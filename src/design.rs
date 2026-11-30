//! Minimum-energy filter design: minimize sum h[n]^2 over causal real h subject to Re H >= 1 on [0,
//! wlo], phase >= theta on [wlo, whi], and |H| <= hmax at all frequencies.  The first two apply to
//! the filter followed by a delay: there H stands for e^{-jw delay} H.  MATH.md derives everything
//! here.
//!
//! Few constraints are active at the optimum, so this is an exchange method: solve the QP on a
//! sparse set of frequencies, find where denser check grids are still violated, add those
//! frequencies, drop the clearly slack ones, and repeat until nothing is violated.
//!
//! A design can end in infinite tails, fixed shapes with one amplitude each, which model the
//! infinite-tap limit.  That limit's response is singular at the band edges (a log at whi, a cusp
//! at wlo), so plain taps approach it only as 1/taps.  Power-law tails c n^-s cos(n w0 + phi) carry
//! the singularities.  Such a design is made on a warped frequency axis, tan(p/2) = r tan(w/2),
//! which centres the band edges on [0, pi] however low they are, and its taps and tails are then
//! coefficients of the warped basis (the discrete Laguerre functions).  Where two singularities
//! still lie close together (the edges of a narrow band, or a wide band's edges and their mirror
//! images), decaying tails c (1 - rate)^n cos(n w0 + phi) carry what lies between the taps and the
//! power laws.  A dozen or two taps are then enough for any band.  With tails the phase band also
//! requires Re(e^{-j theta} H) >= 0, which keeps H on the +e^{j theta} side of the origin.

use clarabel::algebra::CscMatrix;
use clarabel::solver::{
    DefaultSettingsBuilder, DefaultSolver, IPSolver, SolverStatus, SupportedConeT,
};
use num_complex::Complex64;
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spec {
    pub wlo: f64,   // radians per sample
    pub theta: f64, // minimum phase lead, radians
    pub whi: f64,
    pub hmax: f64,  // infinite for no ceiling
    pub delay: f64, // samples of delay after the filter, which the gain and phase floors include
}

/// Why there is no design.
#[derive(Debug, PartialEq)]
pub enum Failure {
    Infeasible,
    Numerical, // neither a reliable design nor a proof of infeasibility
    Cancelled,
}

/// The tail t[n] = q^n n^-s cos(n w0 + phi), which continues a design past its taps.  In a warped
/// design n counts the warped basis's functions and w0 is a warped frequency.  A tail is either a
/// power law (q = 1), for a singularity of the response at w0, or a decaying exponential (s = 0, w0
/// = 0 or pi), for what a wide phase band leaves near that end of the axis.
#[derive(Clone)]
struct Tail {
    w0: f64,
    phi: f64,
    q: f64,
    li: Polylog, // of order s
}

impl Tail {
    fn power(w0: f64, phi: f64, s: f64) -> Self {
        let (q, li) = (1.0, Polylog::new(s));
        Tail { w0, phi, q, li }
    }

    fn decaying(w0: f64, phi: f64, rate: f64) -> Self {
        let (q, li) = (1.0 - rate, Polylog::new(0.0));
        Tail { w0, phi, q, li }
    }

    /// Whether the tail's response has a log singularity, at w0.
    fn log(&self) -> bool {
        self.q == 1.0 && self.li.s == 1.0
    }

    fn term(&self, n: usize) -> f64 {
        let n = n as f64;
        self.q.powf(n) * n.powf(-self.li.s) * (n * self.w0 + self.phi).cos()
    }

    /// sum_{n >= 1} t[n] e^{-jwn}.
    fn response(&self, w: f64) -> Complex64 {
        let e = Complex64::from_polar(1.0, self.phi);
        let (up, down) = (
            self.li.at(self.q, self.w0 - w),
            self.li.at(self.q, -self.w0 - w),
        );
        0.5 * (e * up + e.conj() * down)
    }
}

pub struct Solution {
    pub h: Vec<f64>, // the taps (of a design with tails: its first coefficients in the warped basis)
    pub delay: f64,  // the delay it was designed for
    warp: f64,       // r of the frequency axis it was designed on: 1 unless it has tails
    tails: Vec<(Tail, f64)>, // each tail with its amplitude
    // h minus the tails' terms for n < taps, so that the response can use the tails' full sums.
    fir: Vec<f64>,
}

impl Solution {
    /// Frequencies where the response is infinite (log singularities of the limit's tails).
    pub fn singularities(&self) -> impl Iterator<Item = f64> + '_ {
        (self.tails.iter())
            .filter(|(t, c)| t.log() && *c != 0.0)
            .map(|(t, _)| warp(1.0 / self.warp, t.w0))
    }

    /// The response of the filter followed by its delay, e^{-jw delay} H(e^{jw}): infinite within a
    /// relative 1e-9 of a log singularity (so plots skip it).
    pub fn response(&self, w: f64) -> Complex64 {
        if self.singularities().any(|w0| (w - w0).abs() < 1e-9 * w0) {
            return Complex64::new(f64::INFINITY, 0.0);
        }
        let p = warp(self.warp, w);
        let tails = self.tails.iter().map(|(t, c)| c * t.response(p));
        Complex64::from_polar(1.0, -w * self.delay)
            * envelope(self.warp, p)
            * (dtft(&self.fir, p) + tails.sum::<Complex64>())
    }

    /// sum h[n]^2 over taps and tails.
    #[cfg(test)]
    fn energy(&self) -> f64 {
        let (tails, c): (Vec<Tail>, Vec<f64>) = self.tails.iter().cloned().unzip();
        let g = gram(&tails, self.h.len());
        let quad: f64 = (0..c.len())
            .flat_map(|i| (0..c.len()).map(move |j| (i, j)))
            .map(|(i, j)| c[i] * g[i][j] * c[j])
            .sum();
        self.h.iter().map(|v| v * v).sum::<f64>() + quad
    }
}

/// Jobs and their outcomes as plain numbers, which is how a web page passes them to and from the
/// workers that run its designs.
#[cfg(any(target_arch = "wasm32", test))]
pub mod wire {
    use super::*;

    pub fn job(spec: Spec, taps: usize, limit: bool, fine: bool) -> Vec<f64> {
        let (taps, limit, fine) = (taps as f64, limit as u8 as f64, fine as u8 as f64);
        vec![
            spec.wlo, spec.theta, spec.whi, spec.hmax, spec.delay, taps, limit, fine,
        ]
    }

    /// Runs a job.  Its outcome is the solution's numbers, or for a failure a single one.
    pub fn run(job: &[f64]) -> Vec<f64> {
        let &[wlo, theta, whi, hmax, delay, taps, limit, fine] = job else {
            panic!("not a job");
        };
        let spec = Spec {
            wlo,
            theta,
            whi,
            hmax,
            delay,
        };
        match design(spec, taps as usize, limit != 0.0, fine != 0.0, || false) {
            Ok(s) => {
                let tails = s.tails.iter();
                let tails = tails.flat_map(|(t, c)| [t.w0, t.phi, t.q, t.li.s, *c]);
                let head = [s.delay, s.warp, s.h.len() as f64];
                (head.into_iter().chain(s.h).chain(s.fir).chain(tails)).collect()
            }
            Err(Failure::Infeasible) => vec![0.0],
            Err(_) => vec![1.0],
        }
    }

    pub fn outcome(wire: &[f64]) -> Result<Solution, Failure> {
        match *wire {
            [delay, warp, taps, ref rest @ ..] => {
                let (h, rest) = rest.split_at(taps as usize);
                let (fir, tails) = rest.split_at(taps as usize);
                let tail = |&[w0, phi, q, s, amplitude]: &[f64; 5]| {
                    let li = Polylog::new(s);
                    (Tail { w0, phi, q, li }, amplitude)
                };
                Ok(Solution {
                    h: h.to_vec(),
                    delay,
                    warp,
                    tails: tails.as_chunks().0.iter().map(tail).collect(),
                    fir: fir.to_vec(),
                })
            }
            [0.0] => Err(Failure::Infeasible),
            _ => Err(Failure::Numerical),
        }
    }
}

/// The frequency warp tan(p/2) = r tan(w/2) of [0, pi] onto itself, which stretches the low
/// frequencies by r; 1/r undoes it.  It belongs to the discrete Laguerre functions whose pole a has
/// (1 + a) / (1 - a) = r: an orthonormal basis of the causal sequences, whose k-th function has the
/// response envelope(p) e^{-jkp} at the warped frequency p.  So a filter with coefficients c in
/// that basis has the energy sum c[k]^2, and its response is the envelope times the plain response
/// of c at p.
fn warp(r: f64, w: f64) -> f64 {
    2.0 * (r * (w / 2.0).sin()).atan2((w / 2.0).cos())
}

/// The warped basis's envelope sqrt(1 - a^2) / (1 - a e^{-jw}), at the warped frequency p.
fn envelope(r: f64, p: f64) -> Complex64 {
    ((r + 1.0) + (r - 1.0) * Complex64::from_polar(1.0, -p)) / (2.0 * r.sqrt())
}

/// The decaying tails' rates at a pair of singularities run from DECAY.0 / taps, the fastest that
/// outlasts the taps, down to DECAY.1 times half the distance between the pair, each DECAY.2
/// times slower than the last.
const DECAY: (f64, f64, f64) = (4.0, 0.25, 1.5);

/// The pairs of singularities that can lie closer together than the taps resolve, each as its
/// midpoint and half the distance between the two: the lowest band edge and its mirror image
/// about 0, the highest and its mirror image about pi, and the two edges of a phase band.
fn pairs(wlo: f64, whi: f64) -> Vec<(f64, f64)> {
    let mut pairs = vec![(0.0, wlo), (PI, PI - wlo.max(whi))];
    if whi > wlo {
        pairs.push(((wlo + whi) / 2.0, (whi - wlo) / 2.0));
    }
    pairs
}

/// The tails that model the infinite-tap limit past `taps` coefficients, for band edges at the
/// warped frequencies wlo and whi (whi < wlo without a phase band).  MATH.md 3 derives them.
fn tail_model(wlo: f64, whi: f64, theta: f64, hmax: f64, taps: usize) -> Vec<Tail> {
    // Power laws, in both phases, by order.  At wlo with a phase band, the cusp's first two terms:
    // orders 1 + alpha and 2 + alpha, alpha = 1/2 + theta/pi.  Where a constraint stops (whi, or wlo
    // without a phase band) the singularity is a log, of orders 1 and 2.  A ceiling caps the log on
    // an interval that starts at that edge, where the response turns off the floor's line onto the
    // circle |H| = hmax.  That is a junction like the cusp, of orders 1 + beta and 2 + beta, with
    // beta the angle between line and circle over pi: 1/2 for the phase floor's ray, which meets the
    // circle squarely, and more for the gain floor's line Re H = 1.  The interval can be far too
    // narrow to resolve, the response outside it still log-like, so under a ceiling these edges
    // get all four orders: the ceiling then holds to within a hair of the edge (see `clear`), an
    // interval that carries no energy to speak of.
    let stop: Vec<f64> = if hmax.is_finite() {
        let beta = if whi > wlo {
            0.5
        } else {
            1.0 - (1.0 / hmax).acos() / PI
        };
        vec![1.0, 1.0 + beta, 2.0, 2.0 + beta]
    } else {
        vec![1.0, 2.0]
    };
    let edges: Vec<(f64, Vec<f64>)> = if whi > wlo {
        let s = 1.5 + theta / PI;
        vec![(whi, stop), (wlo, vec![s, s + 1.0])]
    } else {
        vec![(wlo, stop)]
    };
    let mut tails: Vec<Tail> = (edges.into_iter())
        .flat_map(|(w0, orders)| orders.into_iter().map(move |s| (w0, s)))
        .flat_map(|(w0, s)| [0.0, PI / 2.0].map(|phi| Tail::power(w0, phi, s)))
        .collect();
    tails.sort_by(|a, b| a.li.s.total_cmp(&b.li.s));
    // Decaying exponentials.  The power laws hold only far out, past n = 1 / (the distance between
    // neighbouring singularities).  A pair closer together than the taps resolve leaves the
    // coefficients between the taps and there to follow some other course: for a wide phase band,
    // whose edges lie close to the ends of the axis and so to their own mirror images, a power of
    // n set by the phase floor.  Exponentials at the pair's midpoint, with rates in a fixed ratio,
    // follow any such course closely.  With a few dozen taps, an ordinary band has no such pair.
    for (mid, half) in pairs(wlo, whi) {
        let fastest = (DECAY.0 / taps as f64).min(0.5);
        let rates = std::iter::successors(Some(fastest), |rate| Some(rate / DECAY.2))
            .take_while(|rate| *rate >= (DECAY.1 * half).max(1e-9));
        // In both phases, though at 0 and pi the sine is identically 0.
        let phases = if mid % PI == 0.0 { 1 } else { 2 };
        tails.extend(rates.flat_map(|rate| {
            (0..phases).map(move |k| Tail::decaying(mid, k as f64 * PI / 2.0, rate))
        }));
    }
    tails
}

/// How many coefficients to give an infinite-tap limit before its tails.  The tails carry nearly
/// all of it, so a dozen do while dragging.  A final design gets more, and more again under a
/// ceiling, whose far end no tail models (MATH.md 3.6).
pub fn limit_taps(spec: &Spec, fine: bool) -> usize {
    match (fine, spec.hmax.is_finite()) {
        (false, _) => 12,
        (true, false) => 24,
        (true, true) => 32,
    }
}

/// Designs `taps` coefficients, and with `limit` the tails that follow them to model the
/// infinite-tap limit.  `fine` checks the constraints on denser grids: for final designs, not live
/// dragging.  `cancelled` is polled, to stop early.
pub fn design(
    spec: Spec,
    taps: usize,
    limit: bool,
    fine: bool,
    cancelled: impl Fn() -> bool + Clone + Send + Sync + 'static,
) -> Result<Solution, Failure> {
    let Spec {
        wlo,
        theta,
        whi,
        hmax,
        delay,
    } = spec;
    // At wlo, Re H >= 1 and phase >= theta force |H| >= sec(theta) (or just |H| >= 1 without a
    // phase band).  A lower ceiling is infeasible, which the exchange would be slow to prove.
    if hmax < if whi >= wlo { 1.0 / theta.cos() } else { 1.0 } {
        return Err(Failure::Infeasible);
    }
    // Nor can a phase band reach Nyquist with any lead to make up, theta or the delay's lag.  The
    // response is real there, so it would have turned at least half a turn forward since DC, and a
    // causal response never winds forward.
    if whi >= wlo && whi >= PI && (theta > 0.0 || delay > 0.0) {
        return Err(Failure::Infeasible);
    }
    // In the limit a phase band of one point (whi = wlo) costs nothing: a feature that narrows as
    // the taps grow meets it with vanishing energy.  So the limit is the gain-only one.
    let whi = if limit && whi == wlo { 0.0 } else { whi };
    // A design with tails is made on the warped axis that centres its band edges on pi/2 (in tan(w
    // / 2), geometrically), though it never squeezes the low frequencies.  From here on wlo and whi
    // are warped, as is every grid; `turn` knows the true frequency.
    let r = if limit {
        let (ulo, uhi) = ((wlo / 2.0).tan(), (whi / 2.0).tan());
        let centre = if whi > wlo { (ulo * uhi).sqrt() } else { ulo };
        (1.0 / centre).clamp(1.0, 1e12)
    } else {
        1.0
    };
    let (wlo, whi) = if r == 1.0 {
        (wlo, whi)
    } else {
        (warp(r, wlo), warp(r, whi))
    };
    let mut tails = if limit {
        tail_model(wlo, whi, theta, hmax, taps)
    } else {
        vec![]
    };
    // The tails' energy is c' G c, with G their Gram matrix.  Its Cholesky factor L whitens them: u
    // = L' c has the energy |u|^2, so the QP is over (taps, u), with P = I.  A tail that is
    // numerically a combination of those before it (the higher orders far out, where their Gram
    // entries are lost to rounding, or a sine phase at w0 = pi, which is identically 0) is dropped.
    let (chol, independent) = cholesky(&gram(&tails, taps));
    let mut keep = independent.iter();
    tails.retain(|_| *keep.next().unwrap());
    let nv = taps + tails.len();
    let (rot, back) = (
        Complex64::from_polar(1.0, PI / 2.0 - theta),
        Complex64::from_polar(1.0, -theta),
    );

    // Each tail's terms for n < taps.  From n = taps on, a tail's response is its full sum (a
    // polylog) minus these.  So x = (taps, amplitudes) has the response of y = fold(x), the taps
    // less each amplitude times its head, with the tails' full sums.
    let heads: Vec<Vec<f64>> = (tails.iter())
        .map(|t| {
            (0..taps)
                .map(|n| if n == 0 { 0.0 } else { t.term(n) })
                .collect()
        })
        .collect();
    let fold = |x: &[f64]| -> Vec<f64> {
        let mut y = x.to_vec();
        for (head, c) in heads.iter().zip(&x[taps..]) {
            y[..taps]
                .iter_mut()
                .zip(head)
                .for_each(|(y, g)| *y -= c * g);
        }
        y
    };
    // A constraint point: a frequency, kept just off the log singularities, and the tails' full
    // sums there.  `clear` is how far off: a relative 2e-10 of the singularity's distance from the
    // nearer end of the axis, which is much the same fraction of its true frequency.
    type Point = (f64, Vec<Complex64>);
    let clear = |w0: f64| (2e-10 * w0.min(PI - w0)).max(1e-12);
    let point = |w: f64| -> Point {
        let log = tails
            .iter()
            .find(|t| t.log() && (w - t.w0).abs() < clear(t.w0) / 2.0);
        let w = log.map_or(w, |t| t.w0 - clear(t.w0));
        (w, tails.iter().map(|t| t.response(w)).collect())
    };
    // For a folded vector y: the tails' part of H given their full sums `sums`, and the delayed H
    // at a point.  The constraints only ever see the delayed response, H times `turn`.
    let tail_part = |y: &[f64], sums: &[Complex64]| -> Complex64 {
        sums.iter().zip(&y[taps..]).map(|(r, c)| r * c).sum()
    };
    // `turn` is the delay and, on a warped axis, the basis's envelope.  Scaling that down by
    // sqrt(r) keeps the QP's numbers of order 1 however low the band; the coefficients are scaled
    // back at the end.
    let turn =
        |w: f64| Complex64::from_polar(1.0, -warp(1.0 / r, w) * delay) * envelope(r, w) / r.sqrt();
    let eval =
        |y: &[f64], (w, sums): &Point| turn(*w) * (dtft(&y[..taps], *w) + tail_part(y, sums));

    // Constraints come in three kinds, indexed 0, 1, 2 throughout: the gain floor, the phase floor
    // and the ceiling.  `violation` is positive where one is broken: the gain shortfall 1 - Re H;
    // degrees below theta (or with tails, past theta + 90 deg, the far side of the origin); |H| /
    // hmax - 1.  A point is violated above LIMIT, or ten times that while dragging, and stays in the
    // QP while within 1000 LIMIT of violation.
    const LIMIT: [f64; 3] = [1e-5, 1e-3, 1e-5];
    let limits = LIMIT.map(|l| if fine { l } else { 10.0 * l });
    let violation = |kind: usize, hw: Complex64| match kind {
        0 => 1.0 - hw.re,
        1 => {
            let below = ((hw * rot).re / hw.norm()).asin();
            let behind = if limit {
                (-(hw * back).re / hw.norm()).asin()
            } else {
                below
            };
            below.max(behind).to_degrees()
        }
        _ => hw.norm() / hmax - 1.0,
    };
    // Rows (or cone entries) per point of each kind, and so multipliers per point.
    let width = [1, 1 + limit as usize, 3];

    // The QP over the active points, for `solve_qp`, in the taps and the whitened tail amplitudes.
    // Rows: per gain point -Re H <= -1; per phase point Re(e^{j(pi/2 - theta)} H) <= 0, and with
    // tails -Re(e^{-j theta} H) <= 0; per ceiling point the cone (hmax, Re H, Im H).
    let qp = |[wa, wp, wm]: &[Vec<Point>; 3], qr: bool| -> Result<(Vec<f64>, Vec<f64>), Failure> {
        let lin = wa.len() + wp.len() * width[1];
        // The delayed H's coefficient on each variable at a point: e^{-jwn} per tap, then each
        // tail's full sum minus its head, whitened (t' = L^-1 t, since c' t = u' L^-1 t), all times
        // `turn`.
        let response = |(w, sums): &Point| -> Vec<Complex64> {
            let (z, turn) = (Complex64::from_polar(1.0, -w), turn(*w));
            let fir: Vec<Complex64> =
                std::iter::successors(Some(Complex64::new(1.0, 0.0)), |p| Some(p * z))
                    .take(taps)
                    .collect();
            let tails = sums
                .iter()
                .zip(&heads)
                .map(|(r, g)| r - fir.iter().zip(g).map(|(z, g)| z * g).sum::<Complex64>());
            let mut tails: Vec<Complex64> = tails.collect();
            for i in 0..tails.len() {
                let before: Complex64 = (0..i).map(|j| chol[i][j] * tails[j]).sum();
                tails[i] = (tails[i] - before) / chol[i][i];
            }
            fir.into_iter().chain(tails).map(|c| turn * c).collect()
        };
        // (Clarabel row, coefficients over the variables)
        let mut rows: Vec<(usize, Vec<f64>)> = vec![];
        for p in wa {
            rows.push((rows.len(), response(p).iter().map(|z| -z.re).collect()));
        }
        for p in wp {
            let z = response(p);
            rows.push((rows.len(), z.iter().map(|z| (z * rot).re).collect()));
            if limit {
                rows.push((rows.len(), z.iter().map(|z| -(z * back).re).collect()));
            }
        }
        for (i, p) in wm.iter().enumerate() {
            let z = response(p);
            rows.push((lin + 3 * i + 1, z.iter().map(|z| -z.re).collect()));
            rows.push((lin + 3 * i + 2, z.iter().map(|z| -z.im).collect()));
        }
        if cancelled() {
            return Err(Failure::Cancelled);
        }
        let b: Vec<f64> = (wa.iter().map(|_| -1.0))
            .chain((0..lin - wa.len()).map(|_| 0.0))
            .chain(wm.iter().flat_map(|_| [hmax, 0.0, 0.0]))
            .collect();
        let cones: Vec<_> = [SupportedConeT::NonnegativeConeT(lin)]
            .into_iter()
            .chain(wm.iter().map(|_| SupportedConeT::SecondOrderConeT(3)))
            .collect();
        let (mut x, z) = solve_qp(nv, &rows, &b, &cones, qr, &cancelled)?;
        // The tails' amplitudes from the whitened ones: L' c = u.
        for i in (0..chol.len()).rev() {
            let after: f64 = (i + 1..chol.len()).map(|j| chol[j][i] * x[taps + j]).sum();
            x[taps + i] = (x[taps + i] - after) / chol[i][i];
        }
        Ok((x, z))
    };
    // Solves the QP (over QR factors if `qr`, directly if that fails), then drops the points that
    // have no multiplier and are clearly slack.  A dropped point comes back if it is violated
    // again.
    let solve = |active: &mut [Vec<Point>; 3], qr: bool| -> Result<Vec<f64>, Failure> {
        let (x, z) = match qp(active, qr) {
            Err(Failure::Numerical) if qr => qp(active, false),
            r => r,
        }?;
        let y = fold(&x);
        let tol = 1e-6 * z.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let mut z = &z[..];
        for (k, points) in active.iter_mut().enumerate() {
            let (mine, rest) = z.split_at(points.len() * width[k]);
            z = rest;
            let mut multipliers = mine.chunks(width[k]);
            points.retain(|p| {
                let m = multipliers.next().unwrap();
                m.iter().map(|v| v * v).sum::<f64>().sqrt() > tol
                    || violation(k, eval(&y, p)) > -1e3 * LIMIT[k]
            });
        }
        Ok(x)
    };

    // A grid on [lo, hi] with (taps + delay) * spacing at most `density`: the ends and the FFT bins
    // pi k / K between them (K = bins(density), a power of two), so that one FFT evaluates the
    // whole grid.  A band with fewer than `min` bins gets `min` even steps instead.  With `crowd`,
    // points also close in on each end geometrically (to 1e-8 of the band), where tails are
    // singular.  On a warped axis the envelope adds 1 to the taps, and the delay, which turns
    // fastest towards Nyquist there, gets points of its own in `bands`.
    let bins = |density: f64| {
        let degree = taps as f64 + if r == 1.0 { delay } else { 1.0 };
        ((degree * PI / density).ceil() as usize).next_power_of_two()
    };
    let grid = |lo: f64, hi: f64, density: f64, min: usize| -> Vec<f64> {
        let k = bins(density) as f64;
        let (a, b) = (
            (lo * k / PI).ceil() as usize,
            (hi * k / PI).floor() as usize,
        );
        if b + 1 >= a + min {
            let inner = (a..=b).map(|i| PI * i as f64 / k);
            [lo].into_iter().chain(inner).chain([hi]).collect()
        } else {
            (0..=min)
                .map(|i| lo + (hi - lo) * i as f64 / min as f64)
                .collect()
        }
    };
    let log_at = |w: f64| tails.iter().any(|t| t.log() && t.w0 == w);
    let bands = |density: f64, min: usize, crowd: bool, bands: &[(f64, f64)]| -> Vec<Point> {
        let mut g = vec![];
        for &(lo, hi) in bands.iter().filter(|(lo, hi)| lo <= hi) {
            let mut band = grid(lo, hi, density, min);
            band.extend((1..=16).filter(|_| crowd).flat_map(|k| {
                let d = (hi - lo) * 10f64.powf(-0.5 * k as f64);
                [lo + d, hi - d]
            }));
            if r != 1.0 && delay > 0.0 {
                // Points evenly spaced in true frequency, with delay * spacing at most `density`.
                let (a, b) = (warp(1.0 / r, lo), warp(1.0 / r, hi));
                let n = (delay * (b - a) / density).ceil() as usize;
                band.extend((1..n).map(|i| warp(r, a + (b - a) * i as f64 / n as f64)));
            }
            // Around a close pair of singularities the tails' responses vary with the distance d
            // from its midpoint, in proportion to d (the decaying tails have their poles there).
            // So on either side of each, points d * density / 2 apart, from a fraction of the
            // pair's own size out to where the grid itself is that dense.  That is none at all
            // for an ordinary band.
            for (mid, half) in pairs(wlo, whi).into_iter().filter(|_| limit) {
                let reach = 2.0 / (taps as f64 + 1.0);
                let ds = std::iter::successors(Some(DECAY.1 * half), |d| {
                    Some(d * (1.0 + density / 2.0))
                });
                let ws = ds
                    .take_while(|d| *d < reach)
                    .flat_map(|d| [mid - d, mid + d]);
                band.extend(ws.filter(|w| lo < *w && *w < hi));
            }
            // Points stay clear of a log singularity at either end of the band.
            let (above, below) = (lo + clear(lo), hi - clear(hi));
            let (at_lo, at_hi) = (log_at(lo), log_at(hi));
            g.extend(band.into_iter().map(|w| {
                if at_lo && w < above {
                    above
                } else if at_hi && w > below {
                    below
                } else {
                    w
                }
            }));
        }
        g.sort_by(f64::total_cmp);
        g.dedup();
        g.into_iter().map(point).collect()
    };
    // Start sparse, at taps * spacing = 2: the exchange fills in where needed.
    let mut active = [
        bands(2.0, 4, false, &[(0.0, wlo)]),
        bands(2.0, 4, false, &[(wlo, whi)]),
        vec![],
    ];
    let mut qr = true;
    let mut x = solve(&mut active, qr)?;
    // Check grids have taps * spacing = 1 while dragging, and are 4x denser for final designs.
    // Between grid points a constraint can dip by (taps * spacing)^2 / 8 max |H| (Bernstein's
    // inequality), so the gain and phase grids are made denser by sqrt(max |H|) over their band,
    // which `scales` returns.  With tails that max is over the gain band's constrained points: they
    // include the junction at wlo, where |H| can be large, and the log singularity at whi is
    // crowded anyway.
    let (base, min0) = if fine { (0.25, 100.0) } else { (1.0, 10.0) };
    let scales = |x: &[f64], gain_points: &[Point]| -> [f64; 2] {
        let scale = |peak: f64| peak.sqrt().min(32.0);
        if limit {
            let y = fold(x);
            let norms = gain_points.iter().map(|p| eval(&y, p).norm());
            return [scale(norms.fold(1.0, f64::max)); 2];
        }
        let k = bins(base);
        let table = fft(&x[..taps], 2 * k);
        [(0.0, wlo), (wlo, whi)].map(|(lo, hi)| {
            let inner = (0..=k)
                .filter(|i| (lo..=hi).contains(&(PI * *i as f64 / k as f64)))
                .map(|i| table[i]);
            let ends = [lo, hi].map(|w| dtft(&x[..taps], w));
            scale(inner.chain(ends).map(|z| z.norm()).fold(1.0, f64::max))
        })
    };
    // A violation in units of 100 LIMIT: above 1 at convergence, the design has failed.  The phase
    // is measured as a distance relative to max(1, |H|), since degrees blow up where H passes near
    // 0.
    let gross = |kind: usize, hw: Complex64| match kind {
        1 => {
            let behind = if limit { -(hw * back).re } else { f64::MIN };
            (hw * rot).re.max(behind) / (1e-3 * hw.norm().max(1.0))
        }
        _ => violation(kind, hw) / 1e-3,
    };
    // A check grid `s` times denser than the base, and its FFT size.
    let grid_for = |s: f64, bands_: &[(f64, f64)]| {
        let grid = bands(base / s, (min0 * s) as usize, limit, bands_);
        (grid, bins(base / s))
    };
    let mut scale = scales(&x, &active[0]);
    loop {
        let checks = [
            grid_for(scale[0], &[(0.0, wlo)]),
            grid_for(scale[1], &[(wlo, whi)]),
            if hmax.is_finite() {
                // Split at each band edge, so that the grid crowds both sides of the tails there.
                let top = wlo.max(whi);
                grid_for(1.0, &[(0.0, wlo), (wlo, top), (top, PI)])
            } else {
                (vec![], 1)
            },
        ];
        // The points to add for one kind: each violated local maximum on its check grid, refined
        // (see `refine`), and the grossest violation.  Frequencies already in `active` are left
        // out: their violation is solver tolerance, and adding them again would loop forever.  Also
        // returns the largest gross violation over the grid and `active`.
        let worst = |x: &[f64], kind: usize, active: &[Point]| {
            let (check, k) = &checks[kind];
            let (k, v) = (*k, |hw| violation(kind, hw));
            let y = &fold(x)[..];
            // The solver can leave a constrained point in violation, by its own tolerance.  Other
            // points are then violated as much, and constraining them too gains nothing, so only
            // points violated by the limit more than that are added.
            let slop = active.iter().map(|p| v(eval(y, p))).fold(0.0, f64::max);
            let limit = limits[kind] + slop;
            // H on the FFT bins pi i / K, where an FFT is cheaper than evaluating each point.
            let table = (check.len() * taps > 8 * k).then(|| fft(&y[..taps], 2 * k));
            let at = |p: &Point| {
                let bin = (p.0 * k as f64 / PI).round();
                match &table {
                    Some(t) if bin * PI / k as f64 == p.0 => {
                        turn(p.0) * (t[bin as usize] + tail_part(y, &p.1))
                    }
                    _ => eval(y, p),
                }
            };
            let vs: Vec<f64> = check.iter().map(|p| v(at(p))).collect();
            let f = |w: f64| v(eval(y, &point(w)));
            let peaks = (0..vs.len()).filter(|&i| {
                (i == 0 || vs[i] >= vs[i - 1]) && (i + 1 == vs.len() || vs[i] >= vs[i + 1])
            });
            let found = peaks.filter_map(|i| {
                let (l, r) = (i.saturating_sub(1), (i + 1).min(vs.len() - 1));
                let (ws, fs) = ([l, i, r].map(|j| check[j].0), [l, i, r].map(|j| vs[j]));
                refine(ws, fs, l < i && i < r, limit, fine, f)
            });
            let mut points = found
                .filter(|w| !active.iter().any(|p| p.0 == *w))
                .map(point)
                .collect::<Vec<_>>();
            // The grossest violation on the grid is added too if it is beyond its limit.  It need
            // not be at a peak of `violation`: where H crosses the origin inside the phase band,
            // the angle peaks at the crossing, and constraining that alone only moves the crossing.
            let (worst, w) = (check.iter())
                .map(|p| (gross(kind, at(p)), p.0))
                .fold((f64::MIN, 0.0), |a, b| if b.0 > a.0 { b } else { a });
            if worst > 1.0 && !active.iter().chain(&points).any(|p| p.0 == w) {
                points.push(point(w));
            }
            let most = (active.iter())
                .map(|p| gross(kind, eval(y, p)))
                .fold(worst, f64::max);
            (points, most)
        };
        // Each round adds at least one point.  Reaching the round cap is a failure, not a design
        // that may break its constraints.  So is converging on a design that is still grossly
        // violated when solved directly: the solver's relative tolerance is too loose next to huge
        // coefficients (e.g. a few taps with a steep phase floor at very low frequencies).
        for round in 0.. {
            let found: [_; 3] = std::array::from_fn(|kind| worst(&x, kind, &active[kind]));
            if found.iter().all(|(points, _)| points.is_empty()) {
                if found.iter().all(|&(_, most)| most <= 1.0) {
                    break;
                }
                if !qr {
                    return Err(Failure::Numerical);
                }
                qr = false;
            }
            if round == 100 {
                return Err(Failure::Numerical);
            }
            for (points, (new, _)) in active.iter_mut().zip(found) {
                points.extend(new);
            }
            x = solve(&mut active, qr)?;
        }
        // Done unless max |H| has grown enough to need denser grids.
        let now = scales(&x, &active[0]);
        if now.iter().zip(&scale).all(|(n, s)| *n <= 1.5 * s) {
            break;
        }
        scale = now;
    }
    x.iter_mut().for_each(|v| *v /= r.sqrt()); // undoes the scaling in `turn`
    Ok(Solution {
        h: x[..taps].to_vec(),
        delay,
        warp: r,
        fir: fold(&x)[..taps].to_vec(),
        tails: tails.into_iter().zip(x[taps..].iter().copied()).collect(),
    })
}

/// Solves the QP in Clarabel form: minimize |x|^2 / 2 subject to b - Ax in `cones`, over `nv`
/// variables with A given by `rows` as (row, coefficients).  Returns x and the multipliers.
///
/// With `qr` the QP is solved over the QR factors of the rows: rows' = Q R, x = Q u, |x| = |u| and
/// rows x = R' u, with u of size min(rows, nv).  That is exact, since the
/// optimum lies in the span of the rows, and several times faster, since R' is triangular where the
/// rows were dense.  But with many nearly dependent rows R is close to singular, and the solver can
/// stall or return an inaccurate answer, so callers fall back to solving directly.
fn solve_qp(
    nv: usize,
    rows: &[(usize, Vec<f64>)],
    b: &[f64],
    cones: &[SupportedConeT<f64>],
    qr: bool,
    cancelled: &(impl Fn() -> bool + Clone + Send + Sync + 'static),
) -> Result<(Vec<f64>, Vec<f64>), Failure> {
    let kq = rows.len().min(nv); // reflectors
    // Householder vectors: Q = H_0 H_1 ... (first r columns)
    let mut reflectors: Vec<Vec<f64>> = vec![];
    let (mut colptr, mut rowval, mut nzval) = (vec![0], vec![], vec![]);
    if qr {
        let mut cols: Vec<Vec<f64>> = rows.iter().map(|(_, v)| v.clone()).collect();
        for k in 0..kq {
            let x = &cols[k][k..];
            let norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            let mut v = x.to_vec();
            v[0] += if x[0] > 0.0 { norm } else { -norm };
            let vn = v.iter().map(|a| a * a).sum::<f64>().sqrt();
            v.iter_mut()
                .for_each(|a| *a /= if vn > 0.0 { vn } else { 1.0 });
            for c in cols[k..].iter_mut() {
                let c = &mut c[k..];
                let d = 2.0 * v.iter().zip(c.iter()).map(|(a, b)| a * b).sum::<f64>();
                c.iter_mut().zip(&v).for_each(|(ci, vi)| *ci -= d * vi);
            }
            reflectors.push(v);
        }
        // Now cols[i][k] = R[k][i], so row i of R' has entries k <= i (and k < taps).
        for k in 0..kq {
            for ((row, _), col) in rows[k..].iter().zip(&cols[k..]) {
                rowval.push(*row);
                nzval.push(col[k]);
            }
            colptr.push(rowval.len());
        }
    } else {
        for k in 0..nv {
            for (row, v) in rows {
                rowval.push(*row);
                nzval.push(v[k]);
            }
            colptr.push(rowval.len());
        }
    }
    let n = if qr { kq } else { nv };
    let a = CscMatrix::new(b.len(), n, colptr, rowval, nzval);
    let p = CscMatrix::identity(n);
    // Healthy solves take 10-40 iterations.  One still going at 80 is stalling on a nearly singular
    // problem: take its best answer (the exchange checks it), or failing that solve directly.
    let settings = DefaultSettingsBuilder::default()
        .verbose(false)
        .max_iter(80)
        .build()
        .unwrap();
    let mut solver = DefaultSolver::new(&p, &vec![0.0; n], &a, b, cones, settings)
        .map_err(|_| Failure::Numerical)?;
    solver.set_termination_callback({
        let cancelled = cancelled.clone();
        move |_| cancelled()
    });
    solver.solve();
    match solver.solution.status {
        SolverStatus::Solved | SolverStatus::AlmostSolved => {
            let mut x = solver.solution.x.clone();
            if qr {
                x.resize(nv, 0.0);
                for (k, v) in reflectors.iter().enumerate().rev() {
                    let d = 2.0 * v.iter().zip(&x[k..]).map(|(a, b)| a * b).sum::<f64>();
                    x[k..].iter_mut().zip(v).for_each(|(xi, vi)| *xi -= d * vi);
                }
            }
            Ok((x, solver.solution.z.clone()))
        }
        SolverStatus::PrimalInfeasible | SolverStatus::AlmostPrimalInfeasible => {
            Err(Failure::Infeasible)
        }
        _ if cancelled() => Err(Failure::Cancelled),
        _ => Err(Failure::Numerical),
    }
}

/// Refines a local maximum of the violation `f` at grid point x1, between its neighbours x0 and x2
/// (`interior` if it has both), to a frequency where `f` exceeds `limit`, if there is one: by
/// golden-section search between the neighbours for `fine` designs, otherwise the peak of the
/// parabola through the three points.
fn refine(
    [x0, x1, x2]: [f64; 3],
    [y0, y1, y2]: [f64; 3],
    interior: bool,
    limit: f64,
    fine: bool,
    f: impl Fn(f64) -> f64,
) -> Option<f64> {
    let (mut top, mut w) = (y1, x1);
    let (d0, d2) = (x1 - x0, x1 - x2);
    let den = d0 * (y1 - y2) - d2 * (y1 - y0);
    if interior && den != 0.0 {
        let xv = (x1 - 0.5 * (d0 * d0 * (y1 - y2) - d2 * d2 * (y1 - y0)) / den).clamp(x0, x2);
        // The parabola's value there, in Newton's form.
        let (s0, s2) = ((y1 - y0) / d0, (y1 - y2) / d2);
        let yv = y0 + (xv - x0) * (s0 + (s2 - s0) / (x2 - x0) * (xv - x1));
        if yv > top {
            (top, w) = (yv, xv);
        }
    }
    if top.is_nan() || top <= limit {
        return None;
    }
    if !fine {
        // The parabola can overestimate a sharp peak, so check it (adding it regardless could
        // cycle).
        return [(w, f(w)), (x1, y1)]
            .into_iter()
            .find(|p| p.1 > limit)
            .map(|p| p.0);
    }
    let (mut a, mut b) = (x0, x2);
    let g = (5f64.sqrt() - 1.0) / 2.0;
    let (mut c, mut d) = (b - g * (b - a), a + g * (b - a));
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..30 {
        if fc > fd {
            (b, d, fd) = (d, c, fc);
            c = b - g * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + g * (b - a);
            fd = f(d);
        }
    }
    let best = [(x1, y1), (c, fc), (d, fd)]
        .into_iter()
        .max_by(|p, q| p.1.total_cmp(&q.1))
        .unwrap();
    (best.1 > limit).then_some(best.0)
}

/// sum_n h[n] e^{-jwn}.
fn dtft(h: &[f64], w: f64) -> Complex64 {
    let z = Complex64::from_polar(1.0, -w);
    (h.iter().rev()).fold(Complex64::new(0.0, 0.0), |acc, &hn| acc * z + hn)
}

/// The DFT sum_n x[n] e^{-2 pi j i n / m}, i <= m / 2, of `x` zero-padded to m.
fn fft(x: &[f64], m: usize) -> Vec<Complex64> {
    let plan = realfft::RealFftPlanner::new().plan_fft_forward(m);
    let mut input = x.to_vec();
    input.resize(m, 0.0);
    let mut out = plan.make_output_vec();
    plan.process(&mut input, &mut out).unwrap();
    out
}

/// The tails' Gram matrix, sum_{n >= start} t_i[n] t_j[n].  With cos a cos b = (cos(a-b) +
/// cos(a+b)) / 2, each entry is two tail sums of n^-(s_i + s_j).
fn gram(tails: &[Tail], start: usize) -> Vec<Vec<f64>> {
    let entry = |a: &Tail, b: &Tail| {
        // The polylog of order s_a + s_b: one tail's own if the other's order is 0.
        let li = if b.li.s == 0.0 {
            a.li.clone()
        } else if a.li.s == 0.0 {
            b.li.clone()
        } else {
            Polylog::new(a.li.s + b.li.s)
        };
        let q = a.q * b.q;
        let diff = Complex64::from_polar(1.0, a.phi - b.phi) * li.tail(start, q, a.w0 - b.w0);
        let sum = Complex64::from_polar(1.0, a.phi + b.phi) * li.tail(start, q, a.w0 + b.w0);
        0.5 * (diff + sum).re
    };
    tails
        .iter()
        .map(|a| tails.iter().map(|b| entry(a, b)).collect())
        .collect()
}

/// The Cholesky factor L (its rows) of a Gram matrix, over the rows and columns that are numerically
/// independent of those before them, and which those are.  One is independent if what is left of
/// its diagonal entry is above 1e-8 of the entry (it is at least 1e-4 radians from the span of
/// those before) and above 1e-13, clear of the rounding in `Polylog::tail`.
fn cholesky(g: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<bool>) {
    let (mut l, mut kept): (Vec<Vec<f64>>, Vec<usize>) = (vec![], vec![]);
    let independent = (0..g.len())
        .map(|i| {
            let mut row: Vec<f64> = vec![];
            for (j, &k) in kept.iter().enumerate() {
                let before: f64 = (0..j).map(|m| row[m] * l[j][m]).sum();
                row.push((g[i][k] - before) / l[j][j]);
            }
            let left = g[i][i] - row.iter().map(|v| v * v).sum::<f64>();
            let independent = left > 1e-8 * g[i][i] && left > 1e-13;
            if independent {
                row.push(left.sqrt());
                l.push(row);
                kept.push(i);
            }
            independent
        })
        .collect();
    (l, independent)
}

/// Li_s(q e^{jx}) = sum_{n >= 1} n^-s q^n e^{jnx} for real s >= 1 and 1/2 <= q <= 1, by its
/// expansion about q e^{jx} = 1:
///
///     Li_s(e^mu) = Gamma(1-s) (-mu)^(s-1) + sum_k zeta(s-k) mu^k / k!,   mu = ln q + jx,
///
/// with x reduced to [-pi, pi), where the terms fall about as fast as 2^-k.  For integer s the
/// singular term and the k = s-1 term combine into mu^(s-1)/(s-1)! (H_(s-1) - ln(-mu)).  The terms
/// don't cancel, so the result is good to rounding, about 1e-16.  The small sum of a tail far out,
/// found by subtracting its head, has that as an absolute error.  For s = 0 the sum is geometric,
/// and needs none of this.
#[derive(Clone)]
struct Polylog {
    s: f64,
    coef: Vec<f64>, // zeta(s-k) / k!, but 0 for integer s's k = s-1
    gamma: f64,     // Gamma(1-s), for non-integer s
}

impl Polylog {
    fn new(s: f64) -> Self {
        let mut fact = 1.0;
        let coef = (0..if s == 0.0 { 0 } else { 60 })
            .map(|k| {
                fact *= k.max(1) as f64;
                let z = s - k as f64;
                if z == 1.0 { 0.0 } else { zeta(z) / fact }
            })
            .collect();
        Polylog {
            s,
            coef,
            gamma: libm::tgamma(1.0 - s),
        }
    }

    fn at(&self, q: f64, x: f64) -> Complex64 {
        let (x, s) = ((x + PI).rem_euclid(2.0 * PI) - PI, self.s);
        if s == 0.0 {
            let z = Complex64::from_polar(q, x);
            return z / (1.0 - z);
        }
        let mu = Complex64::new(q.ln(), x);
        let series = self
            .coef
            .iter()
            .rev()
            .fold(Complex64::new(0.0, 0.0), |acc, &c| acc * mu + c);
        let singular = if mu == Complex64::new(0.0, 0.0) {
            Complex64::new(if s == 1.0 { f64::INFINITY } else { 0.0 }, 0.0)
        } else if s.fract() == 0.0 {
            let n = s as i32 - 1;
            let fact: f64 = (1..=n).map(|i| i as f64).product();
            mu.powi(n) / fact * ((1..=n).map(|i| 1.0 / i as f64).sum::<f64>() - (-mu).ln())
        } else {
            self.gamma * (-mu).powf(s - 1.0)
        };
        series + singular
    }

    /// sum_{n >= start} n^-s q^n e^{jnx}, for start >= 1.
    fn tail(&self, start: usize, q: f64, x: f64) -> Complex64 {
        if self.s == 0.0 {
            let z = Complex64::from_polar(q, x);
            return z.powu(start.max(1) as u32) / (1.0 - z);
        }
        let head: Complex64 = (1..start)
            .map(|n| {
                let size = q.powi(n as i32) * (n as f64).powf(-self.s);
                Complex64::from_polar(size, x * n as f64)
            })
            .sum();
        self.at(q, x) - head
    }
}

/// The Riemann zeta function for real s != 1: Euler-Maclaurin summation from n = 13 for s >= 0, and
/// the functional equation for s < 0.
fn zeta(s: f64) -> f64 {
    if s < 0.0 {
        return 2f64.powf(s)
            * PI.powf(s - 1.0)
            * (PI * s / 2.0).sin()
            * libm::tgamma(1.0 - s)
            * zeta(1.0 - s);
    }
    const B: [f64; 8] = [
        1.0 / 6.0,
        -1.0 / 30.0,
        1.0 / 42.0,
        -1.0 / 30.0,
        5.0 / 66.0,
        -691.0 / 2730.0,
        7.0 / 6.0,
        -3617.0 / 510.0,
    ];
    let n = 13f64;
    let mut z: f64 = (1..13).map(|k| (k as f64).powf(-s)).sum();
    z += n.powf(1.0 - s) / (s - 1.0) + 0.5 * n.powf(-s);
    let (mut poch, mut fact) = (s, 2.0); // rising factorial s (s+1) ... (s+2j-2), and (2j)!
    for (j, b) in B.iter().enumerate() {
        let j = j as f64 + 1.0;
        z += b / fact * poch * n.powf(-s - 2.0 * j + 1.0);
        poch *= (s + 2.0 * j - 1.0) * (s + 2.0 * j);
        fact *= (2.0 * j + 1.0) * (2.0 * j + 2.0);
    }
    z
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(flo: f64, theta: f64, fhi: f64, hmax: f64, delay: f64) -> Spec {
        Spec {
            wlo: flo * PI,
            theta: theta.to_radians(),
            whi: fhi * PI,
            hmax,
            delay,
        }
    }

    const NONE: f64 = f64::INFINITY;

    /// How far a design breaks each constraint at worst: the gain shortfall, the phase shortfall in
    /// degrees, |H| / hmax - 1, and how far Re(e^{-j theta} H) goes negative on the phase band.
    /// The frequencies are spaced evenly, spaced by ratio from wlo / 1000 up, and closing in on
    /// each band edge.
    fn violations(s: &Solution, sp: Spec) -> [f64; 4] {
        let (rot, back) = (
            Complex64::from_polar(1.0, PI / 2.0 - sp.theta),
            Complex64::from_polar(1.0, -sp.theta),
        );
        let low = sp.wlo / 1000.0;
        let even = (0..=6000).map(|k| PI * k as f64 / 6000.0);
        let by_ratio = (0..=6000).map(|k| low * (PI / low).powf(k as f64 / 6000.0));
        let near = [sp.wlo, sp.whi].into_iter().flat_map(|edge| {
            (1..=40).flat_map(move |k| {
                let d = edge * 10f64.powf(-0.2 * k as f64);
                [edge - d, (edge + d).min(PI)]
            })
        });
        let mut worst = [0.0f64; 4];
        for w in even.chain(by_ratio).chain(near) {
            let h = s.response(w);
            if !h.re.is_finite() {
                continue; // a log singularity
            }
            if w <= sp.wlo {
                worst[0] = worst[0].max(1.0 - h.re);
            }
            if (sp.wlo..=sp.whi).contains(&w) {
                worst[1] = worst[1].max(((h * rot).re / h.norm()).asin().to_degrees());
                worst[3] = worst[3].max(-(h * back).re);
            }
            if sp.hmax.is_finite() {
                worst[2] = worst[2].max(h.norm() / sp.hmax - 1.0);
            }
        }
        worst
    }

    /// Final designs keep their constraints to about the limits, and designs made while dragging,
    /// on sparser grids, to about ten times those.
    #[test]
    fn fir_meets_constraints() {
        for (taps, sp) in [
            (32, spec(0.01, 60.0, 0.1, NONE, 0.0)),
            (64, spec(0.01, 30.0, 0.05, 5.0, 0.0)), // active ceiling (unconstrained peak 6.7)
            (256, spec(0.01, 45.0, 0.1, 10.0, 0.5)), // peak 19.6
            (1024, spec(0.01, 30.0, 0.05, 5.0, 0.0)),
            // The taps must lead by up to 225 deg here.
            (64, spec(0.1, 45.0, 0.5, NONE, 2.0)),
        ] {
            for (fine, slack) in [(true, 1.0), (false, 10.0)] {
                let s = design(sp, taps, false, fine, || false).unwrap();
                let [g, p, m, _] = violations(&s, sp);
                assert!(
                    g < 1e-4 * slack && p < 0.01 * slack && m < 1e-4 * slack,
                    "{taps} taps, fine {fine}: gain {g}, phase {p}, ceiling {m}"
                );
            }
        }
        // |H| = sec(89.5 deg) = 115 at the junction, so the gain floor can dip far between check
        // points.
        let sp = spec(0.5, 89.5, 0.5, NONE, 0.0);
        let s = design(sp, 8, false, true, || false).unwrap();
        let [g, p, _, _] = violations(&s, sp);
        assert!(g < 1e-4 && p < 0.01, "gain {g}, phase {p}");
    }

    #[test]
    fn reports_failures() {
        let fir = |sp, taps| design(sp, taps, false, true, || false).map(|s| s.energy());
        let limit = |sp| design(sp, 24, true, true, || false).map(|s| s.energy());
        // A ceiling below sec(theta) can't be met at wlo: found before any solve.
        let low = spec(0.5, 30.0, 0.75, 1.1, 0.0);
        assert_eq!(fir(low, 512), Err(Failure::Infeasible));
        // Phase >= 80 deg up to 0.3 Nyquist needs far more gain than 8: the QP proves it.
        let steep = spec(0.01, 80.0, 0.3, 8.0, 0.0);
        assert_eq!(fir(steep, 16), Err(Failure::Infeasible));
        // The QR-reduced QP stalls on this one (hundreds of nearly dependent ceiling rows); the
        // direct one proves it.
        let stalls = spec(0.001, 60.0, 0.01, 3.0, 0.0);
        assert_eq!(fir(stalls, 1024), Err(Failure::Infeasible));
        // A phase band can't reach Nyquist with any lead to make up, theta or a delay's lag: for
        // no number of taps, so there is no limit either.  With neither, H = 1 will do.
        for sp in [
            spec(0.01, 30.0, 1.0, NONE, 0.0),
            spec(0.1, 0.0, 1.0, NONE, 0.01),
        ] {
            assert_eq!(fir(sp, 64), Err(Failure::Infeasible), "{sp:?}");
            assert_eq!(limit(sp), Err(Failure::Infeasible), "{sp:?}");
        }
        let e = fir(spec(0.1, 0.0, 1.0, NONE, 0.0), 64).unwrap();
        assert!((e - 1.0).abs() < 1e-6, "{e}");
        // Two taps with a phase floor at 1e-8 Nyquist need coefficients ~1e7, where the solver's
        // relative tolerance leaves constraints broken by degrees: a failure, not a design.
        let huge = spec(1e-8, 30.0, 5e-8, NONE, 0.0);
        assert_eq!(fir(huge, 2), Err(Failure::Numerical));
    }

    /// A violation that peaks between a grid point and its neighbour is found from the parabola
    /// through them, even when no grid point is violated itself.
    #[test]
    fn refine_finds_a_peak_between_grid_points() {
        let f = |x: f64| x - 2.0 * x * x; // peaks at 0.25, with the value 0.125
        let (xs, ys) = ([-1.0, 0.0, 1.0], [-3.0, 0.0, -1.0]);
        assert_eq!(refine(xs, ys, true, 0.01, false, f), Some(0.25));
        let w = refine(xs, ys, true, 0.01, true, f).unwrap();
        assert!((w - 0.25).abs() < 1e-6, "{w}");
        assert_eq!(refine(xs, ys, true, 0.2, false, f), None);
    }

    /// The tails' sums, against the sums taken term by term.
    #[test]
    fn tail_sums_match_direct_sums() {
        // Polylogarithms on the unit circle, where the terms fall slowly...
        for s in [1.0, 1.45, 2.0, 2.67, 4.3] {
            for x in [0.3, 2.0, -0.7] {
                let direct: Complex64 = (1..4_000_000)
                    .map(|n| Complex64::from_polar((n as f64).powf(-s), x * n as f64))
                    .sum();
                let z = Polylog::new(s).at(1.0, x);
                assert!(
                    (z - direct).norm() < 2e-5,
                    "Li_{s}(e^j{x}) = {z} vs {direct}"
                );
            }
        }
        let zeta3 = Polylog::new(3.0).at(1.0, 0.0).re;
        assert!((zeta3 - 1.202_056_903_159_594).abs() < 1e-12);
        // ... and inside it, as the decaying tails need them.
        for s in [0.0, 1.0, 1.5, 2.67, 5.0] {
            for q in [0.5f64, 0.9, 0.999] {
                for x in [0.0, 0.3, -PI] {
                    let term = |n: usize| {
                        Complex64::from_polar(q.powi(n as i32) * (n as f64).powf(-s), x * n as f64)
                    };
                    let li = Polylog::new(s);
                    for (start, z) in [(1, li.at(q, x)), (40, li.tail(40, q, x))] {
                        let direct: Complex64 = (start..60_000).map(term).sum();
                        assert!(
                            (z - direct).norm() < 1e-12 * direct.norm().max(1.0),
                            "Li_{s}({q} e^j{x}) from {start} = {z} vs {direct}"
                        );
                    }
                }
            }
        }
        // The Gram matrix of tails of both kinds.
        let tails = [(0.3, 1.0), (0.3, 2.0), (0.05, 1.4), (0.05, 2.4)]
            .into_iter()
            .flat_map(|(w0, s)| [0.0, PI / 2.0].map(|phi| Tail::power(w0, phi, s)))
            .chain(
                [
                    (0.0, 0.0, 0.1),
                    (0.0, 0.0, 0.001),
                    (PI, 0.0, 0.01),
                    (1.2, 0.0, 0.03),
                ]
                .map(|(w0, phi, rate)| Tail::decaying(w0, phi, rate)),
            )
            .chain([Tail::decaying(1.2, PI / 2.0, 0.03)])
            .collect::<Vec<_>>();
        let g = gram(&tails, 64);
        for (i, a) in tails.iter().enumerate() {
            for (j, b) in tails.iter().enumerate() {
                let direct: f64 = (64..1_000_000).map(|n| a.term(n) * b.term(n)).sum();
                assert!(
                    (g[i][j] - direct).abs() < 1e-6,
                    "{i} {j}: {} vs {direct}",
                    g[i][j]
                );
            }
        }
    }

    #[test]
    fn warped_basis_is_orthonormal() {
        // Parseval: the mean of |H|^2 over frequency is the sum of the squared coefficients.
        let h = vec![0.7, -1.3, 0.4, 2.0, -0.6];
        let s = Solution {
            h: h.clone(),
            delay: 0.0,
            warp: 7.3,
            tails: vec![],
            fir: h.clone(),
        };
        let n = 400_000;
        let mean: f64 = (0..n)
            .map(|k| s.response(PI * (k as f64 + 0.5) / n as f64).norm_sqr())
            .sum::<f64>()
            / n as f64;
        let energy: f64 = h.iter().map(|v| v * v).sum();
        assert!((mean - energy).abs() < 1e-9 * energy, "{mean} vs {energy}");
        let w = warp(1.0 / 7.3, warp(7.3, 0.3));
        assert!((w - 0.3).abs() < 1e-15, "{w}");
    }

    /// A limit design, with the taps the GUI gives one.
    fn limit(sp: Spec, fine: bool) -> Solution {
        design(sp, limit_taps(&sp, fine), true, fine, || false).unwrap()
    }

    /// Without a phase band the limit has the closed form E = 2a / (1 + a), a = wlo / pi, at any
    /// frequency.  A phase band of one point changes nothing: a feature that narrows as the taps
    /// grow meets it with vanishing energy.
    #[test]
    fn gain_only_limit_is_exact() {
        for (flo, fhi) in [(0.01, 0.0), (1e-8, 0.0), (0.3, 0.0), (0.01, 0.01)] {
            for fine in [false, true] {
                let e = limit(spec(flo, 30.0, fhi, NONE, 0.0), fine).energy();
                let exact = 2.0 * flo / (1.0 + flo);
                assert!((e / exact - 1.0).abs() < 1e-4, "{flo}, fine {fine}: {e}");
            }
        }
    }

    /// The limit's energy against values that 96 coefficients settle on, and its constraints.  A
    /// final design is within 0.03% without a ceiling and 0.3% under one, whose far end no tail
    /// models, and a design made while dragging within 0.1% and 1.5%.
    #[test]
    fn limit_matches_references() {
        for (sp, energy) in [
            (spec(0.01, 30.0, 0.05, NONE, 0.0), 1.484006),
            (spec(0.01, 30.0, 0.05, NONE, 1.5), 2.248754),
            // A ceiling active from fhi up to about 0.11.  Plain FIR: 2.643 with 1024 taps.
            (spec(0.01, 30.0, 0.05, 3.5, 0.0), 2.46274),
            // A steep floor on a narrow band, where H crosses the origin in early rounds.
            (spec(0.15, 85.0, 0.165, NONE, 0.0), 47.7002),
            // Bands 1% and 3000:1 wide, which lean on the decaying tails.  Without them the GUI's
            // coefficients were 1% and 2.4% off.
            (spec(0.01, 45.0, 0.0101, NONE, 0.0), 0.0294378),
            (spec(1e-4, 45.0, 0.3, NONE, 0.0), 9778.03),
            // A low band: the energy scales with frequency, 31.86 flo here.
            (spec(1e-6, 30.0, 2e-6, NONE, 0.0), 3.186073e-5),
            // No phase band (a point), under a low ceiling: active on a wide interval from flo up.
            (spec(0.2, 30.0, 0.2, 1.2, 1.0), 0.945647),
        ] {
            let (ceiling, band) = (sp.hmax.is_finite(), sp.whi > sp.wlo);
            for (fine, slack) in [(true, 1.0), (false, 5.0)] {
                let s = limit(sp, fine);
                let tolerance = if ceiling { 3e-3 } else { 3e-4 } * slack;
                let e = s.energy();
                assert!(
                    (e / energy - 1.0).abs() < tolerance,
                    "{sp:?}, fine {fine}: {e}"
                );
                let [g, p, m, behind] = violations(&s, sp);
                assert!(
                    g < 1e-4 * slack && m < 1e-4 * slack && (!band || p < 0.01 * slack),
                    "{sp:?}, fine {fine}: gain {g}, phase {p}, ceiling {m}"
                );
                // The phase band stays on the +e^{j theta} side of the origin.
                assert!(!band || behind == 0.0, "{sp:?}: {behind}");
            }
        }
    }

    /// A design comes back from a web worker as it went in.
    #[test]
    fn wire_round_trips() {
        for (sp, taps, limit) in [
            (spec(0.01, 30.0, 0.05, 3.5, 0.5), 32, true),
            (spec(1e-4, 45.0, 0.3, NONE, 0.0), 12, true),
            (spec(0.01, 30.0, 0.05, NONE, 1.0), 64, false),
        ] {
            let direct = design(sp, taps, limit, false, || false).unwrap();
            let sent = wire::outcome(&wire::run(&wire::job(sp, taps, limit, false))).unwrap();
            assert_eq!(direct.h, sent.h);
            assert_eq!(direct.singularities().count(), sent.singularities().count());
            for k in 0..=200 {
                let w = PI * 10f64.powf(-0.03 * k as f64);
                assert_eq!(direct.response(w), sent.response(w), "{sp:?} at {w}");
            }
        }
        let low = wire::job(spec(0.5, 30.0, 0.75, 1.1, 0.0), 64, false, true);
        assert_eq!(
            wire::outcome(&wire::run(&low)).err(),
            Some(Failure::Infeasible)
        );
    }

    /// Plain FIR designs approach the limit from above, as 1 / taps.
    #[test]
    fn fir_converges_on_the_limit() {
        let sp = spec(0.01, 30.0, 0.05, NONE, 0.0);
        let fir = |taps| design(sp, taps, false, true, || false).unwrap().energy();
        let (e256, e1024, limit) = (fir(256), fir(1024), limit(sp, true).energy());
        assert!(limit < e1024 && e1024 < e256, "{limit} {e1024} {e256}");
        let extrapolated = (4.0 * e1024 - e256) / 3.0;
        assert!(
            (extrapolated / limit - 1.0).abs() < 1e-3,
            "{extrapolated} vs {limit}"
        );
    }
}
