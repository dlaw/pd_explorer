//! Minimum-energy filter design: minimize sum h[n]^2 over causal real h subject to Re H >= 1 on [0,
//! wlo], phase >= theta on [wlo, whi], and |H| <= hmax at all frequencies.  The first two apply to
//! the filter followed by a delay: there H stands for e^{-jw delay} H.  MATH.md derives everything
//! here.
//!
//! Each constraint at one frequency is a linear inequality on the taps, a cut: the floors as they
//! stand, and the ceiling as the half-plane that touches its circle where the response has gone
//! through it.  Few cuts bind at the optimum, so this is an exchange method: find the least energy
//! that satisfies the cuts so far (`Working`, a dual active-set method that carries on from the
//! last round's answer), look on denser check grids for where that response still breaks a
//! constraint, add cuts there, and repeat until it breaks none (`exchange`).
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
    cancelled: impl Fn() -> bool,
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
    // Nor can the floors ask for more phase lead than the taps have to give.  Counted from DC,
    // where the gain floor holds H within 90 deg of real, the phase of H at w is the sum of what
    // its zeros add: less than pi - w for a conjugate pair, and half that for a real zero (MATH.md
    // 1.2).  At the top of their band the floors ask for theta (or without a phase band, for more
    // than -90 deg) on top of the delay's lag.  At Nyquist no number of taps has any lead to give.
    let (top, least) = if whi >= wlo {
        (whi, theta)
    } else {
        (wlo, -PI / 2.0)
    };
    let zeros = if limit {
        f64::INFINITY
    } else {
        taps as f64 - 1.0
    };
    let lead = if top >= PI {
        0.0
    } else {
        zeros * (PI - top) / 2.0
    };
    if least + delay * top > lead {
        return Err(Failure::Infeasible);
    }
    let mut model = Model::new(spec, taps, limit, fine);
    let x = exchange(&mut model, &cancelled)?;
    Ok(model.solution(&x))
}

/// The constraints, as they are indexed throughout: the gain floor Re H >= 1 on [0, wlo], the
/// phase floor on [wlo, whi], and the ceiling |H| <= hmax everywhere.  The floors are of the
/// delayed response.
const GAIN: usize = 0;
const PHASE: usize = 1;
const CEILING: usize = 2;

/// The limits of violation for a final design: of the gain 1 - Re H, of the phase in degrees
/// below theta, and of |H| / hmax - 1.  A design made while dragging allows ten times as much.
const LIMIT: [f64; 3] = [1e-5, 1e-3, 1e-5];
/// A round of an exchange leaves for later the floors' violations that, in units of their limits,
/// are less than this part of the floors' worst: for a plain design, and for one with tails.  The
/// second have few variables, so that their solves are cheap, and tails that make each look at
/// the response between grid points dear.
const LAZY: [f64; 2] = [0.05, 0.2];
/// An exchange still adding cuts after this many rounds has failed.
const ROUNDS: usize = 100;
/// How far the response may stand on the wrong side of the phase floor, relative to max(1, |H|),
/// before the point where it stands furthest gets a cut of its own.
const GROSS: f64 = 1e-3;
/// No design is looked for whose variables have more energy than this: with coefficients of
/// 1e8, rounding leaves the constraints barely within their limits, and at 1e9 it breaks them.
const BOUND: f64 = 1e16;

/// The variables of least energy that keep every constraint, by an exchange of cuts.
///
/// Each round solves for the least energy that satisfies the cuts so far, finds on the check grids
/// where that solution still breaks a constraint, and adds a cut at each peak of the violation.
/// The ceiling's cut there is the half-plane that touches its circle where the response has gone
/// through it.  No cut is ever dropped, so from round to round the cuts only tighten: the energy
/// rises toward the optimum, and the cuts on either side of where a constraint binds close in on
/// it.
fn exchange(model: &mut Model, cancelled: &impl Fn() -> bool) -> Result<Vec<f64>, Failure> {
    let Spec { theta, hmax, .. } = model.spec;
    // With tails the phase band also requires Re(e^{-j theta} H) >= 0, which keeps H on the
    // +e^{j theta} side of the origin.
    let (both, fine) = (model.limit, model.fine);
    let (rot, back) = (
        Complex64::from_polar(1.0, PI / 2.0 - theta),
        Complex64::from_polar(1.0, -theta),
    );
    let limits = LIMIT.map(|l| if fine { l } else { 10.0 * l });
    // The size of H for measuring an angle.  Next to the origin, where two cuts of the phase
    // floor can pin it, H has no angle to speak of and breaks nothing.
    let size = |h: Complex64| h.norm().max(1e-6);
    // Positive where a constraint is broken: the gain shortfall 1 - Re H; degrees below theta
    // (or with `both`, past theta + 90 deg, the far side of the origin); |H| / hmax - 1.
    let violation = |kind: usize, h: Complex64| match kind {
        GAIN => 1.0 - h.re,
        PHASE => {
            // (Rounding can put a ratio past 1, which has no arcsine.)
            let angle = |along: f64| (along / size(h)).clamp(-1.0, 1.0).asin();
            let below = angle((h * rot).re);
            let behind = if both { angle(-(h * back).re) } else { below };
            below.max(behind).to_degrees()
        }
        _ => h.norm() / hmax - 1.0,
    };
    // A constraint's cuts at a point, where the delayed response is now `h`.  Each is Re(d H) >=
    // rhs for some complex d: the gain floor's Re H >= 1; the phase floor's Re(-e^{j(pi/2 -
    // theta)} H) >= 0, and with `both` Re(e^{-j theta} H) >= 0; the ceiling's Re(-e^{-j psi} H /
    // hmax) >= -1 for psi the direction of `h`.  The phase floor's are scaled to read in degrees,
    // near enough, while |H| is what it is now.
    let cuts = |model: &Model, kind: usize, point: &Point, h: Complex64| -> Vec<Cut> {
        let (row, wave) = (model.row(point), model.wave(point.w));
        let cut = |d: Complex64, rhs: f64| Cut {
            row: row.iter().map(|z| (d * z).re).collect(),
            rhs,
            limit: limits[kind],
            patient: kind != CEILING,
            wave: wave.map(|p| [d.norm(), point.w, p - d.arg()]),
        };
        let degrees = 180.0 / PI / size(h);
        match kind {
            GAIN => vec![cut(1.0.into(), 1.0)],
            PHASE if both => vec![cut(-rot * degrees, 0.0), cut(back * degrees, 0.0)],
            PHASE => vec![cut(-rot * degrees, 0.0)],
            _ => vec![cut(-Complex64::from_polar(1.0 / hmax, -h.arg()), -1.0)],
        }
    };
    // The first cuts, made as for a response of 1.
    let (starts, one) = (model.start(), Complex64::new(1.0, 0.0));
    let mut first = vec![];
    for kind in [GAIN, PHASE] {
        for w in &starts[kind] {
            first.extend(cuts(model, kind, &model.point(*w), one));
        }
    }
    // The frequencies that have the phase floor's cuts.
    let [_, mut floored] = starts;
    // By Parseval's theorem a design's energy is the mean of |H|^2 over frequency, which under
    // the ceiling is hmax^2 at most.  So once the cuts alone call for more, there is no design.
    // The variables' energy is r times the design's.
    let most = (model.r * (hmax * (1.0 + limits[CEILING])).powi(2)).min(BOUND);
    let mut work = Working::new(first, most, model.limit);
    // A round takes up only the floors' violations that, in units of their limits, are within
    // LAZY of the floors' worst, and its solve lets their cuts be broken by a quarter of that:
    // while the worst is large, the small ones would only be reshuffled.  The ceiling is never
    // left for later.  Its cut depends on where the response is, and one that is put off has to
    // be made again, for another direction.
    let mut threshold = 0.0f64;
    for _ in 0..ROUNDS {
        if cancelled() {
            return Err(Failure::Cancelled);
        }
        work.solve(threshold / 4.0, cancelled)?;
        let y = model.ready(&work.x);
        let checks = model.checks(&y);
        let violations = |kind: usize| checks[kind].iter().map(move |c| violation(kind, c.1));
        let worst =
            [GAIN, PHASE, CEILING].map(|kind| violations(kind).fold(0.0, f64::max) / limits[kind]);
        threshold = (LAZY[model.limit as usize] * worst[GAIN].max(worst[PHASE])).max(1.0);
        // On each check grid, every violated local maximum, refined (see `refine`).
        let mut new: Vec<Cut> = vec![];
        for (kind, check) in checks.iter().enumerate() {
            let vs: Vec<f64> = violations(kind).collect();
            let peaks = (0..vs.len()).filter(|&i| {
                (i == 0 || vs[i] >= vs[i - 1]) && (i + 1 == vs.len() || vs[i] >= vs[i + 1])
            });
            let found = peaks.filter_map(|i| {
                let (l, r) = (i.saturating_sub(1), (i + 1).min(vs.len() - 1));
                let (ws, fs) = ([l, i, r].map(|j| check[j].0), [l, i, r].map(|j| vs[j]));
                let f = |w: f64| violation(kind, model.at(&y, &model.point(w), None));
                let over = if kind == CEILING { 1.0 } else { threshold };
                refine(ws, fs, l < i && i < r, over * limits[kind], fine, f)
            });
            for w in found.collect::<Vec<_>>() {
                let point = model.point(w);
                new.extend(cuts(model, kind, &point, model.at(&y, &point, None)));
                if kind == PHASE {
                    floored.push(point.w);
                }
            }
            // The phase floor's check point where the response stands furthest on the wrong side
            // gets cuts too, if that is far.  It need not be at a peak of the violation: where H
            // crosses the origin inside the phase band, the angle peaks at the crossing, and
            // constraining that alone only moves the crossing.
            if kind == PHASE {
                let depth = |h: Complex64| {
                    let behind = if both { -(h * back).re } else { f64::MIN };
                    (h * rot).re.max(behind) / h.norm().max(1.0)
                };
                let deepest = (check.iter().map(|&(w, h)| (depth(h), w, h)))
                    .fold((f64::MIN, 0.0, one), |a, b| if b.0 > a.0 { b } else { a });
                if deepest.0 > GROSS && !floored.contains(&deepest.1) {
                    new.extend(cuts(model, PHASE, &model.point(deepest.1), deepest.2));
                    floored.push(deepest.1);
                }
            }
        }
        if new.is_empty() {
            return match worst.iter().all(|w| *w <= 1.0) {
                true => Ok(work.x),
                // A peak that the grid shows and `refine` cannot find again.
                false => Err(Failure::Numerical),
            };
        }
        let before = work.cuts.len();
        new.into_iter().for_each(|c| work.push(c));
        work.restart(before);
    }
    Err(Failure::Numerical)
}

/// A grid on [lo, hi]: the ends and the FFT bins pi i / k between them, so that one FFT evaluates
/// the whole grid.  A band with fewer than `min` bins gets `min` even steps instead.
fn grid(k: usize, lo: f64, hi: f64, min: usize) -> Vec<f64> {
    let kf = k as f64;
    let (a, b) = (
        (lo * kf / PI).ceil() as usize,
        (hi * kf / PI).floor() as usize,
    );
    if b + 1 >= a + min {
        let inner = (a..=b).map(|i| PI * i as f64 / kf);
        [lo].into_iter().chain(inner).chain([hi]).collect()
    } else {
        (0..=min)
            .map(|i| lo + (hi - lo) * i as f64 / min as f64)
            .collect()
    }
}

/// The bin of an FFT over 2 k points that is exactly the frequency w, if one is.
fn bin(k: usize, w: f64) -> Option<usize> {
    let i = (w * k as f64 / PI).round();
    (i * PI / k as f64 == w).then_some(i as usize)
}

/// A constraint point: a frequency on the design's axis, with what the response there is made of.
struct Point {
    w: f64,
    // What the plain response of the variables is multiplied by to give the delayed response:
    // the delay and, on a warped axis, the basis's envelope, over sqrt(r).
    turn: Complex64,
    sums: Vec<Complex64>, // the tails' full sums
}

/// A design's variables, and how its delayed response depends on them.  A plain design's are its
/// taps.  A design with tails is made on the warped axis that centres its band edges on pi/2 (in
/// tan(w / 2), geometrically), though it never squeezes the low frequencies.  Its variables are
/// the first `taps` coefficients of the warped basis and the tails' amplitudes, whitened, all
/// times sqrt(r): that keeps the numbers of order 1 however low the band.
struct Model {
    spec: Spec,
    taps: usize,
    limit: bool, // whether it has tails
    fine: bool,
    r: f64,   // the warp: 1 for a plain design
    wlo: f64, // the band edges on the design's axis
    whi: f64, // less than wlo without a phase band
    tails: Vec<Tail>,
    // The Cholesky factor L of the tails' Gram matrix G.  Their energy is c' G c, so u = L' c has
    // the energy |u|^2: the whitened amplitudes.
    chol: Vec<Vec<f64>>,
    // Each tail's terms for n < taps.  From n = taps on, a tail's response is its full sum (a
    // polylog) minus these.
    heads: Vec<Vec<f64>>,
    scale: [f64; 2], // how much denser than the base each floor's check grid is
    grids: Option<[Vec<Point>; 3]>, // the check grids for that scale
}

impl Model {
    fn new(spec: Spec, taps: usize, limit: bool, fine: bool) -> Self {
        let Spec {
            wlo,
            theta,
            whi,
            hmax,
            ..
        } = spec;
        // In the limit a phase band of one point (whi = wlo) costs nothing: a feature that
        // narrows as the taps grow meets it with vanishing energy.  So the limit is the
        // gain-only one.
        let whi = if limit && whi == wlo { 0.0 } else { whi };
        let (ulo, uhi) = ((wlo / 2.0).tan(), (whi / 2.0).tan());
        let centre = if whi > wlo { (ulo * uhi).sqrt() } else { ulo };
        let r = if limit {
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
        // A tail that is numerically a combination of those before it (the higher orders far out,
        // where their Gram entries are lost to rounding, or a sine phase at w0 = pi, which is
        // identically 0) is dropped.
        let (chol, independent) = cholesky(&gram(&tails, taps));
        let mut keep = independent.iter();
        tails.retain(|_| *keep.next().unwrap());
        let head = |t: &Tail| -> Vec<f64> {
            (0..taps)
                .map(|n| if n == 0 { 0.0 } else { t.term(n) })
                .collect()
        };
        let heads = tails.iter().map(head).collect();
        Model {
            spec,
            taps,
            limit,
            fine,
            r,
            wlo,
            whi,
            tails,
            chol,
            heads,
            scale: [1.0; 2],
            grids: None,
        }
    }

    /// The true frequency at the axis's frequency w.
    fn omega(&self, w: f64) -> f64 {
        if self.r == 1.0 {
            w
        } else {
            warp(1.0 / self.r, w)
        }
    }

    /// How far constraint points keep from a log singularity at w0: a relative 2e-10 of its
    /// distance from the nearer end of the axis, which is much the same fraction of its true
    /// frequency.
    fn clear(w0: f64) -> f64 {
        (2e-10 * w0.min(PI - w0)).max(1e-12)
    }

    /// The constraint point at w, or just below a log singularity that w is within half of
    /// `clear` of.
    fn point(&self, w: f64) -> Point {
        let near = |t: &&Tail| t.log() && (w - t.w0).abs() < Self::clear(t.w0) / 2.0;
        let w = (self.tails.iter().find(near)).map_or(w, |t| t.w0 - Self::clear(t.w0));
        let delay = Complex64::from_polar(1.0, -self.omega(w) * self.spec.delay);
        let turn = delay * envelope(self.r, w) / self.r.sqrt();
        let sums = self.tails.iter().map(|t| t.response(w)).collect();
        Point { w, turn, sums }
    }

    /// The solution with the tails' amplitudes in place of the whitened ones (L' c = u), and the
    /// coefficients less each amplitude times its tail's head, so that the response can use the
    /// tails' full sums.
    fn ready(&self, x: &[f64]) -> Vec<f64> {
        let (mut y, taps) = (x.to_vec(), self.taps);
        for i in (0..self.chol.len()).rev() {
            let after: f64 = (i + 1..self.chol.len())
                .map(|j| self.chol[j][i] * y[taps + j])
                .sum();
            y[taps + i] = (y[taps + i] - after) / self.chol[i][i];
        }
        let (coefficients, amplitudes) = y.split_at_mut(taps);
        for (head, c) in self.heads.iter().zip(amplitudes.iter()) {
            (coefficients.iter_mut().zip(head)).for_each(|(y, g)| *y -= c * g);
        }
        y
    }

    /// The delayed response at a point of a solution made ready, given the plain response of its
    /// coefficients there if an FFT has it.
    fn at(&self, y: &[f64], point: &Point, plain: Option<Complex64>) -> Complex64 {
        let (taps, amplitudes) = y.split_at(self.taps);
        let tails: Complex64 = (point.sums.iter().zip(amplitudes))
            .map(|(r, c)| r * c)
            .sum();
        point.turn * (plain.unwrap_or_else(|| dtft(taps, point.w)) + tails)
    }

    /// The delayed H's coefficient on each variable at a point: e^{-jwn} per coefficient, then
    /// each tail's full sum minus its head, whitened (t' = L^-1 t, since c' t = u' L^-1 t), all
    /// times `turn`.
    fn row(&self, point: &Point) -> Vec<Complex64> {
        let fir: Vec<Complex64> = (0..self.taps)
            .map(|n| Complex64::from_polar(1.0, -point.w * n as f64))
            .collect();
        let head = |g: &Vec<f64>| fir.iter().zip(g).map(|(z, g)| z * g).sum::<Complex64>();
        let mut tails: Vec<Complex64> = (point.sums.iter().zip(&self.heads))
            .map(|(r, g)| r - head(g))
            .collect();
        for i in 0..tails.len() {
            let before: Complex64 = (0..i).map(|j| self.chol[i][j] * tails[j]).sum();
            tails[i] = (tails[i] - before) / self.chol[i][i];
        }
        (fir.into_iter().chain(tails))
            .map(|c| point.turn * c)
            .collect()
    }

    /// For a plain design, whose coefficient on tap k at w is e^{-j (k w + p)}: p.  Two cuts
    /// made of such rows have an inner product in closed form.
    fn wave(&self, w: f64) -> Option<f64> {
        (!self.limit).then_some(self.spec.delay * w)
    }

    /// How finely the response can vary: it is a sum of exponentials with frequencies up to this.
    /// On a warped axis the envelope adds 1 to the degree of the coefficients' polynomial, and
    /// the delay gets points of its own in `bands`.
    fn reach(&self) -> f64 {
        self.taps as f64 + if self.r == 1.0 { self.spec.delay } else { 1.0 }
    }

    /// A grid's FFT size, for reach * spacing at most `density`.
    fn bins(&self, density: f64) -> usize {
        ((self.reach() * PI / density).ceil() as usize).next_power_of_two()
    }

    /// A grid on each of `bands` with reach * spacing at most `density` and at least `min` steps.
    /// With `crowd`, points also close in on each end geometrically (to 1e-8 of the band), where
    /// tails are singular.
    fn bands(&self, density: f64, min: usize, crowd: bool, bands: &[(f64, f64)]) -> Vec<f64> {
        let mut g = vec![];
        for &(lo, hi) in bands.iter().filter(|(lo, hi)| lo <= hi) {
            let mut band = grid(self.bins(density), lo, hi, min);
            // That takes a fixed number of steps, each `ratio` times closer than the last.
            let ratio = 1.0 + density.clamp(0.25, 1.0);
            let steps = if crowd {
                (1e8f64.ln() / ratio.ln()).ceil() as i32
            } else {
                0
            };
            band.extend((1..=steps).flat_map(|k| {
                let d = (hi - lo) * ratio.powi(-k);
                [lo + d, hi - d]
            }));
            if self.r != 1.0 && self.spec.delay > 0.0 {
                // Points evenly spaced in true frequency, with delay * spacing at most `density`:
                // on a warped axis the delay turns fastest towards Nyquist.
                let (a, b) = (self.omega(lo), self.omega(hi));
                let n = (self.spec.delay * (b - a) / density).ceil() as usize;
                band.extend((1..n).map(|i| warp(self.r, a + (b - a) * i as f64 / n as f64)));
            }
            // Around a close pair of singularities the tails' responses vary with the distance d
            // from its midpoint, in proportion to d (the decaying tails have their poles there).
            // So on either side of each, points d * density / 2 apart, from a fraction of the
            // pair's own size out to where the grid itself is that dense.  That is none at all
            // for an ordinary band.
            for (mid, half) in pairs(self.wlo, self.whi).into_iter().filter(|_| self.limit) {
                let reach = 2.0 / (self.taps as f64 + 1.0);
                // (From 1e-9 at the least, as the tails' rates are: a pair can be of no size at
                // all, at an end of the axis, and these steps must end.)
                let start = (DECAY.1 * half).max(1e-9);
                let ds = std::iter::successors(Some(start), |d| Some(d * (1.0 + density / 2.0)));
                let ws = ds
                    .take_while(|d| *d < reach)
                    .flat_map(|d| [mid - d, mid + d]);
                band.extend(ws.filter(|w| lo < *w && *w < hi));
            }
            // Points stay clear of a log singularity at either end of the band.
            let log_at = |w: f64| self.tails.iter().any(|t| t.log() && t.w0 == w);
            let (above, below) = (lo + Self::clear(lo), hi - Self::clear(hi));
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
        g
    }

    /// The frequencies of the first cuts, on the gain floor and on the phase floor.  A plain
    /// design's are evenly spaced, pi / reach apart at most, which is about as close together as
    /// the points where a floor binds in the end.  A design with tails starts at reach * spacing
    /// = 2, and the exchange fills in where needed.
    fn start(&self) -> [Vec<f64>; 2] {
        [(0.0, self.wlo), (self.wlo, self.whi)].map(|(lo, hi)| {
            if self.limit {
                return self.bands(2.0, 4, false, &[(lo, hi)]);
            }
            let steps = (((hi - lo) * self.reach() / PI).ceil() as usize).max(4);
            let mut ws: Vec<f64> = (0..=steps)
                .filter(|_| lo <= hi)
                .map(|i| lo + (hi - lo) * i as f64 / steps as f64)
                .collect();
            ws.dedup();
            ws
        })
    }

    /// The check grids' density before any scale, and their least number of steps in a band:
    /// reach * spacing = 1 while dragging, and 4x denser for final designs.
    fn density(&self) -> (f64, f64) {
        if self.fine {
            (0.25, 100.0)
        } else {
            (1.0, 10.0)
        }
    }

    /// The check grids for the present `scale`.  Between grid points a constraint can dip by
    /// (reach * spacing)^2 / 8 max |H| (Bernstein's inequality), so each floor's grid is denser
    /// than `density` by its `scale`.
    fn check_grids(&self) -> [Vec<Point>; 3] {
        let (base, min) = self.density();
        let (crowd, top) = (self.limit, self.wlo.max(self.whi));
        let floor = |kind: usize, band| {
            let s = self.scale[kind];
            self.bands(base / s, (min * s) as usize, crowd, &[band])
        };
        // The ceiling's grid is split at each band edge, so that it has them, and crowds both
        // sides of the tails there.
        let ceiling = match self.spec.hmax.is_finite() {
            true => self.bands(
                base,
                min as usize,
                crowd,
                &[(0.0, self.wlo), (self.wlo, top), (top, PI)],
            ),
            false => vec![],
        };
        let (gain, phase) = (
            floor(GAIN, (0.0, self.wlo)),
            floor(PHASE, (self.wlo, self.whi)),
        );
        [gain, phase, ceiling].map(|ws| ws.into_iter().map(|w| self.point(w)).collect())
    }

    /// Each constraint's check points, and the delayed response of a solution made ready at
    /// them.  The floors' grids are made denser first where |H| has grown enough to need it:
    /// each by the square root of the largest |H| on it.  With tails both go by the gain floor's,
    /// which includes the junction at wlo, where |H| can be large: the log singularity at whi is
    /// crowded anyway.
    fn checks(&mut self, y: &[f64]) -> [Vec<(f64, Complex64)>; 3] {
        loop {
            if self.grids.is_none() {
                self.grids = Some(self.check_grids());
            }
            let grids = self.grids.as_ref().unwrap();
            // H on the FFT bins pi i / K comes from one FFT for all three grids, since each
            // one's bins are among those of the densest: if that is cheaper than evaluating
            // each point.
            let k = self.bins(self.density().0 / self.scale[GAIN].max(self.scale[PHASE]));
            let points: usize = grids.iter().map(Vec::len).sum();
            let table = (points * self.taps > 8 * k).then(|| fft(&y[..self.taps], 2 * k));
            let at = |p: &Point| {
                let plain = table.as_ref().and_then(|t| Some(t[bin(k, p.w)?]));
                (p.w, self.at(y, p, plain))
            };
            let checks = grids
                .each_ref()
                .map(|g| g.iter().map(at).collect::<Vec<_>>());
            let needed = [GAIN, PHASE].map(|kind| {
                let on = &checks[if self.limit { GAIN } else { kind }];
                let peak = on.iter().fold(1.0, |m, c| c.1.norm().max(m));
                peak.sqrt().min(32.0)
            });
            if (0..2).all(|kind| needed[kind] <= 1.5 * self.scale[kind]) {
                return checks;
            }
            (self.scale, self.grids) = ([0, 1].map(|b| needed[b].max(self.scale[b])), None);
        }
    }

    /// The solution from its variables: the scaling in `turn` undone.
    fn solution(&self, x: &[f64]) -> Solution {
        let scaled = |v: &[f64]| -> Vec<f64> { v.iter().map(|v| v / self.r.sqrt()).collect() };
        let y = scaled(&self.ready(x));
        let amplitudes = y[self.taps..].iter().copied();
        Solution {
            h: scaled(&x[..self.taps]),
            delay: self.spec.delay,
            warp: self.r,
            fir: y[..self.taps].to_vec(),
            tails: self.tails.iter().cloned().zip(amplitudes).collect(),
        }
    }
}

/// One linear constraint on a design's variables, row . x >= rhs: a floor at a frequency, or the
/// ceiling there as seen from one direction (the half-plane that touches its circle there).
struct Cut {
    row: Vec<f64>,
    rhs: f64,
    // Its constraint's limit of violation, in the row's own units.
    limit: f64,
    // Whether a solve may leave it broken for now, by a given multiple of that limit: a floor's
    // cut.  The ceiling's are held to a quarter of their limit.
    patient: bool,
    // Where the row is a sampled wave, row[k] = amplitude cos(k frequency + phase), those three:
    // the inner product of two such rows has a closed form.
    wave: Option<[f64; 3]>,
}

impl Cut {
    /// The inner product of two cuts' rows.
    fn product(&self, other: &Cut) -> f64 {
        let (Some([a, w, p]), Some([b, v, q])) = (self.wave, other.wave) else {
            return dot(&self.row, &other.row);
        };
        // cos x cos y = (cos(x - y) + cos(x + y)) / 2, and the sum over k < n of cos(k t + f) is
        // cos(f + (n - 1) t / 2) sin(n t / 2) / sin(t / 2), or n cos f at t = 0.
        let n = self.row.len() as f64;
        let sum = |t: f64, f: f64| {
            let (half, lead) = ((t / 2.0).sin(), (f + (n - 1.0) * t / 2.0).cos());
            if half == 0.0 {
                lead * n
            } else {
                lead * (n * t / 2.0).sin() / half
            }
        };
        // The sum is the same a whole turn of t away, and the frequencies are within [0, pi].  So
        // their sum is taken a turn back if that is nearer 0, where n t / 2 is exact enough for
        // the sine of it to be.
        let turn = if w + v > PI { 2.0 * PI } else { 0.0 };
        0.5 * a * b * (sum(w - v, p - q) + sum(w + v - turn, p + q))
    }
}

/// How far a cut may be broken and still count as kept: rounding.
const SLACK: f64 = 1e-10;
/// A cut's normal counts as a combination of the working set's when less than this part of its
/// squared length is left at right angles to them: what rounding leaves of a difference of
/// squares.  Where the normals are kept orthonormal that is found directly, and far less will do.
const DEPENDENT: f64 = 1e-11;
const DEPENDENT_DIRECT: f64 = 1e-20;

/// A solve that is still bringing cuts in after this many passes over them has failed.
const PASSES: usize = 1000;

/// Goldfarb and Idnani's dual active-set method for
///
///     minimize |x|^2 / 2  subject to  row . x >= rhs  for every cut.
///
/// The cuts in the working set hold with equality, and x is the least solution of those
/// equations, a combination of their normals: x = A' u, where A A' u = rhs.  The multipliers u
/// come from the Cholesky factor R of the set's Gram matrix, A A' = R' R, which is all that is
/// kept of it.  While no multiplier is negative, x is also the optimum over those cuts as
/// inequalities, so its energy is a lower bound on the optimum over them all, and a cut that x
/// breaks is brought in by `add`, which keeps that so.  Cuts can be added at any time, and
/// `solve` then starts from where it was.
struct Working {
    cuts: Vec<Cut>,
    inside: Vec<bool>, // whether each cut is in the working set
    set: Vec<usize>,   // the cuts in the working set
    r: Vec<Vec<f64>>,  // upper triangular, by rows: r[i] is row i from its diagonal entry on
    u: Vec<f64>,       // the set's multipliers
    x: Vec<f64>,
    most: f64, // no x that keeps every cut has more energy than this, the caller knows
    // For designs of few variables, the set's normals made orthonormal, Q, with A = R' Q.  Then
    // what is left of a new normal comes from the normal itself, and x from Q, at the cost of a
    // pass over the variables for each of the set's cuts.  That tells apart normals that are
    // 30,000 times more nearly parallel than their inner products can, which the limit of a wide
    // phase band needs.  Without it, all that is known of the normals is their inner products.
    q: Option<Vec<Vec<f64>>>,
}

impl Working {
    /// Starts with every cut in the working set that its multiplier allows.
    fn new(cuts: Vec<Cut>, most: f64, orthonormal: bool) -> Self {
        let mut w = Working {
            most,
            q: orthonormal.then(Vec::new),
            inside: vec![false; cuts.len()],
            set: vec![],
            r: vec![],
            u: vec![],
            x: vec![0.0; cuts[0].row.len()],
            cuts,
        };
        w.restart(0);
        w
    }

    fn push(&mut self, cut: Cut) {
        self.cuts.push(cut);
        self.inside.push(false);
    }

    /// Puts the cuts from `first` on in the working set, as far as their multipliers allow.
    fn restart(&mut self, first: usize) {
        for p in first..self.cuts.len() {
            let (along, left, rest) = self.split(p, &self.products(p));
            if left > DEPENDENT * self.size(p) {
                self.append(p, 0.0, along, left, rest);
            }
        }
        self.settle();
    }

    /// The multipliers and x from scratch, taking out of the set any cut whose multiplier turns
    /// out negative, the worst first.
    fn settle(&mut self) {
        // x's components along the set's normals made orthonormal: R^-T rhs.
        let along = loop {
            let rhs = self.set.iter().map(|&p| self.cuts[p].rhs).collect();
            let along = self.forth(rhs);
            self.u = self.back(along.clone());
            let worst = (0..self.u.len()).min_by(|&i, &j| self.u[i].total_cmp(&self.u[j]));
            match worst {
                Some(l) if self.u[l] < 0.0 => self.remove(l),
                _ => break along,
            }
        };
        self.x.iter_mut().for_each(|v| *v = 0.0);
        let mut step = |by: f64, along: &[f64]| {
            (self.x.iter_mut().zip(along)).for_each(|(x, a)| *x += by * a);
        };
        match &self.q {
            Some(q) => (along.iter().zip(q)).for_each(|(c, q)| step(*c, q)),
            None => (self.u.iter().zip(&self.set)).for_each(|(u, &p)| step(*u, &self.cuts[p].row)),
        }
    }

    fn size(&self, p: usize) -> f64 {
        dot(&self.cuts[p].row, &self.cuts[p].row)
    }

    /// The inner products of cut p's normal with the set's, where the work goes by those.
    fn products(&self, p: usize) -> Vec<f64> {
        let cut = &self.cuts[p];
        (self.set.iter())
            .filter(|_| self.q.is_none())
            .map(|&i| self.cuts[i].product(cut))
            .collect()
    }

    /// The normal's components along the set's normals made orthonormal, and the squared length
    /// of what is left of it, at right angles to them all.  From its inner products with the
    /// set's those are R^-T products, and its own squared length less theirs.  With Q they come
    /// of taking each of Q's rows out of the normal, twice over since the first pass leaves a
    /// little of each behind, and what is left is returned too.
    fn split(&self, p: usize, products: &[f64]) -> (Vec<f64>, f64, Vec<f64>) {
        let Some(q) = &self.q else {
            let along = self.forth(products.to_vec());
            let left = self.size(p) - dot(&along, &along);
            return (along, left, vec![]);
        };
        let (mut rest, mut along) = (self.cuts[p].row.clone(), vec![0.0; q.len()]);
        for _ in 0..2 {
            for (a, q) in along.iter_mut().zip(q) {
                let c = dot(q, &rest);
                *a += c;
                (rest.iter_mut().zip(q)).for_each(|(r, q)| *r -= c * q);
            }
        }
        let left = dot(&rest, &rest);
        (along, left, rest)
    }

    /// How little may be left of a normal that still counts as independent of the set's.
    fn dependent(&self) -> f64 {
        match self.q {
            Some(_) => DEPENDENT_DIRECT,
            None => DEPENDENT,
        }
    }

    /// Puts cut `p` in the set, with the multiplier `u`.
    fn append(&mut self, p: usize, u: f64, along: Vec<f64>, left: f64, rest: Vec<f64>) {
        (self.r.iter_mut().zip(along)).for_each(|(row, a)| row.push(a));
        self.r.push(vec![left.sqrt()]);
        if let Some(q) = &mut self.q {
            q.push(rest.iter().map(|v| v / left.sqrt()).collect());
        }
        self.set.push(p);
        self.u.push(u);
        self.inside[p] = true;
    }

    /// Takes the set's l-th cut out, by Givens rotations that make R triangular again.  Q's rows
    /// turn with R's.
    fn remove(&mut self, l: usize) {
        self.inside[self.set.remove(l)] = false;
        self.u.remove(l);
        // Without column l, each row from l on begins one column early: row l and the row below
        // it now begin in the same column, and a rotation of the two clears the lower one's first
        // entry, which is then shifted out.  And so on down.
        for (i, row) in self.r[..=l].iter_mut().enumerate() {
            row.remove(l - i);
        }
        for c in l..self.r.len() - 1 {
            let (above, below) = self.r.split_at_mut(c + 1);
            let (a, b) = (&mut above[c], &mut below[0]);
            let h = a[0].hypot(b[0]);
            let (cos, sin) = if h == 0.0 {
                (1.0, 0.0)
            } else {
                (a[0] / h, b[0] / h)
            };
            a[0] = h;
            for k in 1..a.len() {
                let (x, y) = (a[k], b[k]);
                (a[k], b[k - 1]) = (cos * x + sin * y, cos * y - sin * x);
            }
            b.pop();
            if let Some(q) = &mut self.q {
                let (above, below) = q.split_at_mut(c + 1);
                for (x, y) in above[c].iter_mut().zip(&mut below[0]) {
                    (*x, *y) = (cos * *x + sin * *y, cos * *y - sin * *x);
                }
            }
        }
        self.r.pop();
        if let Some(q) = &mut self.q {
            q.pop();
        }
    }

    /// R^-T v.
    fn forth(&self, mut v: Vec<f64>) -> Vec<f64> {
        for (i, row) in self.r.iter().enumerate() {
            v[i] /= row[0];
            let vi = v[i];
            (v[i + 1..].iter_mut().zip(&row[1..])).for_each(|(v, r)| *v -= r * vi);
        }
        v
    }

    /// R^-1 v.
    fn back(&self, mut v: Vec<f64>) -> Vec<f64> {
        for (i, row) in self.r.iter().enumerate().rev() {
            v[i] = (v[i] - dot(&row[1..], &v[i + 1..])) / row[0];
        }
        v
    }

    /// Brings in cut `p`, if x breaks it.  x moves toward it at right angles to the set's
    /// normals, while the set's multipliers change to keep it the optimum.  If one of them
    /// reaches zero first, its cut leaves the set and the move goes on.  When x cannot move (the
    /// normal is a combination of the set's) and no multiplier falls, no x satisfies them all.
    /// Without Q, x itself is not kept up: where it stands shows in the multipliers.
    fn add(&mut self, p: usize) -> Result<(), Failure> {
        let (rhs, size) = (self.cuts[p].rhs, self.size(p));
        let mut products = self.products(p);
        let mut up = 0.0;
        for _ in 0..=10 * self.cuts.len() {
            let (along, left, rest) = self.split(p, &products);
            let short = match self.q {
                Some(_) => rhs - dot(&self.cuts[p].row, &self.x),
                None => rhs - dot(&products, &self.u) - up * size,
            };
            let free = left > self.dependent() * size;
            if short <= SLACK {
                // Met, perhaps by the moves so far: then it keeps its multiplier, in the set.  It
                // cannot if its normal has become a combination of the set's, which rounding
                // alone brings about: then the set's own multipliers are made anew.
                match (up > 0.0, free) {
                    (true, true) => self.append(p, up, along, left, rest),
                    (true, false) => self.settle(),
                    _ => {}
                }
                return Ok(());
            }
            let fall = self.back(along.clone());
            // The first multiplier to reach zero, and the step that takes it there.
            let first = (fall.iter().zip(&self.u).enumerate())
                .filter(|(_, (f, _))| **f > 0.0)
                .map(|(i, (f, u))| (u.max(0.0) / f, i))
                .min_by(|a, b| a.0.total_cmp(&b.0));
            let full = if free { short / left } else { f64::INFINITY };
            let step = first.map_or(f64::INFINITY, |(t, _)| t).min(full);
            if step == f64::INFINITY {
                return Err(self.unmeetable(p, &fall));
            }
            (self.u.iter_mut().zip(&fall)).for_each(|(u, f)| *u -= step * f);
            up += step;
            if free {
                (self.x.iter_mut().zip(&rest)).for_each(|(x, d)| *x += step * d);
            }
            match first {
                Some((t, l)) if t <= full => {
                    self.remove(l);
                    if self.q.is_none() {
                        products.remove(l);
                    }
                }
                _ => {
                    self.append(p, up, along, left, rest);
                    return Ok(());
                }
            }
        }
        Err(Failure::Numerical)
    }

    /// A lower bound on the energy of any x that keeps every cut: twice the dual objective, u .
    /// rhs - |A' u|^2 / 2, which is one for any multipliers that are not negative.  For the
    /// set's own it is the energy of x.
    fn bound(&self) -> f64 {
        let rhs = self.set.iter().map(|&p| self.cuts[p].rhs);
        let twice = 2.0 * self.u.iter().zip(rhs).map(|(u, b)| u * b).sum::<f64>();
        // With Q, x is not made of the multipliers, which here it must be.
        let mut made = vec![0.0; self.x.len() * self.q.is_some() as usize];
        for (u, &p) in self.u.iter().zip(&self.set) {
            (made.iter_mut().zip(&self.cuts[p].row)).for_each(|(x, a)| *x += u * a);
        }
        let x = if self.q.is_some() { &made } else { &self.x };
        twice - dot(x, x)
    }

    /// Why cut `p` cannot be brought in, when its normal is a combination of the set's, by the
    /// coefficients `fall`, of which none is positive.  Were that exact, no x could keep them
    /// all: the cut asks for more than the set's cuts allow.  As computed, something is left of
    /// the normal, and an x that keeps them all has an inner product with that of at least `gap`,
    /// so its energy is at least gap^2 over the squared length of what is left.  That proves
    /// there is no x if it is beyond `most`.  Short of that, nothing is proven.
    fn unmeetable(&self, p: usize, fall: &[f64]) -> Failure {
        let cut = &self.cuts[p];
        let (mut left, mut gap) = (cut.row.clone(), cut.rhs);
        for (c, &i) in fall.iter().zip(&self.set) {
            (left.iter_mut().zip(&self.cuts[i].row)).for_each(|(e, a)| *e -= c * a);
            gap -= c * self.cuts[i].rhs;
        }
        if gap > 0.0 && gap * gap > self.most * dot(&left, &left) {
            Failure::Infeasible
        } else {
            Failure::Numerical
        }
    }

    /// Brings x to the optimum over all the cuts: the cuts it breaks by more than `slack` times
    /// their limits (or a quarter of its limit, for a cut that is not patient) are brought in,
    /// the worst first, until it breaks none.  Each one raises the energy, so passes that fail
    /// to are rounding at work, on a set of normals that is all but dependent: after a few of
    /// them the solve has failed.
    fn solve(&mut self, slack: f64, cancelled: &impl Fn() -> bool) -> Result<(), Failure> {
        let (mut energy, mut stalled) = (0.0, 0);
        for _ in 0..PASSES {
            if stalled == 20 {
                break;
            }
            self.settle();
            if self.bound() > self.most {
                return Err(Failure::Infeasible);
            }
            // How far x breaks a cut, in units of its limit, if by more than it may.
            let short = |p: usize| {
                let cut = &self.cuts[p];
                let may = if cut.patient { slack } else { slack.min(0.25) };
                let short = cut.rhs - dot(&cut.row, &self.x);
                (short > (may * cut.limit).max(SLACK)).then_some((short / cut.limit, p))
            };
            let mut broken: Vec<(f64, usize)> = (0..self.cuts.len())
                .filter(|&p| !self.inside[p])
                .filter_map(short)
                .collect();
            if broken.is_empty() {
                return Ok(());
            }
            let now = dot(&self.x, &self.x);
            stalled = if now > energy * (1.0 + 1e-12) {
                0
            } else {
                stalled + 1
            };
            energy = energy.max(now);
            broken.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, p) in broken {
                if !self.inside[p] {
                    self.add(p)?;
                }
                if cancelled() {
                    return Err(Failure::Cancelled);
                }
            }
        }
        Err(Failure::Numerical)
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    // Four sums side by side, which the compiler can vectorize.
    let ((a4, a1), (b4, b1)) = (a.as_chunks::<4>(), b.as_chunks::<4>());
    let rest: f64 = a1.iter().zip(b1).map(|(a, b)| a * b).sum();
    let mut sums = [0.0; 4];
    for (a, b) in a4.iter().zip(b4) {
        for i in 0..4 {
            sums[i] += a[i] * b[i];
        }
    }
    sums.iter().sum::<f64>() + rest
}

/// The parabola through a grid's local maximum and its neighbours can put the peak between them
/// too low, by a part of how far the violation falls to the lower neighbour.  A peak that it puts
/// within this part of that fall of the limit is looked at all the same.
const DOUBT: f64 = 0.25;

/// Refines a local maximum of the violation `f` at grid point x1, between its neighbours x0 and x2
/// (`interior` if it has both), to a frequency where `f` exceeds `limit`, if there is one: by
/// Brent's search between the neighbours for `fine` designs, otherwise the peak of the parabola
/// through the three points.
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
    if top.is_nan() || top + DOUBT * (y1 - y0.min(y2)) <= limit {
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
    // Brent's method, on -f: steps to the vertex of the parabola through the best three points so
    // far, and golden-section steps where those would not do.
    let golden = (3.0 - 5f64.sqrt()) / 2.0;
    let tolerance = 1e-5 * (x2 - x0);
    let (mut a, mut b) = (x0, x2);
    let (mut x, mut fx) = (x1, -y1);
    // The next best two, by value: the neighbours.
    let [(mut w, mut fw), (mut v, mut fv)] = if y0 > y2 {
        [(x0, -y0), (x2, -y2)]
    } else {
        [(x2, -y2), (x0, -y0)]
    };
    // The last step, and the one before it, which a parabola's step must beat by half.
    let (mut step, mut before) = (0.0f64, if interior { b - a } else { 0.0 });
    for _ in 0..30 {
        let middle = 0.5 * (a + b);
        if (x - middle).abs() <= 2.0 * tolerance - 0.5 * (b - a) {
            break;
        }
        let mut parabola = false;
        if before.abs() > tolerance {
            let (r, q) = ((x - w) * (fx - fv), (x - v) * (fx - fw));
            let (mut p, mut q) = ((x - v) * q - (x - w) * r, 2.0 * (q - r));
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            let last = before;
            before = step;
            if p.abs() < (0.5 * q * last).abs() && p > q * (a - x) && p < q * (b - x) {
                step = p / q;
                let u = x + step;
                if u - a < 2.0 * tolerance || b - u < 2.0 * tolerance {
                    step = tolerance.copysign(middle - x);
                }
                parabola = true;
            }
        }
        if !parabola {
            before = if x >= middle { a - x } else { b - x };
            step = golden * before;
        }
        let u = x + if step.abs() >= tolerance {
            step
        } else {
            tolerance.copysign(step)
        };
        let fu = -f(u);
        if fu <= fx {
            if u >= x {
                a = x;
            } else {
                b = x;
            }
            (v, fv, w, fw, x, fx) = (w, fw, x, fx, u, fu);
        } else {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                (v, fv, w, fw) = (w, fw, u, fu);
            } else if fu <= fv || v == x || v == w {
                (v, fv) = (u, fu);
            }
        }
    }
    (-fx > limit).then_some(x)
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

    /// Times and energies over a spread of specifications: `cargo test --release survey --
    /// --ignored --nocapture`.
    #[test]
    #[ignore]
    fn survey() {
        let run = |name: &str, sp: Spec, taps: usize, limit: bool| {
            let mut line = format!("{name}:");
            for fine in [false, true] {
                let taps = if limit { limit_taps(&sp, fine) } else { taps };
                let start = std::time::Instant::now();
                let r = design(sp, taps, limit, fine, || false);
                let ms = start.elapsed().as_secs_f64() * 1e3;
                line += &match r {
                    Ok(s) => {
                        let v = violations(&s, sp);
                        format!(
                            " | {:.9e} {ms:.1} ms {:.0e} {:.0e} {:.0e}",
                            s.energy(),
                            v[0],
                            v[1],
                            v[2]
                        )
                    }
                    Err(e) => format!(" | {e:?} {ms:.1} ms"),
                };
            }
            println!("{line}");
        };
        for (taps, flo, theta, fhi, hmax, delay) in [
            (64, 0.01, 30.0, 0.05, NONE, 1.0),
            (64, 0.01, 30.0, 0.05, 5.0, 1.0),
            (64, 0.1, 45.0, 0.5, NONE, 2.0),
            (256, 0.01, 30.0, 0.05, NONE, 0.0),
            (256, 0.01, 45.0, 0.1, 10.0, 0.5),
            (256, 0.02, 45.0, 0.2, NONE, 0.0),
            (256, 0.05, 20.0, 0.5, NONE, 0.0),
            (1024, 0.01, 30.0, 0.05, NONE, 0.0),
            (1024, 0.01, 30.0, 0.05, 5.0, 0.0),
            (1024, 0.001, 60.0, 0.02, NONE, 0.0),
            (1024, 0.02, 45.0, 0.2, NONE, 0.0),
            (1024, 0.05, 20.0, 0.5, NONE, 0.0),
        ] {
            let name = format!("fir {taps} {flo} {theta} {fhi} {hmax} {delay}");
            run(&name, spec(flo, theta, fhi, hmax, delay), taps, false);
        }
        for (flo, theta, fhi, hmax, delay) in [
            (0.01, 30.0, 0.05, NONE, 0.0),
            (0.01, 30.0, 0.05, 3.5, 0.0),
            (0.01, 45.0, 0.0101, NONE, 0.0),
            (1e-4, 45.0, 0.3, NONE, 0.0),
            (1e-6, 30.0, 0.1, NONE, 0.0),
            (0.01, 30.0, 0.05, NONE, 1.5),
            (0.2, 30.0, 0.2, 1.2, 1.0),
            (0.15, 85.0, 0.165, NONE, 0.0),
        ] {
            let name = format!("limit {flo} {theta} {fhi} {hmax} {delay}");
            run(&name, spec(flo, theta, fhi, hmax, delay), 0, true);
        }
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
        // Phase >= 80 deg up to 0.3 Nyquist needs far more gain than 8, and a decade of 60 deg
        // far more than 3.  Under a ceiling the energy is hmax^2 at most, and here the floors
        // alone call for more: the first solve proves it, for any number of taps.
        let steep = spec(0.01, 80.0, 0.3, 8.0, 0.0);
        assert_eq!(fir(steep, 16), Err(Failure::Infeasible));
        let decade = spec(0.001, 60.0, 0.01, 3.0, 0.0);
        assert_eq!(fir(decade, 1024), Err(Failure::Infeasible));
        assert_eq!(limit(decade), Err(Failure::Infeasible));
        // 64 taps can do with a ceiling of 3.5445 and no less.  Just below that the energy the
        // cuts call for stays within hmax^2: the proof is a set of cuts that no taps satisfy.
        let (above, below) = (
            spec(0.01, 30.0, 0.05, 3.56, 0.0),
            spec(0.01, 30.0, 0.05, 3.53, 0.0),
        );
        assert!(fir(above, 64).is_ok());
        assert_eq!(fir(below, 64), Err(Failure::Infeasible));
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
        // Short of Nyquist, taps have (taps - 1) (pi - whi) / 2 of lead to give there: 139.5 deg
        // for 32 taps at 0.95 Nyquist.  This floor asks for 30 deg and the delay's 85.5 deg, and
        // with a delay of a whole sample for 201 deg.
        assert!(fir(spec(0.2, 30.0, 0.95, NONE, 0.5), 32).is_ok());
        assert_eq!(
            fir(spec(0.2, 30.0, 0.95, NONE, 1.0), 32),
            Err(Failure::Infeasible)
        );
        // Two taps with a phase floor at 1e-8 Nyquist need coefficients ~1e7.  Its cuts are too
        // nearly parallel to tell apart, which shows that a design needs an energy of 1e13 at
        // least, not that there is none: a failure, neither a design nor a proof.
        let huge = spec(1e-8, 30.0, 5e-8, NONE, 0.0);
        assert_eq!(fir(huge, 2), Err(Failure::Numerical));
    }

    /// A small generator of numbers in [0, 1), the same ones every time.
    fn random() -> impl FnMut() -> f64 {
        let mut state = 0x2545F4914F6CDD1Du64;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// The working set ends at the optimum: x satisfies every cut, is a combination of the cuts
    /// it meets exactly with no negative multiplier, and has no other cut's multiplier.  In both
    /// its forms: by the normals' inner products, and with the normals kept orthonormal.
    #[test]
    fn working_set_finds_the_optimum() {
        let cut = |row: Vec<f64>, rhs: f64| Cut {
            row,
            rhs,
            limit: 1.0,
            patient: true,
            wave: None,
        };
        for orthonormal in [false, true] {
            let mut uniform = random();
            for (n, m) in [(3, 2), (6, 12), (10, 40), (25, 25)] {
                let cuts: Vec<Cut> = (0..m)
                    .map(|_| cut((0..n).map(|_| uniform() - 0.5).collect(), uniform() + 0.1))
                    .collect();
                let mut work = Working::new(cuts, BOUND, orthonormal);
                let Ok(()) = work.solve(0.0, &|| false) else {
                    continue; // more cuts than variables can contradict each other
                };
                let mut combination = vec![0.0; n];
                for (&p, u) in work.set.iter().zip(&work.u) {
                    let cut = &work.cuts[p];
                    assert!(*u >= 0.0, "{n} {m}: multiplier {u}");
                    let short = cut.rhs - dot(&cut.row, &work.x);
                    assert!(short.abs() < 1e-9, "{n} {m}: active cut off by {short}");
                    (combination.iter_mut().zip(&cut.row)).for_each(|(c, a)| *c += u * a);
                }
                for cut in &work.cuts {
                    let short = cut.rhs - dot(&cut.row, &work.x);
                    assert!(short < 1e-9, "{n} {m}: cut broken by {short}");
                }
                for (c, x) in combination.iter().zip(&work.x) {
                    assert!((c - x).abs() < 1e-9, "{n} {m}: {c} vs {x}");
                }
                let energy = dot(&work.x, &work.x);
                assert!((work.bound() - energy).abs() < 1e-9 * energy, "{n} {m}");
            }
            // x >= 1 with eps y - x >= 1 needs y >= 2 / eps: an energy of 4 / eps^2 + 1.
            let outcome = |eps: f64, most: f64| {
                let mut work = Working::new(vec![cut(vec![1.0, 0.0], 1.0)], most, orthonormal);
                work.push(cut(vec![-1.0, eps], 1.0));
                work.solve(0.0, &|| false).map(|()| dot(&work.x, &work.x))
            };
            // No x at all, and none with as little energy as the caller knows a design to have.
            assert_eq!(outcome(0.0, BOUND), Err(Failure::Infeasible));
            assert_eq!(outcome(1e-3, 1e6), Err(Failure::Infeasible));
            let energy = outcome(1e-3, BOUND).unwrap();
            assert!((energy / 4.000001e6 - 1.0).abs() < 1e-9, "{energy}");
            // Normals too nearly parallel for their inner products to tell apart: those prove
            // only that the energy is 4 / eps^2 at least.  Kept orthonormal, they are told apart.
            assert_eq!(outcome(1e-7, 1e12), Err(Failure::Infeasible));
            match (orthonormal, outcome(1e-7, BOUND)) {
                (false, outcome) => assert_eq!(outcome, Err(Failure::Numerical)),
                (true, outcome) => {
                    let energy = outcome.unwrap();
                    assert!((energy / 4e14 - 1.0).abs() < 1e-6, "{energy}");
                }
            }
        }
    }

    /// The closed form for the inner product of two sampled waves, against the sum.
    #[test]
    fn wave_products_match_sums() {
        let wave = |n: usize, [a, w, p]: [f64; 3]| Cut {
            row: (0..n).map(|k| a * (k as f64 * w + p).cos()).collect(),
            rhs: 0.0,
            limit: 1.0,
            patient: true,
            wave: Some([a, w, p]),
        };
        let waves = [
            [1.0, 0.3, 0.2],
            [-2.5, 0.3, 1.1],        // the same frequency
            [0.7, 0.3 + 1e-8, -0.4], // and very nearly
            [1.3, 2.9, 2.0],
            [0.4, PI, 0.5],        // the frequencies add up to a whole turn
            [0.9, PI - 3e-9, 1.7], // and very nearly
            [3.0, 1e-3, PI / 2.0],
        ];
        for n in [1, 2, 17, 1024] {
            for a in waves {
                for b in waves {
                    let (a, b) = (wave(n, a), wave(n, b));
                    let (closed, sum) = (a.product(&b), dot(&a.row, &b.row));
                    assert!(
                        (closed - sum).abs() < 1e-12 * n as f64,
                        "{n} taps, {:?} and {:?}: {closed} vs {sum}",
                        a.wave,
                        b.wave
                    );
                }
            }
        }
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

    /// Early rounds of these limits hold the response at zero somewhere in the phase band, between
    /// the two cuts that the floor has there.  The angle of that is rounding, and once counted as
    /// a violation that no cut could mend.
    #[test]
    fn limit_gets_past_a_response_of_zero() {
        for sp in [
            spec(0.004878, 65.3, 0.014453, 19.517, 0.0),
            spec(0.0026, 65.0, 0.0172, 21.0, 0.5),
        ] {
            let [g, p, m, behind] = violations(&limit(sp, false), sp);
            assert!(
                g < 1e-3 && p < 0.1 && m < 1e-3 && behind == 0.0,
                "{sp:?}: gain {g}, phase {p}, ceiling {m}, behind {behind}"
            );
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
