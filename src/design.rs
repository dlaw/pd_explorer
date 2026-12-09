//! Minimum-energy filter design: minimize sum h[n]^2 over causal real h subject to Re H >= 1 on [0,
//! wc], robust stability on [wc, pi], and |H| <= hmax at all frequencies.  H is the response of the
//! filter followed by a delay, sum h[n] e^{-jw (n + delay)}.  MATH.md derives everything here.
//!
//! Robust stability is |1 + G H| >= sin(theta) for every plant G with Im G < 0 and |G| < 1 / (J
//! f^2), f = w / pi.  At one frequency it allows H a cone of phase (theta to 180 deg - theta, at
//! any gain), a disc of gain ((1 - sin theta) J f^2 at most, at any phase) and the fillets that
//! join them.  A design is in the cone at wc, crosses the lower fillet as the disc grows, and is
//! within the disc from there on.
//!
//! Each constraint at one frequency is a linear inequality on the taps, a cut: the gain floor as it
//! stands, the ceiling as the half-plane that touches its circle where the response has gone
//! through it, and the stable region, which is not convex, as a half-plane inside it that an
//! earlier design (the anchor) chooses.  Few cuts bind at the optimum, so this is an exchange
//! method: find the least energy that satisfies the cuts so far (`Working`, a dual active-set
//! method that carries on from the last round's answer), look on denser check grids for where
//! that response still breaks a constraint, add cuts there, and repeat until it breaks none.  The
//! design then becomes the anchor, and that is repeated until the energy stops falling
//! (`exchange`).
//!
//! A design can end in infinite tails, fixed shapes with one amplitude each, which model the
//! infinite-tap limit.  That limit's response is singular where it turns from one constraint's
//! edge onto another's (at wc) and where it leaves the edge of the stable region for the inside
//! (the door), so plain taps approach it only as 1/taps.  Power-law tails c n^-s cos(n w0 + phi)
//! carry the singularities.  Such a design is
//! made on a warped frequency axis, tan(p/2) = r tan(w/2), which centres those two frequencies on
//! [0, pi] however low they are, and its taps and tails are then coefficients of the warped basis
//! (the discrete Laguerre functions).  Where two singularities still lie close together, decaying
//! tails c (1 - rate)^n cos(n w0 + phi) carry what lies between the taps and the power laws.

use num_complex::Complex64;
use std::f64::consts::PI;

mod model;
#[cfg(test)]
mod studies;
mod tails;
#[cfg(test)]
mod tests;
#[cfg(any(target_arch = "wasm32", test))]
pub mod wire;
mod working;

use model::*;
use tails::*;
use working::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spec {
    pub wc: f64,    // the top of the gain floor's band, radians per sample
    pub theta: f64, // the stability margin is its sine; radians
    pub j: f64,     // the plant's gain is below 1 / (j f^2), f = w / pi
    pub hmax: f64,  // infinite for no ceiling
    pub delay: f64, // samples of delay after the filter, which H includes
}

impl Spec {
    /// The margin k: |1 + G H| >= k for every plant G.
    fn k(&self) -> f64 {
        self.theta.sin()
    }

    /// The reciprocal of the plants' largest gain at the frequency w.
    fn c(&self, w: f64) -> f64 {
        self.j * (w / PI).powi(2)
    }

    /// Where the gain floor's line Re H = 1 meets the edge of the stable region at wc, the
    /// response of least gain that keeps both, and the angle psi of that point of the edge (see
    /// `Model::stable`).  None where the disc there holds the response 1, which then keeps both.
    fn corner(&self) -> Option<(Complex64, f64)> {
        let (k, c) = (self.k(), self.c(self.wc));
        if (1.0 - k) * c >= 1.0 {
            None
        } else if (1.0 - k * k) * c <= 1.0 {
            Some((Complex64::new(1.0, self.theta.tan()), self.theta + PI / 2.0))
        } else {
            let psi = ((1.0 / c - 1.0) / k).max(-1.0).acos();
            Some((c * (1.0 + Complex64::from_polar(k, psi)), psi))
        }
    }

    /// A J below which no filter of any length keeps the gain floor and stability, whatever its
    /// ceiling (MATH.md 1.5): 0 where the bound does not apply.  It is I1 / ((1 - k) I2), for
    /// the integrals of a weight over [0, wc] and, times f^2, over [wc, pi].  The weight is the
    /// product of a(w) = cos(w / 2)^2c and b(w) = (2 |cos w - cos wc|)^-beta, each of which rises
    /// or falls all the way across either band.  So a sum over cells of each one's least value
    /// in the cell is below I1, and a sum of the greatest is above I2, however coarse the cells:
    /// the bound errs only towards 0.  The cells close in on wc, where b is infinite, and on pi,
    /// where a is if it rises; the last piece next to each is bounded in closed form.
    fn least_inertia(&self) -> f64 {
        let (wc, beta) = (self.wc, (0.5 + self.theta / PI - 1e-9).min(0.97));
        let c = self.delay - 1.0 + beta;
        if 2.0 * c < -0.97 || !(1e-7..PI - 1e-3).contains(&wc) {
            return 0.0;
        }
        // As a part of what it is at wc, which keeps a long delay's within range.
        let a = |w: f64| ((w / 2.0).cos() / (wc / 2.0).cos()).powf(2.0 * c);
        let b = |w: f64| (4.0 * ((w + wc) / 2.0).sin() * ((w - wc).abs() / 2.0).sin()).powf(-beta);
        // Points from `from` towards `to`: `even` of them over the first half of the way, then
        // each 0.06 of what is left closer, down to `stop` of it.
        let cells = |from: f64, to: f64, even: usize, stop: f64| {
            let first = (0..even).map(move |i| from + 0.5 * (to - from) * i as f64 / even as f64);
            let gaps = std::iter::successors(Some(0.5 * (to - from)), |d| Some(0.94 * d));
            first.chain(
                gaps.take_while(move |d| d.abs() > stop)
                    .map(move |d| to - d),
            )
        };
        // The integral of (s t)^-beta over a piece of width d beside wc, where t is the distance
        // from wc.  A sine over its angle only falls, so b's integral is no less than that with
        // s = 2 M, M the most of sin((w + wc) / 2) there, and no more than that with s = 4 m
        // sin(d / 2) / d, m the least.
        let piece = |d: f64, s: f64| (s * d).powf(-beta) * d / (1.0 - beta);
        let below: Vec<f64> = cells(0.0, wc, 64, 1e-4 * wc).collect();
        let under = wc - below[below.len() - 1];
        let i1 = a(wc - under).min(1.0) * piece(under, 2.0 * (wc.sin() + under).min(1.0))
            + (below.windows(2))
                .map(|w| (w[1] - w[0]) * a(w[0]).min(a(w[1])) * b(w[0]))
                .sum::<f64>();
        // Above wc the cells go the other way: out from wc, and then on to pi.
        let mid = (wc + PI) / 2.0;
        let mut above: Vec<f64> = cells(PI, wc, 0, 1e-4 * wc.min(PI - wc)).collect();
        above.reverse();
        above.extend(cells(mid, PI, 96, 1e-4 * (PI - mid)));
        let (first, last) = (above[0] - wc, PI - above[above.len() - 1]);
        let least = wc.sin().min((wc + first).sin());
        let near = piece(first, 4.0 * least * (first / 2.0).sin() / first);
        // On the last piece cos(w / 2) is at least (pi - w) / last of what it is at the piece's
        // start, by the same token: where a rises, that bounds it by a power that is integrated.
        let far = last * a(PI - last) * b(PI - last) / (2.0 * c + 1.0).min(1.0);
        let i2 = a(above[0]).max(1.0) * near * (above[0] / PI).powi(2)
            + far
            + (above.windows(2))
                .map(|w| (w[1] - w[0]) * a(w[0]).max(a(w[1])) * b(w[0]) * (w[1] / PI).powi(2))
                .sum::<f64>();
        (1.0 - 1e-5) * i1 / ((1.0 - self.k()) * i2)
    }
}

/// The stability margin of the response H = c u: the least |1 + G H| over the plants G with Im G <
/// 0 and |G| < 1 / c.  The products G H fill a half-disc of radius |u| on the clockwise side of
/// u, and the margin is its distance from -1: the distance of -1 from its straight edge where the
/// edge reaches that far (the cone), from the nearer end of the edge where it does not (the
/// fillets), and from its arc where u is below the real axis (the disc).  There it is counted
/// negative by as much as the half-disc reaches past -1.
fn margin(u: Complex64) -> f64 {
    if u.im <= 0.0 {
        1.0 - u.norm()
    } else if u.norm() >= u.re.abs() / u.norm() {
        u.im / u.norm()
    } else {
        (u - u.re.signum()).norm()
    }
}

/// Why there is no design.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Failure {
    // No design was found.  The stable region is not convex, so that is a proof that there is
    // none only where J is below `Spec::least_inertia`, or the gain floor and the ceiling alone
    // rule one out.
    Infeasible,
    Numerical, // neither a reliable design nor cuts that no variables satisfy
    Cancelled,
}

#[derive(Clone)]
pub struct Solution {
    // The taps.  Of a design with tails: its first coefficients in the warped basis, less the
    // tails' terms there, so that the response can use the tails' full sums.
    pub h: Vec<f64>,
    pub delay: f64,          // the delay it was designed for
    warp: f64,               // r of the frequency axis it was designed on: 1 unless it has tails
    tails: Vec<(Tail, f64)>, // each tail with its amplitude
}

impl Solution {
    /// Frequencies where the response is infinite (log singularities of the limit's tails).
    pub fn singularities(&self) -> impl Iterator<Item = f64> + '_ {
        (self.tails.iter())
            .filter(|(t, c)| t.log() && *c != 0.0)
            .map(|(t, _)| warp(1.0 / self.warp, t.w0))
    }

    /// The response H, of the filter followed by its delay: infinite within a relative 1e-9 of a
    /// log singularity (so plots skip it).
    pub fn response(&self, w: f64) -> Complex64 {
        if self.singularities().any(|w0| (w - w0).abs() < 1e-9 * w0) {
            return Complex64::new(f64::INFINITY, 0.0);
        }
        let p = warp(self.warp, w);
        let tails = self.tails.iter().map(|(t, c)| c * t.response(p));
        Complex64::cis(-w * self.delay)
            * envelope(self.warp, p)
            * (horner(&self.h, Complex64::cis(-p)) + tails.sum::<Complex64>())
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
        // The coefficients with the tails' terms put back.
        let term = |n: usize| (self.tails.iter().map(|(t, c)| c * t.term(n))).sum::<f64>();
        let head = |n: usize| (self.h[n] + if n == 0 { 0.0 } else { term(n) }).powi(2);
        (0..self.h.len()).map(head).sum::<f64>() + quad
    }
}

/// The point of the lower fillet a fraction `t` of the way round it, as a ratio to J f^2: from
/// where it leaves the cone's edge (t = 0: gain cos theta, phase theta) to where it meets the
/// disc (t = 1: gain 1 - sin theta, phase 0).  The margin is sin theta all along it.
pub fn fillet(theta: f64, t: f64) -> Complex64 {
    1.0 + Complex64::from_polar(theta.sin(), PI / 2.0 + theta + t * (PI / 2.0 - theta))
}

/// How many coefficients to give an infinite-tap limit before its tails.  The tails carry nearly
/// all of it, so a dozen do while dragging.  A final design gets more, and more again under a
/// ceiling, which makes the response turn where no tail is.  A delay turns the response faster
/// the higher it reaches, which the coefficients have to follow: half as many again for each
/// sample of it, up to four (MATH.md 6.6).
pub fn limit_taps(spec: &Spec, fine: bool) -> usize {
    let taps = match (fine, spec.hmax.is_finite()) {
        (false, _) => 12,
        (true, false) => 24,
        (true, true) => 32,
    };
    taps + taps / 2 * spec.delay.ceil().min(4.0) as usize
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
    if spec.j < spec.least_inertia() {
        return Err(Failure::Infeasible);
    }
    designed(spec, taps, limit, fine, true, &cancelled).map(|a| a.design)
}

/// The design, as an anchor: made from nothing, and where that may not find the design, or
/// the best one, also from the design that another specification has.  `rescue` is whether
/// to do so when there is no design.
fn designed(
    spec: Spec,
    taps: usize,
    limit: bool,
    fine: bool,
    rescue: bool,
    cancelled: &impl Fn() -> bool,
) -> Result<Anchor, Failure> {
    // This specification's design from another's, which is itself made from others' if `too`.
    let from = |other: Spec, too: bool| {
        let from = designed(other, taps, limit, false, too, cancelled)?;
        made(spec, taps, limit, fine, Some(&from), cancelled)
    };
    let mut design = made(spec, taps, limit, fine, None, cancelled);
    if matches!(design, Err(Failure::Cancelled)) {
        return design;
    }
    // Where the corner is on the fillet there are two kinds of plain design, with the response
    // at wc at the corner and well above it, and the one that comes of nothing can have several
    // times the energy of the other.  The design for the least J whose corner is on the cone's
    // edge is a design of this specification too, so the one made from it has no more energy
    // than that; and it is of the kind that such a J has.  The lesser of the two is the design.
    let (k, c) = (spec.k(), spec.c(spec.wc));
    let fillet = |(_, psi): (Complex64, f64)| psi > spec.theta + PI / 2.0;
    if !limit && spec.corner().is_some_and(fillet) {
        let harder = Spec {
            j: spec.j / ((1.0 - k * k) * c),
            ..spec
        };
        design = match (design, from(harder, false)) {
            (_, Err(Failure::Cancelled)) => return Err(Failure::Cancelled),
            (Ok(a), Ok(b)) => Ok(if b.energy < a.energy { b } else { a }),
            (a, b) => a.or(b),
        };
    }
    // A design made from nothing can fail where one made from the design of an easier
    // specification does not: for a J a tenth greater, for no ceiling, and for nine tenths of
    // the delay.  Each is tried in turn while there is no design.  The design without a ceiling
    // is the design under any ceiling that it keeps, so it is made by all these means itself.
    // (A limit is made only from the limit without a ceiling: it takes long enough to find
    // that it has none.)
    let easier = [
        (!limit).then_some(Spec {
            j: spec.j * 1.1,
            ..spec
        }),
        Some(Spec {
            hmax: f64::INFINITY,
            ..spec
        }),
        (!limit).then_some(Spec {
            delay: 0.9 * spec.delay,
            ..spec
        }),
    ];
    let easier = easier.into_iter().flatten();
    for other in easier.filter(|other| rescue && *other != spec) {
        if design.is_err() {
            design = match from(other, other.hmax != spec.hmax) {
                Err(Failure::Cancelled) => return Err(Failure::Cancelled),
                made => made.or(design),
            };
        }
    }
    design
}

/// The design, as an anchor: made from the design `from`, or from nothing.
///
/// It is made in stages.  The first design is held to no more than a dragged one is, and is of
/// few taps or, for a limit, without tails at the door.  The design as a dragged one is held
/// is made from that: a plain design with all its taps, and a limit as the best of the trials
/// that look for its door (MATH.md 6.6).  A final design is made from the dragged one.
fn made(
    spec: Spec,
    taps: usize,
    limit: bool,
    fine: bool,
    from: Option<&Anchor>,
    cancelled: impl Fn() -> bool,
) -> Result<Anchor, Failure> {
    // At wc the response has at least the corner's gain (or with the disc there holding the
    // response 1, at least 1).  A lower ceiling leaves no design, which the exchange would be
    // slow to find out.
    if spec.hmax < spec.corner().map_or(1.0, |(h, _)| h.norm()) {
        return Err(Failure::Infeasible);
    }
    // A stage of the design, held to what a final design is if `finely`.  While dragging, a
    // design of many taps has fewer variables than taps (see `Model::tapered`).
    let make = |size: usize, finely: bool, door: Option<f64>, from: Option<&Anchor>| {
        let mut model = Model::new(spec, size, limit, finely, door);
        if !fine {
            model = model.tapered();
        }
        exchange(&mut model, from, STEPS[finely as usize], &cancelled)
    };
    // The sizes of a first design.  A plain design made from nothing has the fifth of SHORT
    // first, or its own taps if it has fewer; where that has no design, each longer size in
    // turn, and then each shorter one.  Made from a design, it has its own taps.  A limit's is
    // as many coefficients as it is given, and then twice and four times as many, up to MOST.
    let mut sizes: Vec<usize> = match (limit, from) {
        (true, _) => [1, 2, 4].map(|by| (by * taps).min(taps.max(MOST))).to_vec(),
        (false, Some(_)) => vec![taps],
        (false, None) => {
            let (shorter, longer) = SHORT.split_at(4);
            let shorter = shorter.iter().rev().filter(|n| **n < taps);
            (longer.iter().map(|n| *n.min(&taps)))
                .chain(shorter.copied())
                .collect()
        }
    };
    sizes.dedup();
    // The last failure, and the first designs of the limits that had no design with tails at
    // the door.
    let (mut failure, mut firsts) = (Failure::Infeasible, vec![]);
    for size in sizes {
        let mut first = match make(size, false, None, from) {
            Err(Failure::Cancelled) => return Err(Failure::Cancelled),
            Err(other) => {
                failure = other;
                continue;
            }
            Ok(first) => Some(first),
        };
        let (taps, over) = (
            if limit { size } else { taps },
            first.as_ref().unwrap().over,
        );
        // A limit's door is near where its first design goes over, if it does.  (Where the disc
        // holds the response 1 at wc, the model has a door of its own.)
        let sought = limit && spec.corner().is_some();
        let sought = sought && 1.001 * spec.wc < over && over < 0.999 * PI;
        let (door, dragged) = if sought {
            // The trials are limits with tails at one frequency or another, made from the
            // first.  Each keeps the constraints, so the one of least energy has the best
            // door of them, and is the limit if it has less energy than the first.
            let first = first.as_ref().unwrap();
            let mut trials = vec![];
            let energy = |x: f64| {
                let door = over * x.exp();
                let trial = make(taps, false, Some(door), Some(first));
                let energy = trial.as_ref().map_or(f64::INFINITY, |a| a.energy);
                trials.extend(trial.map(|trial| (x, door, trial)));
                energy
            };
            let within = ((1.001 * spec.wc / over).ln(), (0.999 * PI / over).ln());
            let x = least(DOOR, within, energy);
            let mut trials = trials.into_iter();
            match trials.find(|t| t.0 == x && t.2.energy < first.energy) {
                Some((_, door, trial)) => (Some(door), Ok(trial)),
                None if cancelled() => return Err(Failure::Cancelled),
                None => (None, Err(Failure::Infeasible)),
            }
        } else if size < taps {
            (None, make(taps, false, None, first.as_ref()))
        } else {
            (None, Ok(first.take().unwrap()))
        };
        // A final design is made from the dragged one.
        let made = match (dragged, fine) {
            (Ok(dragged), true) => make(taps, true, door, Some(&dragged)),
            (dragged, _) => dragged,
        };
        match made {
            Err(Failure::Cancelled) => return Err(Failure::Cancelled),
            Err(other) => {
                failure = other;
                firsts.extend(first.filter(|_| sought).map(|first| (size, first)));
            }
            made => return made,
        }
    }
    // A limit that has no design with tails at the door, of any size, makes do without them:
    // it is its first design of the most coefficients, held to what a final one is if it is
    // to be one.
    for (size, first) in firsts.into_iter().rev() {
        let made = match fine {
            true => make(size, true, None, Some(&first)),
            false => Ok(first),
        };
        match made {
            Err(Failure::Cancelled) => return Err(Failure::Cancelled),
            Err(other) => failure = other,
            made => return made,
        }
    }
    Err(failure)
}

/// The constraints, as they are indexed throughout: the gain floor Re H >= 1 on [0, wc], robust
/// stability on [wc, pi], and the ceiling |H| <= hmax everywhere.
const GAIN: usize = 0;
const STABLE: usize = 1;
const CEILING: usize = 2;

/// The limit of violation for a final design: of the gain, 1 - Re H; of the stability margin,
/// sin(theta) less the margin; and of the ceiling, |H| / hmax - 1.  A design made while dragging
/// allows ten times as much.
const LIMIT: f64 = 1e-5;
/// A round of an exchange leaves for later the violations that are less than this part of the
/// worst on the gain floor and of stability: for a plain design, and for one with tails.  The
/// second have few variables, so that their solves are cheap, and tails that make each look at
/// the response between grid points dear.
const LAZY: [f64; 2] = [0.05, 0.2];
/// An exchange gets this many rounds: one still adding cuts after them has failed, or has to make
/// do with the last design it made.
const ROUNDS: usize = 100;
/// A design is made again from itself (see `exchange`) until that lowers its energy by less than
/// this part, or this many times: while dragging, and for a final design.
const GAINED: [f64; 2] = [1e-3, 1e-6];
const STEPS: [usize; 2] = [4, 40];
/// The sizes of a plain design's first design (see `made`), each about 1.4 times the last.
const SHORT: [usize; 14] = [4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384];
/// A limit that has no design with the coefficients it is given is tried with twice and four
/// times as many, but no more than this.
const MOST: usize = 96;
/// A limit's door is looked for as the logarithm of its ratio to where the first design goes
/// over (see `least`): in steps of this at first, to within this, in this many trials at most.
const DOOR: (f64, f64, usize) = (0.1, 0.02, 8);
/// The least and greatest step by ratio of the stability check grid's points at low frequency
/// (see `Model::check_grids`), less 1.
const STEP: (f64, f64) = (0.002, 0.05);
/// No design is looked for whose variables have more energy than this: with coefficients of
/// 1e8, rounding leaves the constraints barely within their limits, and at 1e9 it breaks them.
const BOUND: f64 = 1e16;

/// What holds a cut's half-plane: the gain floor, the ceiling, or a part of the stable region
/// (see `Model::stable`).
#[derive(Clone, Copy, PartialEq, Debug)]
enum Part {
    Gain,
    Tangent,
    Axis,
    Disc,
    Ceiling,
}

/// What a design is made from: a design, the frequency where it goes over from the upper parts
/// of the stable region to the disc, and its energy.
struct Anchor {
    design: Solution,
    over: f64,
    energy: f64,
}

/// The design of least energy that keeps every constraint, by an exchange of cuts, as an anchor.
///
/// Each round solves for the least energy that satisfies the cuts so far, finds on the check grids
/// where that solution still breaks a constraint, and adds a cut at each peak of the violation.
/// The gain floor and the ceiling are convex, and their cuts are implied by them.  The stable
/// region is not, and its cuts are half-planes inside it, chosen by an anchor (see
/// `Model::stable`): the design `from`, or with none, each round's solution as it stands.  When
/// no constraint is broken, the design becomes the anchor, the stable region's cuts are made
/// again for it, and the exchange goes on.  An anchor keeps all its own cuts, so the energy can
/// only fall, and that is repeated until it falls by less than GAINED, or `most` designs have
/// been made.
fn exchange(
    model: &mut Model,
    from: Option<&Anchor>,
    most: usize,
    cancelled: &impl Fn() -> bool,
) -> Result<Anchor, Failure> {
    let (k, hmax, fine) = (model.spec.k(), model.spec.hmax, model.fine as usize);
    let limit = if model.fine { LIMIT } else { 10.0 * LIMIT };
    // Positive where a constraint is broken.
    let violation = |model: &Model, kind: usize, w: f64, h: Complex64| match kind {
        GAIN => 1.0 - h.re,
        STABLE => k - margin(h / model.c(w)),
        _ => h.norm() / hmax - 1.0,
    };
    // The anchor, once it is a solution of this exchange and no longer `from`: its variables, the
    // same made ready, and where it goes over.  Once `steps` is not 0 it is a design, the last
    // made here, which is then the outcome when the exchange ends, as it does by a failure.
    type Own = Option<(Vec<f64>, Vec<f64>, f64)>;
    let (mut anchor, mut steps): (Own, usize) = (None, 0);
    // The anchor's response at a point and where it goes over, if there is an anchor.
    let anchored = |model: &Model, anchor: &Own, point: &Point| {
        let own = (anchor.as_ref()).map(|(_, y, over)| (model.at(y, point, None), *over));
        own.or_else(|| from.map(|a| (a.design.response(model.omega(point.w)), a.over)))
    };
    // The first cuts: the gain floor's, and the stable region's as the design that this one is
    // made from has them, up to where it goes over.
    let gain = |w: &f64| model.cut(&model.point(*w), (Part::Gain, Complex64::ONE, 1.0));
    let mut first: Vec<Cut> = model.start(0.0, model.wc).iter().map(gain).collect();
    for w in from.map_or(vec![], |a| model.start(model.wc, warp(model.r, a.over))) {
        let point = model.point(w);
        let held = anchored(model, &None, &point);
        let halves = model.stable(held, &point, held.unwrap().0, Some(Part::Tangent));
        first.extend(halves.into_iter().map(|half| model.cut(&point, half)));
    }
    // By Parseval's theorem a design's energy is the mean of |H|^2 over frequency, which under
    // the ceiling is hmax^2 at most.  So once cuts that every design keeps call for more, there
    // is no design.  The gain floor's cuts and the ceiling's are such, and so are the disc's
    // where it holds the response from wc on.  Elsewhere the stable region's cuts are an
    // anchor's choice, and say nothing of other designs.  There the bound is only a quick way
    // out of a design from nothing that is going badly, which `designed` then makes another
    // way; a design made from one does without it.  The variables' energy is r times the
    // design's.
    let ceiling = model.r * (hmax * (1.0 + limit)).powi(2);
    let bound = if from.is_none() || model.spec.corner().is_none() {
        ceiling.min(BOUND)
    } else {
        BOUND
    };
    let mut work = Working::new(first, bound, limit, model.limit);
    // A round takes up only the violations of the gain floor and of stability that are within
    // LAZY of their worst, and its solve lets the gain floor's cuts be broken by a quarter of
    // that: while the worst is large, the small ones would only be reshuffled.  The ceiling is
    // never left for later.  Its cut depends on where the response is, and one that is put off
    // has to be made again, for another direction.
    let (mut threshold, mut rounds) = (0.0f64, 0);
    let failure = loop {
        if cancelled() {
            return Err(Failure::Cancelled);
        }
        rounds += 1;
        match work.solve(threshold / 4.0, cancelled) {
            Err(Failure::Cancelled) => return Err(Failure::Cancelled),
            Err(failure) => break failure,
            Ok(()) if rounds > ROUNDS || work.x.iter().any(|x| !x.is_finite()) => {
                break Failure::Numerical;
            }
            Ok(()) => {}
        }
        let x = work.x.clone();
        let y = model.ready(&x);
        let checks = model.checks(&y);
        let model = &*model;
        let over = model.over(&checks[STABLE], 3.0 * limit);
        // Without a design to make this one from, each round's solution is the anchor of the
        // next.
        if steps == 0 && from.is_none() {
            work = model.remake(work, &y, over);
            anchor = Some((x.clone(), y.clone(), over));
        }
        let violations: [Vec<f64>; 3] = [GAIN, STABLE, CEILING].map(|kind| {
            let at = |c: &(f64, Complex64)| violation(model, kind, c.0, c.1);
            checks[kind].iter().map(at).collect()
        });
        let worst = violations
            .each_ref()
            .map(|vs| vs.iter().copied().fold(0.0, f64::max) / limit);
        threshold = (LAZY[model.limit as usize] * worst[GAIN].max(worst[STABLE])).max(1.0);
        // On each check grid, every violated local maximum, refined (see `refine`), gets a cut:
        // the gain floor's Re H >= 1, the stable region's, or the ceiling's Re(-e^{-j psi} H /
        // hmax) >= -1 for psi the direction of the response there.
        let mut new: Vec<Cut> = vec![];
        for (kind, (check, vs)) in checks.iter().zip(&violations).enumerate() {
            let peaks = (0..vs.len()).filter(|&i| {
                (i == 0 || vs[i] >= vs[i - 1]) && (i + 1 == vs.len() || vs[i] >= vs[i + 1])
            });
            let found = peaks.filter_map(|i| {
                let (l, r) = (i.saturating_sub(1), (i + 1).min(vs.len() - 1));
                let (ws, fs) = ([l, i, r].map(|j| check[j].0), [l, i, r].map(|j| vs[j]));
                let f = |w: f64| violation(model, kind, w, model.at(&y, &model.point(w), None));
                let over = if kind == CEILING { 1.0 } else { threshold };
                refine(ws, fs, l < i && i < r, over * limit, model.fine, f)
            });
            for w in found {
                let point = model.point(w);
                let h = model.at(&y, &point, None);
                let halves = match kind {
                    GAIN => vec![(Part::Gain, Complex64::ONE, 1.0)],
                    STABLE => model.stable(anchored(model, &anchor, &point), &point, h, None),
                    _ => vec![(
                        Part::Ceiling,
                        -Complex64::from_polar(1.0 / hmax, -h.arg()),
                        -1.0,
                    )],
                };
                new.extend(halves.into_iter().map(|half| model.cut(&point, half)));
            }
        }
        if !new.is_empty() {
            let before = work.cuts.len();
            new.into_iter().for_each(|c| work.push(c));
            work.restart(before);
            continue;
        }
        if worst.iter().any(|w| *w > 1.0) {
            // A peak that the grid shows and `refine` cannot find again.
            break Failure::Numerical;
        }
        // A design, which is the next anchor if it has enough less energy than the last.
        let energy = dot(&x, &x);
        let gained = match &anchor {
            Some((last, ..)) if steps > 0 => dot(last, last) - energy,
            _ => f64::INFINITY,
        };
        steps += 1;
        if gained > 0.0 {
            anchor = Some((x, y, over));
        }
        if gained < GAINED[fine] * energy || steps >= most {
            break Failure::Numerical;
        }
        let (_, y, over) = anchor.as_ref().unwrap();
        work = model.remake(work, y, *over);
        threshold = 0.0;
    };
    match anchor {
        // The variables' energy is r times the design's.
        Some((x, _, over)) if steps > 0 => Ok(Anchor {
            design: model.solution(&x),
            over,
            energy: dot(&x, &x) / model.r,
        }),
        _ => Err(failure),
    }
}
