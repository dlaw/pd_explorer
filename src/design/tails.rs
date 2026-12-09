//! The tails that continue a design past its taps, to model the infinite-tap limit: their
//! shapes, the warped axis they are made on, their inner products, and the polylogarithm and
//! zeta function that sum them (MATH.md 6 and its appendix).

use super::*;

/// The tail t[n] = q^n n^-s cos(n w0 + phi), which continues a design past its taps.  In a warped
/// design n counts the warped basis's functions and w0 is a warped frequency.  A tail is either a
/// power law (q = 1), for a singularity of the response at w0, or a decaying exponential (s = 0),
/// for what a close pair of singularities leaves around w0, between them.
#[derive(Clone)]
pub(super) struct Tail {
    pub(super) w0: f64,
    pub(super) phi: f64,
    pub(super) q: f64,
    pub(super) li: Polylog, // of order s
}

impl Tail {
    pub(super) fn power(w0: f64, phi: f64, s: f64) -> Self {
        let (q, li) = (1.0, Polylog::new(s));
        Tail { w0, phi, q, li }
    }

    pub(super) fn decaying(w0: f64, phi: f64, rate: f64) -> Self {
        let (q, li) = (1.0 - rate, Polylog::new(0.0));
        Tail { w0, phi, q, li }
    }

    /// Whether the tail's response has a log singularity, at w0.
    pub(super) fn log(&self) -> bool {
        self.q == 1.0 && self.li.s == 1.0
    }

    pub(super) fn term(&self, n: usize) -> f64 {
        let n = n as f64;
        self.q.powf(n) * n.powf(-self.li.s) * (n * self.w0 + self.phi).cos()
    }

    /// sum_{n >= 1} t[n] e^{-jwn}.
    pub(super) fn response(&self, w: f64) -> Complex64 {
        let (e, li) = (Complex64::cis(self.phi), |x: f64| self.li.at(self.q, x));
        0.5 * (e * li(self.w0 - w) + e.conj() * li(-self.w0 - w))
    }
}

/// The frequency warp tan(p/2) = r tan(w/2) of [0, pi] onto itself, which stretches the low
/// frequencies by r; 1/r undoes it.  It belongs to the discrete Laguerre functions whose pole a has
/// (1 + a) / (1 - a) = r: an orthonormal basis of the causal sequences, whose k-th function has the
/// response envelope(p) e^{-jkp} at the warped frequency p, before any delay.  So a filter with
/// coefficients c in that basis has the energy sum c[k]^2, and its response is the envelope times
/// sum c[k] e^{-jkp}, times the delay's e^{-jw delay}.
pub(super) fn warp(r: f64, w: f64) -> f64 {
    if r == 1.0 {
        return w; // exactly, and at once: every plain design's axis
    }
    2.0 * (r * (w / 2.0).sin()).atan2((w / 2.0).cos())
}

/// The warped basis's envelope sqrt(1 - a^2) / (1 - a e^{-jw}), at the warped frequency p.
pub(super) fn envelope(r: f64, p: f64) -> Complex64 {
    ((r + 1.0) + (r - 1.0) * Complex64::cis(-p)) / (2.0 * r.sqrt())
}

/// The decaying tails' rates at a pair of singularities run from DECAY.0 / taps, the fastest that
/// outlasts the taps, down to DECAY.1 times half the distance between the pair, each DECAY.2
/// times slower than the last.
pub(super) const DECAY: (f64, f64, f64) = (4.0, 0.25, 1.5);

/// The pairs of singularities that can lie closer together than the taps resolve, each as its
/// midpoint and half the distance between the two: the gain floor's edge wc and its mirror image
/// about 0, the door (wx, about) and its mirror image about pi, and those two.
pub(super) fn pairs(wc: f64, wx: f64) -> Vec<(f64, f64)> {
    let mut pairs = vec![(0.0, wc), (PI, PI - wx)];
    if wx > wc {
        pairs.push(((wc + wx) / 2.0, (wx - wc) / 2.0));
    }
    pairs
}

/// The tails that model the infinite-tap limit past `taps` coefficients, for the gain floor's edge
/// at the warped frequency wc and the door at about wx, with power laws at the door if `door`.
/// MATH.md 6 derives them.
pub(super) fn tail_model(spec: &Spec, wc: f64, wx: f64, door: bool, taps: usize) -> Vec<Tail> {
    // Power laws at wc, in both phases, by order.  Where the gain floor's line meets the edge of
    // the stable region at the angle psi, the response turns from one onto the other: a junction
    // of exponent beta = psi / pi, with orders 1 + beta and 2 + beta.  Where the disc holds the
    // response 1, it turns off the line onto the disc's circle, or the ceiling's: a junction
    // again, with beta the angle between line and circle over pi, and order 2 for a door that
    // is not quite where its tails are.  It leaves that circle at a door, which can be too near
    // wc to tell from it: from further off the gain floor then just stops, which makes a log,
    // of order 1 as well.  That one is for a model without a door only.  A log's response is
    // infinite at wc, where no check can look, and next to a circle that the line all but
    // touches, a model with a door would use it to break both constraints there and nowhere
    // else, for a jump from the line to well along the circle that no filter can make.
    // The exponents are taken to the nearest 1/1024: then no sum of two orders is close to a
    // whole number without being one, where the polylog's expansion would lose its accuracy.
    let exponent = |angle: f64| (1024.0 * angle / PI).round() / 1024.0;
    let orders = match spec.corner() {
        Some((_, psi)) => [1.0, 2.0].map(|m| m + exponent(psi)).to_vec(),
        None => {
            let cap = spec.hmax.min((1.0 - spec.k()) * spec.c(spec.wc));
            let beta = exponent(PI - (1.0 / cap).acos());
            let log = (!door).then_some(1.0);
            log.into_iter()
                .chain([1.0 + beta, 2.0, 2.0 + beta])
                .collect()
        }
    };
    // At the door the response leaves the edge of the stable region, a smooth curve, for the
    // inside.  What holds it there lets go in proportion to the distance, which makes a term
    // (w - wx) ln(w - wx) and the same times (w - wx): of orders 2 and 3.
    let edges = [(wc, orders)]
        .into_iter()
        .chain(door.then(|| (wx, vec![2.0, 3.0])));
    let mut tails: Vec<Tail> = edges
        .flat_map(|(w0, orders)| orders.into_iter().map(move |s| (w0, s)))
        .flat_map(|(w0, s)| [0.0, PI / 2.0].map(|phi| Tail::power(w0, phi, s)))
        .collect();
    tails.sort_by(|a, b| a.li.s.total_cmp(&b.li.s));
    // Decaying exponentials.  The power laws hold only far out, past n = 1 / (the distance between
    // neighbouring singularities).  A pair closer together than the taps resolve leaves the
    // coefficients between the taps and there to follow some other course.  Exponentials at the
    // pair's midpoint, with rates in a fixed ratio, follow any such course closely.
    for (mid, half) in pairs(wc, wx) {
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

/// The tails' Gram matrix, sum_{n >= start} t_i[n] t_j[n].  With cos a cos b = (cos(a-b) +
/// cos(a+b)) / 2, each entry is two tail sums of n^-(s_i + s_j).
pub(super) fn gram(tails: &[Tail], start: usize) -> Vec<Vec<f64>> {
    // The polylog of each order s_i + s_j, made once.
    let mut polylogs: Vec<Polylog> = vec![];
    let mut entry = |a: &Tail, b: &Tail| {
        let s = a.li.s + b.li.s;
        let made = polylogs.iter().position(|li| li.s == s);
        let made = made.unwrap_or_else(|| {
            polylogs.push(Polylog::new(s));
            polylogs.len() - 1
        });
        let (li, q) = (&polylogs[made], a.q * b.q);
        let diff = Complex64::cis(a.phi - b.phi) * li.tail(start, q, a.w0 - b.w0);
        let sum = Complex64::cis(a.phi + b.phi) * li.tail(start, q, a.w0 + b.w0);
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
pub(super) fn cholesky(g: &[Vec<f64>]) -> (Vec<Vec<f64>>, Vec<bool>) {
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
/// with x reduced to [-pi, pi), where the terms fall as (|mu| / 2 pi)^k: at least as fast as
/// 2^-k.  For integer s the singular term and the k = s-1 term combine into mu^(s-1)/(s-1)!
/// (H_(s-1) - ln(-mu)).  Away from the integers the terms don't cancel, and the result is good
/// to rounding, about 1e-16; next to one, those two terms do, which is why `tail_model` keeps
/// its orders 1/1024 from them at the least.  The small sum of a tail far out, found by
/// subtracting its head, has the rounding as an absolute error.  For s = 0 the sum is
/// geometric, and needs none of this.
#[derive(Clone)]
pub(super) struct Polylog {
    pub(super) s: f64,
    coef: Vec<f64>, // zeta(s-k) / k!, but 0 for integer s's k = s-1
    gamma: f64,     // Gamma(1-s), for non-integer s
}

impl Polylog {
    pub(super) fn new(s: f64) -> Self {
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

    pub(super) fn at(&self, q: f64, x: f64) -> Complex64 {
        let (x, s) = ((x + PI).rem_euclid(2.0 * PI) - PI, self.s);
        if s == 0.0 {
            let z = Complex64::from_polar(q, x);
            return z / (1.0 - z);
        }
        let mu = Complex64::new(q.ln(), x);
        // As many terms as are above 1e-17 of the first.
        let terms = (40.0 / (2.0 * PI / mu.norm()).ln()).ceil().clamp(1.0, 60.0);
        let series = horner(&self.coef[..terms as usize], mu);
        let singular = if mu == Complex64::ZERO {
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
    pub(super) fn tail(&self, start: usize, q: f64, x: f64) -> Complex64 {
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
