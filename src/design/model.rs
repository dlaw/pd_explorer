//! A design's variables and how its response depends on them: the points where the
//! constraints are checked and cut, the check grids, and the search between grid points for
//! a violation's peak (MATH.md 2, 4.2 and 4.3).

use super::*;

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
pub(super) struct Point {
    pub(super) w: f64,
    // What the sum of the coefficients' e^{-jwn} and the tails' sums is multiplied by to give the
    // response: the delay's e^{-jw delay} and, on a warped axis, the basis's envelope, over
    // sqrt(r).
    turn: Complex64,
    sums: Vec<Complex64>, // the tails' full sums
}

/// A design's variables, and how its response depends on them.  A plain design's are its
/// taps.  A design with tails is made on the warped axis that centres wc and the door, where the
/// response leaves the edge of the stable region, on pi/2 (in tan(w / 2), geometrically), though
/// it never squeezes the low frequencies.  Its variables are the first `taps` coefficients of the
/// warped basis and the tails' amplitudes, whitened, all times sqrt(r): that keeps the numbers of
/// order 1 however low the band.  A plain design of many taps that is made while dragging has
/// fewer variables than taps: its first taps, and the amplitudes of the tapered waves that make
/// up the rest (see `tapered`).
pub(super) struct Model {
    pub(super) spec: Spec,
    taps: usize,
    pub(super) limit: bool, // whether it has tails
    pub(super) fine: bool,
    pub(super) r: f64,  // the warp: 1 for a plain design
    pub(super) wc: f64, // on the design's axis: the gain floor's edge,
    wx: f64,            // and the door, or about where it is
    door: bool,         // whether wx is taken to be the door, and has tails
    tails: Vec<Tail>,
    // The Cholesky factor L of the tails' Gram matrix.  Tails of amplitudes c have the energy
    // |u|^2, where u = L' c are the whitened amplitudes.
    chol: Vec<Vec<f64>>,
    // Each tail's terms for n < taps.  From n = taps on, a tail's response is its full sum (a
    // polylog) minus these.
    heads: Vec<Vec<f64>>,
    basis: Vec<Vec<f64>>, // the tapered waves, if the taps from TAPERED.0 on are made of them
    scale: [f64; 2],      // how much denser than the base each floor's check grid is
    grids: Option<[Vec<Point>; 3]>, // the check grids for that scale
}

impl Model {
    /// A design with tails has them at `door` too, if that is given: the frequency where its
    /// response is taken to leave the edge of the stable region.
    pub(super) fn new(spec: Spec, taps: usize, limit: bool, fine: bool, door: Option<f64>) -> Self {
        // Not given, the door is about where the disc's radius, which grows as w^2, has caught
        // up with the gain, which grows from the corner's as w^(2 theta / pi) while the phase is
        // held at theta.
        let behind =
            spec.corner().map_or(1.0, |(h, _)| h.norm()) / ((1.0 - spec.k()) * spec.c(spec.wc));
        let guess = (spec.wc * behind.max(1.0).powf(1.0 / (2.0 - 2.0 * spec.theta / PI))).min(PI);
        // Where the disc holds the response 1 at wc, the response runs along the disc's circle
        // or the ceiling's from there to its door.  Of a circle of radius R at wc, that is about
        // RIDE.0 e^(-RIDE.1 R) of wc further on, if that is far enough to tell from wc.
        let cap = spec.hmax.min((1.0 - spec.k()) * spec.c(spec.wc));
        let ride = RIDE.0 * (-RIDE.1 * cap).exp();
        let rides = limit && spec.corner().is_none() && ride >= RIDE.2;
        let ridden = Some(spec.wc * (1.0 + ride)).filter(|w| rides && *w < 0.999 * PI);
        let door = door.or(ridden);
        let cross = door.unwrap_or(guess);
        let centre = ((spec.wc / 2.0).tan() * (cross / 2.0).tan()).sqrt();
        let r = if limit {
            (1.0 / centre).clamp(1.0, 1e12)
        } else {
            1.0
        };
        let (wc, wx) = (warp(r, spec.wc), warp(r, cross));
        let mut tails = if limit {
            tail_model(&spec, wc, wx, door.is_some(), taps)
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
            wc,
            wx,
            door: door.is_some(),
            tails,
            chol,
            heads,
            basis: vec![],
            scale: [1.0; 2],
            grids: None,
        }
    }

    /// The same with its taps from TAPERED.0 on made of tapered waves, if it is a plain design of
    /// MANY.0 taps or more that span MANY.1 cycles of the wave at wc.
    pub(super) fn tapered(mut self) -> Self {
        let cycles = self.spec.wc * self.taps as f64 / (2.0 * PI);
        if !self.limit && self.taps >= MANY.0 && cycles >= MANY.1 {
            self.basis = tapered(&self.spec, self.taps);
        }
        self
    }

    /// The true frequency at the axis's frequency w.
    pub(super) fn omega(&self, w: f64) -> f64 {
        warp(1.0 / self.r, w)
    }

    /// The reciprocal of the plants' largest gain at the axis's frequency w.
    pub(super) fn c(&self, w: f64) -> f64 {
        self.spec.c(self.omega(w))
    }

    /// How far constraint points keep from a log singularity at w0: a relative 2e-10 of its
    /// distance from the nearer end of the axis, which is much the same fraction of its true
    /// frequency.
    fn clear(w0: f64) -> f64 {
        (2e-10 * w0.min(PI - w0)).max(1e-12)
    }

    /// The constraint point at w, or just below a log singularity that w is within half of
    /// `clear` of.
    pub(super) fn point(&self, w: f64) -> Point {
        let near = |t: &&Tail| t.log() && (w - t.w0).abs() < Self::clear(t.w0) / 2.0;
        let w = (self.tails.iter().find(near)).map_or(w, |t| t.w0 - Self::clear(t.w0));
        let delay = Complex64::cis(-self.omega(w) * self.spec.delay);
        let turn = delay * envelope(self.r, w) / self.r.sqrt();
        let sums = self.tails.iter().map(|t| t.response(w)).collect();
        Point { w, turn, sums }
    }

    /// The solution with the tails' amplitudes in place of the whitened ones (L' c = u), and the
    /// coefficients less each amplitude times its tail's head, so that the response can use the
    /// tails' full sums.  Of tapered waves, the taps that they make up.
    pub(super) fn ready(&self, x: &[f64]) -> Vec<f64> {
        let (mut y, taps) = (x.to_vec(), self.taps);
        if !self.basis.is_empty() {
            let amplitudes = y.split_off(TAPERED.0);
            y.resize(taps, 0.0);
            for (c, wave) in amplitudes.iter().zip(&self.basis) {
                (y[TAPERED.0..].iter_mut().zip(wave)).for_each(|(y, v)| *y += c * v);
            }
        }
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

    /// The response at a point of a solution made ready, given the sum of its coefficients'
    /// e^{-jwn} there if an FFT has it.
    pub(super) fn at(&self, y: &[f64], point: &Point, sum: Option<Complex64>) -> Complex64 {
        let (taps, amplitudes) = y.split_at(self.taps);
        let tails: Complex64 = (point.sums.iter().zip(amplitudes))
            .map(|(r, c)| r * c)
            .sum();
        point.turn * (sum.unwrap_or_else(|| horner(taps, Complex64::cis(-point.w))) + tails)
    }

    /// H's coefficient on each variable at a point: e^{-jwn} per coefficient, then each tail's full
    /// sum minus its head, whitened (t' = L^-1 t, since c' t = u' L^-1 t), all times `turn`.
    fn row(&self, point: &Point) -> Vec<Complex64> {
        let fir: Vec<Complex64> = (0..self.taps)
            .map(|n| Complex64::cis(-point.w * n as f64))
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
    /// With `crowd`, points also close in geometrically (to 1e-8 of the band) on each end where a
    /// power law is, and the tails are singular.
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
            let singular = |w: f64| self.tails.iter().any(|t| t.q == 1.0 && t.w0 == w);
            for (end, inwards) in [(lo, 1.0), (hi, -1.0)] {
                let ds = (1..=steps).map(|k| inwards * (hi - lo) * ratio.powi(-k));
                band.extend(ds.filter(|_| singular(end)).map(|d| end + d));
            }
            if self.r != 1.0 && self.spec.delay > 0.0 {
                // Points evenly spaced in true frequency, with delay * spacing at most `density`:
                // on a warped axis the delay turns fastest towards Nyquist.
                let (a, b) = (self.omega(lo), self.omega(hi));
                let n = (self.spec.delay * (b - a) / density).ceil() as usize;
                band.extend((1..n).map(|i| warp(self.r, a + (b - a) * i as f64 / n as f64)));
            }
            // Around a close pair of singularities the tails' responses vary with the distance d
            // from its midpoint, in proportion to d (the decaying tails have their poles there),
            // down to the slowest tail's rate, and within that as fast as at it.  So on either
            // side of each, points d * density / 2 apart, from that rate out to where the grid
            // itself is that dense, and as close together as the first of them within it.  That
            // is none at all for an ordinary band.
            for (mid, half) in pairs(self.wc, self.wx).into_iter().filter(|_| self.limit) {
                let reach = 2.0 / (self.taps as f64 + 1.0);
                // (From 1e-9 at the least, as the tails' rates are: a pair can be of no size at
                // all, at an end of the axis, and these steps must end.)
                let start = (DECAY.1 * half).max(1e-9);
                // (No more than the densest grid has, whatever the density.)
                let within = (0..(2.0 / density).min(256.0) as usize)
                    .map(|i| i as f64 * start * density / 2.0);
                let beyond =
                    std::iter::successors(Some(start), |d| Some(d * (1.0 + density / 2.0)));
                let ds = within.chain(beyond.take_while(|d| *d < reach));
                let ws = ds
                    .filter(|_| start < reach)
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

    /// The frequencies of the first cuts on a band.  A plain design's are evenly spaced, pi /
    /// reach apart at most, which is about as close together as the points where a constraint
    /// binds in the end.  A design with tails starts at reach * spacing = 2, and the exchange
    /// fills in where needed.
    pub(super) fn start(&self, lo: f64, hi: f64) -> Vec<f64> {
        if self.limit {
            return self.bands(2.0, 4, false, &[(lo, hi)]);
        }
        // No more cuts bind than there are variables.
        let reach = match self.basis.len() {
            0 => self.reach(),
            waves => (TAPERED.0 + waves) as f64 + self.spec.delay,
        };
        let steps = (((hi - lo) * reach / PI).ceil() as usize).max(4);
        (0..=steps)
            .map(|i| lo + (hi - lo) * i as f64 / steps as f64)
            .collect()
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
        let (crowd, wc) = (self.limit, self.wc);
        let floor = |kind: usize, bands: &[(f64, f64)]| {
            let s = self.scale[kind];
            self.bands(base / s, (min * s) as usize, crowd, bands)
        };
        // The grids of the stable region and of the ceiling are split where there are tails, and
        // crowd both sides of them: at wc, so that the ceiling's has it, and at the door.
        let door = if self.door { self.wx } else { PI };
        let above = [(wc, door), (door, PI)];
        let ceiling = match self.spec.hmax.is_finite() {
            true => self.bands(
                base,
                min as usize,
                crowd,
                &[&[(0.0, wc)], &above[..]].concat(),
            ),
            false => vec![],
        };
        let gain = floor(GAIN, &[(0.0, wc)]);
        let mut stable = floor(STABLE, &above);
        // The stable region changes with frequency as fast as the frequency itself, however few
        // the taps: a response of steady gain crosses the fillet while the frequency grows by
        // about k / 2.  So its grid also has points an eighth of that apart by ratio, from wc up
        // to where the grid is as dense itself.
        let step = (self.spec.k() / 8.0).clamp(STEP.0, STEP.1);
        let bins = self.bins(base / self.scale[STABLE]) as f64;
        let top = if self.r == 1.0 {
            PI / (bins * step)
        } else {
            PI
        };
        let ratios = std::iter::successors(Some(self.spec.wc), |w| Some(w * (1.0 + step)));
        stable.extend(
            ratios
                .skip(1)
                .take_while(|w| *w < top.min(PI))
                .map(|w| warp(self.r, w)),
        );
        stable.sort_by(f64::total_cmp);
        stable.dedup();
        [gain, stable, ceiling].map(|ws| ws.into_iter().map(|w| self.point(w)).collect())
    }

    /// Each constraint's check points, and the response of a solution made ready at them.  The
    /// grids of the gain floor and of stability are made denser first where |H| has grown enough to
    /// need it: each by the square root of the largest |H| on it.
    pub(super) fn checks(&mut self, y: &[f64]) -> [Vec<(f64, Complex64)>; 3] {
        loop {
            if self.grids.is_none() {
                self.grids = Some(self.check_grids());
            }
            let grids = self.grids.as_ref().unwrap();
            // H on the FFT bins pi i / K comes from one FFT for all three grids, since each
            // one's bins are among those of the densest: if that is cheaper than evaluating
            // each point.
            let k = self.bins(self.density().0 / self.scale[GAIN].max(self.scale[STABLE]));
            let points: usize = grids.iter().map(Vec::len).sum();
            let table = (points * self.taps > 8 * k).then(|| fft(&y[..self.taps], 2 * k));
            let at = |p: &Point| {
                let sum = table.as_ref().and_then(|t| Some(t[bin(k, p.w)?]));
                (p.w, self.at(y, p, sum))
            };
            let checks = grids
                .each_ref()
                .map(|g| g.iter().map(at).collect::<Vec<_>>());
            let needed = [GAIN, STABLE].map(|kind| {
                let peak = checks[kind].iter().fold(1.0, |m, c| c.1.norm().max(m));
                peak.sqrt().min(32.0)
            });
            if (0..2).all(|kind| needed[kind] <= 1.5 * self.scale[kind]) {
                return checks;
            }
            (self.scale, self.grids) = ([0, 1].map(|b| needed[b].max(self.scale[b])), None);
        }
    }

    /// The half-planes Re(d H) >= rhs that hold the response to the stable region at a point, where
    /// it is now `h`.  They are chosen by an anchor, given as its response at the point and the
    /// frequency where it goes over; without one, `h` stands for its response, and it does not go
    /// over.
    ///
    /// Past where the anchor goes over, the response is held within the disc |H| <= (1 - k) c: by
    /// the half-plane that touches the disc in the direction of `h`.  Up to there it is held to
    /// the upper parts: above the real axis, and outside the set S of the disc of radius k c
    /// about +c and all that lies behind it as seen from the origin.  The ray at the angle theta
    /// touches that disc, and S is convex, so a half-plane that touches S lies outside it.  The
    /// one taken touches S where its edge has the anchor's gain: on the disc, at the angle psi
    /// about +c, or on the ray, for which psi is theta + 90 deg.  The anchor itself is in it,
    /// being in the upper parts.  The half-planes are scaled to read as stability margins for a
    /// response near `h`.
    ///
    /// Nothing holds the response out of the mirror image of S, past the cone's far edge.  A
    /// design of least energy leads by no more than it must, and does not come near it; if one
    /// did, the exchange's check, which is of the margin itself, would fail it.
    ///
    /// A new cut (`was` is None) is made of the half-plane that `h` breaks by more.  A cut made
    /// again has `h` the anchor's own response, and is made of the one that held it.
    pub(super) fn stable(
        &self,
        anchor: Option<(Complex64, f64)>,
        point: &Point,
        h: Complex64,
        was: Option<Part>,
    ) -> Vec<(Part, Complex64, f64)> {
        let (k, theta, c) = (self.spec.k(), self.spec.theta, self.c(point.w));
        if anchor.is_some_and(|(_, over)| self.past(point.w, over)) {
            let d = -Complex64::from_polar(1.0 / c, -h.arg());
            return vec![(Part::Disc, d, k - 1.0)];
        }
        let g = anchor.map_or(h, |a| a.0).norm();
        let psi = ((((g / c).powi(2) - 1.0 - k * k) / (2.0 * k)).clamp(-1.0, -k)).acos();
        let s = c.max(h.norm() / theta.cos());
        let d = Complex64::from_polar(1.0 / s, -psi);
        let tangent = (Part::Tangent, d, (k + psi.cos()) * c / s);
        let axis = (Part::Axis, Complex64::new(0.0, -1.0 / s), 0.0);
        match was {
            Some(Part::Tangent) => vec![tangent],
            Some(_) => vec![tangent, axis],
            None if tangent.2 - (d * h).re >= -h.im / s => vec![tangent],
            None => vec![axis],
        }
    }

    /// Whether the warped frequency w is at or past `over`, where an anchor goes over, to within
    /// rounding: a response that the disc holds from wc on goes over at wc, which is a grid's
    /// first point, and the way to the warped axis and back can leave that a bit short of it.
    fn past(&self, w: f64, over: f64) -> bool {
        self.omega(w) >= over * (1.0 - 1e-12)
    }

    /// The cut that a half-plane Re(d H) >= rhs makes at a point.
    pub(super) fn cut(&self, point: &Point, (part, d, rhs): (Part, Complex64, f64)) -> Cut {
        let mut row: Vec<f64> = self.row(point).iter().map(|z| (d * z).re).collect();
        // A tapered wave's coefficient is that of the taps it is made of.
        if !self.basis.is_empty() {
            let rest = row.split_off(TAPERED.0);
            row.extend(self.basis.iter().map(|wave| dot(wave, &rest)));
        }
        // A plain design's coefficient on tap k is e^{-jw (k + delay)}.
        let wave = [d.norm(), point.w, self.spec.delay * point.w - d.arg()];
        Cut {
            row,
            rhs,
            part,
            w: point.w,
            wave: (!self.limit && self.basis.is_empty()).then_some(wave),
        }
    }

    /// Where a response goes over from the upper parts of the stable region to the disc, given
    /// what it is on the stability check grid: midway between where it comes within the disc and
    /// where it then leaves the upper parts, each to within `slack`.  If it leaves the upper
    /// parts before it is within the disc, as one that is not yet a design does, it goes over
    /// where it next comes within the disc.  Where the disc holds the response 1 at wc, that is
    /// taken to be at wc: a design gains next to nothing by the upper parts there.  Where it
    /// all but does, it is no sooner than where the disc's radius is 1.
    pub(super) fn over(&self, stable: &[(f64, Complex64)], slack: f64) -> f64 {
        let k = self.spec.k();
        let u = |i: usize| stable[i].1 / self.c(stable[i].0);
        let within = |i: &usize| 1.0 - u(*i).norm() >= k - slack;
        let upper = |i: &usize| {
            let u = u(*i);
            u.im >= -slack && margin(Complex64::new(u.re, u.im.max(0.0))) >= k - slack
        };
        let at = |i: usize| stable.get(i).map_or(PI, |c| self.omega(c.0));
        let n = stable.len();
        if self.spec.corner().is_none() {
            return self.spec.wc;
        }
        // The number of points from wc up that are in the upper parts.
        let b = (0..n).find(|i| !upper(i)).unwrap_or(n);
        let over = if b > 0 && within(&(b - 1)) {
            let d = (0..b).rev().find(|i| !within(i)).map_or(0, |i| i + 1);
            (at(d) + at(b - 1)) / 2.0
        } else {
            at((b..n).find(within).unwrap_or(n))
        };
        // At wc the gain is 1 or more, which a disc of a radius below 1 does not hold, whatever
        // `slack` lets pass for within it.  So where the disc there is nearly that large, no
        // response goes over before it is: a disc's cut any sooner would be at odds with the
        // gain floor, and the cuts would have no solution.
        let held = (1.0 - k) * self.spec.c(self.spec.wc);
        if held >= OVER {
            over.max(self.spec.wc / held.sqrt())
        } else {
            over
        }
    }

    /// The cuts of `work` made again for a new anchor.  The gain floor's and the ceiling's stay
    /// as they are, and so do the disc's from where the anchor goes over: each is a half-plane
    /// that its convex constraint implies, whatever the anchor.  The rest are made as the anchor
    /// has them.  Those of the working set come first, and start the new one.
    pub(super) fn remake(&self, work: Working, y: &[f64], over: f64) -> Working {
        let (held, orthonormal) = (work.set.len(), work.q.is_some());
        let rest = (0..work.cuts.len()).filter(|p| !work.inside[*p]);
        let order: Vec<usize> = work.set.iter().copied().chain(rest).collect();
        let mut old: Vec<Option<Cut>> = work.cuts.into_iter().map(Some).collect();
        let (mut cuts, mut first): (Vec<Cut>, usize) = (vec![], 0);
        for (i, p) in order.into_iter().enumerate() {
            let cut = old[p].take().unwrap();
            let stays = match cut.part {
                Part::Gain | Part::Ceiling => true,
                Part::Disc => self.past(cut.w, over),
                _ => false,
            };
            if stays {
                cuts.push(cut);
            } else {
                let point = self.point(cut.w);
                let h = self.at(y, &point, None);
                for half in self.stable(Some((h, over)), &point, h, Some(cut.part)) {
                    if !cuts.iter().any(|c| c.w == cut.w && c.part == half.0) {
                        cuts.push(self.cut(&point, half));
                    }
                }
            }
            if i + 1 == held {
                first = cuts.len();
            }
        }
        let rest = cuts.split_off(if first == 0 { cuts.len() } else { first });
        let mut work = Working::new(cuts, work.most, work.limit, orthonormal);
        rest.into_iter().for_each(|c| work.push(c));
        work
    }

    /// The solution from its variables: the scaling in `turn` undone.
    pub(super) fn solution(&self, x: &[f64]) -> Solution {
        let y: Vec<f64> = (self.ready(x).iter().map(|v| v / self.r.sqrt())).collect();
        let (h, amplitudes) = y.split_at(self.taps);
        Solution {
            h: h.to_vec(),
            delay: self.spec.delay,
            warp: self.r,
            tails: (self.tails.iter().cloned().zip(amplitudes.iter().copied())).collect(),
        }
    }
}

/// A plain design of many taps that is made while dragging has those from the first of these on
/// made of tapered waves: the knots where the waves peak are each further on than the last by
/// the second (see `tapered`).
const TAPERED: (usize, f64) = (48, 0.2);
/// That is done for this many taps or more, if they span this many cycles of the wave at wc.
/// With fewer of either, the waves cost more energy and save less time.
const MANY: (usize, f64) = (192, 2.0);
/// A knot has waves at wc if the phase of one turns by this much between the knots either side.
const TURN: f64 = 0.7;

/// An orthonormal basis of tapered waves for the taps from TAPERED.0 on (MATH.md 4.6).  Far out,
/// a design's taps are a slowly changing level and a wave at wc whose amplitude and phase
/// change slowly too.  So there are knots, each further on than the last by the same ratio, and
/// at each knot a taper that is 1 there and falls evenly to 0 at the knots either side: by
/// itself, and where it is wide enough to tell them apart, times cos and sin of wc (n + delay).
fn tapered(spec: &Spec, taps: usize) -> Vec<Vec<f64>> {
    let (head, ratio) = TAPERED;
    let (mut knots, end) = (vec![head as f64], (taps - 1) as f64);
    loop {
        let next = (knots[knots.len() - 1] * (1.0 + ratio)).round();
        if next >= end {
            break;
        }
        knots.push(next);
    }
    knots.push(end);
    // Rising from the knot before to the knot, or falling from it to the knot after: 1 at the
    // knot, and with no knot on that side, 1 throughout.
    let ramp = |other: Option<&f64>, knot: f64, n: f64| other.map_or(1.0, |o| (n - o) / (knot - o));
    let taper = |i: usize, n: f64| {
        let rise = ramp(knots.get(i.wrapping_sub(1)), knots[i], n);
        rise.min(ramp(knots.get(i + 1), knots[i], n))
            .clamp(0.0, 1.0)
    };
    let mut basis: Vec<Vec<f64>> = vec![];
    for i in 0..knots.len() {
        let width = knots[(i + 1).min(knots.len() - 1)] - knots[i.saturating_sub(1)];
        for wave in 0..if spec.wc * width >= TURN { 3 } else { 1 } {
            let mut v: Vec<f64> = (head..taps)
                .map(|n| {
                    let phase = spec.wc * (n as f64 + spec.delay);
                    taper(i, n as f64) * [1.0, phase.cos(), phase.sin()][wave]
                })
                .collect();
            // What is left of it at right angles to those before (Gram-Schmidt, twice over, since
            // the first pass leaves a little of each behind), if that is more than rounding.
            let size = dot(&v, &v);
            for u in basis.iter().chain(&basis) {
                let along = dot(u, &v);
                (v.iter_mut().zip(u)).for_each(|(v, u)| *v -= along * u);
            }
            let left = dot(&v, &v);
            if left > 1e-10 * size {
                basis.push(v.iter().map(|v| v / left.sqrt()).collect());
            }
        }
    }
    basis
}

/// How far beyond wc the door is where the disc holds the response 1 there (see `Model::new`),
/// and the least that counts, as parts of wc.
const RIDE: (f64, f64, f64) = (12.0, 3.8, 1e-3);
/// A response goes over to the disc no sooner than where the disc's radius is 1, if at wc it is
/// this or more (see `Model::over`).
const OVER: f64 = 0.9;

/// The parabola through a grid's local maximum and its neighbours can put the peak between them
/// too low, by a part of how far the violation falls to the lower neighbour.  A peak that it puts
/// within this part of that fall of the limit is looked at all the same: where the parabola is
/// all that is tried, and where the peak is searched for.
const DOUBT: [f64; 2] = [0.25, 1.0];

/// Refines a local maximum of the violation `f` at grid point x1, between its neighbours x0 and x2
/// (`interior` if it has both), to a frequency where `f` exceeds `limit`, if there is one: by
/// Brent's search between the neighbours for `fine` designs and at a band's end, where a peak
/// can hide right next to a point that a cut holds, and otherwise by the peak of the parabola
/// through the three points.
pub(super) fn refine(
    [x0, x1, x2]: [f64; 3],
    [y0, y1, y2]: [f64; 3],
    interior: bool,
    limit: f64,
    fine: bool,
    f: impl Fn(f64) -> f64,
) -> Option<f64> {
    let (mut top, mut w) = (y1, x1);
    if let Some(xv) = vertex([x0, x1, x2], [y0, y1, y2]).filter(|_| interior) {
        let xv = xv.clamp(x0, x2);
        // The parabola's value there, in Newton's form.
        let (s0, s2) = ((y1 - y0) / (x1 - x0), (y1 - y2) / (x1 - x2));
        let yv = y0 + (xv - x0) * (s0 + (s2 - s0) / (x2 - x0) * (xv - x1));
        if yv > top {
            (top, w) = (yv, xv);
        }
    }
    let search = fine || !interior;
    if top.is_nan() || top + DOUBT[search as usize] * (y1 - y0.min(y2)) <= limit {
        return None;
    }
    if !search {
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

/// Where the parabola through three points turns, if they are not in line.
fn vertex([x0, x1, x2]: [f64; 3], [y0, y1, y2]: [f64; 3]) -> Option<f64> {
    let (d0, d2) = (x1 - x0, x1 - x2);
    let den = d0 * (y1 - y2) - d2 * (y1 - y0);
    (den != 0.0).then(|| x1 - 0.5 * (d0 * d0 * (y1 - y2) - d2 * d2 * (y1 - y0)) / den)
}

/// The x in [lo, hi] where `f` is least, of those tried, if the least is not far from 0.  `f`
/// is tried at 0 and at `step`, and then beyond whichever end has the least so far, twice as far
/// again each time, until the least has a greater on either side of it.  It is then tried where
/// the parabola through those three turns: once, if the three are within four steps of each
/// other, and otherwise until the parabola turns within `tol` of the least.  A trial that fails
/// is infinite, and the next is then halfway to it.  There are `most` trials at most.
pub(super) fn least(
    (step, tol, most): (f64, f64, usize),
    (lo, hi): (f64, f64),
    mut f: impl FnMut(f64) -> f64,
) -> f64 {
    let mut tried: Vec<(f64, f64)> = [0.0, step.min(hi)].map(|x| (x, f(x))).to_vec();
    loop {
        tried.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = tried.len();
        let i = (0..n).min_by(|&i, &j| tried[i].1.total_cmp(&tried[j].1));
        let (i, (x, y)) = (i.unwrap(), tried[i.unwrap()]);
        let (next, last) = if i == 0 {
            ((3.0 * x - 2.0 * tried[1].0).max(lo), false)
        } else if i + 1 == n {
            ((3.0 * x - 2.0 * tried[i - 1].0).min(hi), false)
        } else {
            let (below, above) = (tried[i - 1], tried[i + 1]);
            let turn = match (below.1.is_finite(), above.1.is_finite()) {
                (false, _) => (below.0 + x) / 2.0,
                (_, false) => (above.0 + x) / 2.0,
                _ => vertex([below.0, x, above.0], [below.1, y, above.1]).unwrap_or(x),
            };
            (
                turn,
                above.0 - below.0 < 4.0 * step || (turn - x).abs() < tol,
            )
        };
        if !y.is_finite() || n == most || tried.iter().any(|t| t.0 == next) {
            return x;
        }
        tried.push((next, f(next)));
        if last {
            return if tried[n].1 < y { next } else { x };
        }
    }
}

/// sum_n c[n] z^n.
pub(super) fn horner(c: &[f64], z: Complex64) -> Complex64 {
    (c.iter().rev()).fold(Complex64::ZERO, |sum, &c| sum * z + c)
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
