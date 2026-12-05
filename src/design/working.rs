//! The least energy within a set of cuts, by Goldfarb and Idnani's dual active-set method
//! (MATH.md 2.4).

use super::*;

/// One linear constraint on a design's variables, row . x >= rhs: a half-plane for the delayed
/// response at the frequency w of the design's axis.
pub(super) struct Cut {
    pub(super) row: Vec<f64>,
    pub(super) rhs: f64,
    pub(super) part: Part,
    pub(super) w: f64,
    // Where the row is a sampled wave, row[k] = amplitude cos(k frequency + phase), those three:
    // the inner product of two such rows has a closed form.
    pub(super) wave: Option<[f64; 3]>,
}

impl Cut {
    /// The inner product of two cuts' rows.
    pub(super) fn product(&self, other: &Cut) -> f64 {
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
pub(super) const SLACK: f64 = 1e-10;
/// A cut's normal counts as a combination of the working set's when less than this part of its
/// squared length is left at right angles to them: what rounding leaves of a difference of
/// squares.  Where the normals are kept orthonormal that is found directly, and far less will do.
pub(super) const DEPENDENT: [f64; 2] = [1e-11, 1e-20];

/// A solve that is still bringing cuts in after this many passes over them has failed.
pub(super) const PASSES: usize = 1000;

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
pub(super) struct Working {
    pub(super) cuts: Vec<Cut>,
    pub(super) inside: Vec<bool>, // whether each cut is in the working set
    pub(super) set: Vec<usize>,   // the cuts in the working set
    r: Vec<Vec<f64>>, // upper triangular, by rows: r[i] is row i from its diagonal entry on
    pub(super) u: Vec<f64>, // the set's multipliers
    pub(super) x: Vec<f64>,
    pub(super) most: f64, // no x that keeps every cut has more energy than this, the caller knows
    pub(super) limit: f64, // how far a cut may be broken, in its row's own units
    // For designs of few variables, the set's normals made orthonormal, Q, with A = R' Q.  Then
    // what is left of a new normal comes from the normal itself, and x from Q, at the cost of a
    // pass over the variables for each of the set's cuts.  That tells apart normals that are
    // 30,000 times more nearly parallel than their inner products can, which a limit whose
    // singularities lie far apart needs.  Without it, all that is known of the normals is their
    // inner products.
    pub(super) q: Option<Vec<Vec<f64>>>,
}

impl Working {
    /// Starts with every cut in the working set that its multiplier allows.
    pub(super) fn new(cuts: Vec<Cut>, most: f64, limit: f64, orthonormal: bool) -> Self {
        let mut w = Working {
            most,
            limit,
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

    pub(super) fn push(&mut self, cut: Cut) {
        self.cuts.push(cut);
        self.inside.push(false);
    }

    /// Puts the cuts from `first` on in the working set, as far as their multipliers allow.
    pub(super) fn restart(&mut self, first: usize) {
        for p in first..self.cuts.len() {
            let (along, left, rest) = self.split(p, &self.products(p));
            // (By the first test either way: what it leaves out, `solve` can still bring in.)
            if left > DEPENDENT[0] * self.size(p) {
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
            let free = left > DEPENDENT[self.q.is_some() as usize] * size;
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
    pub(super) fn bound(&self) -> f64 {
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
    /// the limit are brought in, the worst first, until it breaks none.  Only the gain floor's
    /// cuts get more than a quarter of the limit: the others depend on where the response is, and
    /// one left broken would have to be made again.  Each cut brought in raises the energy, so
    /// passes that fail to are rounding at work, on a set of normals that is all but dependent:
    /// after a few of them the solve has failed.
    pub(super) fn solve(
        &mut self,
        slack: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<(), Failure> {
        let (mut energy, mut stalled) = (0.0, 0);
        for _ in 0..PASSES {
            if stalled == 20 {
                break;
            }
            self.settle();
            if self.bound() > self.most {
                return Err(Failure::Infeasible);
            }
            // How far x breaks a cut, if by more than it may.
            let short = |p: usize| {
                let cut = &self.cuts[p];
                let may = match cut.part {
                    Part::Gain => slack,
                    _ => slack.min(0.25),
                };
                let short = cut.rhs - dot(&cut.row, &self.x);
                (short > (may * self.limit).max(SLACK)).then_some((short, p))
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

pub(super) fn dot(a: &[f64], b: &[f64]) -> f64 {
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
