use super::*;

pub(super) const NONE: f64 = f64::INFINITY;

/// f_c, theta in degrees, the frequency (over f_c) where the disc's radius is 1, hmax, delay.
pub(super) fn spec(fc: f64, theta: f64, m: f64, hmax: f64, delay: f64) -> Spec {
    let theta = theta.to_radians();
    Spec {
        wc: fc * PI,
        theta,
        j: 1.0 / ((1.0 - theta.sin()) * (m * fc).powi(2)),
        hmax,
        delay,
    }
}

/// How far a design breaks each constraint at worst: the gain shortfall, the margin's
/// shortfall, and |H| / hmax - 1.  The frequencies are spaced evenly, by ratio from wc / 1000
/// up, and closely around wc: far more finely than any check grid, because a violation between
/// two check points can be narrow.
pub(super) fn violations(s: &Solution, sp: Spec) -> [f64; 3] {
    let n = 100_000;
    let even = (0..=n).map(|i| PI * i as f64 / n as f64);
    let ratio = (0..40000).map(|i| sp.wc * 1e-3 * 1.0004f64.powi(i));
    let near = (-20000..=20000).map(|i| sp.wc * (1.0 + 5e-6 * i as f64));
    let mut worst = [f64::MIN; 3];
    for w in even.chain(ratio).chain(near).filter(|w| *w <= PI) {
        let h = s.response(w);
        assert!(!h.re.is_nan() && !h.im.is_nan(), "no response at {w}");
        if w <= sp.wc {
            worst[0] = worst[0].max(1.0 - h.re);
        }
        // (A limit's response is infinite at a logarithm: MATH.md 6.7.)
        if w >= sp.wc && h.is_finite() {
            worst[1] = worst[1].max(sp.k() - margin(h / sp.c(w)).max(0.0));
        }
        if h.is_finite() {
            worst[2] = worst[2].max(h.norm() / sp.hmax - 1.0);
        }
    }
    worst
}

/// A small generator of numbers in [0, 1), the same ones every time.
pub(super) fn random() -> impl FnMut() -> f64 {
    let mut state = 0x2545F4914F6CDD1Du64;
    move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// The margin is the least |1 + G H| over the plants, here by trying plants; and it is k all
/// along the fillet, which runs from the cone's edge to the disc's.
#[test]
fn margin_is_the_least_over_plants() {
    let mut rand = random();
    for _ in 0..300 {
        let u = Complex64::from_polar(3.0 * rand(), 2.0 * PI * rand());
        // Plants over the closed half-disc, finely: Im G <= 0, |G| <= 1.
        let plants = (0..=400).flat_map(|i| {
            (0..=400).map(move |j| Complex64::from_polar(i as f64 / 400.0, -PI * j as f64 / 400.0))
        });
        let least = plants
            .map(|p| (1.0 + u * p).norm())
            .fold(f64::MAX, f64::min);
        let m = margin(u).max(0.0);
        assert!((m - least).abs() < 1e-2, "{u}: {m} vs {least}");
    }
    for theta in [5f64, 30.0, 80.0].map(f64::to_radians) {
        for i in 0..=10 {
            let u = fillet(theta, i as f64 / 10.0);
            assert!((margin(u) - theta.sin()).abs() < 1e-12, "{theta} {i}");
        }
        let cone = Complex64::from_polar(theta.cos(), theta);
        assert!((fillet(theta, 0.0) - cone).norm() < 1e-12, "{theta}");
        assert!(
            (fillet(theta, 1.0) - (1.0 - theta.sin())).norm() < 1e-12,
            "{theta}"
        );
    }
}

/// The half-planes that hold a response to the upper parts lie inside the stable region, up
/// to a phase of 90 degrees at least, and an anchor in the upper parts is in its own.
#[test]
fn stable_cuts_lie_inside_the_region() {
    let mut rand = random();
    for theta in [5.0, 30.0, 60.0, 85.0] {
        let sp = spec(0.1, theta, 3.0, NONE, 0.5);
        let model = Model::new(sp, 8, false, true, None);
        let point = model.point(0.3 * PI);
        let c = model.c(point.w);
        for _ in 0..200 {
            // An anchor in the upper parts.
            let a = c * Complex64::from_polar(3.0 * rand(), PI * rand());
            if margin(a / c) < sp.k() {
                continue;
            }
            let halves = model.stable(Some((a, PI)), &point, a, Some(Part::Axis));
            assert_eq!(halves.len(), 2);
            let short = |z: Complex64| {
                (halves.iter().map(|(_, d, rhs)| rhs - (d * z).re)).fold(f64::MIN, f64::max)
            };
            assert!(
                short(a) < 1e-12,
                "{theta}: anchor {a} left out by {}",
                short(a)
            );
            for _ in 0..200 {
                let z = c * Complex64::new(4.0 * rand(), 8.0 * rand() - 4.0);
                assert!(
                    short(z) > 0.0 || margin(z / c) >= sp.k() - 1e-12,
                    "{theta}: anchor {a}, {z} has the margin {}",
                    margin(z / c)
                );
            }
        }
    }
}

/// Final designs keep their constraints to about the limit, and designs made while dragging,
/// on sparser grids, to about ten times that.
#[test]
fn designs_meet_constraints() {
    for (taps, sp) in [
        (32, spec(0.01, 60.0, 3.0, NONE, 0.0)),
        (64, spec(0.01, 30.0, 5.0, 8.0, 1.0)), // an active ceiling (the peak is 10.4)
        (256, spec(0.01, 45.0, 4.0, NONE, 0.5)),
        (1024, spec(0.01, 30.0, 5.0, NONE, 0.0)),
        (64, spec(0.02, 30.0, 3.0, NONE, 2.0)),
        (12, spec(0.03, 6.0, 1.6, NONE, 0.0)), // a fillet far narrower than the taps resolve
        (16, spec(0.1, 30.0, 0.8, NONE, 0.0)), // within the disc from fc on
        // Narrow violations between check points: off the cone's edge, and just under fc.
        (48, spec(0.006, 8.3, 1.4, NONE, 0.47)),
        (16, spec(0.3, 5.0, 1.0, NONE, 0.0)),
        (64, spec(0.1, 30.0, 3.0, NONE, 0.27)), // made from the design for a shorter delay
    ] {
        for (fine, slack) in [(true, 1.0), (false, 10.0)] {
            let s = design(sp, taps, false, fine, || false).unwrap();
            let [g, m, c] = violations(&s, sp);
            assert!(
                g < 1.5e-5 * slack && m < 1.5e-5 * slack && c < 1.5e-5 * slack,
                "{taps} taps, fine {fine}: gain {g}, margin {m}, ceiling {c}"
            );
        }
    }
}

/// Energies against those of an independent program, which solves each design as a dense
/// grid of constraints for every frequency of going over to the disc.  The designs here have
/// the less energy, by what their limit of violation is worth: five times as much at 70
/// degrees, where the gains are high, as at 30.
#[test]
fn designs_match_references() {
    for (taps, sp, energy, slack) in [
        (16, spec(0.1, 30.0, 3.0, NONE, 0.0), 6.879208, 1.0),
        (32, spec(0.02, 20.0, 5.0, NONE, 0.0), 3.386397, 1.0),
        (32, spec(0.05, 30.0, 4.0, NONE, 0.0), 8.311028, 1.0),
        (32, spec(0.05, 30.0, 4.0, 3.636171141, 0.0), 8.738126, 1.0), // an active ceiling
        (16, spec(0.1, 30.0, 1.2, NONE, 0.0), 2.138313, 1.0),         // the corner is on the fillet
        (16, spec(0.1, 30.0, 0.8, NONE, 0.0), 0.243930, 1.0),         // within the disc from fc on
        (64, spec(0.01, 30.0, 5.0, NONE, 1.0), 18.911788, 1.0),
        (24, spec(0.05, 70.0, 2.0, NONE, 0.0), 474.460139, 5.0),
        (24, spec(0.02, 70.0, 4.0, NONE, 0.0), 3779.268419, 5.0),
        (32, spec(0.005, 70.0, 4.0, NONE, 1.0), 24718.282930, 5.0),
    ] {
        for (fine, tolerance) in [(true, 1e-4), (false, 1e-3)] {
            let e = design(sp, taps, false, fine, || false).unwrap().energy();
            assert!(
                (e / energy - 1.0).abs() < slack * tolerance,
                "{taps} {sp:?}, fine {fine}: {e}"
            );
        }
    }
}

#[test]
fn reports_failures() {
    let fir = |sp, taps| design(sp, taps, false, true, || false).map(|s| s.energy());
    // A ceiling below the corner's gain, sec(theta), can't be met at wc: found before any
    // solve.
    let low = spec(0.1, 30.0, 5.0, 1.1, 0.0);
    assert_eq!(fir(low, 512), Err(Failure::Infeasible));
    // The lead that the delay calls for where these come within the disc takes more gain
    // than the disc allows at Nyquist: the independent program finds no design either.
    for (taps, sp) in [
        (16, spec(0.1, 30.0, 3.0, NONE, 1.0)),
        (32, spec(0.05, 45.0, 4.0, NONE, 0.5)),
        (24, spec(0.2, 60.0, 2.0, NONE, 0.0)),
    ] {
        assert!(fir(sp, taps).is_err(), "{sp:?}");
    }
    // With no stability to keep (a huge J) and nothing to lead, H = 1 will do.
    let e = fir(spec(1.0, 30.0, 1e-3, NONE, 0.0), 64).unwrap();
    assert!((e - 1.0).abs() < 1e-6, "{e}");
    let stopped = design(spec(0.01, 30.0, 5.0, NONE, 1.0), 64, false, true, || true);
    assert_eq!(stopped.err(), Some(Failure::Cancelled));
}

/// No filter of any length keeps the gain floor and stability with a J below `least_inertia`.
/// That is a sum which is never more than the bound it is of, I1 / ((1 - k) I2): here against
/// the two integrals as an independent program has them, to nine digits.  A specification
/// below it is refused at once, and no design that these tests make is.
#[test]
fn least_inertia_is_a_lower_bound() {
    for (sp, bound) in [
        (spec(0.01, 30.0, 5.0, NONE, 0.0), 6.8121922),
        (spec(0.05, 60.0, 3.0, NONE, 1.0), 449.86771),
        (spec(0.02, 45.0, 4.0, NONE, 0.5), 108.39907),
        (spec(0.001, 10.0, 20.0, NONE, 2.0), 34.070779),
        (spec(0.2, 80.0, 2.0, NONE, 0.0), 933.53595),
        (spec(0.01, 30.0, 5.0, NONE, 100.0), 3037.8592),
        (spec(0.3, 5.0, 1.5, NONE, 0.0), 0.10762479),
    ] {
        let j = sp.least_inertia();
        assert!(0.85 * bound < j && j < bound, "{sp:?}: {j} against {bound}");
        let refused = design(sp, 16, false, false, || true).err() == Some(Failure::Infeasible);
        assert_eq!(refused, sp.j < j, "{sp:?}");
    }
}

/// A design of many taps that is made while dragging has its far taps made of tapered waves
/// (MATH.md 4.6).  It keeps its constraints as any dragged design does, and the final design,
/// which has every tap to itself, has little less energy.
#[test]
fn tapered_waves_cost_little() {
    for (taps, sp) in [
        (210, spec(0.05, 30.0, 5.0, NONE, 0.0)), // a knot that rounds to the last tap
        (256, spec(0.02, 45.0, 4.0, NONE, 0.5)),
        (512, spec(0.01, 30.0, 10.0, NONE, 1.0)),
        (1024, spec(0.01, 30.0, 5.0, 8.0, 1.0)), // under a ceiling
    ] {
        let [dragged, last] =
            [false, true].map(|fine| design(sp, taps, false, fine, || false).unwrap());
        let [g, m, c] = violations(&dragged, sp);
        assert!(
            g < 1.5e-4 && m < 1.5e-4 && c < 1.5e-4,
            "{taps} taps: gain {g}, margin {m}, ceiling {c}"
        );
        let (dragged, last) = (dragged.energy(), last.energy());
        assert!(
            dragged < 1.005 * last,
            "{taps} taps: {dragged} against {last}"
        );
    }
}

/// Designs that a first design of 16 taps made from nothing does not lead to, and that are made
/// all the same: by a first design of another size, or from the design of another
/// specification (MATH.md 4.5).
#[test]
fn designs_are_made_another_way() {
    let energy = |sp, taps| design(sp, taps, false, true, || false).map(|s| s.energy());
    let near = |e: Result<f64, Failure>, to: f64| e.is_ok_and(|e| (e / to - 1.0).abs() < 1e-4);
    let at = |fc: f64, theta: f64, j: f64, hmax: f64, delay: f64| Spec {
        wc: fc * PI,
        theta: theta.to_radians(),
        j,
        hmax,
        delay,
    };
    // Under this ceiling 16 and 64 taps have no design.
    let low = at(0.01, 30.0, 1030.0, 5.39, 1.0);
    assert!(energy(low, 64).is_err());
    assert!(near(energy(low, 256), 10.41352), "{:?}", energy(low, 256));
    // A ceiling above the gain of the design without one, 14.2, changes nothing; and the rounds
    // from nothing pass through more energy than a lower one allows.
    let free = at(0.00939549, 51.42, 42223.8, NONE, 0.0);
    for (hmax, e) in [(NONE, 35.29499), (14.5, 35.29499), (12.0, 59.83091)] {
        let e10 = energy(Spec { hmax, ..free }, 10);
        assert!(near(e10, e), "a ceiling of {hmax}: {e10:?}");
    }
    // Five taps have a design, since four have: but none from nothing.
    let few = at(0.108595, 3.57016, 34.511, NONE, 1.74903);
    let (e4, e5) = (energy(few, 4).unwrap(), energy(few, 5).unwrap());
    assert!(near(Ok(e4), 126.3247) && e5 < e4, "{e4} {e5}");
    // Next to the longest delay that has a design: from the design for a shorter one.
    let late = energy(spec(0.1, 30.0, 3.0, NONE, 0.29), 128);
    assert!(near(late, 25.86814), "{late:?}");
    // The corner is on the fillet, and the design that comes of nothing is of the kind with
    // the response at the corner: 47.9 here, and 13.2 there, which is more than 52 taps have.
    let kinds = energy(spec(0.0175296, 37.6691, 1.021, NONE, 1.68127), 8);
    assert!(near(kinds, 13.56172), "{kinds:?}");
    let more = at(0.00232307, 56.8948, 1.08389e6, NONE, 0.0);
    let (e52, e54) = (energy(more, 52).unwrap(), energy(more, 54).unwrap());
    assert!(near(Ok(e54), 7.585599) && e54 < e52, "{e52} {e54}");
    // The design without a ceiling is itself made from another specification's.  Under a
    // ceiling above its gain, 17.4, it is the design.
    let high = spec(0.05491, 50.91, 4.205, NONE, 0.0);
    for hmax in [NONE, 18.0] {
        let e64 = energy(Spec { hmax, ..high }, 64);
        assert!(near(e64, 102.1907), "a ceiling of {hmax}: {e64:?}");
    }
}

/// A limit design, with the taps the GUI gives one.
pub(super) fn limit(sp: Spec, fine: bool) -> Solution {
    design(sp, limit_taps(&sp, fine), true, fine, || false).unwrap()
}

/// With the disc far above the response there is only the gain floor, and the limit has the
/// closed form E = 2a / (1 + a), a = wc / pi, at any frequency.
#[test]
fn gain_only_limit_is_exact() {
    for (fc, m) in [
        (0.01, 1e-3),
        (1e-8, 1e-3),
        (0.3, 1e-3),
        (0.01, 1e-5),
        (0.01, 1e-7),
    ] {
        for fine in [false, true] {
            let e = limit(spec(fc, 30.0, m, NONE, 0.0), fine).energy();
            let exact = 2.0 * fc / (1.0 + fc);
            assert!((e / exact - 1.0).abs() < 1e-4, "{fc} {m}, fine {fine}: {e}");
        }
    }
}

/// The limit's energy against what 128 coefficients give, and its constraints.  With the GUI's
/// coefficients a final limit is within 0.25% of that, and one made while dragging within 1%.
#[test]
fn limit_matches_references() {
    for (sp, energy) in [
        (spec(0.01, 30.0, 5.0, NONE, 0.0), 4.5734860),
        (spec(0.01, 30.0, 5.0, NONE, 1.0), 10.872172),
        (spec(0.1, 30.0, 3.0, NONE, 0.0), 5.7647029),
        (spec(0.01, 60.0, 5.0, NONE, 0.0), 385.77608),
        (spec(0.02, 45.0, 3.0, NONE, 2.0), 703.27997),
        // The corner is on the fillet, and then within the disc.
        (spec(0.1, 30.0, 1.2, NONE, 0.0), 1.6186301),
        (spec(0.1, 30.0, 0.8, NONE, 0.0), 0.18603418),
        // A low band: the energy scales with frequency.
        (spec(1e-6, 30.0, 5.0, NONE, 0.0), 6.6488998e-4),
        // A reach of 30, which takes more coefficients than the GUI gives one at first.
        (spec(1e-4, 30.0, 30.0, NONE, 0.0), 2.3266576),
        // An active ceiling.
        (spec(0.05, 30.0, 4.0, 3.636171141, 0.0), 7.0710346),
    ] {
        for (fine, slack, within) in [(true, 1.0, 2.5e-3), (false, 10.0, 1e-2)] {
            let s = limit(sp, fine);
            let e = s.energy();
            assert!(
                (e / energy - 1.0).abs() < within,
                "{sp:?}, fine {fine}: {e}"
            );
            let [g, m, c] = violations(&s, sp);
            assert!(
                g < 1.5e-5 * slack && m < 1.5e-5 * slack && c < 1.5e-5 * slack,
                "{sp:?}, fine {fine}: gain {g}, margin {m}, ceiling {c}"
            );
        }
    }
}

/// The limit runs along the edge of the stable region as far as plain designs of many taps do,
/// and leaves it at a corner where they do: at its door (MATH.md 6.2).
#[test]
fn limit_leaves_the_edge_at_its_door() {
    // The gain over the disc's radius.
    let over = |s: &Solution, sp: Spec, f: f64| {
        let w = f * sp.wc;
        s.response(w).norm() / ((1.0 - sp.k()) * sp.c(w))
    };
    let on = |s: &Solution, sp: Spec, fs: [f64; 2], within: f64| {
        (0..=50).all(|i| {
            let f = fs[0] + (fs[1] - fs[0]) * i as f64 / 50.0;
            (over(s, sp, f) - 1.0).abs() < within
        })
    };
    // With the corner on the cone's edge: 1024 taps are on the disc's circle from 13.5 to 14.6
    // times fc, and well within it at 15.5.
    let sp = spec(0.01, 30.0, 5.0, NONE, 1.0);
    let fir = design(sp, 1024, false, true, || false).unwrap();
    assert!(on(&fir, sp, [13.5, 14.6], 1e-3) && over(&fir, sp, 15.5) < 0.9);
    for (fine, within) in [(false, 0.02), (true, 0.005)] {
        let s = limit(sp, fine);
        let sharp = |t: &&(Tail, f64)| t.0.li.s == 2.0;
        let door = warp(1.0 / s.warp, s.tails.iter().find(sharp).unwrap().0.w0) / sp.wc;
        assert!((door / 14.67 - 1.0).abs() < 0.03, "the door is at {door}");
        assert!(on(&s, sp, [13.5, 14.4], within), "fine {fine}");
        assert!(s.energy() < fir.energy());
    }
    // With the disc holding the response 1 at fc: 1024 taps are on its circle up to 1.12 times
    // fc, and well within it at 1.2.
    let sp = spec(0.1, 30.0, 0.95, NONE, 0.0);
    let fir = design(sp, 1024, false, true, || false).unwrap();
    assert!(on(&fir, sp, [1.04, 1.12], 2e-3) && over(&fir, sp, 1.2) < 0.9);
    for fine in [false, true] {
        let s = limit(sp, fine);
        assert!(on(&s, sp, [1.001, 1.1], 0.01), "fine {fine}");
        let e = s.energy();
        assert!(e < fir.energy() && (e / 0.227355 - 1.0).abs() < 5e-4, "{e}");
    }
}

/// Plain FIR designs approach the limit from above, as 1 / taps.
#[test]
fn fir_converges_on_the_limit() {
    let sp = spec(0.01, 30.0, 5.0, NONE, 0.0);
    let fir = |taps| design(sp, taps, false, true, || false).unwrap().energy();
    let (e256, e1024, limit) = (fir(256), fir(1024), limit(sp, true).energy());
    assert!(limit < e1024 && e1024 < e256, "{limit} {e1024} {e256}");
    let extrapolated = (4.0 * e1024 - e256) / 3.0;
    assert!(
        (extrapolated / limit - 1.0).abs() < 1e-2,
        "{extrapolated} vs {limit}"
    );
}

/// Where the gain floor's line touches the disc at fc, the limit goes through the point of
/// contact as plain designs do.  A model with a log at fc would jump from the line to well
/// along the circle, breaking both constraints closer to fc than any check looks, for 14%
/// less energy than the designs approach.
#[test]
fn limit_makes_no_jump_where_the_disc_touches() {
    let sp = spec(0.1, 30.0, 1.0, NONE, 0.0);
    let fir = |taps| design(sp, taps, false, true, || false).unwrap().energy();
    let extrapolated = (4.0 * fir(1024) - fir(256)) / 3.0;
    for (fine, within) in [(false, 2e-2), (true, 5e-3)] {
        let s = limit(sp, fine);
        assert!(s.singularities().next().is_none());
        let jump = s.response(sp.wc * (1.0 + 1e-7)) - s.response(sp.wc * (1.0 - 1e-7));
        assert!(jump.norm() < 1e-3, "fine {fine}: a jump of {jump}");
        let e = s.energy();
        assert!(
            (e / extrapolated - 1.0).abs() < within,
            "fine {fine}: {e} vs {extrapolated}"
        );
    }
}

/// Next to where the line touches the disc.  With the corner at the fillet's very end, a
/// response does not go over at wc, though it is within the disc there to the slack that
/// `Model::over` allows: the disc's cut there would leave the gain floor no solution.  And
/// under a ceiling the tails of a close pair of singularities peak between the two, where
/// the checks have to look.
#[test]
fn limits_are_made_where_the_disc_all_but_touches() {
    let sp = spec(0.191266, 49.020796, 1.000621973, NONE, 1.031972);
    for fine in [false, true] {
        let s = design(sp, limit_taps(&sp, fine), true, fine, || false);
        let e = s.map(|s| s.energy());
        assert!(
            e.is_ok_and(|e| (e / 4.2037 - 1.0).abs() < 2e-3),
            "fine {fine}: {e:?}"
        );
    }
    let sp = spec(0.0868663, 24.219363, 0.993403941, 1.08042367, 0.0);
    let v = violations(&limit(sp, false), sp);
    assert!(v.iter().all(|v| *v < 2e-4), "{v:?}");
}

/// The working set ends at the optimum: x satisfies every cut, is a combination of the cuts
/// it meets exactly with no negative multiplier, and has no other cut's multiplier.  In both
/// its forms: by the normals' inner products, and with the normals kept orthonormal.
#[test]
fn working_set_finds_the_optimum() {
    let cut = |row: Vec<f64>, rhs: f64| Cut {
        row,
        rhs,
        part: Part::Gain,
        w: 0.0,
        wave: None,
    };
    for orthonormal in [false, true] {
        let mut uniform = random();
        for (n, m) in [(3, 2), (6, 12), (10, 40), (25, 25)] {
            // Cuts that one point keeps, so that they do not contradict each other.
            let point: Vec<f64> = (0..n).map(|_| 4.0 * uniform() - 2.0).collect();
            let cuts: Vec<Cut> = (0..m)
                .map(|_| {
                    let row: Vec<f64> = (0..n).map(|_| uniform() - 0.5).collect();
                    let rhs = dot(&row, &point) - 0.1 * uniform();
                    cut(row, rhs)
                })
                .collect();
            let mut work = Working::new(cuts, BOUND, 1.0, orthonormal);
            work.solve(0.0, &|| false).unwrap();
            assert!(!work.set.is_empty(), "{n} {m}: no cut binds");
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
            let mut work = Working::new(vec![cut(vec![1.0, 0.0], 1.0)], most, 1.0, orthonormal);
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
        part: Part::Gain,
        w: 0.0,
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

/// A design comes back from a web worker as it went in.
#[test]
fn wire_round_trips() {
    for (sp, taps, limit) in [
        (spec(0.01, 30.0, 5.0, 8.0, 0.5), 32, true),
        (spec(1e-4, 45.0, 3.0, NONE, 0.0), 12, true),
        (spec(0.01, 30.0, 5.0, NONE, 1.0), 64, false),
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
    // A ceiling below the corner's gain.
    let low = wire::job(spec(0.1, 30.0, 5.0, 1.1, 0.0), 64, false, true);
    assert_eq!(
        wire::outcome(&wire::run(&low)).err(),
        Some(Failure::Infeasible)
    );
}
