//! Studies of the designs over many specifications, which take minutes: each is run by name,
//! `cargo test --release <name> -- --ignored --nocapture`.  MATH.md 2.9, 3.6 and 3.8 report
//! them.

use super::tests::*;
use super::*;

/// A random specification and number of taps: taps 8 to `most` and fc 0.001 to 0.3 by ratio,
/// theta 5 to 80 degrees, the disc of radius 1 at 1.1 to 8 times fc by ratio, a delay of 0
/// to 2 samples (none for one in three), and for one in three a ceiling of 1 to 10 times the
/// corner's gain by ratio.
fn any(rand: &mut impl FnMut() -> f64, most: usize) -> (Spec, usize) {
    let mut ratio = |lo: f64, hi: f64| lo * (hi / lo).powf(rand());
    let taps = ratio(8.0, most as f64 + 0.99) as usize;
    let (fc, theta, m) = (
        ratio(1e-3, 0.3),
        5.0 + 75.0 * ratio(1.0, 2.0).log2(),
        ratio(1.1, 8.0),
    );
    let delay = if ratio(1.0, 8.0) < 2.0 {
        0.0
    } else {
        2.0 * ratio(1.0, 2.0).log2()
    };
    let mut sp = spec(fc, theta, m, f64::INFINITY, delay);
    if ratio(1.0, 8.0) < 2.0 {
        sp.hmax = sp.corner().map_or(1.0, |(h, _)| h.norm()) * ratio(1.0, 10.0);
    }
    (sp, taps)
}

/// What the tails at the door gain: the limit's energy with the GUI's coefficients, without
/// them and with them, over what 128 coefficients give.  `cargo test --release doors --
/// --ignored --nocapture`.
#[test]
#[ignore]
fn doors() {
    for sp in [
        spec(0.01, 30.0, 5.0, NONE, 0.0),
        spec(0.01, 30.0, 5.0, NONE, 1.0),
        spec(0.1, 30.0, 3.0, NONE, 0.0),
        spec(0.01, 60.0, 5.0, NONE, 0.0),
        spec(0.02, 10.0, 5.0, NONE, 0.5),
    ] {
        let taps = limit_taps(&sp, true);
        let mut model = Model::new(sp, taps, true, true, None);
        let without = exchange(&mut model, None, STEPS[1], &|| false).unwrap();
        let (with, most) = (
            limit(sp, true),
            design(sp, 128, true, true, || false).unwrap(),
        );
        println!(
            "fc {} theta {:.0} delay {}: {:.2}% without, {:.2}% with",
            sp.wc / PI,
            sp.theta.to_degrees(),
            sp.delay,
            100.0 * (without.design.energy() / most.energy() - 1.0),
            100.0 * (with.energy() / most.energy() - 1.0)
        );
    }
}

/// Whether a design made from another has less energy than the design made from nothing:
/// `cargo test --release rivals -- --ignored --nocapture`, with "count most" in RIVALS.  The
/// others are the designs for a J three times as great and a third, for half theta, for half
/// a sample more delay, and for twice and half the taps.
#[test]
#[ignore]
fn rivals() {
    let v: Vec<usize> = (std::env::var("RIVALS").unwrap().split_whitespace())
        .map(|v| v.parse().unwrap())
        .collect();
    let mut rand = random();
    let (mut tried, mut made_from, mut better, mut most) = (0, 0, 0, 0.0f64);
    for i in 0..v[0] {
        let (sp, taps) = any(&mut rand, v[1]);
        let Ok(base) = design(sp, taps, false, true, || false) else {
            continue;
        };
        tried += 1;
        let others = [
            (
                Spec {
                    j: 3.0 * sp.j,
                    ..sp
                },
                taps,
            ),
            (
                Spec {
                    j: sp.j / 3.0,
                    ..sp
                },
                taps,
            ),
            (
                Spec {
                    theta: sp.theta / 2.0,
                    ..sp
                },
                taps,
            ),
            (
                Spec {
                    delay: sp.delay + 0.5,
                    ..sp
                },
                taps,
            ),
            (sp, 2 * taps),
            (sp, (taps / 2).max(4)),
        ];
        for (k, (other, n)) in others.into_iter().enumerate() {
            let Ok(from) = made(other, n, false, true, None, || false) else {
                continue;
            };
            let mut model = Model::new(sp, taps, false, true, None);
            let Ok(rival) = exchange(&mut model, Some(&from), STEPS[1], &|| false) else {
                continue;
            };
            made_from += 1;
            let gain = 1.0 - rival.design.energy() / base.energy();
            most = most.max(gain);
            if gain > 1e-4 {
                better += 1;
                let m = (1.0 / ((1.0 - sp.k()) * sp.j)).sqrt() * PI / sp.wc;
                println!(
                    "{i} taps {taps} fc {:.5} theta {:.2} m {m:.3} hmax {:.3} delay {:.3}: other {k} is {:.3}% better",
                    sp.wc / PI,
                    sp.theta.to_degrees(),
                    sp.hmax,
                    sp.delay,
                    100.0 * gain
                );
            }
        }
    }
    println!(
        "{tried} designs, {made_from} made from others, {better} of those better by 0.01% or more, at most {:.3}%",
        100.0 * most
    );
}

/// Whether a design that is held to go over to the disc at another frequency has less energy:
/// `cargo test --release passages -- --ignored --nocapture`, with "count most" in PASSAGES.
/// The other frequencies are 0.7 to 1.4 times the design's own.
#[test]
#[ignore]
fn passages() {
    let v: Vec<usize> = (std::env::var("PASSAGES").unwrap().split_whitespace())
        .map(|v| v.parse().unwrap())
        .collect();
    let mut rand = random();
    let (mut tried, mut better, mut most) = (0, 0, 0.0f64);
    for i in 0..v[0] {
        let (sp, taps) = any(&mut rand, v[1]);
        let Ok(base) = made(sp, taps, false, true, None, || false) else {
            continue;
        };
        tried += 1;
        let mut gains = vec![];
        for factor in [0.7, 0.8, 0.9, 0.95, 0.98, 1.02, 1.05, 1.1, 1.2, 1.4] {
            let over = (factor * base.over).clamp(sp.wc, PI);
            let mut from = Anchor {
                design: base.design.clone(),
                over,
                ..base
            };
            let mut energy = f64::INFINITY;
            for _ in 0..6 {
                let mut model = Model::new(sp, taps, false, true, None);
                match exchange(&mut model, Some(&from), 1, &|| false) {
                    Ok(a) => {
                        energy = a.design.energy();
                        from = Anchor { over, ..a };
                    }
                    Err(_) => break,
                }
            }
            gains.push(1.0 - energy / base.design.energy());
        }
        let best = gains.iter().copied().fold(f64::MIN, f64::max);
        most = most.max(best);
        if best > 1e-4 {
            better += 1;
            let m = (1.0 / ((1.0 - sp.k()) * sp.j)).sqrt() * PI / sp.wc;
            let list: Vec<String> = gains.iter().map(|g| format!("{:.3}", 100.0 * g)).collect();
            println!(
                "{i} taps {taps} fc {:.5} theta {:.2} m {m:.3} hmax {:.3} delay {:.3} over {:.4}: % better {}",
                sp.wc / PI,
                sp.theta.to_degrees(),
                sp.hmax,
                sp.delay,
                base.over / PI,
                list.join(" ")
            );
        }
    }
    println!(
        "{tried} designs, {better} better by 0.01% or more going over elsewhere, at most {:.3}%",
        100.0 * most
    );
}

/// Designs for random specifications: `cargo test --release survey -- --ignored --nocapture`,
/// with "count most fine" in SURVEY.
#[test]
#[ignore]
fn survey() {
    let v: Vec<usize> = (std::env::var("SURVEY").unwrap().split_whitespace())
        .map(|v| v.parse().unwrap())
        .collect();
    let mut rand = random();
    let (mut made, mut failed, mut worst, mut times) = (0, [0; 2], [f64::MIN; 3], vec![]);
    for i in 0..v[0] {
        let (sp, taps) = any(&mut rand, v[1]);
        let t = std::time::Instant::now();
        // With a fourth number, limits instead: of that many coefficients, or the GUI's (0).
        let s = match v.get(3) {
            Some(0) => design(sp, limit_taps(&sp, v[2] != 0), true, v[2] != 0, || false),
            Some(&n) => design(sp, n, true, v[2] != 0, || false),
            None => design(sp, taps, false, v[2] != 0, || false),
        };
        let ms = t.elapsed().as_secs_f64() * 1e3;
        let line = match &s {
            Ok(s) => {
                let e = violations(s, sp);
                (0..3).for_each(|k| worst[k] = worst[k].max(e[k]));
                made += 1;
                times.push(ms);
                format!(
                    "E {:.6e} violations {:.1e} {:.1e} {:.1e}",
                    s.energy(),
                    e[0],
                    e[1],
                    e[2]
                )
            }
            Err(e) => {
                failed[(*e == Failure::Numerical) as usize] += 1;
                format!("{e:?}")
            }
        };
        if std::env::var("LINES").is_ok() {
            let m = (1.0 / ((1.0 - sp.k()) * sp.j)).sqrt() * PI / sp.wc;
            println!(
                "{i} taps {taps} fc {:.5} theta {:.2} m {m:.3} hmax {:.3} delay {:.3}: {line} in {ms:.2} ms",
                sp.wc / PI,
                sp.theta.to_degrees(),
                sp.hmax,
                sp.delay
            );
        }
    }
    times.sort_by(f64::total_cmp);
    let at = |q: f64| times[((times.len() - 1) as f64 * q) as usize];
    println!(
        "made {made}, infeasible {}, numerical {}; worst violations {:.1e} {:.1e} {:.1e}; ms median {:.2} 90% {:.2} max {:.2}",
        failed[0],
        failed[1],
        worst[0],
        worst[1],
        worst[2],
        at(0.5),
        at(0.9),
        at(1.0)
    );
}

/// One design, its energy, time and violations: `cargo test --release show -- --ignored
/// --nocapture`, with the specification in SPEC as "taps fc theta m hmax delay fine".  With
/// LIMIT it is the limit, of that many coefficients or of the GUI's for 1.  With ALONE it is
/// made without the designs of easier specifications, and with CURVE its response is listed.
#[test]
#[ignore]
fn show() {
    let v: Vec<f64> = (std::env::var("SPEC").unwrap().split_whitespace())
        .map(|v| v.parse().unwrap())
        .collect();
    let sp = spec(v[1], v[2], v[3], v[4], v[5]);
    let t = std::time::Instant::now();
    let limit = std::env::var("LIMIT").is_ok();
    let taps = match std::env::var("LIMIT") {
        Ok(n) if n != "1" => n.parse().unwrap(),
        Ok(_) => limit_taps(&sp, v[6] != 0.0),
        _ => v[0] as usize,
    };
    let rescue = std::env::var("ALONE").is_err();
    let make = || designed(sp, taps, limit, v[6] != 0.0, rescue, &|| false).map(|a| a.design);
    let s = make();
    let mut ms = t.elapsed().as_secs_f64() * 1e3;
    // The least of several times.
    for _ in 0..std::env::var("REPEAT").map_or(0, |v| v.parse().unwrap()) {
        let t = std::time::Instant::now();
        let _ = make();
        ms = ms.min(t.elapsed().as_secs_f64() * 1e3);
    }
    match s {
        Ok(s) => {
            let v = violations(&s, sp);
            println!(
                "E {:.7e} in {ms:.2} ms, violations {:.1e} {:.1e} {:.1e}",
                s.energy(),
                v[0],
                v[1],
                v[2]
            );
            if std::env::var("CURVE").is_ok() {
                for i in 0..=400 {
                    let w = sp.wc * (PI / sp.wc).powf(i as f64 / 400.0);
                    let h = s.response(w);
                    let rho = (1.0 - sp.k()) * sp.c(w);
                    println!(
                        "{:.5} {:.5} {:8.3} {:.5}",
                        w / PI,
                        h.norm(),
                        h.arg().to_degrees(),
                        h.norm() / rho
                    );
                }
            }
        }
        Err(e) => println!("{e:?} in {ms:.2} ms"),
    }
}

/// A random specification over more than `any` covers: fc 0.0003 to 0.5, theta 5 to 80 degrees,
/// the disc of radius 1 at 0.5 to 30 times fc (so that for some the disc holds the response 1 at
/// fc), a delay of 0 to 4 samples (none for one in three), and for one in two a ceiling of 1 to
/// 10 times the least gain at fc.
fn wide(rand: &mut impl FnMut() -> f64) -> Spec {
    let mut ratio = |lo: f64, hi: f64| lo * (hi / lo).powf(rand());
    let (fc, theta, m) = (
        ratio(3e-4, 0.5),
        5.0 + 75.0 * ratio(1.0, 2.0).log2(),
        ratio(0.5, 30.0),
    );
    let delay = if ratio(1.0, 8.0) < 2.0 {
        0.0
    } else {
        4.0 * ratio(1.0, 2.0).log2()
    };
    let mut sp = spec(fc, theta, m, f64::INFINITY, delay);
    if ratio(1.0, 4.0) < 2.0 {
        sp.hmax = sp.corner().map_or(1.0, |(h, _)| h.norm()) * ratio(1.0, 10.0);
    }
    sp
}

/// What must hold of the designs whatever the method, for random specifications: `cargo test
/// --release audit -- --ignored --nocapture`, with "first count wide" in AUDIT and the tap counts
/// in LADDER.  A line that starts with !! is a finding, and one with ?? a design made while
/// dragging that breaks a constraint by more than 1.5 of its limits (LOOSE):
///
/// * BROKEN: a design breaks a constraint by more than the limit of violation.
/// * LOST: there is a design of some taps, and none of more.  (A design of N taps is one of
///   more, with zeros after it.)
/// * DEARER: more taps have more energy.
/// * MISSED: the most taps are given no design, and have one, made from a first design of
///   another size than `design` tries.
/// * NO LIMIT: there is a design, and no limit.
/// * LIMIT DEARER: the limit has more energy than a design.
/// * TIGHTER: a specification that asks for less (a higher ceiling, a greater J, a smaller
///   theta) has no design where this has one, or has more energy.
/// * UNSETTLED: a design has less energy when it is made again from itself.
/// * CEILING: a ceiling above the gain of the design without one changes the design.
#[test]
#[ignore]
fn audit() {
    let v: Vec<usize> = (std::env::var("AUDIT").unwrap().split_whitespace())
        .map(|v| v.parse().unwrap())
        .collect();
    let ladder: Vec<usize> = (std::env::var("LADDER")
        .unwrap_or("4 6 8 12 16 24 32 64 128 256 512".into()))
    .split_whitespace()
    .map(|n| n.parse().unwrap())
    .collect();
    let mut rand = random();
    for i in 0..v[0] + v[1] {
        let sp = if v[2] != 0 {
            wide(&mut rand)
        } else {
            any(&mut rand, 64).0
        };
        if i < v[0] {
            continue;
        }
        let m = (1.0 / ((1.0 - sp.k()) * sp.j)).sqrt() * PI / sp.wc;
        let name = format!(
            "case {i} fc {:.5} theta {:.2} m {m:.3} hmax {:.3} delay {:.3}",
            sp.wc / PI,
            sp.theta.to_degrees(),
            sp.hmax,
            sp.delay
        );
        let energy = |s: &Result<Solution, Failure>| s.as_ref().map(|s| s.energy()).ok();
        let show = |e: Option<f64>| e.map_or("none".to_string(), |e| format!("{e:.6e}"));
        let mut line = name.clone();
        // The ladder of taps.
        let mut least: Option<(usize, f64)> = None;
        for &n in &ladder {
            let made = designed(sp, n, false, true, true, &|| false);
            // Made again from itself, a design has no less energy.
            if let Ok(a) = &made {
                let mut model = Model::new(sp, n, false, true, None);
                if let Ok(b) = exchange(&mut model, Some(a), STEPS[1], &|| false)
                    && b.energy < a.energy * (1.0 - 1e-4)
                {
                    println!(
                        "!! UNSETTLED {name}: {n} taps have {:.4}% less energy when made again from the design",
                        100.0 * (1.0 - b.energy / a.energy)
                    );
                }
            }
            let s = made.map(|a| a.design);
            line += &format!(
                " | {n}: {}",
                s.as_ref()
                    .map_or_else(|e| format!("{e:?}"), |s| format!("{:.6e}", s.energy()))
            );
            if let Ok(s) = &s {
                // The same as a dragged one is held, which may break the constraints by ten
                // times as much.
                if let Ok(dragged) = design(sp, n, false, false, || false) {
                    let viol = violations(&dragged, sp);
                    if viol.iter().any(|v| *v > 1.5e-4) {
                        println!(
                            "?? LOOSE {name}: {n} taps, dragged, break the constraints by {:.1e} {:.1e} {:.1e}",
                            viol[0], viol[1], viol[2]
                        );
                    }
                }
                let viol = violations(s, sp);
                if viol.iter().any(|v| *v > 1.5e-5) {
                    println!(
                        "!! BROKEN {name}: {n} taps break the constraints by {:.1e} {:.1e} {:.1e}",
                        viol[0], viol[1], viol[2]
                    );
                }
            }
            match (least, energy(&s)) {
                (Some((k, _)), None) => println!(
                    "!! LOST {name}: a design of {k} taps, none of {n} ({:?})",
                    s.as_ref().err().unwrap()
                ),
                (Some((k, e0)), Some(e)) if e > e0 * (1.0 + 1e-4) => {
                    println!(
                        "!! DEARER {name}: {n} taps have {:.4}% more energy than {k}",
                        100.0 * (e / e0 - 1.0)
                    )
                }
                _ => {}
            }
            if let Some(e) = energy(&s)
                && least.is_none_or(|(_, e0)| e < e0)
            {
                least = Some((n, e));
            }
        }
        // Where the most taps have no design, one made from a first design of other sizes.
        let top = *ladder.last().unwrap();
        if design(sp, top, false, true, || false).is_err() {
            for n in [32, 48, 96, 128, 192, 256, 384, 512] {
                let mut model = Model::new(sp, n.min(top), false, false, None);
                let Ok(first) = exchange(&mut model, None, STEPS[0], &|| false) else {
                    continue;
                };
                let mut model = Model::new(sp, top, false, true, None);
                if let Ok(a) = exchange(&mut model, Some(&first), STEPS[1], &|| false) {
                    let viol = violations(&a.design, sp);
                    println!(
                        "!! MISSED {name}: {top} taps have a design, E {:.6e}, made from a first of {n}; it breaks the constraints by {:.1e} {:.1e} {:.1e}",
                        a.energy, viol[0], viol[1], viol[2]
                    );
                    least = least.or(Some((top, a.energy)));
                    break;
                }
            }
        }
        // The limit.
        for fine in [false, true] {
            let l = design(sp, limit_taps(&sp, fine), true, fine, || false);
            line += &format!(
                " | limit {}: {}",
                if fine { "final" } else { "dragged" },
                l.as_ref()
                    .map_or_else(|e| format!("{e:?}"), |s| format!("{:.6e}", s.energy()))
            );
            if let Ok(s) = &l {
                let viol = violations(s, sp);
                let slack = if fine { 1.0 } else { 10.0 };
                if viol.iter().any(|v| *v > 1.5e-5 * slack) {
                    println!(
                        "{} {name}: the limit (final {fine}) breaks the constraints by {:.1e} {:.1e} {:.1e}",
                        if fine { "!! BROKEN" } else { "?? LOOSE" },
                        viol[0],
                        viol[1],
                        viol[2]
                    );
                }
            }
            match (least, energy(&l)) {
                (Some((k, _)), None) => println!(
                    "!! NO LIMIT {name}: a design of {k} taps, no limit (final {fine}: {:?})",
                    l.as_ref().err().unwrap()
                ),
                (Some((k, e0)), Some(e)) if e > e0 * (1.0 + 1e-4) => {
                    println!(
                        "!! LIMIT DEARER {name}: the limit (final {fine}) has {:.4}% more energy than {k} taps",
                        100.0 * (e / e0 - 1.0)
                    )
                }
                _ => {}
            }
        }
        // Specifications that ask for less, at the taps of the first design.
        if let Some(n) = ladder
            .iter()
            .copied()
            .find(|&n| design(sp, n, false, true, || false).is_ok())
        {
            let e0 = energy(&design(sp, n, false, true, || false)).unwrap();
            let easier = [
                (
                    "a ceiling 1.2 times as high",
                    Spec {
                        hmax: 1.2 * sp.hmax,
                        ..sp
                    },
                ),
                (
                    "J 1.05 times as great",
                    Spec {
                        j: 1.05 * sp.j,
                        ..sp
                    },
                ),
                (
                    "J 1.2 times as great",
                    Spec {
                        j: 1.2 * sp.j,
                        ..sp
                    },
                ),
                (
                    "J twice as great",
                    Spec {
                        j: 2.0 * sp.j,
                        ..sp
                    },
                ),
                (
                    "theta 0.95 times as great",
                    Spec {
                        theta: 0.95 * sp.theta,
                        ..sp
                    },
                ),
            ];
            for (what, other) in easier {
                let e = energy(&design(other, n, false, true, || false));
                if e.is_none_or(|e| e > e0 * (1.0 + 1e-4)) {
                    println!(
                        "!! TIGHTER {name}: with {what}, {n} taps have {} against {e0:.6e}",
                        show(e)
                    );
                }
            }
        }
        // A ceiling above the gain of the design without one changes nothing.
        let free = Spec { hmax: NONE, ..sp };
        let found = |&n: &usize| Some((n, design(free, n, false, true, || false).ok()?));
        if let Some((n, s)) = ladder.iter().find_map(found) {
            let peak = (0..=20_000)
                .map(|i| s.response(PI * i as f64 / 20_000.0).norm())
                .fold(0.0, f64::max);
            let above = Spec {
                hmax: 1.02 * peak,
                ..sp
            };
            let e = energy(&design(above, n, false, true, || false));
            if e.is_none_or(|e| (e / s.energy() - 1.0).abs() > 1e-3) {
                println!(
                    "!! CEILING {name}: {n} taps without a ceiling have {:.6e} and a gain of {peak:.4} at most; under a ceiling of 1.02 times that, {}",
                    s.energy(),
                    show(e)
                );
            }
        }
        println!("{line}");
    }
}

/// A random specification with a wide band, where long designs come near the limit: fc 0.05 to
/// 0.3, theta 5 to 80 degrees, a delay of 0 to 2 samples (none for one in two), and the disc of
/// radius 1 at 0.5 to 6 times fc, or for one in two within a ten-thousandth to a tenth of fc
/// itself, on either side, where the gain floor's line all but touches the disc.  One in three
/// has a ceiling: of 1 to 10 times the least gain at fc, or for one in two of those, of that
/// gain and a ten-thousandth to a tenth more.
fn broad(rand: &mut impl FnMut() -> f64) -> Spec {
    let u: [f64; 10] = std::array::from_fn(|_| rand());
    let ratio = |lo: f64, hi: f64, u: f64| lo * (hi / lo).powf(u);
    let close = |u: f64| ratio(1e-4, 0.1, u);
    let m = match (u[2] < 0.5, u[3] < 0.5) {
        (true, _) => ratio(0.5, 6.0, u[4]),
        (false, true) => 1.0 + close(u[4]),
        (false, false) => 1.0 - close(u[4]),
    };
    let delay = if u[5] < 0.5 { 0.0 } else { 2.0 * u[6] };
    let mut sp = spec(ratio(0.05, 0.3, u[0]), 5.0 + 75.0 * u[1], m, NONE, delay);
    if u[7] < 1.0 / 3.0 {
        let above = match u[8] < 0.5 {
            true => ratio(1.0, 10.0, u[9]),
            false => 1.0 + close(u[9]),
        };
        sp.hmax = sp.corner().map_or(1.0, |(h, _)| h.norm()) * above;
    }
    sp
}

/// The limit against what long designs approach, for specifications with a wide band: `cargo
/// test --release approach -- --ignored --nocapture`, with "first count" in APPROACH.  The
/// designs have 256, 512 and 1024 taps.  Where their energies fall as a power of the taps, that
/// power law has an end, and the limit should be there.  A line that starts with !! is a
/// finding:
///
/// * BROKEN: the limit breaks a constraint by more than 1.5 of its limits of violation.  For
///   one made while dragging the line starts with ?? LOOSE, as in `audit`.
/// * LOW: the limit has less energy than the designs approach, by more than half of what 1024
///   taps are above that, and by more than 0.5%.  For a limit made while dragging it is 2%,
///   and the line starts with ??: its limits of violation are ten times a final design's, and
///   where the line all but touches the disc they are worth that much energy and more.
/// * LIMIT DEARER: the limit has more energy than 1024 taps.
/// * NO LIMIT: 1024 taps have a design, and there is no limit.
#[test]
#[ignore]
fn approach() {
    let v: Vec<usize> = (std::env::var("APPROACH").unwrap().split_whitespace())
        .map(|v| v.parse().unwrap())
        .collect();
    let mut rand = random();
    for i in 0..v[0] + v[1] {
        let sp = broad(&mut rand);
        if i < v[0] {
            continue;
        }
        let m = (1.0 / ((1.0 - sp.k()) * sp.j)).sqrt() * PI / sp.wc;
        let name = format!(
            "case {i} fc {:.8} theta {:.6} m {m:.9} hmax {:.8} delay {:.6}",
            sp.wc / PI,
            sp.theta.to_degrees(),
            sp.hmax,
            sp.delay
        );
        let made = |n: usize, limit: bool, fine: bool| design(sp, n, limit, fine, || false).ok();
        let show = |e: Option<f64>| e.map_or("none".to_string(), |e| format!("{e:.6e}"));
        let long = [256, 512, 1024].map(|n| made(n, false, true).map(|s| s.energy()));
        let made = [false, true].map(|fine| made(limit_taps(&sp, fine), true, fine));
        let limits = made.each_ref().map(|s| s.as_ref().map(|s| s.energy()));
        // The end of E + c N^-p through the three.
        let end = match long {
            [Some(a), Some(b), Some(c)] if a > b && b > c => {
                let r = (b - c) / (a - b);
                (0.2..=0.7)
                    .contains(&r)
                    .then(|| c - (b - c) * r / (1.0 - r))
            }
            _ => None,
        };
        println!(
            "{name} | 256: {} | 512: {} | 1024: {} | approach: {} | limit dragged: {} | limit final: {}",
            show(long[0]),
            show(long[1]),
            show(long[2]),
            show(end),
            show(limits[0]),
            show(limits[1])
        );
        let kinds = [("dragged", 1e-4, "?? LOOSE"), ("final", 1e-5, "!! BROKEN")];
        for (s, (kind, most, mark)) in made.iter().zip(kinds) {
            let v = s.as_ref().map_or([0.0; 3], |s| violations(s, sp));
            if v.iter().any(|v| *v > 1.5 * most) {
                println!(
                    "{mark} {name}: the limit, {kind}, breaks the constraints by {:.1e} {:.1e} {:.1e}",
                    v[0], v[1], v[2]
                );
            }
        }
        let kinds = [("dragged", 2e-2, "??"), ("final", 5e-3, "!!")];
        for (limit, (kind, part, mark)) in limits.into_iter().zip(kinds) {
            match (limit, long[2], end) {
                (None, Some(_), _) => {
                    println!(
                        "!! NO LIMIT {name}: 1024 taps have a design, and the limit, {kind}, none"
                    )
                }
                (Some(l), Some(c), _) if l > c * (1.0 + 1e-4) => println!(
                    "!! LIMIT DEARER {name}: the limit, {kind}, has {:.3}% more energy than 1024 taps",
                    100.0 * (l / c - 1.0)
                ),
                (Some(l), Some(c), Some(e)) if l < e - (0.5 * (c - e)).max(part * e) => println!(
                    "{mark} LOW {name}: the limit, {kind}, has {:.2}% less energy than long designs approach",
                    100.0 * (1.0 - l / e)
                ),
                _ => {}
            }
        }
    }
}
