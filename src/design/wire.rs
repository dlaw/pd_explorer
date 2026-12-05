//! Jobs and their outcomes as plain numbers, which is how a web page passes them to and from the
//! workers that run its designs.

use super::*;

pub fn job(spec: Spec, taps: usize, limit: bool, fine: bool) -> Vec<f64> {
    let (taps, limit, fine) = (taps as f64, limit as u8 as f64, fine as u8 as f64);
    vec![
        spec.wc, spec.theta, spec.j, spec.hmax, spec.delay, taps, limit, fine,
    ]
}

/// Runs a job.  Its outcome is the solution's numbers, or for a failure a single one.
pub fn run(job: &[f64]) -> Vec<f64> {
    let &[wc, theta, j, hmax, delay, taps, limit, fine] = job else {
        panic!("not a job");
    };
    let spec = Spec {
        wc,
        theta,
        j,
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
