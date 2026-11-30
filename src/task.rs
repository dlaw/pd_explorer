use crate::platform::Worker;
use crate::{Design, design};
use eframe::egui;

/// A design to make: `design::design`'s arguments.
pub type Job = (design::Spec, usize, bool, bool);

/// The only way to stop a design is to replace its worker, which in a browser takes a moment.  So
/// a design that has been under way for less than this many seconds is left to finish.  Waiting
/// longer than that for a design is slow.
const PATIENCE: f64 = 0.25;

/// Designs made in the background, one at a time.  Starting another supersedes the one under
/// way, which is stopped unless it is nearly done.
#[derive(Default)]
pub struct Task {
    worker: Option<Worker>,
    under_way: Option<(Job, f64)>, // the design under way, and when it began
    queued: Option<Job>,           // the newest job, while the worker finishes an older one
    waiting: Option<f64>,          // since when a design has been awaited
    pub made: Option<Job>,         // the last design to finish
    pub started: f64,              // when the newest design was asked for
}

impl Task {
    pub fn start(
        &mut self,
        ctx: &egui::Context,
        spec: design::Spec,
        taps: usize,
        limit: bool,
        fine: bool,
    ) {
        self.started = ctx.input(|i| i.time);
        let job = (spec, taps, limit, fine);
        match self.under_way {
            Some((_, began)) if self.started - began < PATIENCE => self.queued = Some(job),
            _ => {
                // Dropping a busy worker stops its design.
                self.worker = self.worker.take().filter(|_| self.under_way.is_none());
                self.send(ctx, job);
            }
        }
    }

    fn send(&mut self, ctx: &egui::Context, job: Job) {
        let worker = self.worker.get_or_insert_with(|| Worker::new(ctx));
        worker.send(job);
        let now = ctx.input(|i| i.time);
        (self.under_way, self.queued) = (Some((job, now)), None);
        // The wait goes on through a design that is stopped, and ends with one that finishes.
        self.waiting.get_or_insert(now);
    }

    /// A finished design, once.  The job that was waiting for it starts.
    pub fn poll(&mut self, ctx: &egui::Context) -> Option<Design> {
        let result = self.worker.as_ref()?.finished()?;
        (self.made, self.waiting) = (self.under_way.take().map(|(job, _)| job), None);
        if let Some(job) = self.queued.take() {
            self.send(ctx, job);
        }
        Some(result)
    }

    pub fn busy(&self) -> bool {
        self.under_way.is_some()
    }

    /// Whether a design has been awaited for a while.  If not yet, repaints once it has.
    pub fn slow(&self, ctx: &egui::Context) -> bool {
        let left = self
            .waiting
            .map(|since| since + PATIENCE - ctx.input(|i| i.time));
        if let Some(left) = left.filter(|left| *left > 0.0) {
            ctx.request_repaint_after_secs(left as f32);
        }
        left.is_some_and(|left| left <= 0.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec(theta: f64) -> design::Spec {
        design::Spec {
            wlo: 0.03,
            theta: theta.to_radians(),
            whi: 0.15,
            hmax: f64::INFINITY,
            delay: 0.0,
        }
    }

    /// Of the designs asked for while one is under way, only the newest is made after it.
    #[test]
    fn task_makes_the_newest_design() {
        let ctx = egui::Context::default();
        let mut task = Task::default();
        for theta in [20.0, 30.0, 40.0] {
            task.start(&ctx, spec(theta), 32, false, true);
        }
        let mut made = vec![];
        while task.busy() {
            made.extend(task.poll(&ctx).map(|result| result.unwrap().h));
            std::thread::yield_now();
        }
        let direct = |theta| design::design(spec(theta), 32, false, true, || false);
        assert_eq!(made, [direct(20.0).unwrap().h, direct(40.0).unwrap().h]);
    }

    /// The wait for a design goes on when a slow one is stopped for a newer, and ends with a
    /// design.
    #[test]
    fn task_is_slow_until_a_design_is_made() {
        let ctx = egui::Context::default();
        let at = |time| {
            ctx.begin_pass(egui::RawInput {
                time: Some(time),
                ..Default::default()
            });
            let _ = ctx.end_pass();
        };
        let mut task = Task::default();
        task.start(&ctx, spec(20.0), 32, false, true);
        at(0.2);
        assert!(!task.slow(&ctx));
        at(0.3);
        task.start(&ctx, spec(30.0), 32, false, true); // stops the first design
        at(0.4);
        assert!(task.slow(&ctx));
        while task.poll(&ctx).is_none() {
            std::thread::yield_now();
        }
        assert!(!task.slow(&ctx));
        assert_eq!(task.made, Some((spec(30.0), 32, false, true)));
    }
}
