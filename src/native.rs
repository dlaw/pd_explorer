//! What differs on the desktop from in a browser (web.rs): how the app starts, and what makes its
//! designs.

use crate::task::Job;
use crate::{Design, design};
use eframe::egui;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, mpsc};
use winit as _; // a dependency only for its features: see Cargo.toml

pub fn run(app: eframe::AppCreator<'static>) -> eframe::Result {
    let viewport = egui::ViewportBuilder::default().with_inner_size([1280.0, 800.0]);
    let options = eframe::NativeOptions {
        viewport,
        dithering: false, // which would add up over the layers of a fillet's band
        ..Default::default()
    };
    eframe::run_native("PD filter explorer", options, app)
}

/// A thread that makes the designs it is sent.
pub struct Worker {
    jobs: mpsc::Sender<Job>,
    results: mpsc::Receiver<Design>,
    stop: Arc<AtomicBool>,
}

impl Worker {
    pub fn new(ctx: &egui::Context) -> Self {
        let (jobs, inbox) = mpsc::channel();
        let (outbox, results) = mpsc::channel();
        let stop = Arc::new(AtomicBool::new(false));
        let (ctx, stopped) = (ctx.clone(), stop.clone());
        std::thread::spawn(move || {
            // Until the worker is dropped, which closes the channel.
            for (spec, taps, limit, fine) in inbox {
                let cancelled = || stopped.load(Relaxed);
                let _ = outbox.send(design::design(spec, taps, limit, fine, cancelled));
                ctx.request_repaint();
            }
        });
        Worker {
            jobs,
            results,
            stop,
        }
    }

    pub fn send(&self, job: Job) {
        let _ = self.jobs.send(job);
    }

    /// A design it has finished, once.
    pub fn finished(&self) -> Option<Design> {
        self.results.try_recv().ok()
    }
}

impl Drop for Worker {
    /// Stops the design under way.
    fn drop(&mut self) {
        self.stop.store(true, Relaxed);
    }
}
