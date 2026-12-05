//! What differs in a browser from on the desktop (native.rs): how the app starts, and what makes
//! its designs.  A page has no threads, so a design is made by a web worker: another copy of this
//! program, which the page starts (`pdNewWorker`, in web/template.html) and which is passed its
//! jobs and passes back their outcomes as arrays of numbers (`design::wire`).

use crate::task::Job;
use crate::{Design, design};
use eframe::egui;
use eframe::wasm_bindgen::{self, JsCast as _, prelude::*};
use eframe::web_sys::{self, MessageEvent, js_sys::Float64Array};
use std::cell::RefCell;
use std::rc::Rc;

/// The page and its workers all run this program.  Only the page has a window, and it starts the
/// app on its canvas.  A worker just waits to be called (`run_design`).
pub fn run(app: eframe::AppCreator<'static>) -> eframe::Result {
    if let Some(window) = web_sys::window() {
        let canvas = (window.document())
            .and_then(|document| document.get_element_by_id("canvas"))
            .and_then(|element| element.dyn_into().ok())
            .expect("the page has no canvas");
        wasm_bindgen_futures::spawn_local(async move {
            let runner = eframe::WebRunner::new();
            // No dithering, which would add up over the layers of a fillet's band.
            let options = eframe::WebOptions {
                dithering: false,
                ..Default::default()
            };
            let started = runner.start(canvas, options, app).await;
            started.expect("the app failed to start");
        });
    }
    Ok(())
}

#[wasm_bindgen]
extern "C" {
    /// The page's: a new web worker, which answers each job with `run_design`'s outcome.
    #[wasm_bindgen(js_name = pdNewWorker)]
    fn new_worker() -> web_sys::Worker;
}

/// What a web worker calls to make a design.
#[wasm_bindgen]
pub fn run_design(job: &[f64]) -> Vec<f64> {
    design::wire::run(job)
}

/// A web worker that makes the designs it is sent.
pub struct Worker {
    worker: web_sys::Worker,
    result: Rc<RefCell<Option<Design>>>,
    _listener: Closure<dyn FnMut(MessageEvent)>,
}

impl Worker {
    pub fn new(ctx: &egui::Context) -> Self {
        let result = Rc::new(RefCell::new(None));
        let (finished, ctx) = (result.clone(), ctx.clone());
        let listener = Closure::new(move |event: MessageEvent| {
            let outcome = Float64Array::from(event.data()).to_vec();
            *finished.borrow_mut() = Some(design::wire::outcome(&outcome));
            ctx.request_repaint();
        });
        let worker = new_worker();
        worker.set_onmessage(Some(listener.as_ref().unchecked_ref()));
        Worker {
            worker,
            result,
            _listener: listener,
        }
    }

    pub fn send(&self, (spec, taps, limit, fine): Job) {
        let job = design::wire::job(spec, taps, limit, fine);
        let _ = self.worker.post_message(&Float64Array::from(&job[..]));
    }

    /// A design it has finished, once.
    pub fn finished(&self) -> Option<Design> {
        self.result.borrow_mut().take()
    }
}

impl Drop for Worker {
    /// Stops the design under way.
    fn drop(&mut self) {
        self.worker.terminate();
    }
}
