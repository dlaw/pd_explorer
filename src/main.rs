//! Interactive design-space explorer for minimum-energy FIR proportional-derivative filters.
//!
//! Each filter has Re H >= 1 below f_lo and phase >= θ_min from f_lo to f_hi, shown on the phase
//! plot as a hatched keep-out region whose top corners are (f_lo, θ_min) and (f_hi, θ_min), and
//! optionally |H| <= H_max, a hatched line on the magnitude plot.  Both floors, and the plotted
//! phase, are of the filter followed by its delay.  Each filter is drawn with its infinite-tap
//! limit, dotted.  The taps and delay sliders set every unlocked filter.

mod design;

use eframe::egui::{self, Align, Color32, CursorIcon, Layout, Stroke, Vec2};
use egui_plot::{
    AxisHints, GridInput, GridMark, HLine, HoverPosition, Line, LineStyle, Plot, PlotPoint,
    PlotResponse, PlotTransform, PlotUi, Points, Polygon,
};
use std::f64::consts::PI;
use std::ops::RangeInclusive;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::{Arc, mpsc};

const X_MIN: f64 = -8.0; // plotted frequencies span 10^X_MIN .. 1 times Nyquist
const DEFAULT_X: (f64, f64) = (-3.0, 0.0);
// f_lo = 0.01, f_hi = 0.05 (log10 0.05 = -1.30103)
const DEFAULT_BAND: [f64; 2] = [-2.0, -1.3010299956639813];
const THETA: RangeInclusive<f64> = 0.5..=89.5;
const DELAY: RangeInclusive<f64> = 0.0..=2.0; // the delay slider's range, in samples
// Dragging range of log10 H_max.  H_max below 1 contradicts the gain floor.
const HMAX: RangeInclusive<f64> = 0.0..=4.0;
const WARN: Color32 = Color32::from_rgb(255, 110, 90);
const HATCH: f32 = 8.0; // keep-out hatch spacing in pixels
const CEILING_BAND: f32 = 12.0; // height in pixels of the hatching above an H_max line
const GRID: Color32 = Color32::from_gray(140);
const REFIT_TIME: f32 = 0.2; // seconds the vertical ranges take to refit after a drag
const SPINNER_DELAY: f64 = 0.05; // seconds a design must be pending before the spinner shows
const SPIKE_GAP: f64 = 1.003; // frequency ratio from a singularity to its nearest plotted points
const WIDTH: f32 = 3.0; // frequency-response line width
const GAP: f32 = 8.0; // extra space between variables in a row of controls
// The help line at the bottom of the window, and tooltips.
const HELP: &str = "Double-click in phase plot for new filter · Double-click on magnitude for \
    magnitude limit · Right-click to delete · Left-drag to pan · Right-drag to zoom to box";
const HMAX_TIP: &str = "Magnitude limit at all frequencies. Type a number to set one (slower \
    designs), or ∞ or nothing to remove it.";
const LOCK_TIP: &str = "Locked: the sliders and region dragging leave this filter alone";
const NUMERICAL_TIP: &str = "The solver couldn't produce a design that reliably meets the limits: \
    near the edge of feasibility, or with coefficients too large to compute accurately (few taps \
    at very low frequencies). Nudge a parameter or add taps. The plots show the last feasible \
    design, faded.";
const INFEASIBLE_TIP: &str = "No filter meets every limit. Raise Hmax, add taps, lower θmin, or \
    narrow flo to fhi. The plots show the last feasible design, faded.";

type Design = Result<design::Solution, design::Failure>;

/// A design running on a background thread.  Starting another cancels it and drops its result.
#[derive(Default)]
struct Task {
    cancel: Arc<AtomicBool>,            // stops the newest run
    rx: Option<mpsc::Receiver<Design>>, // its result, until taken
    started: f64,                       // when it started
}

impl Task {
    fn start(
        &mut self,
        ctx: &egui::Context,
        spec: design::Spec,
        taps: usize,
        limit: bool,
        fine: bool,
    ) {
        self.cancel.store(true, Relaxed);
        self.cancel = Default::default();
        let (tx, rx) = mpsc::channel();
        (self.rx, self.started) = (Some(rx), ctx.input(|i| i.time));
        let (cancel, ctx) = (self.cancel.clone(), ctx.clone());
        std::thread::spawn(move || {
            let cancelled = move || cancel.load(Relaxed);
            let _ = tx.send(design::design(spec, taps, limit, fine, cancelled));
            ctx.request_repaint();
        });
    }

    /// The newest run's result, once.
    fn poll(&mut self) -> Option<Design> {
        let result = self.rx.as_ref()?.try_recv().ok()?;
        self.rx = None;
        Some(result)
    }

    fn busy(&self) -> bool {
        self.rx.is_some()
    }
}

impl Drop for Task {
    /// Stops a design still running for a deleted filter.
    fn drop(&mut self) {
        self.cancel.store(true, Relaxed);
    }
}

#[derive(Default)]
struct Filter {
    band: [f64; 2], // log10 f_lo, log10 f_hi, relative to Nyquist
    theta: f64,     // θ_min in degrees
    hmax: f64,      // log10 H_max; infinite (the default, and fastest) for no limit
    color: Color32,
    taps: usize,
    delay: f64,   // in samples
    locked: bool, // ignores the sliders, and its corners can't be dragged
    design: Task,
    failure: Option<design::Failure>, // of the newest design; `fir` is then the last feasible one
    fir: Option<design::Solution>,
    curve: Option<Curve>,
    limit_design: Task,
    limit_spec: Option<(design::Spec, bool)>, // the newest limit's constraints and grid density
    limit: Option<design::Solution>, // the infinite-tap limit, or None while it is infeasible
    limit_curve: Option<Curve>,
}

/// Frequency response of a design over the plotted range `x`, as points (log10 f, log10 |H|) and
/// (log10 f, phase).
struct Curve {
    x: (f64, f64),
    points: [Vec<[f64; 2]>; 2],
}

impl Filter {
    fn failed(&self) -> bool {
        self.failure.is_some()
    }

    fn spec(&self) -> design::Spec {
        let [wlo, whi] = self.band.map(|x| 10f64.powf(x) * PI);
        design::Spec {
            wlo,
            theta: self.theta.to_radians(),
            whi,
            hmax: 10f64.powf(self.hmax),
            delay: self.delay,
        }
    }

    /// The filter's color, faded while its curves and stems are a stale (last feasible) design.
    fn ink(&self) -> Color32 {
        if self.failed() {
            self.color.gamma_multiply(0.35)
        } else {
            self.color
        }
    }

    /// The keep-out region's top corners on the phase plot: (log10 f_lo, θ_min) and (log10 f_hi,
    /// θ_min).
    fn corners(&self) -> [[f64; 2]; 2] {
        self.band.map(|x| [x, self.theta])
    }

    fn label(&self) -> String {
        if self.failed() {
            return "last feasible design".into();
        }
        format!(
            "flo = {}, θmin = {:.1}°, fhi = {}, Hmax = {}, N = {}, td = {}",
            exp10(self.band[0]),
            self.theta,
            exp10(self.band[1]),
            exp10(self.hmax),
            self.taps,
            self.delay
        )
    }

    /// The row of parameter boxes.  Returns whether to redesign, finely if the edit is finished
    /// rather than a drag in progress, and whether to delete the filter.
    fn edit(&mut self, ui: &mut egui::Ui) -> (Option<bool>, bool) {
        let s = ui.spacing_mut();
        s.interact_size.x = s.interact_size.y; // square color swatch; the boxes fit their text
        s.item_spacing.x = 2.0; // between a box and its label; GAP more between variables
        let label = |ui: &mut egui::Ui, main, sub| {
            ui.add_space(GAP);
            ui.label(subscripted(ui, main, sub));
        };
        let opaque = egui::color_picker::Alpha::Opaque;
        egui::color_picker::color_edit_button_srgba(ui, &mut self.color, opaque);
        let mut redesign = None;
        let mut edited = |r: &egui::Response| {
            if r.changed() || r.drag_stopped() {
                redesign = Some(!r.dragged());
            }
        };
        let [flo, fhi] = &mut self.band;
        label(ui, "f", "lo");
        edited(&log_value(ui, flo, X_MIN..=*fhi));
        label(ui, "θ", "min");
        let theta = egui::DragValue::new(&mut self.theta)
            .range(THETA)
            .speed(0.1)
            .fixed_decimals(1)
            .custom_formatter(trimmed(1))
            .suffix("°");
        edited(&ui.add(theta));
        label(ui, "f", "hi");
        edited(&log_value(ui, fhi, *flo..=0.0));
        label(ui, "H", "max");
        let mut v = 10f64.powf(self.hmax);
        let speed = if v.is_finite() { v * 0.003 } else { 0.0 };
        let hmax = egui::DragValue::new(&mut v)
            .range(1.0..=f64::INFINITY)
            .speed(speed)
            .custom_formatter(|v, _| rounded(v, 3))
            .custom_parser(|s| match s.trim() {
                "" | "∞" | "inf" => Some(f64::INFINITY),
                s => s.parse().ok(),
            });
        let r = ui.add(hmax).on_hover_text(HMAX_TIP);
        if r.changed() {
            self.hmax = v.log10();
        }
        edited(&r);
        // Setting a filter's own taps or delay locks it, so that the sliders leave them be.  Its
        // delay can go beyond the slider's range.
        label(ui, "N", "");
        let taps = ui.add(egui::DragValue::new(&mut self.taps).range(2..=1024));
        label(ui, "t", "d");
        let delay = egui::DragValue::new(&mut self.delay)
            .range(0.0..=1024.0)
            .speed(0.01)
            .fixed_decimals(2)
            .custom_formatter(trimmed(2));
        let delay = ui.add(delay);
        for r in [taps, delay] {
            self.locked |= r.changed();
            edited(&r);
        }
        ui.add_space(GAP);
        let icon = if self.locked { "🔒" } else { "🔓" };
        ui.toggle_value(&mut self.locked, icon)
            .on_hover_text(LOCK_TIP);
        let delete = ui.button("🗑").on_hover_text("Delete this filter").clicked();
        (redesign, delete)
    }

    /// The stem plot of the coefficients, with any failure written across it.  Double-clicking it
    /// exports, and right-clicking it opens a menu.
    fn stem_plot(&self, ui: &mut egui::Ui, id: usize) -> Option<Action> {
        let stems: Vec<[f64; 2]> = (self.fir.iter().flat_map(|s| &s.h))
            .enumerate()
            .map(|(n, v)| [n as f64, *v])
            .collect();
        let x_axis = AxisHints::new_x()
            .formatter(tick)
            .label_spacing(24.0..=32.0);
        let y_axis = AxisHints::new_y()
            .formatter(tick)
            .label_spacing(12.0..=16.0);
        let stem = Plot::new(("stem", id))
            .height(110.0)
            .x_grid_spacer(stem_grid(40.0, 1.0))
            .y_grid_spacer(stem_grid(20.0, 0.0))
            .custom_x_axes(vec![x_axis])
            .custom_y_axes(vec![y_axis])
            .grid_color(GRID)
            .allow_drag(false)
            .allow_zoom(false)
            .allow_scroll(false)
            .allow_boxed_zoom(false)
            .allow_axis_zoom_drag(false)
            .allow_double_click_reset(false)
            .show(ui, |pui| {
                pui.set_plot_bounds_x(-1.0..=stems.len() as f64); // one stem spacing either side
                let zero = HLine::new("", 0.0).color(Color32::from_gray(200));
                pui.hline(zero.width(1.0));
                let stems = Points::new("h[n]", stems).stems(0.0).radius(2.0);
                pui.points(stems.color(self.ink()))
            });
        let frame = *stem.transform.frame();
        outline(ui, frame);
        let failure = match self.failure {
            Some(design::Failure::Infeasible) => Some(("infeasible", INFEASIBLE_TIP)),
            Some(design::Failure::Numerical) => Some(("solver failed", NUMERICAL_TIP)),
            _ => None,
        };
        if let Some((text, _)) = failure {
            let (center, font) = (frame.center(), egui::FontId::proportional(18.0));
            ui.painter()
                .text(center, egui::Align2::CENTER_CENTER, text, font, WARN);
        }
        // Only the current design, so that the title matches the coefficients.
        let h = (self.fir.as_ref().map(|s| &s.h)).filter(|_| !self.failed() && !self.design.busy());
        let export = || {
            let text = h?.iter().map(|v| format!("{v}\n")).collect();
            Some(Action::Export(self.label(), text))
        };
        let stem = stem
            .response
            .on_hover_text(if let Some((_, tip)) = failure {
                tip
            } else if h.is_some() {
                "Double-click to export coefficients · Right-click for menu"
            } else {
                "Coefficients can be exported once a feasible design is finished"
            });
        let mut action = stem.double_clicked().then(export).flatten();
        stem.context_menu(|ui| {
            if ui
                .add_enabled(h.is_some(), egui::Button::new("Export"))
                .clicked()
            {
                action = export();
            }
            if ui.button("Duplicate").clicked() {
                action = Some(Action::Duplicate);
            }
            if ui.button("Delete").clicked() {
                action = Some(Action::Delete);
            }
        });
        action
    }
}

/// What a stem plot's double-click or right-click menu asks for.
enum Action {
    Export(String, String), // (parameters, coefficients)
    Duplicate,
    Delete,
}

/// A draggable part of a filter's limits: on the phase plot, a top corner of the keep-out region
/// (moves f_lo or f_hi, and θ_min), a side (f_lo or f_hi) or the top edge (θ_min); on the magnitude
/// plot, the H_max line.
#[derive(Clone, Copy)]
enum Part {
    Corner(usize),
    Side(usize),
    Top,
    Hmax,
}

struct App {
    filters: Vec<Filter>,
    taps: usize, // the sliders' values, which new filters take
    delay: f64,
    x: (f64, f64), // frequency range of both plots, log10(f / Nyquist)
    dragging: Option<(usize, Part)>,
    transforms: [Option<PlotTransform>; 2], // last frame's magnitude and phase plots
    reset_view: bool,                       // refit both plots to their curves
    // Widths of the gain and phase y axes; the narrower is inset to line the plots up
    y_axes: [f32; 2],
    x_axis: f32, // height of the frequency axis under the phase plot
    refit: bool, // easing the vertical ranges to their fit after a drag
    autoscale: bool,
    export: Option<(String, String)>, // (parameters, coefficients) in the export window
    ctx: egui::Context,
}

impl App {
    fn new(cc: &eframe::CreationContext) -> Self {
        cc.egui_ctx.set_theme(egui::Theme::Dark);
        cc.egui_ctx.set_visuals_of(
            egui::Theme::Dark,
            egui::Visuals {
                panel_fill: Color32::BLACK,
                window_fill: Color32::BLACK,
                extreme_bg_color: Color32::BLACK,
                faint_bg_color: Color32::from_gray(24),
                override_text_color: Some(Color32::WHITE),
                ..egui::Visuals::dark()
            },
        );
        let mut app = App {
            filters: vec![],
            taps: 64,
            delay: 1.0,
            x: DEFAULT_X,
            dragging: None,
            transforms: [None; 2],
            reset_view: true,
            y_axes: [0.0; 2],
            x_axis: 0.0,
            refit: false,
            autoscale: true,
            export: None,
            ctx: cc.egui_ctx.clone(),
        };
        app.add(DEFAULT_BAND[1], 30.0);
        app
    }

    /// Adds a filter whose keep-out region has its top right corner at (log10 f_hi, θ_min), and the
    /// width of the newest filter's.
    fn add(&mut self, fhi: f64, theta: f64) {
        let [flo0, fhi0] = self.filters.last().map_or(DEFAULT_BAND, |f| f.band);
        self.push(Filter {
            band: [(fhi - (fhi0 - flo0)).max(X_MIN), fhi],
            theta,
            hmax: f64::INFINITY, // a limit is opt-in, per filter
            taps: self.taps,
            delay: self.delay,
            ..Default::default()
        });
    }

    /// Adds a copy of filter `i`.
    fn duplicate(&mut self, i: usize) {
        let f = &self.filters[i];
        self.push(Filter {
            band: f.band,
            theta: f.theta,
            hmax: f.hmax,
            taps: f.taps,
            delay: f.delay,
            locked: f.locked,
            ..Default::default()
        });
    }

    /// Adds a filter, in a new color, and starts its design.
    fn push(&mut self, f: Filter) {
        let color = new_color(&self.filters);
        self.filters.push(Filter { color, ..f });
        self.launch(self.filters.len() - 1, true);
    }

    fn remove(&mut self, i: usize) {
        self.filters.remove(i);
        self.dragging = None;
    }

    /// Starts filter `i`'s design, cancelling any still running, and its infinite-tap limit unless
    /// that was last designed from the same constraints.  While dragging (!fine), a limit starts
    /// only once the previous one has finished, so that it never holds up the designs.
    fn launch(&mut self, i: usize, fine: bool) {
        let f = &mut self.filters[i];
        let (spec, taps) = (f.spec(), f.taps);
        f.design.start(&self.ctx, spec, taps, false, fine);
        if f.limit_spec != Some((spec, fine)) && (fine || !f.limit_design.busy()) {
            f.limit_spec = Some((spec, fine));
            let taps = design::limit_taps(&spec, fine);
            f.limit_design.start(&self.ctx, spec, taps, true, fine);
        }
    }

    /// Takes in finished designs.
    fn receive(&mut self) {
        for f in &mut self.filters {
            match f.design.poll() {
                Some(Ok(s)) => (f.failure, f.fir, f.curve) = (None, Some(s), None),
                Some(Err(e)) => f.failure = Some(e), // keep showing the last feasible design
                None => {}
            }
            // No last-feasible fallback for the limit: a stale limit would look like the answer.
            if let Some(r) = f.limit_design.poll() {
                (f.limit, f.limit_curve) = (r.ok(), None);
            }
        }
    }

    /// Brings each filter's curves up to date with its designs and the frequency range.
    fn update_curves(&mut self) {
        let x = self.x;
        for f in &mut self.filters {
            for (s, c) in [(&f.fir, &mut f.curve), (&f.limit, &mut f.limit_curve)] {
                if let Some(s) = s
                    && c.as_ref().is_none_or(|c| c.x != x)
                {
                    *c = Some(curve(x, s));
                }
            }
        }
    }
}

/// Frequency response, of the design followed by its delay, over the plotted range `x`.  The phase
/// ends where it first reaches -180 degrees.  Infinite values (the limit's log singularities) are
/// left out.
fn curve(x: (f64, f64), s: &design::Solution) -> Curve {
    let (x0, x1) = x;
    // Near a singularity, points at a fixed small distance either side instead of wherever the grid
    // falls, so that the spike's height (and the autoscaled range) doesn't jitter as the view
    // changes.
    let singular: Vec<f64> = s.singularities().map(|w| (w / PI).log10()).collect();
    let gap = SPIKE_GAP.log10();
    let mut xs: Vec<f64> = (0..1000)
        .map(|k| x0 + (x1 - x0) * k as f64 / 999.0)
        .filter(|x| singular.iter().all(|w| (x - w).abs() > gap))
        .chain(
            singular
                .iter()
                .flat_map(|w| [w - gap, w + gap])
                .filter(|x| (x0..=x1).contains(x)),
        )
        .collect();
    xs.sort_by(f64::total_cmp);
    let (mag, mut phase): (Vec<_>, Vec<_>) = xs
        .into_iter()
        .filter_map(|x| {
            let z = s.response(10f64.powf(x) * PI);
            (z.re.is_finite() && z.im.is_finite())
                .then(|| ([x, z.norm().max(1e-12).log10()], [x, z.arg().to_degrees()]))
        })
        .unzip();
    // The phase is followed up from 0 at DC: wrapped, it jumps up a turn where it passes -180
    // degrees, and down a turn at 180.
    let (mut last, mut turns) = (0.0, 0.0);
    let mut ended = |p: f64| {
        turns += ((last - p) / 360.0).round();
        last = p;
        turns < 0.0
    };
    // Below the range, in steps of 1/64 of Nyquist or as far as the delay turns it by 180/64
    // degrees, whichever is less.
    let step = PI / (64.0 * s.delay.max(1.0));
    let mut below = (1..)
        .map(|k| k as f64 * step)
        .take_while(|w| *w < 10f64.powf(x0) * PI);
    let gone = below.any(|w| ended(s.response(w).arg().to_degrees()));
    if let Some(i) = phase.iter().position(|p| gone || ended(p[1])) {
        let b = phase.split_off(i)[0];
        if let Some(&a) = phase.last() {
            let t = (-180.0 - a[1]) / (b[1] - 360.0 - a[1]);
            phase.push([a[0] + t * (b[0] - a[0]), -180.0]);
        }
    }
    Curve {
        x,
        points: [mag, phase],
    }
}

/// A bright color for a new filter: of 360 hues, the one most different from every filter's color,
/// or the first if there are no filters.  The hues start at blue, whose opposite is orange, and
/// share a chroma; the green ones are lighter and the magenta ones darker, which keeps them apart
/// for red-green color-blind viewers too.
fn new_color(filters: &[Filter]) -> Color32 {
    let used: Vec<[f64; 3]> = filters.iter().map(|f| oklab(f.color)).collect();
    (0..360)
        .rev() // max_by keeps the last of equals, and the first hue should win
        .map(|k| {
            let hue = f64::to_radians(253.0 + k as f64);
            let lightness = 0.75 + 0.08 * (hue - f64::to_radians(150.0)).cos();
            let color = from_oklab([lightness, 0.18 * hue.cos(), 0.18 * hue.sin()]);
            let [l, a, b] = oklab(color);
            let distance = |u: &[f64; 3]| (l - u[0]).hypot(a - u[1]).hypot(b - u[2]);
            let nearest = used.iter().map(distance).fold(f64::INFINITY, f64::min);
            (nearest, color)
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// A color's OKLab coordinates (lightness, green to red, blue to yellow), in which distance is
/// perceived difference.
fn oklab(color: Color32) -> [f64; 3] {
    let [r, g, b, _] = egui::Rgba::from(color).to_array().map(f64::from);
    let l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b).cbrt();
    let m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b).cbrt();
    let s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b).cbrt();
    [
        0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
        1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
        0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s,
    ]
}

/// The color at OKLab coordinates, clamped to what the screen can show.
fn from_oklab([l, a, b]: [f64; 3]) -> Color32 {
    let [l, m, s] = [
        l + 0.3963377774 * a + 0.2158037573 * b,
        l - 0.1055613458 * a - 0.0638541728 * b,
        l - 0.0894841775 * a - 1.2914855480 * b,
    ]
    .map(|v| v.powi(3));
    let r = 4.0767416621 * l - 3.3077115913 * m + 0.2309699292 * s;
    let g = -1.2684380046 * l + 2.6097574011 * m - 0.3413193965 * s;
    let b = -0.0041960863 * l - 0.7034186147 * m + 1.7076147010 * s;
    egui::Rgba::from_rgb(r as f32, g as f32, b as f32).into()
}

/// Screen distance from `p` to a curve drawn with transform `t`.
fn curve_distance(points: &[[f64; 2]], t: &PlotTransform, p: egui::Pos2) -> f32 {
    let at = |[x, y]: [f64; 2]| t.position_from_point(&PlotPoint::new(x, y));
    points
        .windows(2)
        .map(|w| {
            let (a, b) = (at(w[0]), at(w[1]));
            let ab = b - a;
            let s = ((p - a).dot(ab) / ab.length_sq().max(f32::EPSILON)).clamp(0.0, 1.0);
            (a + s * ab).distance(p)
        })
        .fold(f32::INFINITY, f32::min)
}

/// Thins a curve so its points are at least a line width apart on screen: egui's stroke folds over
/// itself (looks thin or broken) where shorter segments turn sharply.  Each line-width column keeps
/// its extremes, in order, so fast ripple still fills its band.
fn decimate(points: &[[f64; 2]], t: &PlotTransform) -> Vec<[f64; 2]> {
    let px = |p: &[f64; 2]| t.position_from_point(&PlotPoint::new(p[0], p[1]));
    let mut out: Vec<[f64; 2]> = vec![];
    for col in points.chunk_by(|a, b| (px(a).x / WIDTH).floor() == (px(b).x / WIDTH).floor()) {
        let by_y = |&i: &usize, &j: &usize| col[i][1].total_cmp(&col[j][1]);
        let lo = (0..col.len()).min_by(by_y).unwrap();
        let hi = (0..col.len()).max_by(by_y).unwrap();
        for p in [col[lo.min(hi)], col[lo.max(hi)]] {
            if out.last().is_none_or(|q| px(q).distance(px(&p)) >= WIDTH) {
                out.push(p);
            }
        }
    }
    out
}

/// A faint fill with diagonal hatching over the plot-space rectangle [x0, x1] x [y0, y1], the
/// hatching in step with `anchor` so that it pans with the plot.  `t` is last frame's transform,
/// which sets the spacing on screen.
fn hatched(
    pui: &mut PlotUi,
    t: &PlotTransform,
    color: Color32,
    [x0, x1, y0, y1]: [f64; 4],
    anchor: [f64; 2],
) {
    let rect = vec![[x0, y0], [x0, y1], [x1, y1], [x1, y0]];
    pui.polygon(
        Polygon::new("", rect)
            .fill_color(color.gamma_multiply(0.06))
            .stroke(Stroke::NONE)
            .allow_hover(false),
    );
    let px = |x: f64, y: f64| t.position_from_point(&PlotPoint::new(x, y));
    // Screen top left and bottom right; lines x + y = c on screen rise at 45°.
    let (a, b, anchor) = (px(x0, y1), px(x1, y0), px(anchor[0], anchor[1]));
    let step = HATCH * std::f32::consts::SQRT_2;
    let c0 = anchor.x + anchor.y;
    let mut c = c0 + ((a.x + a.y - c0) / step).ceil() * step;
    while c <= b.x + b.y {
        let at = |x: f32| t.value_from_position(egui::pos2(x, c - x));
        let (s, e) = (at((c - b.y).max(a.x)), at((c - a.y).min(b.x)));
        let line = Line::new("", vec![[s.x, s.y], [e.x, e.y]]).color(color.gamma_multiply(0.35));
        pui.line(line.width(1.0).allow_hover(false));
        c += step;
    }
}

/// A filter's H_max line (on plot 0) or phase keep-out region (on plot 1), hatched and outlined,
/// clipped to the view `t`.
fn draw_limits(pui: &mut PlotUi, t: &PlotTransform, f: &Filter, k: usize) {
    let ([left, bottom], [right, top]) = (t.bounds().min(), t.bounds().max());
    let edge = |pui: &mut PlotUi, points: Vec<[f64; 2]>| {
        let line = Line::new("", points).color(f.color);
        pui.line(line.width(1.0).allow_hover(false))
    };
    if k == 0 && (bottom..=top).contains(&f.hmax) {
        let y = t.position_from_point(&PlotPoint::new(left, f.hmax)).y - CEILING_BAND;
        let band = t.value_from_position(egui::pos2(0.0, y)).y.min(top);
        hatched(pui, t, f.color, [left, right, f.hmax, band], [0.0, f.hmax]);
        edge(pui, vec![[left, f.hmax], [right, f.hmax]]);
    }
    let [flo, fhi] = f.band;
    let (x0, x1, y1) = (flo.max(left), fhi.min(right), f.theta.min(top));
    if k == 1 && x0 < x1 && bottom < y1 {
        hatched(pui, t, f.color, [x0, x1, bottom, y1], [flo, f.theta]);
        if f.theta <= top {
            edge(pui, vec![[x0, y1], [x1, y1]]);
        }
        for x in [flo, fhi] {
            if (left..=right).contains(&x) {
                edge(pui, vec![[x, bottom], [x, y1]]);
            }
        }
    }
}

/// The frequency range for Reset view: up to Nyquist, and down to a little below where the lowest
/// filter's response departs from unity by 10% more than it does at DC.
fn fit_x(filters: &[Filter]) -> (f64, f64) {
    let x0 = filters
        .iter()
        .map(|f| {
            let Some(s) = &f.fir else {
                return f.band[0] - 1.0;
            };
            let tol = 0.1 + (s.response(0.0) - 1.0).norm();
            let flat = |x: f64| (s.response(10f64.powf(x) * PI) - 1.0).norm() <= tol;
            let mut x = f.band[0];
            while x > X_MIN && !flat(x) {
                x -= 0.02;
            }
            x - 0.25
        })
        .reduce(f64::min);
    x0.map_or(DEFAULT_X, |x0| clamp_x((x0, 0.0)))
}

/// Keeps a frequency range within [X_MIN, 0] (0 = Nyquist), preserving its width.
fn clamp_x((x0, x1): (f64, f64)) -> (f64, f64) {
    let w = (x1 - x0).clamp(1e-3, -X_MIN);
    let x1 = x1.clamp(X_MIN + w, 0.0);
    (x1 - w, x1)
}

/// Grid for a log10 axis.  Levels of mantissas per decade, coarse to fine: 1 → 1, 2, 5 → 1..9 →
/// 1, 1.5, … → 1, 1.1, …  Each mark's step_size (which sets its fade and label visibility) is the
/// smallest gap within its coarsest level, so a level's labels appear together.
fn log_grid(input: GridInput) -> Vec<GridMark> {
    let fine = [1.0, 0.5, 0.1, 0.05, 0.01, 0.005, 0.001].map(|u: f64| {
        let mantissas = (0..(9.0 / u).round() as usize)
            .map(|k| 1.0 + k as f64 * u)
            .collect();
        ((10.0 / (10.0 - u)).log10(), mantissas)
    });
    let levels = [(1.0, vec![1.0]), (2f64.log10(), vec![1.0, 2.0, 5.0])]
        .into_iter()
        .chain(fine);
    let mut marks = vec![];
    for (gap, mantissas) in levels.take_while(|(gap, _)| *gap >= input.base_step_size) {
        for d in input.bounds.0.floor() as i32..=input.bounds.1.ceil() as i32 {
            for m in &mantissas {
                add_mark(&mut marks, d as f64 + m.log10(), gap, input.bounds);
            }
        }
    }
    marks
}

/// Grid for a stem plot axis: a single level, the finest 1-2-5 step of at least `min_step` that is
/// at least `min_px` apart (base_step_size spans egui_plot's default 8 px), so labels neither crowd
/// nor vanish.
fn stem_grid(min_px: f64, min_step: f64) -> impl Fn(GridInput) -> Vec<GridMark> {
    move |input| {
        let step = (-8..=4)
            .flat_map(|e| [1.0, 2.0, 5.0].map(|m| m * 10f64.powi(e)))
            .find(|s| *s >= min_step && *s >= input.base_step_size * min_px / 8.0)
            .unwrap_or(1e5);
        let (lo, hi) = input.bounds;
        ((lo / step).ceil() as i64..=(hi / step).floor() as i64)
            .map(|k| GridMark {
                value: k as f64 * step,
                step_size: step,
            })
            .collect()
    }
}

/// The white outline of a plot's frame.
fn outline(ui: &egui::Ui, frame: egui::Rect) {
    ui.painter().rect_stroke(
        frame,
        0.0,
        egui::Stroke::new(1.5, Color32::WHITE),
        egui::StrokeKind::Middle,
    );
}

/// Tick label with as many decimals as its step needs (egui_plot's default rounds 0.05 to "0.1").
fn tick(m: GridMark, _: &RangeInclusive<f64>) -> String {
    let decimals = (-m.step_size.log10() - 1e-9).ceil().max(0.0) as usize;
    format!(
        "{:.*}",
        decimals,
        (m.value / m.step_size).round() * m.step_size + 0.0
    )
}

/// A box editing 10^log_v, for log_v in `range`; dragging scales the value.
fn log_value(ui: &mut egui::Ui, log_v: &mut f64, range: RangeInclusive<f64>) -> egui::Response {
    let mut v = 10f64.powf(*log_v);
    let r = ui.add(
        egui::DragValue::new(&mut v)
            .range(10f64.powf(*range.start())..=10f64.powf(*range.end()))
            .speed(10f64.powf(*log_v) * 0.003)
            .custom_formatter(|v, _| rounded(v, 3)),
    );
    if r.changed() {
        *log_v = v.log10();
    }
    r
}

/// Body text "main sub=", with `sub` as a subscript.
fn subscripted(ui: &egui::Ui, main: &str, sub: &str) -> egui::text::LayoutJob {
    let font = egui::TextStyle::Body.resolve(ui.style());
    let normal = egui::TextFormat::simple(font.clone(), ui.visuals().text_color());
    let small = egui::TextFormat {
        font_id: egui::FontId::new(font.size * 0.7, font.family),
        valign: Align::BOTTOM,
        ..normal.clone()
    };
    let mut job = egui::text::LayoutJob::default();
    job.append(main, 0.0, normal.clone());
    job.append(sub, 0.0, small);
    job.append("=", 1.0, normal);
    job
}

/// Adds a grid mark unless it is out of range or a coarser level already has it.
fn add_mark(marks: &mut Vec<GridMark>, value: f64, step_size: f64, (lo, hi): (f64, f64)) {
    if (lo..=hi).contains(&value)
        && !marks
            .iter()
            .any(|m| (m.value - value).abs() < 1e-9 * step_size)
    {
        marks.push(GridMark { value, step_size });
    }
}

/// Formats 10^v to 4 significant digits.
fn exp10(v: f64) -> String {
    rounded(10f64.powf(v), 4)
}

/// Formats `x` to `digits` significant digits: 0.015, 3, 1e-6, ∞.
fn rounded(x: f64, digits: usize) -> String {
    let x: f64 = format!("{:.*e}", digits - 1, x).parse().unwrap();
    if x.is_infinite() {
        "∞".into()
    } else if (1e-4..1e5).contains(&x) {
        format!("{x}")
    } else {
        format!("{x:e}")
    }
}

/// A box's number formatter: up to `decimals` decimals, without trailing zeros.
fn trimmed(decimals: usize) -> impl Fn(f64, RangeInclusive<usize>) -> String {
    move |v, _| egui::emath::format_with_decimals_in_range(v, 0..=decimals)
}

/// Hover label: curve name (if near one), frequency, and the vertical value.
fn hover(value: impl Fn(f64) -> String) -> impl Fn(&HoverPosition) -> Option<String> {
    move |pos| {
        let (name, p) = match *pos {
            HoverPosition::NearDataPoint {
                plot_name,
                position,
                ..
            } => (plot_name, position),
            HoverPosition::Elsewhere { position } => ("", position),
        };
        Some(
            format!("{name}\nf = {}\n{}", exp10(p.x), value(p.y))
                .trim_start()
                .to_string(),
        )
    }
}

impl App {
    /// The limits' parts within reach of `p` on plot `k`, drawn with `t`, in the order a press
    /// picks them: H_max lines on the gain plot; on the phase plot every filter's corners, then
    /// its sides and top edges.
    fn parts_at(&self, k: usize, t: &PlotTransform, p: egui::Pos2) -> Vec<(usize, Part)> {
        let at = |x: f64, y: f64| t.position_from_point(&PlotPoint::new(x, y));
        let filters = self.filters.iter().enumerate();
        if k == 0 {
            let near = |f: &Filter| f.hmax.is_finite() && (at(0.0, f.hmax).y - p.y).abs() < 5.0;
            return filters
                .filter(|(_, f)| near(f))
                .map(|(i, _)| (i, Part::Hmax))
                .collect();
        }
        let corners = filters.clone().flat_map(|(i, f)| {
            (0..2)
                .filter(move |&k| at(f.band[k], f.theta).distance(p) < 10.0)
                .map(move |k| (i, Part::Corner(k)))
        });
        let edges = filters.filter_map(|(i, f)| {
            let (x, top) = (f.band.map(|v| at(v, f.theta).x), at(0.0, f.theta).y);
            let side = (0..2)
                .find(|&k| (p.x - x[k]).abs() < 5.0 && p.y > top)
                .map(Part::Side);
            let edge = (x[0] < p.x && p.x < x[1] && (p.y - top).abs() < 5.0).then_some(Part::Top);
            Some((i, side.or(edge)?))
        });
        corners.chain(edges).collect()
    }

    /// Each filter whose curve on plot `k`, drawn with `t`, passes within reach of `p`, with its
    /// distance.
    fn curves_at(&self, k: usize, t: &PlotTransform, p: egui::Pos2) -> Vec<(usize, f32)> {
        (self.filters.iter().enumerate())
            .filter_map(|(i, f)| {
                let d = curve_distance(&f.curve.as_ref()?.points[k], t, p);
                (d < 6.0).then_some((i, d))
            })
            .collect()
    }

    /// Applies a slider's change to every unlocked filter.
    fn set_unlocked(&mut self, slider: &egui::Response, set: impl Fn(&mut Filter)) {
        if slider.changed() || slider.drag_stopped() {
            for i in 0..self.filters.len() {
                if !self.filters[i].locked {
                    set(&mut self.filters[i]);
                    self.launch(i, !slider.dragged());
                }
            }
        }
    }

    /// The taps and delay sliders, view buttons and help line.
    fn controls(&mut self, ui: &mut egui::Ui) {
        let ctx = &self.ctx.clone();
        egui::Panel::bottom("controls").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 2.0; // as in a filter's row of boxes
                ui.label("Taps");
                ui.with_layout(Layout::right_to_left(Align::Center), |ui| {
                    if ui.button("Reset view").clicked() {
                        (self.x, self.reset_view) = (fit_x(&self.filters), true);
                        ctx.request_repaint();
                    }
                    ui.toggle_value(&mut self.autoscale, "Autoscale");
                    ui.add_space(GAP);
                    ui.with_layout(Layout::left_to_right(Align::Center), |ui| {
                        // The sliders share the width, the taps slider twice as wide as the
                        // delay's.
                        let label = egui::WidgetText::from("Delay");
                        let label =
                            label.into_galley(ui, None, f32::INFINITY, egui::TextStyle::Body);
                        let s = ui.spacing();
                        let fixed =
                            label.size().x + GAP + 2.0 * s.interact_size.x + 5.0 * s.item_spacing.x;
                        let third = (ui.available_width() - fixed) / 3.0;
                        ui.spacing_mut().slider_width = 2.0 * third;
                        let taps = egui::Slider::new(&mut self.taps, 2..=1024).logarithmic(true);
                        let (r, taps) = (ui.add(taps), self.taps);
                        self.set_unlocked(&r, |f| f.taps = taps);
                        ui.add_space(GAP);
                        ui.label(label);
                        ui.spacing_mut().slider_width = third;
                        let delay = egui::Slider::new(&mut self.delay, DELAY)
                            .fixed_decimals(2)
                            .custom_formatter(trimmed(2));
                        let (r, delay) = (ui.add(delay), self.delay);
                        self.set_unlocked(&r, |f| f.delay = delay);
                    });
                });
            });
            ui.add(egui::Label::new(egui::RichText::new(HELP).weak()).wrap());
        });
    }

    /// Each filter's parameters and stem plot.  Returns the panel's area.
    fn filters_panel(&mut self, ui: &mut egui::Ui) -> egui::Rect {
        let rows = |ui: &mut egui::Ui| {
            let (mut duplicate, mut delete) = (None, None);
            for i in 0..self.filters.len() {
                let f = &mut self.filters[i];
                let (redesign, deleted) = ui.horizontal_wrapped(|ui| f.edit(ui)).inner;
                match f.stem_plot(ui, i) {
                    Some(Action::Export(title, text)) => self.export = Some((title, text)),
                    Some(Action::Duplicate) => duplicate = Some(i),
                    Some(Action::Delete) => delete = Some(i),
                    None => {}
                }
                if let Some(fine) = redesign {
                    self.launch(i, fine);
                }
                if deleted {
                    delete = Some(i);
                }
                ui.separator();
            }
            if let Some(i) = duplicate {
                self.duplicate(i);
            }
            if let Some(i) = delete {
                self.remove(i);
            }
        };
        let panel = egui::Panel::right("filters")
            .resizable(true)
            .default_size(600.0);
        (panel.show(ui, |ui| egui::ScrollArea::vertical().show(ui, rows)))
            .response
            .rect
    }

    /// Filters whose design or limit has been pending a while, counted in an overlay at the bottom
    /// right of the stem area so that it never moves anything else.
    fn spinner(&self, area: egui::Rect) {
        let ctx = &self.ctx;
        let now = ctx.input(|i| i.time);
        let mut busy = 0;
        for f in &self.filters {
            let waited = [&f.design, &f.limit_design]
                .iter()
                .filter(|t| t.busy())
                .map(|t| now - t.started)
                .fold(f64::MIN, f64::max);
            if waited >= SPINNER_DELAY {
                busy += 1;
            } else if waited >= 0.0 {
                ctx.request_repaint_after_secs((SPINNER_DELAY - waited) as f32);
            }
        }
        if busy > 0 {
            let corner = area.right_bottom() - Vec2::splat(8.0);
            egui::Area::new(egui::Id::unique("designing"))
                .order(egui::Order::Foreground)
                .interactable(false)
                .pivot(egui::Align2::RIGHT_BOTTOM)
                .fixed_pos(corner)
                .show(ctx, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(format!("designing {busy}"));
                        ui.spinner();
                    })
                });
        }
    }

    fn export_window(&mut self) {
        let ctx = &self.ctx.clone();
        if let Some((title, text)) = &self.export {
            let mut open = true;
            egui::Window::new("Coefficients")
                .open(&mut open)
                .default_height(400.0)
                .show(ctx, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(title);
                        if ui.button("Copy").clicked() {
                            ctx.copy_text(text.clone());
                        }
                    });
                    egui::ScrollArea::vertical().show(ui, |ui| {
                        ui.add(
                            egui::TextEdit::multiline(&mut text.as_str())
                                .code_editor()
                                .desired_width(f32::INFINITY),
                        );
                    });
                });
            if !open {
                self.export = None;
            }
        }
    }

    /// The gain and phase plots, with their shared frequency range and vertical fit or zoom, then
    /// (in `interact`) dragging and clicks on them.
    fn plots(&mut self, ui: &mut egui::Ui, pointer: Option<egui::Pos2>, zoom_y: f32) {
        let ctx = &self.ctx.clone();
        // The gain plot sits directly on the phase plot, which carries the shared frequency
        // axis.
        ui.spacing_mut().item_spacing.y = 0.0;
        let height = ((ui.available_height() - self.x_axis) / 2.0).max(1.0);
        // A y axis, leaving out tick labels within `clear` px of the bottom, so that the gain
        // plot's labels stay clear of the phase plot's top one (often 90°).
        let y_axis = |label: &str, format: fn(f64) -> String, clear: f32| {
            let clear = (clear / height) as f64;
            vec![
                AxisHints::new_y()
                    .label(label)
                    .formatter(move |m, r| {
                        let (lo, hi) = (*r.start(), *r.end());
                        if m.value - lo < clear * (hi - lo) {
                            String::new()
                        } else {
                            format(m.value)
                        }
                    })
                    .label_spacing(16.0..=20.0),
            ]
        };
        // After the controls, which can change the frequency range.
        self.update_curves();
        let (x, reset, autoscale) = (self.x, self.reset_view, self.autoscale);
        // Hold the vertical ranges still while a dot is dragged; they refit on release.
        let fit_y = autoscale && self.dragging.is_none();
        let refit = self.refit && !reset;
        let mut settling = false;

        // The limit (filter, part) under the pointer, hit-tested against last frame's plots.
        let hit = pointer.and_then(|p| {
            let k = (0..2).find(|&k| self.transforms[k].is_some_and(|t| t.frame().contains(p)))?;
            self.parts_at(k, &self.transforms[k]?, p).first().copied()
        });
        let movable = hit.filter(|&(i, _)| !self.filters[i].locked);
        if ctx.input(|i| i.pointer.primary_pressed()) {
            self.dragging = movable;
        }

        let pan = self.dragging.is_none() && movable.is_none();
        let plot = |id: &str, height: f32| {
            Plot::new(id)
                .height(height)
                .link_cursor(egui::Id::unique("bode"), [true, false])
                .x_grid_spacer(log_grid)
                .grid_color(GRID)
                .allow_scroll(false)
                .allow_zoom(false)
                .allow_double_click_reset(false)
                .allow_drag([pan, pan && !autoscale])
                .allow_axis_zoom_drag([true, !autoscale])
        };
        // Sets plot k's view (shared frequency range, then vertical fit, reset or zoom) and
        // draws every filter's curve on it, and on the phase plot its keep-out region and
        // corners.
        let filters = &self.filters;
        let mut draw = |pui: &mut PlotUi, k: usize, default: (f64, f64)| {
            let t = *pui.transform();
            pui.set_plot_bounds_x(x.0..=x.1);
            let curves = filters
                .iter()
                .flat_map(|f| [f.curve.as_ref(), f.limit_curve.as_ref()])
                .flatten()
                .flat_map(|c| c.points[k].iter().copied());
            // The limits too, so they can always be grabbed.
            let limits = filters.iter().flat_map(|f| {
                if k == 0 {
                    f.hmax
                        .is_finite()
                        .then_some([x.0, f.hmax])
                        .into_iter()
                        .collect()
                } else {
                    f.corners().to_vec()
                }
            });
            // Fit leaving 10% of the plot height clear above and below, then on the phase plot
            // widen to 0 to 90 degrees (with no margin of its own) and stop at -180.
            let (lo, hi) = curves
                .chain(limits)
                .fold((f64::MAX, f64::MIN), |(lo, hi), p| {
                    (lo.min(p[1]), hi.max(p[1]))
                });
            let margin = (hi - lo).max(1e-3) / 8.0;
            let (lo, hi) = (lo - margin, hi + margin);
            let (lo, hi) = if k == 1 {
                (lo.clamp(-180.0, 0.0), hi.max(90.0))
            } else {
                (lo, hi)
            };
            // Reset fits at once (or to `default` with nothing to fit); autoscale eases in
            // after a drag. The animations follow the view all the time, so that an easing
            // starts from where it is.
            let fit = (lo <= hi).then_some((lo, hi));
            let view = if reset {
                Some(fit.unwrap_or(default))
            } else {
                fit.filter(|_| fit_y)
            };
            let b = pui.plot_bounds();
            let (lo, hi) = view.unwrap_or((b.min()[1], b.max()[1]));
            let time = if refit && view.is_some() {
                REFIT_TIME
            } else {
                0.0
            };
            let mut ease = |end: usize, v: f64| {
                let eased =
                    ctx.animate_value_with_time(egui::Id::unique(("view", k, end)), v as f32, time);
                if eased == v as f32 {
                    v
                } else {
                    settling = true;
                    eased as f64
                }
            };
            let (mut lo, mut hi) = (ease(0, lo), ease(1, hi));
            let zoomed = pui.response().hovered() && zoom_y != 1.0;
            if let (true, Some(c)) = (zoomed, pui.pointer_coordinate()) {
                let z = zoom_y as f64;
                (lo, hi) = (c.y + (lo - c.y) / z, c.y + (hi - c.y) / z);
            }
            // The phase plot never shows below -180 degrees, where every trace has ended.
            if k == 1 && lo < -180.0 {
                (lo, hi) = (-180.0, hi - 180.0 - lo);
            }
            pui.set_plot_bounds_y(lo..=hi);
            for f in filters {
                draw_limits(pui, &t, f, k);
            }
            for f in filters {
                if let Some(c) = &f.limit_curve {
                    pui.line(
                        Line::new("infinite-tap limit", decimate(&c.points[k], &t))
                            .color(f.color)
                            .width(1.0)
                            .style(LineStyle::Dotted { spacing: 4.0 })
                            .allow_band(false),
                    );
                }
            }
            for f in filters {
                if let Some(c) = &f.curve {
                    pui.line(
                        Line::new(f.label(), decimate(&c.points[k], &t))
                            .color(f.ink())
                            .width(WIDTH)
                            .allow_band(false),
                    );
                }
            }
            if k == 1 {
                for f in filters {
                    let dots = Points::new("", f.corners().to_vec())
                        .radius(6.0)
                        .color(f.color);
                    pui.points(dots.filled(!f.failed()));
                }
            }
            t
        };

        // Each plot inset by how much narrower its y axis was than the other's last frame.
        let widest = self.y_axes[0].max(self.y_axes[1]);
        let inset = self.y_axes.map(|w| widest - w);
        let row = |ui: &mut egui::Ui, k: usize| {
            ui.spacing_mut().item_spacing.x = 0.0;
            ui.add_space(inset[k]);
        };
        let magnitude = ui.horizontal(|ui| {
            row(ui, 0);
            plot("magnitude", height)
                .custom_x_axes(vec![])
                .y_grid_spacer(log_grid)
                .custom_y_axes(y_axis("Gain", exp10, 16.0))
                .label_formatter(hover(|y| format!("|H| = {}", exp10(y))))
                .show(ui, |pui| draw(pui, 0, (-1.0, 1.0)))
        });
        let phase = ui.horizontal(|ui| {
            row(ui, 1);
            plot("phase", height + self.x_axis)
                .custom_x_axes(vec![
                    AxisHints::new_x()
                        .label("Fraction of Nyquist frequency")
                        .formatter(|m, _| exp10(m.value))
                        .label_spacing(28.0..=35.0),
                ])
                // Degree steps, coarsest first; finer steps appear as they spread out.
                .y_grid_spacer(|input| {
                    let steps = [
                        36e4, 18e4, 72e3, 36e3, 18e3, 7200.0, 3600.0, 1800.0, 720.0, 360.0, 180.0,
                        90.0, 30.0, 10.0, 5.0, 1.0, 0.5, 0.1, 0.05, 0.01,
                    ];
                    let mut marks = vec![];
                    for step in steps.into_iter().take_while(|s| *s >= input.base_step_size) {
                        for k in (input.bounds.0 / step).ceil() as i64
                            ..=(input.bounds.1 / step).floor() as i64
                        {
                            add_mark(&mut marks, k as f64 * step, step, input.bounds);
                        }
                    }
                    marks
                })
                .custom_y_axes(y_axis(
                    "Phase",
                    |v| format!("{}°", (v * 1e6).round() / 1e6 + 0.0),
                    0.0,
                ))
                .label_formatter(hover(|y| format!("phase = {y:.1}°")))
                .show(ui, |pui| draw(pui, 1, (-90.0, 90.0)))
        });
        let plots = [magnitude.inner, phase.inner];
        // A drag moves the view after `draw` has set it.  If that took the phase plot below -180
        // degrees, do the frame again, without the drag, instead of showing it.
        if plots[1].transform.bounds().min()[1] < -180.0 {
            ctx.request_discard("phase plot below -180 degrees");
        }
        // Next frame's axis sizes, from this frame's layout: each y axis's width, and how much
        // taller the phase plot is for its frequency axis.
        let frames = plots.each_ref().map(|r| *r.transform.frame());
        let y_axes = [0, 1].map(|k| frames[k].left() - ui.max_rect().left() - inset[k]);
        let x_axis = height + self.x_axis - frames[1].height();
        if (y_axes, x_axis) != (self.y_axes, self.x_axis) {
            (self.y_axes, self.x_axis) = (y_axes, x_axis);
            ctx.request_repaint();
        }
        for f in frames {
            outline(ui, f);
        }
        // After the plots, which set a crosshair while hovered.
        if let Some((_, part)) = self.dragging.or(movable) {
            ctx.set_cursor_icon(match part {
                Part::Corner(_) => CursorIcon::Move,
                Part::Side(_) => CursorIcon::ResizeHorizontal,
                Part::Top | Part::Hmax => CursorIcon::ResizeVertical,
            });
        }
        // Repaint if a plot's curves were thinned with a transform (last frame's) other than
        // its final one.
        if plots.iter().any(|r| {
            r.inner.bounds() != r.transform.bounds() || r.inner.frame() != r.transform.frame()
        }) {
            ctx.request_repaint();
        }
        self.transforms = plots.each_ref().map(|r| Some(r.transform));
        self.reset_view &= !reset;
        // Until the designs from the release are in and the ranges have reached their fit.
        self.refit &= settling || self.filters.iter().any(|f| f.design.busy());

        // Take up panning or box zoom from whichever plot did it.
        if let Some(b) = plots
            .iter()
            .map(|r| r.transform.bounds().range_x())
            .find(|b| (*b.start(), *b.end()) != x)
        {
            self.x = clamp_x((*b.start(), *b.end()));
            ctx.request_repaint();
        }

        self.interact(&plots, pointer, hit);
    }

    /// Dragging and clicks on the plots just shown.  `hit` is the limit under the pointer.
    fn interact(
        &mut self,
        plots: &[PlotResponse<PlotTransform>; 2],
        pointer: Option<egui::Pos2>,
        hit: Option<(usize, Part)>,
    ) {
        let ctx = &self.ctx.clone();
        let (released, moved) = ctx.input(|i| {
            let p = &i.pointer;
            (p.primary_released(), p.delta() != Vec2::ZERO)
        });
        let at = |k: usize| pointer.map(|p| plots[k].transform.value_from_position(p));
        let target = self
            .dragging
            .and_then(|(i, part)| Some((i, part, at(if let Part::Hmax = part { 0 } else { 1 })?)));
        if let (Some((i, part, p)), true) = (target, moved) {
            let f = &mut self.filters[i];
            if let Part::Hmax = part {
                f.hmax = p.y.clamp(*HMAX.start(), *HMAX.end());
            }
            if let Part::Corner(k) | Part::Side(k) = part {
                // f_lo stays at or below f_hi.
                let (lo, hi) = if k == 0 {
                    (X_MIN, f.band[1])
                } else {
                    (f.band[0], 0.0)
                };
                f.band[k] = p.x.clamp(lo, hi);
            }
            if let Part::Corner(_) | Part::Top = part {
                f.theta = p.y.clamp(*THETA.start(), *THETA.end());
            }
            self.launch(i, false);
        }
        if released && let Some((i, _)) = self.dragging.take() {
            self.launch(i, true);
            self.refit = true;
            ctx.request_repaint();
        }
        if let (true, None, Some(p)) = (plots[1].response.double_clicked(), hit, at(1))
            && THETA.contains(&p.y)
        {
            self.add(p.x.min(0.0), p.y);
        }
        // Right-click deletes the filter whose curve or corner it is on, or removes the H_max
        // limit whose line it is on; with more than one of those in reach it does nothing.
        if let (Some(k), Some(p)) = (
            (0..2).find(|&k| plots[k].response.secondary_clicked()),
            pointer,
        ) {
            let t = &plots[k].transform;
            // (filter, whether to delete it rather than its H_max limit)
            let mut targets: Vec<(usize, bool)> = (self.parts_at(k, t, p).into_iter())
                .filter_map(|(i, part)| match part {
                    Part::Hmax => Some((i, false)),
                    Part::Corner(_) => Some((i, true)),
                    _ => None,
                })
                .chain(self.curves_at(k, t, p).into_iter().map(|(i, _)| (i, true)))
                .collect();
            targets.sort();
            targets.dedup();
            if let [(i, delete)] = targets[..] {
                if delete {
                    self.remove(i);
                } else {
                    self.filters[i].hmax = f64::INFINITY;
                    self.dragging = None;
                    self.launch(i, true);
                }
            }
        }
        // Double-clicking a magnitude curve sets that filter's H_max to its gain there.
        if let (true, None, Some(p)) = (plots[0].response.double_clicked(), hit, pointer) {
            let t = &plots[0].transform;
            let nearest = (self.curves_at(0, t, p).into_iter()).min_by(|a, b| a.1.total_cmp(&b.1));
            if let Some((i, _)) = nearest
                && let Some(s) = &self.filters[i].fir
            {
                let w = 10f64.powf(t.value_from_position(p).x) * PI;
                let level = s.response(w).norm().log10();
                self.filters[i].hmax = level.clamp(*HMAX.start(), *HMAX.end());
                self.launch(i, true);
            }
        }
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = &ui.ctx().clone();
        self.receive();
        // The pointer, unless a window or popup covers the plots.
        let pointer = ctx.input(|i| i.pointer.interact_pos()).filter(|p| {
            ctx.layer_id_at(*p)
                .is_some_and(|l| l.order == egui::Order::Background)
        });
        // The wheel zooms frequency about the cursor, or with Shift (autoscale off) the vertical
        // axis.
        let (scroll, pinch, shift) =
            ctx.input(|i| (i.smooth_scroll_delta, i.zoom_delta(), i.modifiers.shift));
        let zoom = pinch * ((scroll.x + scroll.y) * 0.003).exp();
        let vertical = shift && !self.autoscale;
        let hovered = self
            .transforms
            .iter()
            .flatten()
            .find(|t| pointer.is_some_and(|p| t.frame().contains(p)));
        if let (Some(t), Some(p), true) = (hovered, pointer, zoom != 1.0 && !vertical) {
            let (c, z) = (t.value_from_position(p).x, zoom as f64);
            self.x = clamp_x((c + (self.x.0 - c) / z, c + (self.x.1 - c) / z));
        }
        let zoom_y = if vertical { zoom } else { 1.0 };
        self.controls(ui);
        let stems = self.filters_panel(ui);
        self.spinner(stems);
        self.export_window();
        egui::CentralPanel::default().show(ui, |ui| self.plots(ui, pointer, zoom_y));
    }
}

fn main() -> eframe::Result {
    eframe::run_native(
        "PD filter explorer",
        eframe::NativeOptions {
            viewport: egui::ViewportBuilder::default().with_inner_size([1280.0, 800.0]),
            ..Default::default()
        },
        Box::new(|cc| Ok(Box::new(App::new(cc)))),
    )
}
