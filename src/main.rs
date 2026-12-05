//! Interactive design-space explorer for minimum-energy FIR proportional-derivative filters.
//!
//! Each filter has Re H >= 1 below f_c, and from f_c up is robustly stable: |1 + G H| >= sin θ for
//! every plant G with Im G < 0 and |G| < 1 / (J f²).  That holds a response's phase to θ or more
//! (the cone) until its gain has come down to nearly (1 - sin θ) J f², and frees it when the gain
//! is within that (the disc).  Between the two is the fillet, which each plot shades: the
//! magnitude plot from the disc's radius, where the band is brightest, up to the gain at which the
//! cone's edge takes over, and the phase plot from θ, where it is brightest, down to 0°, from the
//! handle at (f_c, θ) to Nyquist.  Optionally |H| <= H_max, a hatched line on the magnitude plot.
//! The gain floor, stability and the plotted phase are of the filter followed by its delay.  Each
//! filter is drawn with its infinite-tap limit, dotted.  The taps and delay sliders set every
//! unlocked filter.  The problem itself is shown under the filters, typeset.

mod design;
mod panel;
// What differs between the desktop and a browser: how the app starts, and what makes its designs.
#[cfg_attr(not(target_arch = "wasm32"), path = "native.rs")]
#[cfg_attr(target_arch = "wasm32", path = "web.rs")]
mod platform;
mod plots;
mod task;

use eframe::egui::{self, Align, Color32, Layout};
use egui_plot::{HLine, PlotTransform};
use std::f64::consts::PI;
use std::ops::RangeInclusive;
use task::Task;

const X_MIN: f64 = -8.0; // plotted frequencies span 10^X_MIN .. 1 times Nyquist
const DEFAULT_X: (f64, f64) = (-3.0, 0.0);
const DEFAULT_FC: f64 = -2.0; // log10 f_c of the starting filter
// How far above f_c the disc's radius is 1, in decades, for the starting filter: 5 times.
const DEFAULT_REACH: f64 = 0.6989700043360187;
const J: RangeInclusive<f64> = -4.0..=20.0; // range of log10 J
const THETA: RangeInclusive<f64> = 0.5..=89.5;
const DELAY: RangeInclusive<f64> = 0.0..=2.0; // the delay slider's range, in samples
const GRID: Color32 = Color32::from_gray(140);
const SPIKE_GAP: f64 = 1.003; // frequency ratio from a singularity to its nearest plotted points
const GAP: f32 = 8.0; // extra space between variables in a row of controls
// The help line at the bottom of the window.
const HELP: &str = "Double-click in phase plot for new filter · Double-click on magnitude for \
    magnitude limit · Right-click to delete · Left-drag to pan · Right-drag to zoom to box";

type Design = Result<design::Solution, design::Failure>;

#[derive(Default)]
struct Filter {
    fc: f64,    // log10 f_c, relative to Nyquist
    theta: f64, // θ in degrees
    j: f64,     // log10 J
    hmax: f64,  // log10 H_max; infinite (as a new filter has it, and fastest) for no limit
    color: Color32,
    taps: usize,
    delay: f64,   // in samples
    locked: bool, // ignores the sliders, and its limits can't be dragged
    design: Task,
    failure: Option<design::Failure>, // of the newest design; `fir` is then the last feasible one
    fir: Option<design::Solution>,
    stale: bool, // `fir` is not the design for these constraints, which failed or is slow
    curve: Option<Curve>,
    limit_design: Task,
    limit_spec: Option<(design::Spec, bool)>, // the newest limit's constraints and grid density
    limit: Option<design::Solution>,          // the infinite-tap limit, or None while there is none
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
        design::Spec {
            wc: 10f64.powf(self.fc) * PI,
            theta: self.theta.to_radians(),
            j: 10f64.powf(self.j),
            hmax: 10f64.powf(self.hmax),
            delay: self.delay,
        }
    }

    /// The filter's color, faded while its curves and stems are a stale (last feasible) design.
    fn ink(&self) -> Color32 {
        if self.stale {
            self.color.gamma_multiply(0.35)
        } else {
            self.color
        }
    }

    /// The point of the fillet a fraction `t` of the way from the cone's edge to the disc's: log10
    /// of its gain at log10 f = x, and its phase in degrees.
    fn fillet(&self, t: f64, x: f64) -> [f64; 2] {
        let z = design::fillet(self.theta.to_radians(), t);
        [z.norm().log10() + self.j + 2.0 * x, z.arg().to_degrees()]
    }

    /// log10 of the disc's radius (1 - sin θ) J f² at log10 f = x, where the fillet ends: the
    /// bright edge of the band on the magnitude plot.
    fn disc(&self, x: f64) -> f64 {
        self.fillet(1.0, x)[0]
    }

    /// How far above f_c the disc's radius is 1, in decades.
    fn reach(&self) -> f64 {
        -self.disc(self.fc) / 2.0
    }

    /// Starts the infinite-tap limit for the filter's constraints, unless the newest one is for
    /// them already and as fine: the taps do not come into it.  While dragging (!fine), a limit
    /// starts only once the previous one has finished, so that it never holds up the designs.
    fn launch_limit(&mut self, ctx: &egui::Context, fine: bool) {
        let spec = self.spec();
        let made = (self.limit_spec).is_some_and(|(made, was)| made == spec && was >= fine);
        if !made && (fine || !self.limit_design.busy()) {
            self.limit_spec = Some((spec, fine));
            let taps = design::limit_taps(&spec, fine);
            self.limit_design.start(ctx, spec, taps, true, fine);
        }
    }

    fn label(&self) -> String {
        if self.stale {
            return "last feasible design".into();
        }
        format!(
            "fc = {}, θ = {:.1}°, J = {}, Hmax = {}, N = {}, td = {}",
            exp10(self.fc),
            self.theta,
            exp10(self.j),
            exp10(self.hmax),
            self.taps,
            self.delay
        )
    }
}

/// A draggable part of a filter's limits: on the phase plot, the handle at the top left corner of
/// the fillet's band (moves f_c and θ), the line down its left side (f_c) or its top edge (θ); on
/// the magnitude plot, the H_max line or the bright edge of the fillet's band (J).
#[derive(Clone, Copy)]
enum Part {
    Corner,
    Side,
    Top,
    Hmax,
    Disc,
}

#[derive(Default)]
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
    x_axis: f32,  // height of the frequency axis under the phase plot
    fitted: bool, // autoscale has had a curve to fit
    autoscale: bool,
    export: Option<(String, String)>, // (parameters, coefficients) in the export window
    problem: Option<egui::TextureHandle>, // the typeset problem, as it was last shown
    ctx: egui::Context,
}

impl App {
    fn new(cc: &eframe::CreationContext) -> Self {
        cc.egui_ctx.options_mut(|o| o.max_passes = plots::PASSES);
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
            taps: 64,
            delay: 1.0,
            x: DEFAULT_X,
            reset_view: true,
            autoscale: true,
            ctx: cc.egui_ctx.clone(),
            ..Default::default()
        };
        app.add(DEFAULT_FC, 30.0, f64::INFINITY); // the starting filter
        app
    }

    /// Adds a filter whose handle is at (log10 f_c, θ), and whose disc reaches as far above f_c as
    /// the newest filter's.  `hmax` is log10 H_max.
    fn add(&mut self, fc: f64, theta: f64, hmax: f64) {
        let reach = self.filters.last().map_or(DEFAULT_REACH, Filter::reach);
        let mut f = Filter {
            fc,
            theta,
            hmax,
            ..Default::default()
        };
        f.j = (f.j - f.disc(fc + reach)).clamp(*J.start(), *J.end());
        self.push(Filter {
            taps: self.taps,
            delay: self.delay,
            ..f
        });
    }

    /// Adds a copy of filter `i`, and locks the original: the copy is the one to change.
    fn duplicate(&mut self, i: usize) {
        let f = &mut self.filters[i];
        let copy = Filter {
            fc: f.fc,
            theta: f.theta,
            j: f.j,
            hmax: f.hmax,
            taps: f.taps,
            delay: f.delay,
            ..Default::default()
        };
        f.locked = true;
        self.push(copy);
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

    /// Starts filter `i`'s design, cancelling any still running, and its infinite-tap limit.
    fn launch(&mut self, i: usize, fine: bool) {
        let f = &mut self.filters[i];
        f.design.start(&self.ctx, f.spec(), f.taps, false, fine);
        f.launch_limit(&self.ctx, fine);
    }

    /// Takes in finished designs, and finds which filters show a stale one.
    fn receive(&mut self) {
        for f in &mut self.filters {
            match f.design.poll(&self.ctx) {
                Some(Ok(s)) => (f.failure, f.fir, f.curve) = (None, Some(s), None),
                Some(Err(e)) => f.failure = Some(e), // keep showing the last feasible design
                None => {}
            }
            // No last-feasible fallback for the limit: a stale limit would look like the answer.
            // If the filter has moved on while it was made, the next one starts.
            if let Some(r) = f.limit_design.poll(&self.ctx) {
                (f.limit, f.limit_curve) = (r.ok(), None);
                f.launch_limit(&self.ctx, false);
            }
            // A coarse design for these constraints is not stale while a fine one is made.
            let made = f.design.made.map(|(spec, taps, ..)| (spec, taps));
            let current = made == Some((f.spec(), f.taps));
            f.stale = f.failed() || !current && f.design.slow(&self.ctx);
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
    use vello_cpu::color::{Oklab, Oklch, OpaqueColor, Srgb};
    // OKLab coordinates, in which distance is perceived difference.
    let lab = |color: Color32| {
        let [r, g, b, _] = color.to_normalized_gamma_f32();
        OpaqueColor::<Srgb>::new([r, g, b]).convert::<Oklab>()
    };
    let used: Vec<_> = filters.iter().map(|f| lab(f.color)).collect();
    (0..360)
        .rev() // max_by keeps the last of equals, and the first hue should win
        .map(|k| {
            let hue = 253.0 + k as f32;
            let lightness = 0.75 + 0.08 * (hue - 150.0).to_radians().cos();
            // Clamped to what the screen can show.
            let rgb = OpaqueColor::<Oklch>::new([lightness, 0.18, hue]).convert::<Srgb>();
            let rgb = rgb.to_rgba8();
            let color = Color32::from_rgb(rgb.r, rgb.g, rgb.b);
            let distance = |u: &OpaqueColor<Oklab>| lab(color).difference(*u);
            let nearest = used.iter().map(distance).fold(f32::INFINITY, f32::min);
            (nearest, color)
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The line at zero on a stem plot and on the phase plot, brighter than the grid.
fn zero_line() -> HLine {
    HLine::new("", 0.0)
        .color(Color32::from_gray(200))
        .width(1.0)
}

/// The frequency range for Reset view: up to Nyquist, and down to a little below where the lowest
/// filter's response departs from unity by 10% more than it does at DC.
fn fit_x(filters: &[Filter]) -> (f64, f64) {
    let x0 = filters
        .iter()
        .map(|f| {
            let Some(s) = &f.fir else {
                return f.fc - 1.0;
            };
            let tol = 0.1 + (s.response(0.0) - 1.0).norm();
            let flat = |x: f64| (s.response(10f64.powf(x) * PI) - 1.0).norm() <= tol;
            let mut x = f.fc;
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

/// The white outline of a plot's frame.
fn outline(ui: &egui::Ui, frame: egui::Rect) {
    ui.painter().rect_stroke(
        frame,
        0.0,
        egui::Stroke::new(1.5, Color32::WHITE),
        egui::StrokeKind::Middle,
    );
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

impl App {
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
    platform::run(Box::new(|cc| Ok(Box::new(App::new(cc)))))
}
