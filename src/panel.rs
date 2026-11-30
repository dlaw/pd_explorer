//! The panel of filters: each one's row of parameters and its stem plot, the count of pending
//! designs, and the window of exported coefficients.

use crate::{App, Filter, GAP, GRID, THETA, X_MIN, design, outline, rounded, trimmed, zero_line};
use eframe::egui::{self, Align, Color32, Layout, Vec2};
use egui_plot::{AxisHints, GridInput, GridMark, Plot, Points};
use std::ops::RangeInclusive;

const WARN: Color32 = Color32::from_rgb(255, 110, 90);
const SPINNER_DELAY: f64 = 0.05; // seconds a design must be pending before the spinner shows
// Tooltips.
const HMAX_TIP: &str = "Magnitude limit at all frequencies. Type a number to set one (slower \
    designs), or ∞ or nothing to remove it.";
const LOCK_TIP: &str = "Locked: the sliders and region dragging leave this filter alone";
const NUMERICAL_TIP: &str = "The solver couldn't produce a design that reliably meets the limits: \
    near the edge of feasibility, or with coefficients too large to compute accurately (few taps \
    at very low frequencies). Nudge a parameter or add taps. The plots show the last feasible \
    design, faded.";
const INFEASIBLE_TIP: &str = "No filter meets every limit. Raise Hmax, add taps, lower θmin, or \
    narrow flo to fhi. The plots show the last feasible design, faded.";

impl Filter {
    /// The row of parameter boxes.  Returns whether to redesign, finely if the edit is finished
    /// rather than a drag in progress, and whether to delete the filter.
    fn edit(&mut self, ui: &mut egui::Ui) -> (Option<bool>, bool) {
        let s = ui.spacing_mut();
        s.interact_size.x = s.interact_size.y; // square color swatch
        s.item_spacing.x = 2.0; // between a box and its label; GAP more between variables
        let opaque = egui::color_picker::Alpha::Opaque;
        egui::color_picker::color_edit_button_srgba(ui, &mut self.color, opaque);
        let mut redesign = None;
        let mut edited = |r: &egui::Response| {
            if r.changed() || r.drag_stopped() {
                redesign = Some(!r.dragged());
            }
        };
        let [flo, fhi] = &mut self.band;
        edited(&log_value(ui, ("f", "lo"), flo, X_MIN..=*fhi));
        let theta = egui::DragValue::new(&mut self.theta)
            .range(THETA)
            .speed(0.1)
            .fixed_decimals(1)
            .custom_formatter(trimmed(1))
            .suffix("°");
        edited(&parameter(ui, ("θ", "min"), "88.8°", theta));
        edited(&log_value(ui, ("f", "hi"), fhi, *flo..=0.0));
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
        let r = parameter(ui, ("H", "max"), "88888", hmax).on_hover_text(HMAX_TIP);
        if r.changed() {
            self.hmax = v.log10();
        }
        edited(&r);
        // Setting a filter's own taps or delay locks it, so that the sliders leave them be.  Its
        // delay can go beyond the slider's range.
        let taps = egui::DragValue::new(&mut self.taps).range(2..=1024);
        let taps = parameter(ui, ("N", ""), "8888", taps);
        let delay = egui::DragValue::new(&mut self.delay)
            .range(0.0..=1024.0)
            .speed(0.01)
            .fixed_decimals(2)
            .custom_formatter(trimmed(2));
        let delay = parameter(ui, ("t", "d"), "88.88", delay);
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
                pui.hline(zero_line());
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

impl App {
    /// Each filter's parameters and stem plot.  Returns the panel's area.
    pub(super) fn filters_panel(&mut self, ui: &mut egui::Ui) -> egui::Rect {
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
        // Wide enough for a row of parameters on one line.  A window narrower than the usual 1280
        // gives it the same share of its width, so that the plots are in view too.
        let width = 672.0 * (ui.available_width() / 1280.0).min(1.0);
        let panel = egui::Panel::right("filters")
            .resizable(true)
            .default_size(width);
        (panel.show(ui, |ui| egui::ScrollArea::vertical().show(ui, rows)))
            .response
            .rect
    }

    /// Filters whose design or limit has been pending a while, counted in an overlay at the bottom
    /// right of the stem area so that it never moves anything else.
    pub(super) fn spinner(&self, area: egui::Rect) {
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

    pub(super) fn export_window(&mut self) {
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

/// Tick label with as many decimals as its step needs (egui_plot's default rounds 0.05 to "0.1").
fn tick(m: GridMark, _: &RangeInclusive<f64>) -> String {
    let decimals = (-m.step_size.log10() - 1e-9).ceil().max(0.0) as usize;
    format!(
        "{:.*}",
        decimals,
        (m.value / m.step_size).round() * m.step_size + 0.0
    )
}

/// Adds a parameter to a row: its name "main sub=" and the box of its value, which a row that
/// wraps keeps together.  The box is as wide as `widest`, the widest text it shows, so that the
/// row keeps its alignment when the value changes.
fn parameter(
    ui: &mut egui::Ui,
    (main, sub): (&str, &str),
    widest: &str,
    value: egui::DragValue,
) -> egui::Response {
    ui.add_space(GAP);
    let name = ui.painter().layout_job(subscripted(ui, main, sub));
    let font = ui.style().drag_value_text_style.resolve(ui.style());
    let text = (ui.painter()).layout_no_wrap(widest.into(), font, Color32::PLACEHOLDER);
    let spacing = ui.spacing();
    let width = text.size().x + 2.0 * spacing.button_padding.x;
    let size = egui::vec2(width, spacing.interact_size.y);
    let both = egui::vec2(name.size().x + spacing.item_spacing.x + width, size.y);
    // The value is at the left of its box, next to its name.
    let layout = Layout::left_to_right(Align::Center).with_main_align(Align::Min);
    let row = |ui: &mut egui::Ui| {
        ui.label(name);
        ui.add(value.min_size(size))
    };
    ui.allocate_ui_with_layout(both, layout, row).inner
}

/// A parameter whose box edits 10^log_v, for log_v in `range`; dragging scales the value.
fn log_value(
    ui: &mut egui::Ui,
    name: (&str, &str),
    log_v: &mut f64,
    range: RangeInclusive<f64>,
) -> egui::Response {
    let mut v = 10f64.powf(*log_v);
    let value = egui::DragValue::new(&mut v)
        .range(10f64.powf(*range.start())..=10f64.powf(*range.end()))
        .speed(10f64.powf(*log_v) * 0.003)
        .custom_formatter(|v, _| rounded(v, 3));
    let r = parameter(ui, name, "0.000888", value);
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
