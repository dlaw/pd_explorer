//! The gain and phase plots: drawing them, and dragging and clicks on them.

use crate::{App, Filter, GRID, Part, THETA, X_MIN, clamp_x, exp10, outline, zero_line};
use eframe::egui::{self, Color32, CursorIcon, Stroke, Vec2};
use egui_plot::{
    AxisHints, GridInput, GridMark, HoverPosition, Line, LineStyle, Plot, PlotPoint, PlotResponse,
    PlotTransform, PlotUi, Points, Polygon,
};
use std::f64::consts::PI;
use std::ops::RangeInclusive;

// Dragging range of log10 H_max.  H_max below 1 contradicts the gain floor.
const HMAX: RangeInclusive<f64> = 0.0..=4.0;
const HATCH: f32 = 8.0; // keep-out hatch spacing in pixels
const CEILING_BAND: f32 = 12.0; // height in pixels of the hatching above an H_max line
const REFIT_TIME: f32 = 0.2; // seconds the vertical ranges take to refit after a drag
const WIDTH: f32 = 3.0; // frequency-response line width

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

    /// The gain and phase plots, with their shared frequency range and vertical fit or zoom, then
    /// (in `interact`) dragging and clicks on them.
    pub(super) fn plots(&mut self, ui: &mut egui::Ui, pointer: Option<egui::Pos2>, zoom_y: f32) {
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
            if k == 1 {
                pui.hline(zero_line());
            }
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
            self.add(p.x.min(0.0), p.y, f64::INFINITY); // a limit is opt-in, per filter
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
