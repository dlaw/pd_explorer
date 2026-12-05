//! The gain and phase plots: drawing them, and dragging and clicks on them.

use crate::{App, Filter, GRID, J, Part, THETA, X_MIN, clamp_x, exp10, outline, zero_line};
use eframe::egui::{self, Color32, CursorIcon, Stroke, Vec2};
use egui_plot::{
    AxisHints, GridInput, GridMark, HoverPosition, Line, LineStyle, Plot, PlotPoint, PlotResponse,
    PlotTransform, PlotUi, Points, Polygon,
};
use std::num::NonZeroUsize;
use std::ops::RangeInclusive;

// Dragging range of log10 H_max.  H_max below 1 contradicts the gain floor.
const HMAX: RangeInclusive<f64> = 0.0..=4.0;
const HATCH: f32 = 8.0; // hatch spacing in pixels
const CEILING_BAND: f32 = 12.0; // height in pixels of the hatching above an H_max line
const SHADE: f32 = 0.55; // opacity of a fillet's band at its bright edge
const SHADES: usize = 32; // steps in which the band fades to nothing
const REFIT_TIME: f32 = 0.2; // seconds autoscale takes to ease the vertical ranges to a new fit
// How much of the gain plot's height autoscale keeps clear below and above its curves, and above
// its highest H_max line, which needs room to be dragged up.
const CLEAR: f64 = 0.1;
const CLEAR_HMAX: f64 = 0.3;
const WIDTH: f32 = 3.0; // frequency-response line width
// How often egui may lay a frame out before it is shown.  A y axis that changes width takes one
// more pass to line the plots up again, and two if it changes again in that pass.
pub(super) const PASSES: NonZeroUsize = NonZeroUsize::new(3).unwrap();

impl App {
    /// The limits' parts within reach of `p` on plot `k`, drawn with `t`, in the order a press
    /// picks them: on the gain plot the H_max lines, then the bright edges of the fillets' bands;
    /// on the phase plot every filter's handle, then the line down from it and its band's top
    /// edge.
    fn parts_at(&self, k: usize, t: &PlotTransform, p: egui::Pos2) -> Vec<(usize, Part)> {
        let at = |x: f64, y: f64| t.position_from_point(&PlotPoint::new(x, y));
        let filters = self.filters.iter().enumerate();
        if k == 0 {
            let near = |f: &Filter| f.hmax.is_finite() && (at(0.0, f.hmax).y - p.y).abs() < 5.0;
            // The band's bright edge slopes: its distance from p is what counts.
            let on = |f: &Filter| across(f, t, p).0.abs() < 5.0;
            let ceilings = filters.clone().filter(|(_, f)| near(f));
            let discs = filters.filter(|(_, f)| on(f));
            return (ceilings.map(|(i, _)| (i, Part::Hmax)))
                .chain(discs.map(|(i, _)| (i, Part::Disc)))
                .collect();
        }
        let corners = (filters.clone())
            .filter(|(_, f)| at(f.fc, f.theta).distance(p) < 10.0)
            .map(|(i, _)| (i, Part::Corner));
        let edges = filters.filter_map(|(i, f)| {
            // The line runs from the handle down to 0°, and the top edge from it to Nyquist.
            let (corner, foot) = (at(f.fc, f.theta), at(f.fc, 0.0));
            let side = (p.x - corner.x).abs() < 5.0 && corner.y < p.y && p.y < foot.y;
            let top = corner.x < p.x && (p.y - corner.y).abs() < 5.0;
            Some((i, side.then_some(Part::Side).or(top.then_some(Part::Top))?))
        });
        corners.chain(edges).collect()
    }

    /// The first of `parts` that belongs to an unlocked filter.
    fn unlocked(&self, parts: &[(usize, Part)]) -> Option<(usize, Part)> {
        let free = |&&(i, _): &&(usize, Part)| !self.filters[i].locked;
        parts.iter().find(free).copied()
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

    /// The filter whose H_max a double-click at `p` on the gain plot, drawn with `t`, sets: never
    /// a locked one, which counts for nothing here.  Near one filter's curve, solid or dotted, it
    /// is that filter, and near several filters' curves it is none.  Away from the curves it is
    /// the filter whose curve is nearest: of those whose band or H_max line `p` is on, if there
    /// are any.
    fn ceiling_at(&self, t: &PlotTransform, p: egui::Pos2) -> Option<usize> {
        let distance = |f: &Filter| {
            let curves = [&f.curve, &f.limit_curve].into_iter().flatten();
            let distances = curves.map(|c| curve_distance(&c.points[0], t, p));
            distances.fold(f32::INFINITY, f32::min)
        };
        let parts = self.parts_at(0, t, p);
        let on = |i: usize, f: &Filter| {
            let (d, width) = across(f, t, p);
            (0.0..width).contains(&d) || parts.iter().any(|&(j, _)| j == i)
        };
        let filters = (self.filters.iter().enumerate()).filter(|(_, f)| !f.locked);
        let near = filters.clone().filter(|(_, f)| distance(f) < 6.0);
        match near.map(|(i, _)| i).collect::<Vec<_>>()[..] {
            [i] => Some(i),
            [] => filters
                .min_by(|&(i, a), &(j, b)| {
                    (on(j, b).cmp(&on(i, a))).then(distance(a).total_cmp(&distance(b)))
                })
                .map(|(i, _)| i),
            _ => None,
        }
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
        // Autoscale eases to every fit but its first, which has no view to ease from.
        let time = if fit_y && self.fitted {
            REFIT_TIME
        } else {
            0.0
        };
        self.fitted |= self.filters.iter().any(|f| f.curve.is_some());

        // The limits' parts (filter, part) under the pointer, hit-tested against last frame's
        // plots.  A press takes the first that is an unlocked filter's: a locked filter's can lie
        // right over it, as a duplicate's original does.
        let parts = pointer.and_then(|p| {
            let k = (0..2).find(|&k| self.transforms[k].is_some_and(|t| t.frame().contains(p)))?;
            Some(self.parts_at(k, &self.transforms[k]?, p))
        });
        let parts = parts.unwrap_or_default();
        let hit = parts.first().copied();
        let movable = self.unlocked(&parts);
        let (pressed, down) =
            ctx.input(|i| (i.pointer.primary_pressed(), i.pointer.primary_down()));
        if pressed {
            self.dragging = movable;
        }
        // A press that takes hold of no limit pans, and goes on panning across the limits.
        let pan = self.dragging.is_none() && (movable.is_none() || down && !pressed);
        let movable = movable.filter(|_| !pan);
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
        // draws every filter's limits and curves on it, and on the phase plot its corner.
        let filters = &self.filters;
        let draw = |pui: &mut PlotUi, k: usize| {
            let t = *pui.transform();
            pui.set_plot_bounds_x(x.0..=x.1);
            // What autoscale shows.  Of phase, -90 to 90 degrees.  Of gain, the curves and the
            // H_max lines (so that those can always be grabbed), with `CLEAR` of the height below
            // and above them and `CLEAR_HMAX` above the highest line.
            let fit = if k == 1 {
                (-90.0, 90.0)
            } else {
                let curves = filters.iter().flat_map(|f| [&f.curve, &f.limit_curve]);
                let curves = curves
                    .flatten()
                    .flat_map(|c| c.points[0].iter().map(|p| p[1]));
                let lines = filters.iter().map(|f| f.hmax).filter(|h| h.is_finite());
                let (lo, hi) = (curves.chain(lines.clone()))
                    .fold((f64::MAX, f64::MIN), |(lo, hi), y| (lo.min(y), hi.max(y)));
                let under = ((hi - lo) / (1.0 - 2.0 * CLEAR)).max(1e-3);
                let height =
                    under.max((lines.fold(lo, f64::max) - lo) / (1.0 - CLEAR - CLEAR_HMAX));
                if lo > hi {
                    (-1.0, 1.0) // nothing to fit
                } else {
                    (lo - CLEAR * height, lo + (1.0 - CLEAR) * height)
                }
            };
            // Autoscale eases to its fit; a reset without it fits at once.  The animations follow
            // the view all the time, so that an easing starts from where it is.
            let view = (reset || fit_y).then_some(fit);
            let b = pui.plot_bounds();
            let (lo, hi) = view.unwrap_or((b.min()[1], b.max()[1]));
            let ease = |end: usize, v: f64| {
                let id = egui::Id::unique(("view", k, end));
                let eased = ctx.animate_value_with_time(id, v as f32, time);
                // Once there, the range itself and not its nearest f32.
                if eased == v as f32 { v } else { eased as f64 }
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
                    let dots = Points::new("", vec![[f.fc, f.theta]])
                        .radius(6.0)
                        .color(f.color);
                    pui.points(dots.filled(!f.failed()));
                }
            }
            t
        };

        // Each plot inset by how much narrower its y axis is than the other's, as last laid out.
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
                .custom_y_axes(y_axis("Gain |H(f)|", exp10, 16.0))
                .label_formatter(hover(|y| format!("|H| = {}", exp10(y))))
                .show(ui, |pui| draw(pui, 0))
        });
        let phase = ui.horizontal(|ui| {
            row(ui, 1);
            plot("phase", height + self.x_axis)
                .custom_x_axes(vec![
                    AxisHints::new_x()
                        .label("Fraction f of Nyquist frequency")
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
                    "Phase ∠H(f)",
                    |v| format!("{}°", (v * 1e6).round() / 1e6 + 0.0),
                    0.0,
                ))
                .label_formatter(hover(|y| format!("phase = {y:.1}°")))
                .show(ui, |pui| draw(pui, 1))
        });
        let plots = [magnitude.inner, phase.inner];
        // A drag moves the view after `draw` has set it.  If that took the phase plot below -180
        // degrees, do the frame again, without the drag, instead of showing it.
        if plots[1].transform.bounds().min()[1] < -180.0 {
            ctx.request_discard("phase plot below -180 degrees");
        }
        // The axis sizes, from this pass's layout: each y axis's width, and how much taller the
        // phase plot is for its frequency axis.  If they have changed, lay the frame out again
        // with them instead of showing the plots out of line (or, after `PASSES`, the next frame).
        let frames = plots.each_ref().map(|r| *r.transform.frame());
        let y_axes = [0, 1].map(|k| frames[k].left() - ui.max_rect().left() - inset[k]);
        let x_axis = height + self.x_axis - frames[1].height();
        if (y_axes, x_axis) != (self.y_axes, self.x_axis) {
            (self.y_axes, self.x_axis) = (y_axes, x_axis);
            ctx.request_discard("axis sizes");
            ctx.request_repaint();
        }
        for f in frames {
            outline(ui, f);
        }
        // After the plots, which set a crosshair while hovered.
        if let Some((_, part)) = self.dragging.or(movable) {
            ctx.set_cursor_icon(match part {
                Part::Corner => CursorIcon::Move,
                Part::Side => CursorIcon::ResizeHorizontal,
                Part::Top | Part::Hmax => CursorIcon::ResizeVertical,
                Part::Disc => CursorIcon::ResizeNwSe, // across the band, which rises to the right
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
        let target = self.dragging.and_then(|(i, part)| {
            let k = if let Part::Hmax | Part::Disc = part {
                0
            } else {
                1
            };
            Some((i, part, at(k)?))
        });
        if let (Some((i, part, p)), true) = (target, moved) {
            let f = &mut self.filters[i];
            match part {
                Part::Hmax => f.hmax = p.y.clamp(*HMAX.start(), *HMAX.end()),
                // The band's bright edge through the pointer: J alone changes.
                Part::Disc => f.j = (f.j + p.y - f.disc(p.x)).clamp(*J.start(), *J.end()),
                _ => {}
            }
            if let Part::Corner | Part::Side = part {
                f.fc = p.x.clamp(X_MIN, 0.0);
            }
            if let Part::Corner | Part::Top = part {
                f.theta = p.y.clamp(*THETA.start(), *THETA.end());
            }
            self.launch(i, false);
        }
        if released && let Some((i, _)) = self.dragging.take() {
            self.launch(i, true);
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
                    Part::Corner => Some((i, true)),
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
        // A double-click on the magnitude plot puts a filter's H_max at the gain there.
        if let (true, Some(p), Some(level)) = (plots[0].response.double_clicked(), pointer, at(0))
            && let Some(i) = self.ceiling_at(&plots[0].transform, p)
        {
            self.filters[i].hmax = level.y.clamp(*HMAX.start(), *HMAX.end());
            self.launch(i, true);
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

/// How far `p` is from the bright edge of `f`'s band on the gain plot, drawn with `t`, towards its
/// faint edge, and the band's width: both in pixels.
fn across(f: &Filter, t: &PlotTransform, p: egui::Pos2) -> (f32, f32) {
    let at = |s: f64, x: f64| t.position_from_point(&PlotPoint::new(x, f.fillet(s, x)[0]));
    let (a, along) = (at(1.0, 0.0), (at(1.0, 1.0) - at(1.0, 0.0)).normalized());
    // From the bright edge straight across to the faint one.
    let over = at(0.0, 0.0) - a;
    let over = over - along * over.dot(along);
    ((p - a).dot(over) / over.length(), over.length())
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

/// A band of `color` that fades evenly from `SHADE` at one edge to nothing at the other.
/// `reach(s)` is the part of it from the bright edge as far as the fraction `s` of the fade.
/// Those parts are drawn one over another, each just opaque enough: strips side by side would
/// show seams where their smoothed edges meet.
fn fade(pui: &mut PlotUi, color: Color32, reach: impl Fn(f64) -> [[f64; 2]; 4]) {
    // The opacity of the last strip of part i, which only the parts from i on cover.
    let shade = |i: usize| SHADE * (SHADES + 1 - i) as f32 / SHADES as f32;
    for i in 1..=SHADES {
        let alpha = 1.0 - (1.0 - shade(i)) / (1.0 - shade(i + 1));
        let part = Polygon::new("", reach(i as f64 / SHADES as f64).to_vec());
        let part = part.fill_color(color.gamma_multiply(alpha));
        pui.polygon(part.stroke(Stroke::NONE).allow_hover(false));
    }
}

/// A filter's limits on plot `k`, clipped to the view `t`.  On the gain plot: its H_max line,
/// hatched above, and the fillet's band, brightest at the disc's radius.  On the phase plot: the
/// fillet's band from f_c to Nyquist, brightest at θ, and the line from the handle down its left
/// edge.  A point a given fraction of the way round the fillet is as far across both bands.
fn draw_limits(pui: &mut PlotUi, t: &PlotTransform, f: &Filter, k: usize) {
    let ([left, bottom], [right, top]) = (t.bounds().min(), t.bounds().max());
    let edge = |pui: &mut PlotUi, points: Vec<[f64; 2]>| {
        let line = Line::new("", points).color(f.color);
        pui.line(line.width(1.0).allow_hover(false))
    };
    // The bands reach a view's width beyond each side, because `t` is last frame's view.
    let (a, b) = (2.0 * left - right, 2.0 * right - left);
    if k == 0 {
        if (bottom..=top).contains(&f.hmax) {
            let y = t.position_from_point(&PlotPoint::new(left, f.hmax)).y - CEILING_BAND;
            let band = t.value_from_position(egui::pos2(0.0, y)).y.min(top);
            hatched(pui, t, f.color, [left, right, f.hmax, band], [0.0, f.hmax]);
            edge(pui, vec![[left, f.hmax], [right, f.hmax]]);
        }
        let at = |s: f64, x: f64| [x, f.fillet(s, x)[0]];
        fade(pui, f.color, |s| {
            [at(1.0, a), at(1.0, b), at(1.0 - s, b), at(1.0 - s, a)]
        });
        return;
    }
    let (a, b) = (f.fc.max(a), b.min(0.0));
    if a < b {
        fade(pui, f.color, |s| {
            let y = f.fillet(s, 0.0)[1];
            [[a, f.theta], [b, f.theta], [b, y], [a, y]]
        });
    }
    edge(pui, vec![[f.fc, f.theta], [f.fc, 0.0]]);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Curve;
    use egui_plot::PlotBounds;

    /// A double-click on the gain plot picks the one filter whose curve it is near; else, of
    /// the filters whose band it is on (or of them all), the one with the nearest curve; and none
    /// where two filters' curves cross.
    #[test]
    fn double_click_picks_a_filter() {
        // 100 pixels to the decade both ways.
        let frame = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(200.0, 200.0));
        let t = PlotTransform::new(
            frame,
            PlotBounds::from_min_max([-2.0, -1.0], [0.0, 1.0]),
            false,
        );
        let line = |from: f64, to: f64| {
            let (x, points) = ((-2.0, 0.0), [vec![[-2.0, from], [0.0, to]], vec![]]);
            Some(Curve { x, points })
        };
        // The band's bright edge passes through (x, 0), and is 0.24 decades below its faint one.
        let filter = |x: f64, curve, limit_curve| {
            let mut f = Filter {
                theta: 30.0,
                hmax: f64::INFINITY,
                curve,
                limit_curve,
                ..Default::default()
            };
            f.j = -f.disc(x);
            f
        };
        let first = || filter(-1.5, line(0.5, 0.5), line(0.3, 0.3));
        let second = || filter(-0.5, line(-0.5, -0.5), line(-0.7, 0.9));
        let at = |filters: Vec<Filter>, x: f64, y: f64| {
            let app = App {
                filters,
                ..Default::default()
            };
            app.ceiling_at(&t, t.position_from_point(&PlotPoint::new(x, y)))
        };
        assert_eq!(
            at(vec![first()], -0.2, -0.9),
            Some(0),
            "one filter, anywhere"
        );
        let both = |x: f64, y: f64| at(vec![first(), second()], x, y);
        assert_eq!(both(-1.9, 0.3), Some(0), "on the first's dotted curve");
        assert_eq!(both(-0.66, -0.2), Some(1), "on the second's band");
        assert_eq!(
            both(-1.78, -0.35),
            Some(0),
            "on the first's band, nearer the second's curve"
        );
        assert_eq!(
            both(-0.3, 0.5),
            Some(0),
            "on the first's curve and the second's band"
        );
        assert_eq!(
            both(-0.5, 0.5),
            None,
            "where the first's curve crosses the second's dotted"
        );
        assert_eq!(
            both(-1.0, 0.0),
            Some(1),
            "on nothing: the second's dotted curve is nearest"
        );
        // A locked filter is never picked, and its curves and band count for nothing.
        let locked = |f: Filter| Filter { locked: true, ..f };
        let second_only = |x: f64, y: f64| at(vec![locked(first()), second()], x, y);
        assert_eq!(
            second_only(-1.9, 0.3),
            Some(1),
            "on the locked first's dotted"
        );
        assert_eq!(
            second_only(-0.5, 0.5),
            Some(1),
            "where the locked first crosses"
        );
        assert_eq!(at(vec![locked(first())], -1.9, 0.3), None, "all locked");
    }

    /// A press on limits that lie one over another takes the first unlocked filter's: a
    /// duplicate, which starts right on its locked original, can be dragged.
    #[test]
    fn press_takes_the_unlocked_filter() {
        let frame = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(200.0, 200.0));
        let bounds = PlotBounds::from_min_max([-2.0, -90.0], [0.0, 90.0]);
        let t = PlotTransform::new(frame, bounds, false);
        // A filter that is itself locked, and its duplicate.
        let original = Filter {
            fc: -1.0,
            theta: 30.0,
            hmax: f64::INFINITY,
            taps: 8,
            locked: true,
            ..Default::default()
        };
        let mut app = App {
            filters: vec![original],
            ..Default::default()
        };
        app.duplicate(0);
        assert!(app.filters[0].locked && !app.filters[1].locked);
        // At the handle, then on the line under it, then on the band's top edge.
        for (x, y) in [(-1.0, 30.0), (-1.0, 15.0), (-0.5, 30.0)] {
            let parts = app.parts_at(1, &t, t.position_from_point(&PlotPoint::new(x, y)));
            assert_eq!(parts.len(), 2, "both filters' parts are under ({x}, {y})");
            assert_eq!(app.unlocked(&parts).map(|(i, _)| i), Some(1));
        }
    }

    /// Autoscale never jumps: whatever changes what it fits, the gain range eases to the new
    /// fit.  Only its first fit, of a plot that was empty, shows at once.  And as the ranges'
    /// labels, and so the axes, change width, the plots stay in line in every frame.
    #[test]
    fn autoscale_eases_to_every_new_fit() {
        // A filter whose gain rises from 1 to 10^top.
        fn filter(top: f64, hmax: f64) -> Filter {
            let (x, points) = ((-2.0, 0.0), [vec![[-2.0, 0.0], [0.0, top]], vec![]]);
            Filter {
                theta: 30.0,
                hmax,
                curve: Some(Curve { x, points }),
                ..Default::default()
            }
        }
        let ctx = egui::Context::default();
        ctx.options_mut(|o| o.max_passes = PASSES);
        let mut app = App {
            x: (-2.0, 0.0),
            autoscale: true,
            ctx: ctx.clone(),
            ..Default::default()
        };
        let mut time = 0.0;
        // Shows the next frame, a sixtieth of a second on, and returns the gain range's top.
        let mut widths = std::collections::BTreeSet::new();
        let mut frame = |app: &mut App| {
            time += 1.0 / 60.0;
            let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(800.0, 600.0));
            let input = egui::RawInput {
                time: Some(time),
                screen_rect: Some(screen),
                ..Default::default()
            };
            let _ = ctx.run_ui(input, |ui| app.plots(ui, None, 1.0));
            let [gain, phase] = app.transforms.map(|t| t.unwrap());
            let left = gain.frame().left();
            assert_eq!(left, phase.frame().left(), "the plots are out of line");
            widths.insert((app.y_axes[0] - app.y_axes[1]) as i32);
            gain.bounds().max()[1]
        };
        assert_eq!(frame(&mut app), 1.0, "nothing to fit");
        app.filters.push(filter(0.5, 1.0));
        let first = frame(&mut app);
        assert!(first > 1.0, "the first fit shows at once");
        // (what changes, whether the range is to move, the change)
        type Change = fn(&mut App);
        let changes: [(&str, bool, Change); 6] = [
            ("a ceiling removed", true, |app| {
                app.filters[0].hmax = f64::INFINITY
            }),
            ("a ceiling put back", true, |app| app.filters[0].hmax = 2.0),
            ("a second filter", true, |app| {
                app.filters.push(filter(3.0, f64::INFINITY))
            }),
            ("the second filter removed", true, |app| app.remove(1)),
            ("a ceiling removed, autoscale off", false, |app| {
                (app.autoscale, app.filters[0].hmax) = (false, f64::INFINITY)
            }),
            ("autoscale turned on", true, |app| app.autoscale = true),
        ];
        for (what, moves, change) in changes {
            let from = frame(&mut app);
            change(&mut app);
            let tops: Vec<f64> = (0..20).map(|_| frame(&mut app)).collect();
            let (to, mut last) = (tops[19], from);
            assert!(
                (to != from) == moves && tops[18] == to,
                "{what}: ends at {to}"
            );
            for top in tops {
                let step = (top - last).abs() / (to - from).abs().max(1e-9);
                assert!(
                    step < 0.2,
                    "{what}: a jump of {step} of the way to the new fit"
                );
                last = top;
            }
        }
        assert!(widths.len() > 2, "the axes changed width: {widths:?}");
    }
}
