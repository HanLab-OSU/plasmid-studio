//! The circular and linear molecule maps.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Stroke, Vec2};

use crate::bio::Feature;
use crate::{feature_color, App, Tab};

const TAU: f32 = std::f32::consts::TAU;

/// The colour primers are drawn and named in, on both maps and in the
/// sequence, and the colour a new primer starts with in the editor.
pub const PRIMER_RGB: (u8, u8, u8) = (126, 58, 176);
pub const PRIMER: Color32 = Color32::from_rgb(PRIMER_RGB.0, PRIMER_RGB.1, PRIMER_RGB.2);

/// The stretch of the molecule a primer covers, so clicking it can also move
/// the selection there. None when the primer anneals nowhere.
fn primer_span(app: &App, pi: usize) -> Option<(usize, usize)> {
    let d = app.doc();
    let prim = d.dna.primers.get(pi)?;
    let b = crate::tools::primer_binds(&d.dna.seq, d.dna.circular, &prim.seq).first().copied()?;
    Some((b.start, b.end.min(d.dna.len().max(1))))
}

/// The font to use for enzyme labels: a real bold face when one was found.
pub fn enzyme_font(app: &App, size: f32) -> FontId {
    if app.bold_font {
        FontId::new(size, egui::FontFamily::Name(crate::BOLD.into()))
    } else {
        FontId::proportional(size)
    }
}

pub fn show(app: &mut App, ui: &mut egui::Ui) {
    let linear = app.doc().linear_view || !app.doc().dna.circular;
    egui::ScrollArea::both()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            if linear {
                linear_map(app, ui);
            } else {
                circular_map(app, ui);
            }
        });
}

fn nice_step(n: usize) -> usize {
    let target = (n as f32 / 12.0).max(1.0);
    let pow = 10f32.powf(target.log10().floor());
    for m in [1.0, 2.0, 2.5, 5.0, 10.0] {
        if pow * m >= target {
            return (pow * m) as usize;
        }
    }
    (pow * 10.0) as usize
}

/// Lay features out in rings so overlapping ones do not collide. Lane 0 is
/// the ring nearest the backbone, and the longest features are placed first,
/// so a long feature keeps the inside track and the short ones it covers sit
/// further out.
///
/// A feature only steps out when something already drawn genuinely lies on top
/// of it. Features that merely touch end to end, or sit a base apart, stay on
/// the same circle, and a feature that starts near its neighbours keeps their
/// distance from the origin as well, so a cluster of small features reads as a
/// neat stack of parallel bars instead of a ragged one.
fn lanes(features: &[Feature], n: usize) -> Vec<usize> {
    // the stretches already taken in each lane, as fractions of the molecule
    let mut taken: Vec<Vec<(f32, f32)>> = Vec::new();
    let mut out = vec![0usize; features.len()];
    if features.is_empty() {
        return out;
    }
    let nn = n.max(1) as f32;
    // where each feature sits on the circle, as fractions of the molecule,
    // with a second copy for the part that comes round past the end
    let spans_of = |f: &Feature| -> Vec<(f32, f32)> {
        // both ends are found in whole bases first and only then turned into a
        // fraction, so a feature that stops where the next one starts gives the
        // same number for both, instead of drifting past it by a rounding step
        let s = f.start as f32 / nn;
        let e = (f.start + f.len(n)) as f32 / nn;
        let mut spans = vec![(s, e)];
        if e > 1.0 {
            spans.push((s - 1.0, e - 1.0));
        }
        spans
    };
    let spans: Vec<Vec<(f32, f32)>> = features.iter().map(spans_of).collect();

    // 1. neighbours on the circle are collected into groups, so a cluster of
    //    features can be given one shared radius. Two features only part
    //    company when they really lie on top of each other: anything that
    //    merely ends where the next one begins keeps the same circle, so a
    //    run of separate features reads as one band at one distance from the
    //    backbone. `gap` is how close two features have to start to count as
    //    neighbours; it is a fraction of the whole molecule, so it means the
    //    same angle however long the sequence is.
    let pad = 0.0;
    let gap = 0.05;
    let mut by_start: Vec<usize> = (0..features.len()).collect();
    by_start.sort_by_key(|i| features[*i].start);
    let furthest = |group: &[usize]| -> f32 {
        group
            .iter()
            .flat_map(|i| spans[*i].iter().map(|(_, e)| *e))
            .fold(0.0f32, f32::max)
    };
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in &by_start {
        let s = spans[*i][0].0;
        match groups.last_mut() {
            Some(g) if s <= furthest(g) + gap => g.push(*i),
            _ => groups.push(vec![*i]),
        }
    }
    // a feature running past the end of a round molecule is a neighbour of one
    // at the very start, so those two groups belong together
    if groups.len() > 1 {
        let wrap_end = groups[groups.len() - 1]
            .iter()
            .flat_map(|i| spans[*i].iter())
            .filter(|(s, _)| *s < 0.0)
            .map(|(_, e)| *e)
            .fold(None, |m: Option<f32>, e| Some(m.map_or(e, |v| v.max(e))));
        let first_start = groups[0]
            .iter()
            .map(|i| spans[*i][0].0)
            .fold(1.0f32, f32::min);
        if wrap_end.map(|e| e >= first_start - gap).unwrap_or(false) {
            let tail = groups.pop().unwrap();
            groups[0].extend(tail);
        }
    }

    // 2. work through each group, longest feature first. The longest one fixes
    //    the radius for the whole group; its neighbours are pulled onto that
    //    same radius, and only step further out when they run into each other.
    for group in groups {
        let mut order = group;
        order.sort_by(|a, b| {
            features[*b]
                .len(n)
                .cmp(&features[*a].len(n))
                .then(features[*a].start.cmp(&features[*b].start))
        });
        let mut base: Option<usize> = None;
        for i in order {
            let sp = &spans[i];
            // same lane as the neighbours of this group whenever it is free
            let lane = match base {
                Some(b) if lane_free(&taken, b, sp, pad) => b,
                _ => {
                    let l = first_free_lane(&taken, sp, pad).unwrap_or_else(|| {
                        taken.push(Vec::new());
                        taken.len() - 1
                    });
                    // the first feature of the group decides where the group
                    // sits; the rest keep that distance from the centre
                    if base.is_none() {
                        base = Some(l);
                    }
                    l
                }
            };
            taken[lane].extend(sp.clone());
            out[i] = lane;
        }
    }
    out
}

/// Whether a lane has nothing in it that clashes with these stretches.
fn lane_free(taken: &[Vec<(f32, f32)>], lane: usize, sp: &[(f32, f32)], pad: f32) -> bool {
    taken.get(lane).map_or(true, |t| {
        !t.iter().any(|(ls, le)| {
            sp.iter().any(|(s, e)| *s < *le + pad && *ls < *e + pad)
        })
    })
}

/// The first lane a set of stretches fits into.
fn first_free_lane(taken: &[Vec<(f32, f32)>], sp: &[(f32, f32)], pad: f32) -> Option<usize> {
    (0..taken.len()).find(|l| lane_free(taken, *l, sp, pad))
}

fn arc_points(center: Pos2, r: f32, a0: f32, a1: f32) -> Vec<Pos2> {
    let steps = (((a1 - a0).abs() / TAU) * 220.0).ceil().max(2.0) as usize;
    (0..=steps)
        .map(|i| {
            let t = a0 + (a1 - a0) * i as f32 / steps as f32;
            Pos2::new(center.x + r * t.cos(), center.y + r * t.sin())
        })
        .collect()
}

fn angle_of(pos: usize, n: usize) -> f32 {
    -std::f32::consts::FRAC_PI_2 + TAU * (pos as f32 / n.max(1) as f32)
}

fn circular_map(app: &mut App, ui: &mut egui::Ui) {
    let zoom = app.doc().zoom;
    // the zoom scales the drawing, so text and the gaps around it scale too
    let z = zoom;
    let avail = ui.available_size();
    let size = Vec2::new(
        ((avail.x - 6.0).max(760.0)) * zoom,
        ((avail.y - 6.0).max(540.0)) * zoom,
    );
    let (rect, resp) = ui.allocate_exact_size(size, Sense::click());
    let p = ui.painter_at(rect);
    let center = rect.center();
    let r = size.x.min(size.y) * 0.27;
    let n = app.doc().dna.len().max(1);

    p.rect_filled(rect, 0.0, Color32::from_rgb(252, 252, 253));

    // GC ring: a histogram band around a faint baseline circle
    if app.view.show_gc_ring && app.doc().dna.kind.is_nucleic() {
        let gc = crate::tools::gc_window(&app.doc().dna.seq, 300);
        let inner = r * 0.46;
        let pts = arc_points(center, inner, 0.0, TAU);
        p.add(egui::Shape::line(
            pts,
            Stroke::new(0.8 * z, Color32::from_rgb(222, 224, 230)),
        ));
        for (i, v) in gc.iter().enumerate() {
            let a = angle_of(i * n / gc.len().max(1), n);
            let h = (v - 0.5) * r * 0.24;
            let (c, s) = (a.cos(), a.sin());
            let col = if *v >= 0.5 {
                Color32::from_rgb(140, 172, 206)
            } else {
                Color32::from_rgb(210, 180, 135)
            };
            p.line_segment(
                [
                    Pos2::new(center.x + inner * c, center.y + inner * s),
                    Pos2::new(center.x + (inner + h) * c, center.y + (inner + h) * s),
                ],
                Stroke::new(1.6 * z, col),
            );
        }
    }

    // backbone: two thin circles with the ruler running between them
    let ring = RING_GAP * z;
    for radius in [r, r - ring] {
        p.add(egui::Shape::line(
            arc_points(center, radius, 0.0, TAU),
            Stroke::new(2.0 * z, Color32::from_rgb(55, 60, 70)),
        ));
    }

    // features
    let feats = app.doc().dna.features.clone();
    let lane_of = lanes(&feats, n);

    // ruler: a tick across the band, the number just inside it
    let step = nice_step(n);
    let mut pos = 0;
    while pos < n {
        let a = angle_of(pos, n);
        let (c, s) = (a.cos(), a.sin());
        p.line_segment(
            [
                Pos2::new(
                    center.x + (r - ring - 2.5 * z) * c,
                    center.y + (r - ring - 2.5 * z) * s,
                ),
                Pos2::new(center.x + r * c, center.y + r * s),
            ],
            Stroke::new(1.0 * z, Color32::from_rgb(80, 86, 98)),
        );
        if pos > 0 {
            // the number reads around the circle, tucked under the inner line
            let at = Pos2::new(
                center.x + (r - ring - 13.5 * z) * c,
                center.y + (r - ring - 13.5 * z) * s,
            );
            let angle = readable(a + std::f32::consts::FRAC_PI_2);
            text_rotated(
                &p,
                ui,
                at,
                angle,
                format!("{}", pos),
                FontId::proportional(13.5 * z),
                Color32::from_rgb(52, 57, 68),
            );
        }
        pos += step;
    }

    let mut clicked_feature: Option<usize> = None;
    // set when a primer took the click, so a double click on one doesn't also
    // jump to the sequence view
    let mut primer_clicked = false;
    let mut label_slots: Vec<(f32, f32)> = Vec::new(); // (y, side) occupied
    // arcs and labels the pointer can land on: (feature index, radius, a0, a1, half width)
    let mut arc_hits: Vec<(usize, f32, f32, f32, f32)> = Vec::new();
    let mut label_hits: Vec<(usize, Rect)> = Vec::new();
    let hover_pos = resp.hover_pos();
    // primers: a purple line just outside the double backbone lines, named
    // out in the margin the way the enzyme sites are
    let mut primer_hits: Vec<(usize, f32, f32, f32, f32)> = Vec::new();
    let mut primer_marks: Vec<(usize, String, String, usize)> = Vec::new();
    if app.view.show_primers && app.doc().dna.kind.is_nucleic() {
        let primers = app.doc().dna.primers.clone();
        let seq = app.doc().dna.seq.clone();
        let circular = app.doc().dna.circular;
        let pr = r + 5.0 * z;
        for (pi, prim) in primers.iter().enumerate() {
            let chosen = app.doc().selected_primer == Some(pi);
            for b in crate::tools::primer_binds(&seq, circular, &prim.seq) {
                let (mut a0, mut a1) = (angle_of(b.start, n), angle_of(b.end.min(n), n));
                // a 20-base primer is a hair's width on a whole plasmid, so
                // give it enough arc to read as an arrow
                let least = 26.0 * z / pr;
                if (a1 - a0).abs() < least {
                    let mid = (a0 + a1) * 0.5;
                    a0 = mid - least * 0.5;
                    a1 = mid + least * 0.5;
                }
                draw_arrow_arc(
                    &p,
                    center,
                    pr,
                    if chosen { 5.0 * z } else { 3.5 * z },
                    a0,
                    a1,
                    b.strand,
                    prim.colour(),
                    None,
                    true,
                );
                primer_hits.push((pi, pr, a0, a1, 6.0 * z));
                let at = ((b.start + b.end.min(n)) / 2) % n.max(1);
                let tip = format!(
                    "{}\n{} bases · Tm {:.1} °C · GC {:.0}%\nbinds {}–{} on the {} strand, {} of the 3' end annealing\n{}\nclick to edit it",
                    prim.name,
                    prim.seq.len(),
                    crate::bio::tm(&prim.seq),
                    crate::bio::gc_percent(&prim.seq),
                    b.start + 1,
                    b.end.min(n),
                    if b.strand < 0 { "bottom" } else { "top" },
                    b.matched,
                    prim.seq
                );
                primer_marks.push((at, format!("{} ({})", prim.name, b.start + 1), tip, pi));
            }
        }
    }
    if let Some(pp) = hover_pos {
        if let Some((pi, ..)) = primer_hits
            .iter()
            .find(|(_, rr, a0, a1, half)| on_arc(pp, center, *rr, *a0, *a1, *half))
        {
            if let Some(prim) = app.doc().dna.primers.get(*pi) {
                ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                let text = format!(
                    "{}\n{} bases · Tm {:.1} °C · GC {:.0}% · reads {}\n{}\nclick to edit it",
                    prim.name,
                    prim.seq.len(),
                    crate::bio::tm(&prim.seq),
                    crate::bio::gc_percent(&prim.seq),
                    prim.direction_label(),
                    prim.seq
                );
                resp.clone().on_hover_text_at_pointer(text);
            }
        }
    }

    // names in the margin: enzyme cuts in dark grey, primers in purple, set
    // horizontally so they read straight off, each with a leader to its place
    // (the last field is the primer a name belongs to, if any)
    let mut marks: Vec<(usize, String, bool, String, Option<usize>)> = Vec::new();
    if app.view.show_enzymes && app.doc().dna.kind.is_nucleic() {
        for (e, sites) in app.doc().visible_enzymes() {
            let count = sites.len();
            for site in sites {
                let tip = format!(
                    "{}\nrecognises {} · cuts the top strand at {} · leaves {}\n{} in this molecule",
                    e.name,
                    e.display_site(),
                    site.cut + 1,
                    e.overhang.label(),
                    if count == 1 {
                        "the only site".to_string()
                    } else {
                        format!("{} sites", count)
                    }
                );
                marks.push((
                    site.cut,
                    format!("{} ({})", e.name, site.cut + 1),
                    false,
                    tip,
                    None,
                ));
            }
        }
        marks.sort_by(|a, b| a.0.cmp(&b.0));
        marks.truncate(90);
    }
    for (pos, text, tip, pi) in primer_marks {
        marks.push((pos, text, true, tip, Some(pi)));
    }
    let mut margin_rects: Vec<Rect> = Vec::new();
    let mut margin_hits: Vec<(Rect, String, Option<usize>)> = Vec::new();
    if !marks.is_empty() {
        let ring_r = r + 18.0 * z;
        let font = enzyme_font(app, 10.5 * z);
        let gap = 13.0 * z;
        // two columns, one each side, every name upright and in angle order
        for right in [true, false] {
            let mut col: Vec<(usize, f32)> = marks
                .iter()
                .enumerate()
                .filter_map(|(i, (pos, ..))| {
                    let a = angle_of(*pos, n);
                    ((a.cos() >= 0.0) == right).then(|| (i, center.y + ring_r * a.sin()))
                })
                .collect();
            col.sort_by(|a, b| a.1.total_cmp(&b.1));
            for k in 1..col.len() {
                if col[k].1 - col[k - 1].1 < gap {
                    col[k].1 = col[k - 1].1 + gap;
                }
            }
            // if the column ran off the bottom, lift it back into the circle
            if let (Some(first), Some(last)) = (col.first().copied(), col.last().copied()) {
                let over = last.1 - (center.y + ring_r);
                if over > 0.0 {
                    let room = (first.1 - (center.y - ring_r)).max(0.0);
                    let lift = over.min(room);
                    for c in col.iter_mut() {
                        c.1 -= lift;
                    }
                }
            }
            for (i, ly) in col {
                let (pos, text, is_primer, tip, primer_i) = &marks[i];
                let a = angle_of(*pos, n);
                let colour = if *is_primer {
                    primer_i
                        .and_then(|pi| app.doc().dna.primers.get(pi))
                        .map(|pr| pr.colour())
                        .unwrap_or(PRIMER)
                } else {
                    Color32::from_rgb(40, 45, 58)
                };
                // a tick at the real place: from the ring for a cut, from the
                // purple line for a primer
                let from = if *is_primer { r + 8.0 * z } else { r };
                let p1 = polar(center, r + 12.0 * z, a);
                p.line_segment(
                    [polar(center, from, a), p1],
                    Stroke::new(
                        1.1 * z,
                        if *is_primer {
                            PRIMER
                        } else {
                            Color32::from_rgb(90, 95, 110)
                        },
                    ),
                );
                // the name hugs the circle, and is joined to its tick
                let dy = ly - center.y;
                let dx = (ring_r * ring_r - dy * dy).max(49.0 * z * z).sqrt();
                let anchor = Pos2::new(center.x + if right { dx } else { -dx }, ly);
                p.line_segment(
                    [p1, anchor],
                    Stroke::new(
                        0.7 * z,
                        if *is_primer {
                            Color32::from_rgb(196, 170, 222)
                        } else {
                            Color32::from_rgb(185, 190, 198)
                        },
                    ),
                );
                let galley = ui.painter().layout_no_wrap(text.clone(), font.clone(), colour);
                let at = Pos2::new(
                    if right {
                        anchor.x + 4.0 * z
                    } else {
                        anchor.x - 4.0 * z - galley.size().x
                    },
                    ly - galley.size().y * 0.5,
                );
                if !app.bold_font {
                    // no bold face on this machine: thicken by drawing twice
                    let twin = ui.painter().layout_no_wrap(text.clone(), font.clone(), colour);
                    p.add(egui::epaint::TextShape::new(
                        at + Vec2::new(0.6, 0.0),
                        twin,
                        colour,
                    ));
                }
                let rect = Rect::from_min_size(at, galley.size());
                p.add(egui::epaint::TextShape::new(at, galley, colour));
                margin_rects.push(rect.expand(2.0));
                margin_hits.push((rect.expand(3.0), tip.clone(), *primer_i));
            }
        }
    }
    if let Some(pp) = hover_pos {
        if let Some((_, tip, _)) = margin_hits.iter().find(|(rc, ..)| rc.contains(pp)) {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Help);
            resp.clone().on_hover_text_at_pointer(tip.clone());
        }
    }

    for (i, f) in feats.iter().enumerate() {
        if !app.view.show_features {
            break;
        }
        let lane = lane_of[i];
        let rr = r - ring - (40.0 + lane as f32 * 28.0) * z;
        let col = feature_color(f);
        let selected = app.doc().selected_feature == Some(i);
        let pieces = f.pieces(n);
        let mut arc_zone: Option<(f32, f32)> = None;
        let w = if selected { 20.5 * z } else { 19.0 * z };
        let hovered = hover_pos
            .map(|pp| {
                pieces.iter().any(|pc| {
                    on_arc(
                        pp,
                        center,
                        rr,
                        angle_of(pc.start, n),
                        angle_of(pc.end, n),
                        12.5 * z,
                    )
                })
            })
            .unwrap_or(false);
        let w = if hovered { 20.5 * z } else { w };
        for pc in &pieces {
            let a0 = angle_of(pc.start, n);
            let a1 = angle_of(pc.end, n);
            arc_hits.push((i, rr, a0, a1, w * 0.5 + 3.0 * z));
            let outline = if selected {
                Some(Stroke::new(1.6 * z, Color32::from_rgb(30, 60, 110)))
            } else if hovered {
                Some(Stroke::new(1.3 * z, Color32::from_rgb(70, 95, 140)))
            } else {
                Some(Stroke::new(0.7 * z, darker(col, 0.62)))
            };
            draw_arrow_arc(&p, center, rr, w, a0, a1, f.strand, col, outline, f.arrow);
            arc_zone = Some(match arc_zone {
                Some((s, e)) => (s.min(a0), e.max(a1)),
                None => (a0, a1),
            });
        }
        let (a0, a1) = arc_zone.unwrap_or((
            angle_of(f.start, n),
            angle_of(f.start + f.len(n), n),
        ));

        // the name inside the arrow, as large as the shaft will carry
        let shaft = ((a1 - a0).abs() * rr - w * 1.8).max(0.0);
        let mut name_font = None;
        for size in [13.0f32, 12.0, 11.0, 10.0] {
            let font = FontId::proportional(size * z);
            let s = ui
                .painter()
                .layout_no_wrap(f.name.clone(), font.clone(), Color32::BLACK)
                .size();
            // the row height carries spacing the letters do not use
            if s.x + 6.0 * z <= shaft && s.y - 3.5 * z <= w {
                name_font = Some(font);
                break;
            }
        }
        let inside = name_font.is_some();
        if let Some(font) = name_font {
            // keep the text clear of the head end
            let pad = (w * 1.8 / rr) * 0.5;
            let (ta, tb) = if f.strand < 0 {
                (a0 + pad * 2.0, a1)
            } else {
                (a0, a1 - pad * 2.0)
            };
            arc_text(&p, ui, center, rr, (ta + tb) * 0.5, &f.name, font, on_fill(col));
        }

        // a feature too small for an inside name keeps its outside label
        if !inside {
            let mid = (a0 + a1) / 2.0;
            let right = mid.cos() >= 0.0;
            let anchor = Pos2::new(
                center.x + (rr + 6.0 * z) * mid.cos(),
                center.y + (rr + 6.0 * z) * mid.sin(),
            );
            let label_r = r + 112.0 * z;
            let mut ly = center.y + label_r * mid.sin();
            let lx = center.x + label_r * mid.cos();
            // avoid stacking labels on top of each other
            let sidef = if right { 1.0 } else { -1.0 };
            let text = format!("{} ({} bp)", f.name, f.len(n));
            let size = ui
                .painter()
                .layout_no_wrap(text.clone(), FontId::proportional(11.5 * z), Color32::BLACK)
                .size();
            let probe = |y: f32| {
                let origin = Pos2::new(
                    if right { lx + 3.0 * z } else { lx - 3.0 * z - size.x },
                    y - size.y * 0.5,
                );
                Rect::from_min_size(origin, size)
            };
            loop {
                let clash = label_slots
                    .iter()
                    .any(|(y, s)| *s == sidef && (*y - ly).abs() < 14.0 * z)
                    || margin_rects.iter().any(|m| m.intersects(probe(ly)));
                if clash {
                    ly += 14.0 * z;
                } else {
                    break;
                }
            }
            label_slots.push((ly, sidef));
            let lp = Pos2::new(lx, ly);
            p.line_segment(
                [anchor, lp],
                Stroke::new(0.8 * z, Color32::from_rgb(180, 184, 192)),
            );
            let galley = p.text(
                lp + Vec2::new(if right { 3.0 * z } else { -3.0 * z }, 0.0),
                if right {
                    Align2::LEFT_CENTER
                } else {
                    Align2::RIGHT_CENTER
                },
                text,
                FontId::proportional(11.5 * z),
                Color32::from_rgb(45, 50, 60),
            );
            label_hits.push((i, galley.expand(3.0)));
        }
    }

    // hovering a feature or its name shows what you can set in the editor:
    // its type, pieces, length and note
    if let Some(pp) = hover_pos {
        let hit = arc_hits
            .iter()
            .find(|(_, rr, a0, a1, half)| on_arc(pp, center, *rr, *a0, *a1, *half))
            .map(|(i, ..)| *i)
            .or_else(|| {
                label_hits
                    .iter()
                    .find(|(_, rc)| rc.contains(pp))
                    .map(|(i, _)| *i)
            });
        if let Some(i) = hit {
            let f = &app.doc().dna.features[i];
            let mut tip = format!(
                "{} · {} · {} {}\n{} → {}",
                f.name,
                f.kind.label(),
                f.len(n),
                app.doc().dna.unit(),
                f.start + 1,
                f.end
            );
            if f.pieces(n).len() > 1 {
                let parts: Vec<String> = f
                    .pieces(n)
                    .iter()
                    .map(|p| format!("{}–{}", p.start + 1, p.end))
                    .collect();
                tip.push_str(&format!("\nin {} pieces: {}", parts.len(), parts.join(", ")));
            }
            tip.push_str(&format!(
                "\n{} · reads {}",
                if f.arrow { "arrow" } else { "box" },
                if f.strand < 0 { "reverse" } else { "forward" }
            ));
            if !f.note.is_empty() {
                tip.push_str(&format!("\nnote: {}", f.note));
            }
            tip.push_str("\ndouble-click to edit");
            ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
            resp.clone().on_hover_text_at_pointer(tip);
        }
    }

    // matches from Find, as small arrows riding the ruler band
    let hits = app.doc().find_hits.clone();
    if !hits.is_empty() {
        let (cs, ce) = app.doc().sel();
        for (s, e, strand) in &hits {
            let a0 = angle_of(*s, n);
            let a1 = angle_of((*e).min(n), n);
            let current = *s == cs && (*e).min(n) == ce && cs != ce;
            let col = if current {
                Color32::from_rgb(208, 36, 108)
            } else {
                Color32::from_rgb(244, 132, 54)
            };
            draw_arrow_arc(
                &p,
                center,
                r - ring * 0.5,
                ring + 10.0 * z,
                a0,
                a1,
                *strand,
                col,
                Some(Stroke::new(0.8 * z, darker(col, 0.6))),
                true,
            );
        }
    }

    // what is under the pointer: a label first, then an arc
    let feature_under = |pp: Pos2| -> Option<usize> {
        label_hits
            .iter()
            .find(|(_, r)| r.contains(pp))
            .map(|(i, _)| *i)
            .or_else(|| {
                arc_hits
                    .iter()
                    .find(|(_, rr, a0, a1, half)| on_arc(pp, center, *rr, *a0, *a1, *half))
                    .map(|(i, ..)| *i)
            })
    };
    let hovered_feature = hover_pos.and_then(feature_under);
    if let Some(hi) = hovered_feature {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        let f = &feats[hi];
        let text = format!(
            "{} · {} · {}–{} ({} {}) · {} strand\nclick to select (Ctrl+C copies it), double-click to edit",
            f.name,
            f.kind.label(),
            f.start + 1,
            f.start + f.len(n),
            f.len(n),
            app.doc().dna.unit(),
            if f.strand < 0 { "reverse" } else { "forward" }
        );
        resp.clone().on_hover_text_at_pointer(text);
    }
    if let Some(pp) = resp.interact_pointer_pos() {
        if resp.clicked() || resp.double_clicked() {
            clicked_feature = feature_under(pp);
        }
    }

    // centre caption
    let d = app.doc();
    p.text(
        center - Vec2::new(0.0, 12.0 * z),
        Align2::CENTER_CENTER,
        &d.dna.name,
        FontId::proportional(18.0 * z),
        Color32::from_rgb(35, 40, 50),
    );
    p.text(
        center + Vec2::new(0.0, 8.0),
        Align2::CENTER_CENTER,
        format!("{} {}", d.dna.len(), d.dna.unit()),
        FontId::proportional(13.0 * z),
        Color32::from_rgb(90, 96, 108),
    );
    p.text(
        center + Vec2::new(0.0, 26.0 * z),
        Align2::CENTER_CENTER,
        if d.dna.kind.is_nucleic() {
            format!(
                "{} {} · GC {:.1}%",
                if d.dna.circular { "circular" } else { "linear" },
                d.dna.kind.label(),
                d.dna.gc_percent()
            )
        } else {
            format!("protein · {:.1} kDa", d.dna.molecular_weight_kda())
        },
        FontId::proportional(11.0 * z),
        Color32::from_rgb(120, 126, 138),
    );

    // selection wedge
    let (sa, sb) = d.sel();
    if sb > sa {
        let a0 = angle_of(sa, n);
        let a1 = angle_of(sb, n);
        let pts = arc_points(center, r + 3.0 * z, a0, a1);
        p.add(egui::Shape::line(
            pts,
            Stroke::new(4.0 * z, Color32::from_rgba_unmultiplied(70, 120, 210, 130)),
        ));
    }

    if let Some(i) = clicked_feature {
        let (s, e) = {
            let f = &app.doc().dna.features[i];
            (f.start, f.end)
        };
        let d = app.doc_mut();
        d.selected_feature = Some(i);
        d.select(s, e);
        if resp.double_clicked() {
            app.open_feature_editor(i);
        }
    } else if let Some(pp) = resp.interact_pointer_pos().filter(|_| resp.clicked()) {
        // a primer's arrow, or its name out in the margin, opens the primer
        let on_primer = primer_hits
            .iter()
            .find(|(_, rr, a0, a1, half)| on_arc(pp, center, *rr, *a0, *a1, *half))
            .map(|(pi, ..)| *pi)
            .or_else(|| {
                margin_hits
                    .iter()
                    .find(|(rc, _, pi)| pi.is_some() && rc.contains(pp))
                    .and_then(|(_, _, pi)| *pi)
            });
        if let Some(pi) = on_primer {
            primer_clicked = true;
            if let Some((s, e)) = primer_span(app, pi) {
                let d = app.doc_mut();
                d.selected_primer = Some(pi);
                d.select(s, e);
            } else {
                app.doc_mut().selected_primer = Some(pi);
            }
            app.open_primer_editor(pi);
        } else {
            // click on the backbone moves the cursor
            let v = pp - center;
            let dist = v.length();
            if (dist - r).abs() < 26.0 * z {
                let mut a = v.y.atan2(v.x) + std::f32::consts::FRAC_PI_2;
                if a < 0.0 {
                    a += TAU;
                }
                let bp = ((a / TAU) * n as f32) as usize;
                let d = app.doc_mut();
                d.cursor = bp.min(n);
                d.anchor = d.cursor;
                d.selected_feature = None;
            }
        }
    }
    if resp.double_clicked() && clicked_feature.is_none() && !primer_clicked {
        app.doc_mut().tab = Tab::Sequence;
    }
    // after a zoom the middle of the molecule should still be in view
    if std::mem::take(&mut app.doc_mut().recenter) {
        ui.scroll_to_rect(
            Rect::from_center_size(center, Vec2::splat(8.0)),
            Some(egui::Align::Center),
        );
    }
}

/// Distance between the two lines of the backbone.
const RING_GAP: f32 = 4.5;

/// Turn an angle so text set at it is never upside down.
fn readable(angle: f32) -> f32 {
    let wrapped = (angle + std::f32::consts::PI).rem_euclid(TAU) - std::f32::consts::PI;
    if wrapped.abs() > std::f32::consts::FRAC_PI_2 {
        wrapped - std::f32::consts::PI * wrapped.signum()
    } else {
        wrapped
    }
}

/// Draw text centred on a point and turned to the given angle.
fn text_rotated(
    p: &egui::Painter,
    ui: &egui::Ui,
    at: Pos2,
    angle: f32,
    text: String,
    font: FontId,
    color: Color32,
) {
    let galley = ui.painter().layout_no_wrap(text, font, color);
    let size = galley.size();
    let dir = Vec2::angled(angle);
    let perp = Vec2::angled(angle + std::f32::consts::FRAC_PI_2);
    let pos = at - dir * (size.x / 2.0) - perp * (size.y / 2.0);
    p.add(egui::epaint::TextShape::new(pos, galley, color).with_angle(angle));
}

/// Set a short piece of text along the circle, letter by letter, centred on an
/// angle. It is turned the way round that reads upright at that part of the
/// ring, so a name inside a feature never prints upside down.
fn arc_text(
    p: &egui::Painter,
    ui: &egui::Ui,
    center: Pos2,
    radius: f32,
    mid: f32,
    text: &str,
    font: FontId,
    color: Color32,
) {
    let radius = radius.max(1.0);
    let flip = (mid + std::f32::consts::FRAC_PI_2).cos() < 0.0;
    let dir = if flip { -1.0 } else { 1.0 };
    let glyphs: Vec<_> = text
        .chars()
        .map(|c| ui.painter().layout_no_wrap(c.to_string(), font.clone(), color))
        .collect();
    let total: f32 = glyphs.iter().map(|g| g.size().x).sum();
    let height = glyphs.first().map(|g| g.size().y).unwrap_or(0.0);
    let mut a = mid - dir * (total / radius) * 0.5;
    for g in glyphs {
        let w = g.size().x;
        let ca = a + dir * (w / radius) * 0.5;
        let angle = if flip {
            ca - std::f32::consts::FRAC_PI_2
        } else {
            ca + std::f32::consts::FRAC_PI_2
        };
        let along = Vec2::angled(angle);
        let perp = Vec2::angled(angle + std::f32::consts::FRAC_PI_2);
        let at = polar(center, radius, ca) - along * (w / 2.0) - perp * (height / 2.0);
        p.add(egui::epaint::TextShape::new(at, g, color).with_angle(angle));
        a += dir * (w / radius);
    }
}

/// Black or white, whichever reads better on this fill colour.
pub fn on_fill(c: Color32) -> Color32 {
    let lum = 0.299 * c.r() as f32 + 0.587 * c.g() as f32 + 0.114 * c.b() as f32;
    if lum > 140.0 {
        Color32::from_rgb(28, 32, 40)
    } else {
        Color32::from_rgb(252, 252, 253)
    }
}

fn polar(center: Pos2, r: f32, a: f32) -> Pos2 {
    Pos2::new(center.x + r * a.cos(), center.y + r * a.sin())
}

fn darker(c: Color32, f: f32) -> Color32 {
    Color32::from_rgb(
        (c.r() as f32 * f) as u8,
        (c.g() as f32 * f) as u8,
        (c.b() as f32 * f) as u8,
    )
}

/// A feature drawn as a ribbon bent along the circle, with a tapered head at
/// the end it points to. The head shrinks for short features, so a 15 bp part
/// still reads as a small block rather than a lopsided blob.
#[allow(clippy::too_many_arguments)]
/// Draw a feature as a band on the circle, with an arrow head at its reading
/// end when `head_on`.
fn draw_arrow_arc(
    p: &egui::Painter,
    center: Pos2,
    r_mid: f32,
    width: f32,
    a0: f32,
    a1: f32,
    strand: i8,
    fill: Color32,
    outline: Option<Stroke>,
    head_on: bool,
) {
    let half = width * 0.5;
    let r_mid = r_mid.max(1.0);
    // keep a very short feature visible: never thinner than a few pixels of arc
    let min_span = 5.0 / r_mid;
    let mut span = (a1 - a0).abs();
    let (mut a0, mut a1) = (a0, a1);
    if span < min_span {
        let mid = (a0 + a1) * 0.5;
        a0 = mid - min_span * 0.5;
        a1 = mid + min_span * 0.5;
        span = min_span;
    }
    // a head about 1.6 ribbon widths long, but never more than half the feature
    let full_head = width * 1.6 / r_mid;
    let head = full_head.min(span * 0.5);
    // a head with no room to run gets a proportionally smaller flare, so short
    // features read as small blocks instead of lopsided blobs
    let flare = (head / full_head).clamp(0.0, 1.0);
    let barb = width * (0.5 + 0.45 * flare);
    let head = if span * r_mid < 7.0 || !head_on {
        0.0
    } else {
        head
    };
    let forward = strand >= 0;
    let (shaft_from, shaft_to, tip_a, neck_a) = if head <= 0.0 {
        (a0, a1, a1, a1)
    } else if forward {
        (a0, a1 - head, a1, a1 - head)
    } else {
        (a0 + head, a1, a0, a0 + head)
    };

    let steps = ((span / TAU) * 260.0).ceil().max(2.0) as usize;
    let along = |t: f32| shaft_from + (shaft_to - shaft_from) * t;

    // filled shaft, as a strip of triangles so any curvature stays clean
    let mut mesh = egui::epaint::Mesh::default();
    for i in 0..=steps {
        let a = along(i as f32 / steps as f32);
        mesh.colored_vertex(polar(center, r_mid - half, a), fill);
        mesh.colored_vertex(polar(center, r_mid + half, a), fill);
        if i > 0 {
            let b = (i as u32) * 2;
            mesh.add_triangle(b - 2, b - 1, b);
            mesh.add_triangle(b - 1, b + 1, b);
        }
    }
    p.add(egui::Shape::mesh(mesh));

    // the head
    if head > 0.0 {
        p.add(egui::Shape::convex_polygon(
            vec![
                polar(center, r_mid + barb, neck_a),
                polar(center, r_mid, tip_a),
                polar(center, r_mid - barb, neck_a),
            ],
            fill,
            Stroke::NONE,
        ));
    }

    if let Some(stroke) = outline {
        let mut pts: Vec<Pos2> = (0..=steps)
            .map(|i| polar(center, r_mid + half, along(i as f32 / steps as f32)))
            .collect();
        if forward && head > 0.0 {
            pts.push(polar(center, r_mid + barb, neck_a));
            pts.push(polar(center, r_mid, tip_a));
            pts.push(polar(center, r_mid - barb, neck_a));
        }
        pts.extend(
            (0..=steps)
                .rev()
                .map(|i| polar(center, r_mid - half, along(i as f32 / steps as f32))),
        );
        if !forward && head > 0.0 {
            pts.push(polar(center, r_mid - barb, neck_a));
            pts.push(polar(center, r_mid, tip_a));
            pts.push(polar(center, r_mid + barb, neck_a));
        }
        p.add(egui::Shape::closed_line(pts, stroke));
    }
}

/// Is this point on the ring segment between two angles?
fn on_arc(p: Pos2, center: Pos2, radius: f32, a0: f32, a1: f32, half_width: f32) -> bool {
    let v = p - center;
    let dist = v.length();
    if (dist - radius).abs() > half_width {
        return false;
    }
    let a = v.y.atan2(v.x);
    let span = (a1 - a0).rem_euclid(TAU);
    let from = (a - a0).rem_euclid(TAU);
    // give very short features a little slack so they stay clickable
    from <= span.max(0.02)
}

/// The outline of a feature bar on the linear map: a rectangle when the arrow
/// is off or the bar is too short for a head, otherwise a bar with a head at
/// its reading end.
pub fn bar_points(r: Rect, strand: i8, arrow_on: bool, z: f32) -> Vec<Pos2> {
    let arrow = if arrow_on {
        (r.width() * 0.45).min(16.0 * z)
    } else {
        0.0
    };
    let barb = (if arrow > 3.0 * z { 15.0 } else { 11.0 }) * z;
    // the head is never wider than the bar it grows out of, otherwise a thin
    // bar gets a flare that reads as a shape of its own
    let barb = barb.min((r.height() * 0.5 - 2.0 * z).max(1.0));
    if arrow <= 3.0 * z {
        vec![
            Pos2::new(r.left(), r.top()),
            Pos2::new(r.right(), r.top()),
            Pos2::new(r.right(), r.bottom()),
            Pos2::new(r.left(), r.bottom()),
        ]
    } else if strand < 0 {
        vec![
            Pos2::new(r.left(), r.center().y),
            Pos2::new(r.left() + arrow, r.center().y - barb),
            Pos2::new(r.left() + arrow, r.top() + 2.0 * z),
            Pos2::new(r.right(), r.top() + 2.0 * z),
            Pos2::new(r.right(), r.bottom() - 2.0 * z),
            Pos2::new(r.left() + arrow, r.bottom() - 2.0 * z),
            Pos2::new(r.left() + arrow, r.center().y + barb),
        ]
    } else {
        vec![
            Pos2::new(r.left(), r.top() + 2.0 * z),
            Pos2::new(r.right() - arrow, r.top() + 2.0 * z),
            Pos2::new(r.right() - arrow, r.center().y - barb),
            Pos2::new(r.right(), r.center().y),
            Pos2::new(r.right() - arrow, r.center().y + barb),
            Pos2::new(r.right() - arrow, r.bottom() - 2.0 * z),
            Pos2::new(r.left(), r.bottom() - 2.0 * z),
        ]
    }
}

fn linear_map(app: &mut App, ui: &mut egui::Ui) {
    let zoom = app.doc().zoom;
    // the zoom scales the drawing, so text and the gaps around it scale too
    let z = zoom;
    let avail = ui.available_size();
    let w = (avail.x - 40.0).max(600.0) * zoom;
    // taller when zoomed in, so the stacked names still have room
    let h = (avail.y - 30.0).max(360.0).max(420.0 * z);
    let (rect, resp) = ui.allocate_exact_size(Vec2::new(w + 40.0, h), Sense::click());
    let p = ui.painter_at(rect);
    p.rect_filled(rect, 0.0, Color32::from_rgb(252, 252, 253));
    let n = app.doc().dna.len().max(1);
    let x0 = rect.left() + 24.0;
    let x1 = rect.right() - 24.0;
    let span = x1 - x0;
    let y = rect.top() + h * 0.5;
    let xof = |pos: usize| x0 + span * (pos as f32 / n as f32);

    // backbone
    p.line_segment(
        [Pos2::new(x0, y), Pos2::new(x1, y)],
        Stroke::new(3.0 * z, Color32::from_rgb(70, 75, 85)),
    );

    // ruler
    let step = nice_step(n);
    let mut pos = 0;
    while pos <= n {
        let x = xof(pos);
        p.line_segment(
            [Pos2::new(x, y + 4.0 * z), Pos2::new(x, y + 12.0 * z)],
            Stroke::new(1.0 * z, Color32::from_rgb(150, 155, 165)),
        );
        p.text(
            Pos2::new(x, y + 24.0 * z),
            Align2::CENTER_CENTER,
            format!("{}", pos),
            FontId::proportional(13.5 * z),
            Color32::from_rgb(52, 57, 68),
        );
        pos += step;
    }

    let primers_here = app.view.show_primers
        && app.doc().dna.kind.is_nucleic()
        && !app.doc().dna.primers.is_empty();

    // features above the line
    let feats = app.doc().dna.features.clone();
    let lane_of = lanes(&feats, n);
    let mut clicked: Option<usize> = None;
    let mut hits: Vec<(usize, Rect)> = Vec::new();
    // where feature names already sit, so two names never print on each other
    let mut name_slots: Vec<Rect> = Vec::new();
    let hover_pos = resp.hover_pos();
    if app.view.show_features {
        for (i, f) in feats.iter().enumerate() {
            let fy = y - (if primers_here { 70.0 } else { 40.0 } + lane_of[i] as f32 * 40.0) * z;
            let col = feature_color(f);
            let pieces = f.pieces(n);
            let rects: Vec<Rect> = pieces
                .iter()
                .map(|pc| {
                    let a = xof(pc.start);
                    let b = xof(pc.end);
                    // keep short features visible, and give the head room to taper
                    Rect::from_min_max(
                        Pos2::new(a, fy - 15.0 * z),
                        Pos2::new(b.max(a + 6.0 * z), fy + 15.0 * z),
                    )
                })
                .collect();
            if rects.is_empty() {
                continue;
            }
            let widest = rects
                .iter()
                .cloned()
                .max_by(|a, b| a.width().partial_cmp(&b.width()).unwrap())
                .unwrap();
            let r = widest;
            let arrow = if f.arrow {
                (r.width() * 0.45).min(16.0 * z)
            } else {
                0.0
            };
            // the name goes inside the arrow when it fits, otherwise above it
            let mut name_font = FontId::proportional(13.0);
            let mut tsize = Vec2::ZERO;
            let mut inside = false;
            for size in [13.0f32, 12.0, 11.0] {
                let font = FontId::proportional(size * z);
                tsize = ui
                    .painter()
                    .layout_no_wrap(f.name.clone(), font.clone(), Color32::BLACK)
                    .size();
                name_font = font;
                if tsize.x + 8.0 * z <= r.width() - arrow && tsize.y + 4.0 * z <= r.height() {
                    inside = true;
                    break;
                }
            }
            let mut name_rect = Rect::from_center_size(
                Pos2::new(r.center().x, fy - 26.0 * z),
                Vec2::new(tsize.x.max(24.0 * z), 15.0 * z),
            );
            if !inside {
                while name_slots
                    .iter()
                    .any(|s| s.intersects(name_rect.expand2(Vec2::new(3.0 * z, 0.0))))
                {
                    name_rect = name_rect.translate(Vec2::new(0.0, -15.0 * z));
                }
                name_slots.push(name_rect);
            }
            let mut zone = rects[0];
            for rr in &rects[1..] {
                zone = zone.union(*rr);
            }
            let zone = if inside {
                zone.expand(3.0 * z)
            } else {
                zone.expand(3.0 * z).union(name_rect)
            };
            let hovered = hover_pos.map(|pp| zone.contains(pp)).unwrap_or(false);
            let selected = app.doc().selected_feature == Some(i);
            let stroke = Stroke::new(
                (if selected {
                    1.6
                } else if hovered {
                    1.3
                } else {
                    0.7
                }) * z,
                if selected {
                    Color32::from_rgb(30, 60, 110)
                } else if hovered {
                    Color32::from_rgb(70, 95, 140)
                } else {
                    darker(col, 0.62)
                },
            );
            // every piece of the feature is drawn; a split feature shows as
            // separate bars on the same line
            for piece in &rects {
                let pts = bar_points(*piece, f.strand, f.arrow, z);
                // the body, then its edge, drawn as a closed outline so the
                // concave notch of the head stays crisp
                p.add(egui::Shape::Path(egui::epaint::PathShape {
                    points: pts.clone(),
                    closed: true,
                    fill: col,
                    stroke: egui::epaint::PathStroke::NONE,
                }));
                p.add(egui::Shape::closed_line(pts, stroke));
            }
            if inside {
                let cx = if f.strand < 0 {
                    r.center().x + arrow * 0.5
                } else {
                    r.center().x - arrow * 0.5
                };
                p.text(
                    Pos2::new(cx, r.center().y),
                    Align2::CENTER_CENTER,
                    &f.name,
                    name_font,
                    on_fill(col),
                );
            } else {
                if name_rect.center().y < fy - 29.0 * z {
                    // the name had to move up: join it to its arrow with a hair line
                    p.line_segment(
                        [
                            Pos2::new(r.center().x, name_rect.bottom()),
                            Pos2::new(r.center().x, fy - 16.0 * z),
                        ],
                        Stroke::new(0.6 * z, Color32::from_rgb(190, 194, 202)),
                    );
                }
                p.text(
                    name_rect.center(),
                    Align2::CENTER_CENTER,
                    &f.name,
                    name_font,
                    Color32::from_rgb(45, 50, 60),
                );
            }
            hits.push((i, zone));
        }
    }

    // primers: a purple line just above the backbone, named in purple above it
    let mut linear_primer_hits: Vec<(usize, Rect)> = Vec::new();
    if primers_here {
        let primers = app.doc().dna.primers.clone();
        let seq = app.doc().dna.seq.clone();
        let circular = app.doc().dna.circular;
        let py = y - 9.0 * z;
        let mut row_end = [f32::MIN; 3];
        for (pi, prim) in primers.iter().enumerate() {
            let chosen = app.doc().selected_primer == Some(pi);
            for b in crate::tools::primer_binds(&seq, circular, &prim.seq) {
                let a = xof(b.start);
                let c = xof(b.end.min(n)).max(a + 16.0 * z);
                let half = (if chosen { 2.6 } else { 1.7 }) * z;
                let tip = ((c - a) * 0.4).min(9.0 * z);
                let pts = if b.strand < 0 {
                    vec![
                        Pos2::new(a, py),
                        Pos2::new(a + tip, py - half * 2.6),
                        Pos2::new(a + tip, py - half),
                        Pos2::new(c, py - half),
                        Pos2::new(c, py + half),
                        Pos2::new(a + tip, py + half),
                        Pos2::new(a + tip, py + half * 2.6),
                    ]
                } else {
                    vec![
                        Pos2::new(a, py - half),
                        Pos2::new(c - tip, py - half),
                        Pos2::new(c - tip, py - half * 2.6),
                        Pos2::new(c, py),
                        Pos2::new(c - tip, py + half * 2.6),
                        Pos2::new(c - tip, py + half),
                        Pos2::new(a, py + half),
                    ]
                };
                p.add(egui::Shape::Path(egui::epaint::PathShape {
                    points: pts,
                    closed: true,
                    fill: prim.colour(),
                    stroke: egui::epaint::PathStroke::NONE,
                }));
                // the name above it, stacked the way the enzyme names are
                let text = format!("{} ({})", prim.name, b.start + 1);
                let font = enzyme_font(app, 10.5 * z);
                let galley = ui
                    .painter()
                    .layout_no_wrap(text.clone(), font.clone(), prim.colour());
                let cx = (a + c) * 0.5;
                let left = (cx - galley.size().x * 0.5)
                    .clamp(rect.left() + 4.0, (rect.right() - galley.size().x - 4.0).max(rect.left() + 4.0));
                let row = row_end.iter().position(|e| left > *e).unwrap_or(0);
                row_end[row] = cx + galley.size().x * 0.5 + 8.0 * z;
                let ty = py - (14.0 + row as f32 * 14.0) * z;
                let at = Pos2::new(left, ty - galley.size().y * 0.5);
                if !app.bold_font {
                    let twin = ui
                        .painter()
                        .layout_no_wrap(text, font, prim.colour());
                    p.add(egui::epaint::TextShape::new(
                        at + Vec2::new(0.6, 0.0),
                        twin,
                        prim.colour(),
                    ));
                }
                // the arrow and its name both take clicks
                let name_zone = Rect::from_min_size(at, galley.size()).expand(3.0);
                let zone =
                    Rect::from_min_max(Pos2::new(a, py - 7.0 * z), Pos2::new(c, py + 7.0 * z));
                linear_primer_hits.push((pi, zone));
                linear_primer_hits.push((pi, name_zone));
                p.add(egui::epaint::TextShape::new(at, galley, prim.colour()));
                if row > 0 {
                    p.line_segment(
                        [Pos2::new(cx, ty + 7.0 * z), Pos2::new(cx, py - 6.0 * z)],
                        Stroke::new(0.6 * z, Color32::from_rgb(196, 170, 222)),
                    );
                }
                if hover_pos
                    .map(|pp| zone.contains(pp) || name_zone.contains(pp))
                    .unwrap_or(false)
                {
                    ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                    resp.clone().on_hover_text_at_pointer(format!(
                        "{} · {} bases · Tm {:.1} °C · reads {}\n{}\nclick to edit it",
                        prim.name,
                        prim.seq.len(),
                        crate::bio::tm(&prim.seq),
                        prim.direction_label(),
                        prim.seq
                    ));
                }
            }
        }
    }

    // matches from Find, marked on the backbone itself
    let found = app.doc().find_hits.clone();
    if !found.is_empty() {
        let (cs, ce) = app.doc().sel();
        for (s, e, strand) in &found {
            let a = xof(*s);
            let b = xof((*e).min(n)).max(a + 7.0 * z);
            let current = *s == cs && (*e).min(n) == ce && cs != ce;
            let col = if current {
                Color32::from_rgb(208, 36, 108)
            } else {
                Color32::from_rgb(244, 132, 54)
            };
            let tip = ((b - a) * 0.4).min(7.0 * z);
            let pts = if *strand < 0 {
                vec![
                    Pos2::new(a, y),
                    Pos2::new(a + tip, y - 6.0 * z),
                    Pos2::new(b, y - 6.0 * z),
                    Pos2::new(b, y + 6.0 * z),
                    Pos2::new(a + tip, y + 6.0 * z),
                ]
            } else {
                vec![
                    Pos2::new(a, y - 6.0 * z),
                    Pos2::new(b - tip, y - 6.0 * z),
                    Pos2::new(b, y),
                    Pos2::new(b - tip, y + 6.0 * z),
                    Pos2::new(a, y + 6.0 * z),
                ]
            };
            p.add(egui::Shape::Path(egui::epaint::PathShape {
                points: pts.clone(),
                closed: true,
                fill: col,
                stroke: egui::epaint::PathStroke::NONE,
            }));
            p.add(egui::Shape::closed_line(
                pts,
                Stroke::new(0.8 * z, darker(col, 0.6)),
            ));
        }
    }

    let feature_under = |pp: Pos2| -> Option<usize> {
        hits.iter().find(|(_, r)| r.contains(pp)).map(|(i, _)| *i)
    };
    if let Some(hi) = hover_pos.and_then(feature_under) {
        ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
        let f = &feats[hi];
        let text = format!(
            "{} · {} · {}–{} ({} {}) · {} strand\nclick to select (Ctrl+C copies it), double-click to edit",
            f.name,
            f.kind.label(),
            f.start + 1,
            f.start + f.len(n),
            f.len(n),
            app.doc().dna.unit(),
            if f.strand < 0 { "reverse" } else { "forward" }
        );
        resp.clone().on_hover_text_at_pointer(text);
    }
    if let Some(pp) = resp.interact_pointer_pos() {
        if resp.clicked() || resp.double_clicked() {
            clicked = feature_under(pp);
        }
    }

    // enzyme sites below, each name a hover away from its details
    if app.view.show_enzymes && app.doc().dna.kind.is_nucleic() {
        let vis = app.doc().visible_enzymes();
        let mut marks: Vec<(usize, String, String)> = Vec::new();
        for (e, sites) in vis {
            let count = sites.len();
            for site in sites {
                let tip = format!(
                    "{}\nrecognises {} · cuts the top strand at {} · leaves {}\n{} in this molecule",
                    e.name,
                    e.display_site(),
                    site.cut + 1,
                    e.overhang.label(),
                    if count == 1 {
                        "the only site".to_string()
                    } else {
                        format!("{} sites", count)
                    }
                );
                marks.push((site.cut, e.name.to_string(), tip));
            }
        }
        marks.sort_by(|a, b| a.0.cmp(&b.0));
        // stack labels into as many rows as it takes so none overlap
        let mut row_end = [f32::MIN; 10];
        for (cut, name, tip) in marks.iter().take(120) {
            let x = xof(*cut);
            let text = format!("{} {}", name, cut + 1);
            let font = enzyme_font(app, 10.5 * z);
            let half = (text.len() as f32 * 3.45 + 5.0) * z;
            let row = (0..row_end.len())
                .find(|r| x - half > row_end[*r])
                .unwrap_or_else(|| {
                    // everything is busy: use the row that frees up first
                    let mut best = 0;
                    for r in 1..row_end.len() {
                        if row_end[r] < row_end[best] {
                            best = r;
                        }
                    }
                    best
                });
            row_end[row] = x + half;
            let ty = y + (34.0 + row as f32 * 14.0) * z;
            p.line_segment(
                [Pos2::new(x, y - 6.0 * z), Pos2::new(x, ty - 6.0 * z)],
                Stroke::new(0.8 * z, Color32::from_rgb(170, 175, 185)),
            );
            let colour = Color32::from_rgb(40, 45, 58);
            if !app.bold_font {
                p.text(
                    Pos2::new(x + 0.6 * z, ty),
                    Align2::CENTER_CENTER,
                    text.clone(),
                    font.clone(),
                    colour,
                );
            }
            let galley = p.text(Pos2::new(x, ty), Align2::CENTER_CENTER, text, font, colour);
            let zone = galley.expand(3.0 * z).union(Rect::from_min_max(
                Pos2::new(x - 3.0 * z, y - 6.0 * z),
                Pos2::new(x + 3.0 * z, ty),
            ));
            if hover_pos.map(|pp| zone.contains(pp)).unwrap_or(false) {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Help);
                resp.clone().on_hover_text_at_pointer(tip.clone());
            }
        }
    }

    // selection
    let (sa, sb) = app.doc().sel();
    if sb > sa {
        let r = Rect::from_min_max(
            Pos2::new(xof(sa), y - 14.0 * z),
            Pos2::new(xof(sb).max(xof(sa) + 2.0), y + 14.0 * z),
        );
        p.rect_filled(r, 2.0, Color32::from_rgba_unmultiplied(70, 120, 210, 60));
    }

    p.text(
        Pos2::new(rect.center().x, rect.top() + 16.0 * z),
        Align2::CENTER_CENTER,
        format!(
            "{} — {} {}, {}",
            app.doc().dna.name,
            app.doc().dna.len(),
            app.doc().dna.unit(),
            if app.doc().dna.circular {
                "circular (shown linearised)"
            } else {
                "linear"
            }
        ),
        FontId::proportional(14.0 * z),
        Color32::from_rgb(40, 45, 55),
    );

    let primer_under = |pp: Pos2| -> Option<usize> {
        linear_primer_hits
            .iter()
            .find(|(_, r)| r.contains(pp))
            .map(|(pi, _)| *pi)
    };
    if let Some(i) = clicked {
        let (s, e) = {
            let f = &app.doc().dna.features[i];
            (f.start, f.end)
        };
        let d = app.doc_mut();
        d.selected_feature = Some(i);
        d.select(s, e);
        if resp.double_clicked() {
            app.open_feature_editor(i);
        }
    } else if let Some(pp) = resp.interact_pointer_pos().filter(|_| resp.clicked()) {
        if let Some(pi) = primer_under(pp) {
            if let Some((s, e)) = primer_span(app, pi) {
                let d = app.doc_mut();
                d.selected_primer = Some(pi);
                d.select(s, e);
            } else {
                app.doc_mut().selected_primer = Some(pi);
            }
            app.open_primer_editor(pi);
        } else if (pp.y - y).abs() < 18.0 * z {
            let bp = (((pp.x - x0) / span) * n as f32).clamp(0.0, n as f32) as usize;
            let d = app.doc_mut();
            d.cursor = bp;
            d.anchor = bp;
            d.selected_feature = None;
        }
    }
    // after a zoom the molecule should still be in view
    if std::mem::take(&mut app.doc_mut().recenter) {
        ui.scroll_to_rect(
            Rect::from_center_size(Pos2::new(rect.center().x, y), Vec2::splat(8.0)),
            Some(egui::Align::Center),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const C: Pos2 = Pos2::new(100.0, 100.0);

    fn point_at(angle: f32, radius: f32) -> Pos2 {
        Pos2::new(C.x + radius * angle.cos(), C.y + radius * angle.sin())
    }

    #[test]
    fn the_shape_of_a_bar_follows_the_arrow_choice() {
        let r = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(60.0, 10.0));
        let with = bar_points(r, 1, true, 1.0);
        let without = bar_points(r, 1, false, 1.0);
        assert_eq!(without.len(), 4, "a box has four corners");
        assert!(with.len() > 4, "an arrow has a head");
        // a forward bar's head points right, a reverse bar's points left
        assert_eq!(with[3], Pos2::new(60.0, 5.0));
        assert_eq!(bar_points(r, -1, true, 1.0)[0], Pos2::new(0.0, 5.0));
    }

    #[test]
    fn a_click_on_the_arc_counts_as_a_hit() {
        let (a0, a1) = (angle_of(100, 1000), angle_of(300, 1000));
        let mid = (a0 + a1) / 2.0;
        assert!(on_arc(point_at(mid, 50.0), C, 50.0, a0, a1, 7.0));
        // a few pixels off the ring is still within the grab width
        assert!(on_arc(point_at(mid, 55.0), C, 50.0, a0, a1, 7.0));
    }

    #[test]
    fn clicks_away_from_the_arc_miss() {
        let (a0, a1) = (angle_of(100, 1000), angle_of(300, 1000));
        let mid = (a0 + a1) / 2.0;
        // too far out
        assert!(!on_arc(point_at(mid, 70.0), C, 50.0, a0, a1, 7.0));
        // right radius, wrong part of the circle
        let elsewhere = angle_of(700, 1000);
        assert!(!on_arc(point_at(elsewhere, 50.0), C, 50.0, a0, a1, 7.0));
    }

    #[test]
    fn a_feature_crossing_the_origin_is_still_clickable() {
        // 900..1100 on a 1000 bp circle, i.e. wrapping past position 0
        let (a0, a1) = (angle_of(900, 1000), angle_of(1100, 1000));
        for bp in [920, 980, 0, 40, 90] {
            let a = angle_of(bp, 1000);
            assert!(
                on_arc(point_at(a, 50.0), C, 50.0, a0, a1, 7.0),
                "missed at {bp}"
            );
        }
        assert!(!on_arc(point_at(angle_of(500, 1000), 50.0), C, 50.0, a0, a1, 7.0));
    }

    #[test]
    fn a_one_base_feature_still_has_something_to_click() {
        let (a0, a1) = (angle_of(500, 5000), angle_of(501, 5000));
        assert!(on_arc(point_at(a0, 50.0), C, 50.0, a0, a1, 7.0));
    }

    #[test]
    fn lanes_keep_overlapping_features_apart() {
        use crate::bio::{Feature, FeatureKind};
        let f = vec![
            Feature::new("a", 0, 500, 1, FeatureKind::Cds),
            Feature::new("b", 100, 600, 1, FeatureKind::Cds),
            Feature::new("c", 700, 900, 1, FeatureKind::Cds),
        ];
        let l = lanes(&f, 1000);
        assert_ne!(l[0], l[1], "overlapping features share a lane");
        assert_eq!(l[0], l[2], "separate features can share a lane");
    }

    #[test]
    fn the_longer_feature_takes_the_lane_by_the_backbone() {
        use crate::bio::{Feature, FeatureKind};
        let f = vec![
            // a short one listed first, sitting inside a long one
            Feature::new("short", 200, 260, 1, FeatureKind::Misc),
            Feature::new("long", 100, 900, 1, FeatureKind::Cds),
            Feature::new("middling", 300, 500, 1, FeatureKind::Gene),
        ];
        let l = lanes(&f, 1000);
        assert_eq!(l[1], 0, "the longest feature belongs in the inner lane");
        assert!(l[0] > 0 && l[2] > 0, "the shorter ones move out");
        // those two do not overlap each other, so they share the next lane
        assert_eq!(l[0], l[2]);
    }

    #[test]
    fn features_that_do_not_overlap_share_one_circle() {
        use crate::bio::{Feature, FeatureKind};
        // a run of separate features, each ending where the next begins
        let f = vec![
            Feature::new("promoter", 180, 240, 1, FeatureKind::Promoter),
            Feature::new("rbs", 240, 255, 1, FeatureKind::Rbs),
            Feature::new("mcs", 255, 315, 1, FeatureKind::Misc),
            Feature::new("reporter", 315, 554, 1, FeatureKind::Cds),
            Feature::new("terminator", 554, 609, 1, FeatureKind::Terminator),
        ];
        let l = lanes(&f, 5292);
        assert!(
            l.iter().all(|lane| *lane == 0),
            "separate features stay on the same circle, got {:?}",
            l
        );
    }

    #[test]
    fn a_feature_round_the_origin_keeps_its_own_lane() {
        use crate::bio::{Feature, FeatureKind};
        let f = vec![
            Feature::new("wrapping", 900, 1100, 1, FeatureKind::Cds),
            Feature::new("at the start", 0, 80, 1, FeatureKind::Misc),
        ];
        let l = lanes(&f, 1000);
        assert_ne!(l[0], l[1], "the wrapped end still covers the start");
    }

    #[test]
    fn neighbours_starting_near_each_other_share_one_distance_from_the_origin() {
        use crate::bio::{Feature, FeatureKind};
        // three small features clustered just after the origin: they should
        // all sit at the same distance from the centre where they can
        let f = vec![
            Feature::new("a", 40, 90, 1, FeatureKind::Promoter),
            Feature::new("b", 120, 170, 1, FeatureKind::Misc),
            Feature::new("c", 200, 250, 1, FeatureKind::Terminator),
        ];
        let l = lanes(&f, 4674);
        assert_eq!(l[0], l[1], "close neighbours keep the same radius");
        assert_eq!(l[1], l[2], "and so does the third");
    }

    #[test]
    fn a_feature_that_runs_into_its_neighbours_steps_further_out() {
        use crate::bio::{Feature, FeatureKind};
        // one wide feature in the cluster cannot share the lane of the narrow
        // ones, so it sits further from the centre while those two keep the
        // same distance
        let f = vec![
            Feature::new("narrow", 100, 140, 1, FeatureKind::Promoter),
            Feature::new("wide", 130, 700, 1, FeatureKind::Cds),
            Feature::new("narrow again", 720, 760, 1, FeatureKind::Misc),
        ];
        let l = lanes(&f, 1000);
        assert_eq!(l[1], l[2], "the wide one and the far narrow one share a radius");
        assert_ne!(l[0], l[1], "the narrow one that collides moves out");
    }
}
