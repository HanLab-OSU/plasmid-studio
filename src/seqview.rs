//! The editable sequence view: bases, complement, translation, features and
//! enzyme cut sites.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, Sense, Stroke, Vec2};

use crate::bio::{self, FeatureKind};
use crate::{feature_color, App};

const GUTTER: f32 = 30.0;

fn base_color(b: u8) -> Color32 {
    match b.to_ascii_uppercase() {
        b'A' => Color32::from_rgb(40, 140, 70),
        b'C' => Color32::from_rgb(40, 90, 190),
        b'G' => Color32::from_rgb(190, 120, 20),
        b'T' => Color32::from_rgb(190, 55, 55),
        _ => Color32::from_rgb(110, 110, 120),
    }
}

pub fn show(app: &mut App, ui: &mut egui::Ui) {
    let kind = app.doc().dna.kind;
    let nucleic = kind.is_nucleic();
    ui.horizontal(|ui| {
        ui.add_enabled_ui(nucleic, |ui| {
            ui.checkbox(&mut app.view.show_complement, "Complement");
            ui.checkbox(&mut app.view.show_translation, "Translation");
            ui.checkbox(&mut app.view.show_enzymes, "Enzymes");
        });
        ui.checkbox(&mut app.view.show_features, "Features");
        ui.add_enabled_ui(nucleic, |ui| {
            ui.checkbox(&mut app.view.show_primers, "Primers");
        });
        ui.checkbox(&mut app.view.colour_bases, "Colour letters");
        ui.separator();
        ui.label(if nucleic { "Bases per line" } else { "Residues per line" });
        ui.add(egui::DragValue::new(&mut app.view.bases_per_line).range(30..=150));
        ui.separator();
        if ui.button("Add feature from selection").clicked() {
            app.dialogs.new_feature = true;
        }
        let sel_feature = app.doc().selected_feature;
        if ui
            .add_enabled(sel_feature.is_some(), egui::Button::new("Edit feature"))
            .clicked()
        {
            if let Some(i) = sel_feature {
                app.open_feature_editor(i);
            }
        }
        if ui.button("Edit as text…").clicked() {
            app.edit_text = app.doc().dna.seq.clone();
            app.dialogs.edit_text = true;
        }
    });
    ui.horizontal(|ui| {
        ui.label(
            egui::RichText::new(format!(
                "{} — click in the sequence and type to edit ({}); click a coloured feature bar to select it, double-click it to change it. Every change can be undone.",
                kind.label(),
                kind.alphabet()
            ))
            .size(11.0)
            .color(Color32::from_rgb(120, 126, 138)),
        );
    });
    ui.separator();

    let font = FontId::monospace(13.0);
    // egui rounds a glyph's advance to whole pixels as it lays a line out, so
    // the grid has to use that same rounded step or the letters drawn one by
    // one (primers, amino acids, ticks) drift away from the bases
    let ppp = ui.ctx().pixels_per_point();
    let cw = {
        let raw = ui.fonts(|f| f.glyph_width(&font, 'A')).max(7.0);
        ((raw * ppp).round() / ppp).max(1.0)
    };
    let bpl = app.view.bases_per_line.max(10);
    let n = app.doc().dna.len();
    let rows = (n + bpl - 1) / bpl.max(1);
    let rows = rows.max(1);

    // row height
    let line = 16.0;
    let mut row_h = line; // top strand
    let show_enzymes = app.view.show_enzymes && nucleic;
    let show_complement = app.view.show_complement && nucleic;
    let show_translation = app.view.show_translation && nucleic;
    let show_primers = app.view.show_primers && nucleic && !app.doc().dna.primers.is_empty();
    // cut names are bold, like on the maps
    let enz_font = crate::mapview::enzyme_font(app, 11.5);

    // where each primer anneals, worked out once for the whole view
    let primer_sites: Vec<(usize, crate::tools::Bind)> = if show_primers {
        let d = app.doc();
        d.dna
            .primers
            .iter()
            .enumerate()
            .flat_map(|(i, pr)| {
                crate::tools::primer_binds(&d.dna.seq, d.dna.circular, &pr.seq)
                    .into_iter()
                    .map(move |b| (i, b))
            })
            .collect()
    } else {
        Vec::new()
    };
    // forward primers ride above the top strand, reverse ones below the
    // bottom strand; each needs room for its box, its pennant and its name,
    // and only the rows a primer actually lands on pay for it
    let slot = 50.0;
    // the clear space between the feature bars and the reverse primer boxes
    let rev_gap = 14.0;
    let mut row_bands: std::collections::HashMap<usize, (usize, usize)> =
        std::collections::HashMap::new();
    for (_, b) in &primer_sites {
        let first = b.start / bpl;
        let last = (b.end.min(n).saturating_sub(1)) / bpl;
        for r in first..=last {
            let slot_counts = row_bands.entry(r).or_insert((0, 0));
            if b.strand >= 0 {
                slot_counts.0 = (slot_counts.0 + 1).min(3);
            } else {
                slot_counts.1 = (slot_counts.1 + 1).min(3);
            }
        }
    }
    if show_complement {
        row_h += line - 2.0;
    }
    // the tick ruler that runs between the strands
    row_h += 9.0;
    row_h += 8.0;
    let base_h = row_h;

    let sites: Vec<(usize, String)> = if show_enzymes {
        app.doc()
            .visible_enzymes()
            .into_iter()
            .flat_map(|(e, ss)| {
                ss.into_iter()
                    .map(|s| (s.cut, e.name.to_string()))
                    .collect::<Vec<_>>()
            })
            .collect()
    } else {
        Vec::new()
    };

    // a row is only as tall as what it carries: cut names, amino acids,
    // feature bars and primers each cost their band on the rows they reach
    let mut row_enz: std::collections::HashSet<usize> = std::collections::HashSet::new();
    for (cut, _) in &sites {
        row_enz.insert(cut / bpl);
    }
    let mut row_feat: std::collections::HashSet<usize> = std::collections::HashSet::new();
    // how many bars of features a row carries, since they stack in two lanes
    let mut row_feat_n: std::collections::HashMap<usize, usize> =
        std::collections::HashMap::new();
    let mut row_cds: std::collections::HashSet<usize> = std::collections::HashSet::new();
    {
        let d = app.doc();
        for f in &d.dna.features {
            let flen = f.len(n);
            let cds = f.kind == FeatureKind::Cds && flen >= 3;
            let mut rows: std::collections::HashSet<usize> = std::collections::HashSet::new();
            for p in f.pieces(n) {
                let to = p.end.min(n);
                if to > p.start {
                    for r in (p.start / bpl)..=((to - 1) / bpl) {
                        rows.insert(r);
                    }
                }
            }
            for r in rows {
                row_feat.insert(r);
                *row_feat_n.entry(r).or_insert(0) += 1;
                if cds {
                    row_cds.insert(r);
                }
            }
        }
    }
    // the feature bars take 13 px each, stacking in at most two lanes, plus a
    // little slack under the last one
    let feat_band = |row: usize| -> f32 {
        let lanes = row_feat_n.get(&row).copied().unwrap_or(0).min(2);
        if lanes == 0 {
            0.0
        } else {
            13.0 + (lanes - 1) as f32 * 14.0 + 4.0
        }
    };
    let extra_of = |row: usize| -> (f32, f32, f32) {
        let (f, v) = row_bands.get(&row).copied().unwrap_or((0, 0));
        let above = f as f32 * slot + if show_enzymes && row_enz.contains(&row) { 30.0 } else { 0.0 };
        // under the strands come the amino acids and the feature bars first,
        // and the reverse primers last, furthest from the letters
        let below = v as f32 * slot
            + if v > 0 { rev_gap } else { 0.0 }
            + if show_translation && row_cds.contains(&row) { 28.0 } else { 0.0 }
            + if app.view.show_features { feat_band(row) } else { 0.0 };
        (above, below, f as f32 * slot)
    };
    let mut tops: Vec<f32> = Vec::with_capacity(rows + 1);
    let mut running = 0.0f32;
    for r in 0..rows {
        tops.push(running);
        let (above, below, _) = extra_of(r);
        running += base_h + above + below;
    }
    tops.push(running);
    let total_h = running;

    let scroll_row = app.doc_mut().scroll_to.take().map(|p| p / bpl);
    let mut area = egui::ScrollArea::vertical().auto_shrink([false, false]);
    if let Some(r) = scroll_row {
        area = area.vertical_scroll_offset((tops[r.min(rows - 1)] - base_h).max(0.0));
    }

    let mut click_base: Option<(usize, bool)> = None; // (base, dragging)
    let mut clicked_feature: Option<(usize, bool)> = None; // (feature, double click)
    // primer boxes the pointer can land on: (primer, where)
    let primer_hits: std::cell::RefCell<Vec<(usize, Rect)>> = std::cell::RefCell::new(Vec::new());
    let mut clicked_primer: Option<usize> = None;
    area.show_viewport(ui, |ui, viewport| {
        let width = GUTTER + cw * bpl as f32 + 86.0;
        let (rect, resp) =
            ui.allocate_exact_size(Vec2::new(width, total_h), Sense::click_and_drag());
        let p = ui.painter_at(ui.clip_rect());
        let mut feature_hits: Vec<(usize, Rect)> = Vec::new();
        let d = &app.docs[app.current];
        let seq = d.dna.seq.as_bytes();
        let (sa, sb) = d.sel();

        // only the rows on screen are drawn
        let first = tops.partition_point(|t| *t <= viewport.min.y).saturating_sub(1);
        let last = tops.partition_point(|t| *t < viewport.max.y).min(rows);
        let range = first..last;
        for row in range.clone() {
            let (fwd_count, rev_count) = row_bands.get(&row).copied().unwrap_or((0, 0));
            let fwd_band = fwd_count as f32 * slot;
            let rev_band = rev_count as f32 * slot;
            let enz_here = show_enzymes && row_enz.contains(&row);
            let cds_here = show_translation && row_cds.contains(&row);
            let feat_here = app.view.show_features && row_feat.contains(&row);
            let start = row * bpl;
            let end = (start + bpl).min(n);
            if start >= n {
                break;
            }
            let top = rect.top() + tops[row];
            let mut y = top;
            let xof = |i: usize| rect.left() + GUTTER + (i - start) as f32 * cw;

            // enzyme line
            if enz_here {
                let mut here: Vec<(usize, &String)> = sites
                    .iter()
                    .filter(|(c, _)| *c >= start && *c < end)
                    .map(|(c, nm)| (*c, nm))
                    .collect();
                here.sort();
                let mut last_x = f32::MIN;
                let mut upper = true;
                for (cut, name) in here {
                    let x = xof(cut);
                    if x - last_x < 60.0 {
                        upper = !upper;
                    } else {
                        upper = true;
                    }
                    last_x = x;
                    let ty = if upper { y } else { y + 14.0 };
                    p.text(
                        Pos2::new(x, ty),
                        Align2::LEFT_TOP,
                        name,
                        enz_font.clone(),
                        Color32::BLACK,
                    );
                    p.line_segment(
                        [Pos2::new(x, ty + 13.0), Pos2::new(x, y + 30.0)],
                        Stroke::new(1.0, Color32::from_rgb(170, 178, 192)),
                    );
                }
                y += 30.0;
            }

            // the primers that ride above the top strand
            let mut draw_primers = |p: &egui::Painter, top_of_band: f32, forward: bool, slots: usize| {
                let mut lane_end = vec![f32::MIN; slots.max(1)];
                for (pi, b) in &primer_sites {
                    if (b.strand >= 0) != forward {
                        continue;
                    }
                    let bs = b.start;
                    let be = b.end.min(n);
                    if be <= start || bs >= end {
                        continue;
                    }
                    let from = bs.max(start);
                    let to = be.min(end);
                    let a = xof(from);
                    let c = xof(to.saturating_sub(1)) + cw;
                    let lane = lane_end
                        .iter()
                        .position(|e| a > *e)
                        .unwrap_or(lane_end.len() - 1);
                    lane_end[lane] = c + 60.0;
                    // the box sits nearest the strand it reads, with its name
                    // on the far side of it
                    let base = top_of_band + lane as f32 * 50.0;
                    // the box hugs the strand; the flag and then the name sit
                    // on the far side of it, the name kept close to the box
                    let (box_top, name_y) = if forward {
                        (base + 33.0, base + 22.0)
                    } else {
                        (base + 1.0, base + 26.0)
                    };
                    let chosen = d.selected_primer == Some(*pi);
                    let base_col = d
                        .dna
                        .primers
                        .get(*pi)
                        .map(|pr| pr.colour())
                        .unwrap_or(crate::mapview::PRIMER);
                    let col = if chosen {
                        Color32::from_rgb(
                            (base_col.r() as f32 * 0.6) as u8,
                            (base_col.g() as f32 * 0.6) as u8,
                            (base_col.b() as f32 * 0.6) as u8,
                        )
                    } else {
                        base_col
                    };
                    let box_r =
                        Rect::from_min_max(Pos2::new(a, box_top), Pos2::new(c, box_top + 16.0));
                    if chosen {
                        p.rect_filled(
                            box_r,
                            0.0,
                            Color32::from_rgba_unmultiplied(
                                base_col.r(),
                                base_col.g(),
                                base_col.b(),
                                34,
                            ),
                        );
                    }
                    p.rect_stroke(
                        box_r,
                        0.0,
                        Stroke::new(if chosen { 1.8 } else { 1.2 }, col),
                        egui::StrokeKind::Inside,
                    );
                    // the primer's own letters, lined up base by base: a
                    // forward primer reads with the top strand, a reverse one
                    // pairs with it, so its letters are the complement
                    let region = d.dna.sub(from, to);
                    let letters: String = if forward {
                        region
                    } else {
                        region.bytes().map(|x| bio::complement(x) as char).collect()
                    };
                    let mid = box_top + 8.0;
                    for (k, ch) in letters.chars().enumerate() {
                        p.text(
                            Pos2::new(xof(from + k) + cw / 2.0, mid),
                            Align2::CENTER_CENTER,
                            ch.to_string(),
                            FontId::monospace(11.5),
                            Color32::from_rgb(40, 45, 55),
                        );
                    }
                    // the 3' end folds out of the box as a pennant, pointing
                    // the way the primer reads
                    let tip_here = if forward { be <= end } else { bs >= start };
                    let mut flag_foot = 0.0;
                    if tip_here {
                        let stroke = Stroke::new(if chosen { 1.6 } else { 1.2 }, col);
                        // 1 for a forward primer, -1 for a reverse one
                        let dir = if forward { 1.0 } else { -1.0 };
                        let away = if forward { -1.0 } else { 1.0 };
                        let corner = Pos2::new(
                            if forward { c } else { a },
                            if forward { box_top } else { box_top + 16.0 },
                        );
                        let foot = (box_r.width() * 0.9).clamp(10.0, 34.0);
                        flag_foot = foot;
                        let fh = 19.0;
                        p.add(egui::Shape::line(
                            vec![
                                Pos2::new(corner.x - foot * dir, corner.y),
                                Pos2::new(corner.x - (foot - 1.0) * dir, corner.y + fh * away),
                                Pos2::new(corner.x - (foot * 0.45) * dir, corner.y + fh * away),
                                corner,
                            ],
                            stroke,
                        ));
                    }
                    // the name, centred over or under the box
                    if let Some(pr) = d.dna.primers.get(*pi) {
                        let tail = if b.tail > 0 {
                            format!(" (+{} nt tail)", b.tail)
                        } else {
                            String::new()
                        };
                        // centred on whatever of the box the pennant leaves free
                        let (nl, nr) = if forward {
                            (a, (c - flag_foot).max(a + 10.0))
                        } else {
                            ((a + flag_foot).min(c - 10.0), c)
                        };
                        let name_galley = p.layout_no_wrap(
                            format!("{}{}", pr.name, tail),
                            FontId::proportional(10.5),
                            col,
                        );
                        let name_r = Rect::from_center_size(
                            Pos2::new((nl + nr) * 0.5, name_y),
                            name_galley.size(),
                        );
                        p.text(
                            Pos2::new((nl + nr) * 0.5, name_y),
                            Align2::CENTER_CENTER,
                            format!("{}{}", pr.name, tail),
                            FontId::proportional(10.5),
                            col,
                        );
                        // the box and its name both take clicks
                        primer_hits.borrow_mut().push((*pi, box_r.expand(2.0)));
                        primer_hits.borrow_mut().push((*pi, name_r.expand(2.0)));
                    }
                }
            };
            if fwd_band > 0.0 {
                draw_primers(&p, y, true, (fwd_band / 30.0) as usize);
                y += fwd_band;
            }

            // selection highlight
            if sb > sa && sb > start && sa < end {
                let a = sa.max(start);
                let b = sb.min(end);
                let r = Rect::from_min_max(
                    Pos2::new(xof(a), y - 1.0),
                    Pos2::new(xof(b), y + line - 2.0),
                );
                p.rect_filled(r, 1.0, Color32::from_rgb(190, 215, 245));
            }
            // find hits
            for (hs, he, _) in &d.find_hits {
                if *he > start && *hs < end {
                    let a = (*hs).max(start);
                    let b = (*he).min(end);
                    let r = Rect::from_min_max(
                        Pos2::new(xof(a), y - 1.0),
                        Pos2::new(xof(b), y + line - 2.0),
                    );
                    p.rect_filled(r, 1.0, Color32::from_rgb(252, 240, 170));
                }
            }

            // top strand
            let text: String = seq[start..end].iter().map(|b| *b as char).collect();
            if app.view.colour_bases {
                for (i, b) in seq[start..end].iter().enumerate() {
                    p.text(
                        Pos2::new(xof(start + i), y),
                        Align2::LEFT_TOP,
                        (*b as char).to_string(),
                        font.clone(),
                        base_color(*b),
                    );
                }
            } else {
                p.text(
                    Pos2::new(rect.left() + GUTTER, y),
                    Align2::LEFT_TOP,
                    &text,
                    font.clone(),
                    Color32::from_rgb(30, 34, 42),
                );
            }
            // cut marks
            if show_enzymes {
                for (cut, _) in sites.iter() {
                    if *cut >= start && *cut < end {
                        let x = xof(*cut);
                        p.line_segment(
                            [Pos2::new(x, y - 2.0), Pos2::new(x, y + line)],
                            Stroke::new(1.0, Color32::from_rgb(200, 80, 80)),
                        );
                    }
                }
            }
            y += line;

            // the tick ruler between the strands: a mark at every base, a
            // taller one every ten, and the row's last position out to the right
            {
                let ry = y + 4.0;
                let left = xof(start);
                let right = xof(end.saturating_sub(1)) + cw;
                let grey = Color32::from_rgb(120, 126, 138);
                p.line_segment([Pos2::new(left, ry), Pos2::new(right, ry)], Stroke::new(0.8, grey));
                for i in start..end {
                    let x = xof(i) + cw / 2.0;
                    let tall = (i + 1) % 10 == 0;
                    let h = if tall { 4.0 } else { 2.0 };
                    p.line_segment(
                        [Pos2::new(x, ry - h), Pos2::new(x, ry + h)],
                        Stroke::new(if tall { 1.0 } else { 0.8 }, grey),
                    );
                }
                if app.view.show_numbers {
                    p.text(
                        Pos2::new(right + 12.0, ry),
                        Align2::LEFT_CENTER,
                        format!("{}", end),
                        FontId::proportional(11.5),
                        Color32::from_rgb(70, 76, 88),
                    );
                }
                y += 9.0;
            }

            // complement
            if show_complement {
                let comp: String = seq[start..end]
                    .iter()
                    .map(|b| {
                        let c = bio::complement(*b) as char;
                        if kind == bio::SeqKind::Rna && c == 'T' {
                            'U'
                        } else {
                            c
                        }
                    })
                    .collect();
                p.text(
                    Pos2::new(rect.left() + GUTTER, y),
                    Align2::LEFT_TOP,
                    &comp,
                    font.clone(),
                    Color32::from_rgb(120, 126, 138),
                );
                y += line - 2.0;
            }
            // the coding features' amino acids, under a ruler of residue
            // numbers with a tick every fifth residue
            if cds_here {
                let num_y = y + 5.0;
                let ruler_y = y + 13.0;
                let aa_y = y + 16.0;
                for f in d.dna.features.iter().filter(|f| f.kind == FeatureKind::Cds) {
                    let flen = f.len(n);
                    if flen < 3 {
                        continue;
                    }
                    // the reading frame runs along the pieces in order, so a
                    // split feature reads as if its pieces were joined up
                    let pieces = f.pieces(n);
                    let mut prefix = 0usize;
                    let grey = Color32::from_rgb(130, 136, 148);
                    for pc in &pieces {
                        if pc.end <= start || pc.start >= end {
                            prefix += pc.end.saturating_sub(pc.start);
                            continue;
                        }
                        let first = pc.start.max(start);
                        let last = pc.end.min(end).saturating_sub(1);
                        p.line_segment(
                            [
                                Pos2::new(xof(first), ruler_y),
                                Pos2::new(xof(last) + cw, ruler_y),
                            ],
                            Stroke::new(0.8, grey),
                        );
                        for i in first..=last {
                            let off = prefix + (i - pc.start);
                        // the middle base of each codon carries its residue
                        let (take, res, colour) = if f.strand > 0 {
                            let ok = off % 3 == 1 && off + 2 < flen;
                            (ok, off / 3 + 1, Color32::from_rgb(60, 100, 60))
                        } else {
                            let from_end = flen.saturating_sub(off + 1);
                            let ok = from_end % 3 == 1 && from_end + 2 < flen;
                            (ok, from_end / 3 + 1, Color32::from_rgb(90, 90, 150))
                        };
                        if !take {
                            continue;
                        }
                        let codon = if f.strand > 0 {
                            let c = d.dna.sub((i + n - 1) % n, (i + 2) % n.max(1));
                            if c.len() == 3 {
                                c
                            } else {
                                d.dna.sub(i.saturating_sub(1), i + 2)
                            }
                        } else {
                            bio::reverse_complement(&d.dna.sub(i.saturating_sub(1), (i + 2).min(n)))
                        };
                        if codon.len() != 3 {
                            continue;
                        }
                        let aa = bio::codon_to_aa(codon.as_bytes());
                        let x = xof(i) + cw / 2.0;
                        p.text(
                            Pos2::new(x, aa_y),
                            Align2::CENTER_TOP,
                            aa.to_string(),
                            FontId::monospace(12.0),
                            if aa == '*' {
                                Color32::from_rgb(190, 60, 60)
                            } else {
                                colour
                            },
                        );
                        // a tick every fifth residue, numbered above the ruler
                        if res % 5 == 0 {
                            p.line_segment(
                                [Pos2::new(x, ruler_y - 3.0), Pos2::new(x, ruler_y + 3.0)],
                                Stroke::new(1.0, grey),
                            );
                            p.text(
                                Pos2::new(x, num_y),
                                Align2::CENTER_CENTER,
                                format!("{}", res),
                                FontId::proportional(10.0),
                                Color32::from_rgb(90, 96, 108),
                            );
                        } else if res % 5 == 1 {
                            p.line_segment(
                                [Pos2::new(x, ruler_y - 2.0), Pos2::new(x, ruler_y + 2.0)],
                                Stroke::new(0.8, grey),
                            );
                        }
                        }
                        prefix += pc.end.saturating_sub(pc.start);
                    }
                }
                y += 28.0;
            }

            // feature bars
            if feat_here {
                let mut drawn = 0;
                let hover = resp.hover_pos();
                for (fi, f) in d.dna.features.iter().enumerate() {
                    let pieces = f.pieces(n);
                    let in_row: Vec<&bio::Segment> = pieces
                        .iter()
                        .filter(|p| p.end > start && p.start < end)
                        .collect();
                    if in_row.is_empty() {
                        continue;
                    }
                    let fy = y + (drawn % 2) as f32 * 14.0;
                    let col = feature_color(f);
                    // the whole feature's reach on this row, for the hover test
                    let probe = Rect::from_min_max(
                        Pos2::new(xof(in_row[0].start.max(start)), fy),
                        Pos2::new(
                            xof(in_row[in_row.len() - 1].end.min(end).saturating_sub(1)) + cw,
                            fy + 13.0,
                        ),
                    );
                    let hovered = hover.map(|pp| probe.contains(pp)).unwrap_or(false);
                    let mut widest: Option<(f32, Rect)> = None;
                    let mut zone: Option<Rect> = None;
                    for (k, seg) in in_row.iter().enumerate() {
                        let a = xof(seg.start.max(start));
                        let last = seg.end.min(end).saturating_sub(1);
                        let b = xof(last.max(seg.start.max(start))) + cw;
                        let r = Rect::from_min_max(Pos2::new(a, fy), Pos2::new(b, fy + 13.0));
                        let is_last_piece = k + 1 == in_row.len();
                        p.rect_filled(r, 2.0, col);
                        if d.selected_feature == Some(fi) || hovered {
                            p.rect_stroke(
                                r,
                                2.0,
                                Stroke::new(
                                    if d.selected_feature == Some(fi) { 1.0 } else { 1.4 },
                                    if d.selected_feature == Some(fi) {
                                        Color32::from_rgb(40, 60, 110)
                                    } else {
                                        Color32::from_rgb(90, 110, 150)
                                    },
                                ),
                                egui::StrokeKind::Outside,
                            );
                        }
                        zone = Some(match zone {
                            Some(z) => z.union(r),
                            None => r,
                        });
                        // the chevron sits at the reading end of the whole
                        // feature: the last piece going forward, the first
                        // piece going reverse, and only when the arrow is on
                        let head_piece = (f.strand >= 0 && is_last_piece)
                            || (f.strand < 0 && k == 0);
                        let ends_here = if f.strand < 0 {
                            seg.start >= start && seg.start < end
                        } else {
                            seg.end > start && seg.end <= end
                        };
                        if f.arrow && head_piece && ends_here {
                            let grey = Color32::from_rgb(120, 126, 138);
                            let (tipx, backx) = if f.strand < 0 {
                                (r.left() - 8.0, r.left() - 2.0)
                            } else {
                                (r.right() + 8.0, r.right() + 2.0)
                            };
                            p.add(egui::Shape::line(
                                vec![
                                    Pos2::new(backx, r.top()),
                                    Pos2::new(tipx, r.center().y),
                                    Pos2::new(backx, r.bottom()),
                                ],
                                Stroke::new(1.1, grey),
                            ));
                        }
                        if widest.map(|(w, _)| r.width() > w).unwrap_or(true) {
                            widest = Some((r.width(), r));
                        }
                    }
                    if let Some(z) = zone {
                        feature_hits.push((fi, z.expand2(egui::vec2(0.0, 2.0))));
                    }
                    // the name goes on the widest piece, when it fits there
                    if let Some((w, r)) = widest {
                        if w > 46.0 {
                            p.text(
                                r.center(),
                                Align2::CENTER_CENTER,
                                &f.name,
                                FontId::proportional(11.0),
                                crate::mapview::on_fill(col),
                            );
                        }
                    }
                    drawn += 1;
                }
                // the bars take the room the row set aside for them, so the
                // primer box below them starts clear of the last one
                y += feat_band(row);
            }

            // reverse primers last, a clear space below the feature bars
            if rev_band > 0.0 {
                y += rev_gap;
                draw_primers(&p, y, false, (rev_band / 30.0) as usize);
                y += rev_band;
            }

            // caret
            if !d.has_sel() && d.cursor >= start && d.cursor <= end {
                let x = xof(d.cursor.min(end));
                let cy = top + if enz_here { 30.0 } else { 0.0 } + fwd_band;
                p.line_segment(
                    [Pos2::new(x, cy - 2.0), Pos2::new(x, cy + line)],
                    Stroke::new(1.6, Color32::from_rgb(40, 70, 150)),
                );
            }
        }

        // a feature bar under the pointer takes the click; otherwise the click
        // lands on a base
        if let Some(pp) = resp.hover_pos() {
            if let Some(pi) = primer_hits
                .borrow()
                .iter()
                .rev()
                .find(|(_, r)| r.contains(pp))
                .map(|(pi, _)| *pi)
            {
                ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                if let Some(pr) = d.dna.primers.get(pi) {
                    let text = format!(
                        "{} · {} bases · Tm {:.1} °C · GC {:.0}% · reads {}\n{}\nclick to edit it",
                        pr.name,
                        pr.seq.len(),
                        bio::tm(&pr.seq),
                        bio::gc_percent(&pr.seq),
                        pr.direction_label(),
                        pr.seq
                    );
                    resp.clone().on_hover_text_at_pointer(text);
                }
            } else if let Some(fi) = feature_at(&feature_hits, pp).as_ref() {
                ui.ctx().set_cursor_icon(egui::CursorIcon::PointingHand);
                if let Some(f) = d.dna.features.get(*fi) {
                    let text = format!(
                        "{} · {} · {}–{} ({} {}) · {} strand\nclick to select (Ctrl+C copies it), double-click to edit",
                        f.name,
                        f.kind.label(),
                        f.start + 1,
                        f.start + f.len(n),
                        f.len(n),
                        d.dna.unit(),
                        if f.strand < 0 { "reverse" } else { "forward" }
                    );
                    resp.clone().on_hover_text_at_pointer(text);
                }
            }
        }
        if let Some(pp) = resp.interact_pointer_pos() {
            let on_primer = primer_hits
                .borrow()
                .iter()
                .rev()
                .find(|(_, r)| r.contains(pp))
                .map(|(pi, _)| *pi);
            if let Some(pi) = on_primer.filter(|_| resp.clicked()) {
                clicked_primer = Some(pi);
            }
            let on_feature = if on_primer.is_some() {
                None
            } else {
                feature_at(&feature_hits, pp)
            };
            let base_from_pointer = resp.dragged()
                || ((resp.clicked() || resp.double_clicked())
                    && on_feature.is_none()
                    && on_primer.is_none());
            if (resp.clicked() || resp.double_clicked()) && on_feature.is_some() {
                clicked_feature = Some((on_feature.unwrap(), resp.double_clicked()));
            }
            if base_from_pointer {
                let local = (pp.y - rect.top()).max(0.0);
                let row = tops
                    .partition_point(|t| *t <= local)
                    .saturating_sub(1)
                    .min(rows.saturating_sub(1));
                let col = (((pp.x - rect.left() - GUTTER) / cw).round().max(0.0) as usize).min(bpl);
                let idx = (row * bpl + col).min(n);
                click_base = Some((idx, resp.dragged()));
            }
        }
    });

    if let Some((fi, double)) = clicked_feature {
        let (fs, fe) = {
            let f = &app.doc().dna.features[fi];
            (f.start, f.end)
        };
        let d = app.doc_mut();
        d.selected_feature = Some(fi);
        d.anchor = fs.min(d.dna.len());
        d.cursor = fe.min(d.dna.len());
        if double {
            app.open_feature_editor(fi);
        }
    }
    // a primer box, or the name over it, opens the primer editor
    if let Some(pi) = clicked_primer {
        app.doc_mut().selected_primer = Some(pi);
        app.open_primer_editor(pi);
    }
    if let Some((idx, dragging)) = click_base {
        let d = app.doc_mut();
        if dragging {
            d.cursor = idx;
        } else {
            d.cursor = idx;
            d.anchor = idx;
            d.selected_feature = None;
        }
    }

    keyboard_edit(app, ui.ctx());
}

/// Which feature bar, if any, sits under this point. Later rows win, so the
/// bar drawn on top is the one that takes the click.
fn feature_at(hits: &[(usize, Rect)], p: Pos2) -> Option<usize> {
    hits.iter().rev().find(|(_, r)| r.contains(p)).map(|(i, _)| *i)
}

fn keyboard_edit(app: &mut App, ctx: &egui::Context) {
    if ctx.memory(|m| m.focused()).is_some() {
        return;
    }
    let any_dialog = {
        let d = &app.dialogs;
        d.pcr || d.design || d.clone || d.assemble || d.find || d.goto || d.new_feature
            || d.about || d.insert || d.paste_new || d.translate || d.stats
            || d.new_molecule || d.edit_text
    };
    if any_dialog {
        return;
    }
    let events = ctx.input(|i| i.events.clone());
    for ev in events {
        match ev {
            egui::Event::Text(t) => {
                let kind = app.doc().dna.kind;
                let typed: Vec<char> = t.chars().filter(|c| c.is_ascii_alphabetic()).collect();
                if !typed.is_empty() {
                    if typed.iter().all(|c| kind.accepts(*c)) {
                        let clean: String = typed.into_iter().collect();
                        app.doc_mut().insert_bases(&clean);
                    } else {
                        app.status = format!(
                            "{} is not a letter {} sequences use ({}).",
                            typed.iter().collect::<String>().to_uppercase(),
                            kind.label(),
                            kind.alphabet()
                        );
                    }
                }
            }
            egui::Event::Key {
                key,
                pressed: true,
                modifiers,
                ..
            } => {
                if modifiers.command {
                    if key == egui::Key::V {
                        // paste handled through Event::Paste
                    }
                    continue;
                }
                let n = app.doc().dna.len();
                let d = app.doc_mut();
                match key {
                    egui::Key::ArrowRight => {
                        d.cursor = (d.cursor + 1).min(n);
                        if !modifiers.shift {
                            d.anchor = d.cursor;
                        }
                    }
                    egui::Key::ArrowLeft => {
                        d.cursor = d.cursor.saturating_sub(1);
                        if !modifiers.shift {
                            d.anchor = d.cursor;
                        }
                    }
                    egui::Key::ArrowDown => {
                        let bpl = app.view.bases_per_line;
                        let d = app.doc_mut();
                        d.cursor = (d.cursor + bpl).min(n);
                        if !modifiers.shift {
                            d.anchor = d.cursor;
                        }
                    }
                    egui::Key::ArrowUp => {
                        let bpl = app.view.bases_per_line;
                        let d = app.doc_mut();
                        d.cursor = d.cursor.saturating_sub(bpl);
                        if !modifiers.shift {
                            d.anchor = d.cursor;
                        }
                    }
                    egui::Key::Home => {
                        d.cursor = 0;
                        d.anchor = 0;
                    }
                    egui::Key::End => {
                        d.cursor = n;
                        d.anchor = n;
                    }
                    egui::Key::Backspace => {
                        if d.has_sel() {
                            d.delete_selection();
                        } else if d.cursor > 0 {
                            let c = d.cursor;
                            d.snapshot("Deleted a base");
                            d.delete_range_inner(c - 1, c);
                        }
                    }
                    egui::Key::Delete => {
                        if d.has_sel() {
                            d.delete_selection();
                        } else if d.cursor < n {
                            let c = d.cursor;
                            d.snapshot("Deleted a base");
                            d.delete_range_inner(c, c + 1);
                        }
                    }
                    _ => {}
                }
            }
            egui::Event::Paste(t) => {
                let clean = app.doc().dna.clean(&t);
                if !clean.is_empty() {
                    app.doc_mut().insert_bases(&clean);
                }
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rect(x0: f32, y0: f32, x1: f32, y1: f32) -> Rect {
        Rect::from_min_max(Pos2::new(x0, y0), Pos2::new(x1, y1))
    }

    #[test]
    fn a_click_on_a_feature_bar_finds_that_feature() {
        let hits = vec![(0usize, rect(10.0, 50.0, 200.0, 60.0)), (1usize, rect(10.0, 62.0, 90.0, 72.0))];
        assert_eq!(feature_at(&hits, Pos2::new(100.0, 55.0)), Some(0));
        assert_eq!(feature_at(&hits, Pos2::new(50.0, 67.0)), Some(1));
    }

    #[test]
    fn a_click_on_the_bases_finds_no_feature() {
        let hits = vec![(0usize, rect(10.0, 50.0, 200.0, 60.0))];
        assert_eq!(feature_at(&hits, Pos2::new(100.0, 30.0)), None);
        assert_eq!(feature_at(&hits, Pos2::new(400.0, 55.0)), None);
    }

    #[test]
    fn the_bar_drawn_last_wins_where_two_overlap() {
        let hits = vec![(3usize, rect(10.0, 50.0, 200.0, 60.0)), (4usize, rect(20.0, 50.0, 60.0, 60.0))];
        assert_eq!(feature_at(&hits, Pos2::new(30.0, 55.0)), Some(4));
        assert_eq!(feature_at(&hits, Pos2::new(150.0, 55.0)), Some(3));
    }
}
