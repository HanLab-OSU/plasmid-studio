//! Table views (enzymes, features, primers, ORFs, history), the gel and
//! alignment views, and the tool dialogs.

use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, RichText, Sense, Vec2};

use std::collections::BTreeMap;

use crate::bio::{self, Dna, Feature, FeatureKind, Primer, SeqKind};
use crate::enzymes::{self, Fragment};
use crate::tools;
use crate::{feature_color, App, Tab};

// ------------------------------------------------------------- enzymes tab

fn nucleic_only(app: &App, ui: &mut egui::Ui, what: &str) -> bool {
    if app.doc().dna.kind.is_nucleic() {
        return true;
    }
    ui.add_space(14.0);
    ui.label(
        RichText::new(format!(
            "{} works on DNA and RNA. {} is a protein sequence.",
            what,
            app.doc().dna.name
        ))
        .size(13.0),
    );
    ui.label("Switch to a nucleic acid molecule in the list on the left, or make a new one.");
    false
}

/// A name box for an enzyme: type part of a name and pick from the shortened
/// list, so the whole database is reachable without a huge dropdown.
fn enzyme_picker(ui: &mut egui::Ui, id: &str, val: &mut String, query: &mut String) {
    egui::ComboBox::from_id_salt(id.to_string())
        .selected_text(if val.is_empty() { "choose" } else { val.as_str() })
        .width(132.0)
        .show_ui(ui, |ui| {
            ui.add_sized(
                [120.0, 18.0],
                egui::TextEdit::singleline(query).hint_text("type a name"),
            );
            let hits = enzymes::matching(query, false);
            egui::ScrollArea::vertical()
                .max_height(210.0)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    for e in hits.iter().take(300) {
                        let label = if e.common {
                            e.name.to_string()
                        } else {
                            format!("{}  ({})", e.name, e.display_site())
                        };
                        ui.selectable_value(val, e.name.to_string(), label);
                    }
                    if hits.is_empty() {
                        ui.label("nothing with that name");
                    }
                });
        });
}

pub fn enzymes_tab(app: &mut App, ui: &mut egui::Ui) {
    if !nucleic_only(app, ui, "Restriction enzyme analysis") {
        return;
    }
    ui.horizontal(|ui| {
        ui.label(RichText::new("Restriction enzymes").strong());
        ui.separator();
        let mut filter = app.doc().filter;
        egui::ComboBox::from_id_salt("enz_tab_filter")
            .selected_text(filter.label())
            .show_ui(ui, |ui| {
                for f in [
                    crate::EnzymeFilter::Unique,
                    crate::EnzymeFilter::UpToTwo,
                    crate::EnzymeFilter::SixCutters,
                    crate::EnzymeFilter::All,
                    crate::EnzymeFilter::Custom,
                ] {
                    ui.selectable_value(&mut filter, f, f.label());
                }
            });
        if filter != app.doc().filter {
            app.doc_mut().filter = filter;
        }
        // how much of the database the table works from
        let all = app.doc().show_all_enzymes;
        let set = if ui
            .selectable_label(!all, format!("everyday ({})", enzymes::counts().1))
            .clicked()
        {
            false
        } else if ui
            .selectable_label(all, format!("whole database ({})", enzymes::ENZYMES.len()))
            .clicked()
        {
            true
        } else {
            all
        };
        if set != all {
            app.doc_mut().show_all_enzymes = set;
        }
        let mut query = app.enzyme_query.clone();
        let before = query.clone();
        ui.add_sized(
            [150.0, 20.0],
            egui::TextEdit::singleline(&mut query).hint_text("name or site"),
        );
        if query != before {
            app.enzyme_query = query;
        }
        if !app.enzyme_query.is_empty() && ui.small_button("clear").clicked() {
            app.enzyme_query.clear();
        }
        if ui.button("Tick the unique cutters").clicked() {
            // count the molecule's cut positions per enzyme once
            let mut seen: std::collections::HashMap<&str, usize> =
                std::collections::HashMap::new();
            for s in app.doc().sites.iter() {
                *seen.entry(s.enzyme.name).or_insert(0) += 1;
            }
            let uniques: Vec<String> = app
                .doc()
                .enzyme_set()
                .iter()
                .filter(|e| seen.get(e.name).copied().unwrap_or(0) == 1)
                .map(|e| e.name.to_string())
                .collect();
            let d = app.doc_mut();
            d.chosen = uniques.into_iter().collect();
        }
        if ui.button("Clear ticks").clicked() {
            app.doc_mut().chosen.clear();
        }
    });
    ui.label(format!(
        "{} enzymes in the table · {} cut sites in the molecule · from the {} ({} database names have no known cut position and cannot be searched)",
        enzymes::matching(&app.enzyme_query.clone(), !app.doc().show_all_enzymes).len(),
        app.doc().sites.len(),
        enzymes::SOURCE,
        enzymes::SKIPPED_NAMES
    ));
    ui.separator();

    let mut jump: Option<usize> = None;
    let mut toggle: Option<String> = None;

    // Work out the rows first: name, site, ends, how many cuts and where. The
    // whole database is nearly 750 enzymes, so the table only draws the rows
    // you can see.
    let show_all = app.doc().show_all_enzymes;
    let query = app.enzyme_query.clone();
    // cut positions grouped by enzyme name once, so the table does not walk
    // the site list for every one of the 741 rows
    let mut by_name: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for s in app.doc().sites.iter() {
        by_name.entry(s.enzyme.name).or_default().push(s.cut + 1);
    }
    let rows: Vec<(&'static enzymes::Enzyme, Vec<usize>)> = enzymes::matching(&query, !show_all)
        .into_iter()
        .map(|e| {
            let cuts = by_name
                .get(e.name)
                .map(|v| v.iter().copied().take(9).collect())
                .unwrap_or_default();
            (e, cuts)
        })
        .collect();

    let row_h = 19.0;
    let cols = [0.0, 26.0, 120.0, 300.0, 396.0, 470.0, 520.0];
    // column headings, drawn once above the scrolling list
    {
        let head = ui.available_width();
        let head_resp = ui.allocate_rect(
            egui::Rect::from_min_size(ui.cursor().min, egui::vec2(head, 16.0)),
            egui::Sense::hover(),
        );
        let p = ui.painter_at(head_resp.rect);
        for (x, h) in cols
            .iter()
            .zip(["", "Enzyme", "Site", "Ends", "Cuts", "Positions"])
        {
            p.text(
                head_resp.rect.min + egui::vec2(*x as f32, 1.0),
                egui::Align2::LEFT_TOP,
                h,
                egui::FontId::proportional(12.0),
                Color32::from_rgb(90, 90, 100),
            );
        }
    }
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show_rows(ui, row_h, rows.len(), |ui, range| {
            let width = ui.available_width();
            for vi in range {
                let (e, cuts) = &rows[vi];
                let (rect, resp) = ui.allocate_exact_size(
                    egui::vec2(width, row_h - 2.0),
                    egui::Sense::click(),
                );
                let p = ui.painter_at(rect);
                let ticked = app.doc().chosen.contains(e.name);
                let strong = cuts.len() == 1;
                if resp.hovered() {
                    p.rect_filled(rect, 2.0, Color32::from_rgb(236, 240, 246));
                }
                // the tick box
                let box_rect = egui::Rect::from_min_size(
                    rect.min + egui::vec2(cols[1], 3.0),
                    egui::vec2(12.0, 12.0),
                );
                p.rect_stroke(
                    box_rect,
                    2.0,
                    egui::Stroke::new(1.0, Color32::from_rgb(120, 125, 135)),
                    egui::StrokeKind::Middle,
                );
                if ticked {
                    p.rect_filled(box_rect, 2.0, Color32::from_rgb(40, 100, 190));
                }
                let name_col = if strong {
                    Color32::from_rgb(25, 90, 45)
                } else if cuts.is_empty() {
                    Color32::from_rgb(150, 150, 158)
                } else {
                    Color32::from_rgb(35, 40, 50)
                };
                let mono = egui::FontId::monospace(12.5);
                p.text(
                    rect.min + egui::vec2(cols[2], 2.0),
                    egui::Align2::LEFT_TOP,
                    e.name,
                    egui::FontId::proportional(13.0),
                    name_col,
                );
                p.text(
                    rect.min + egui::vec2(cols[3], 2.0),
                    egui::Align2::LEFT_TOP,
                    e.display_site(),
                    mono.clone(),
                    Color32::from_rgb(60, 60, 70),
                );
                p.text(
                    rect.min + egui::vec2(cols[4], 2.0),
                    egui::Align2::LEFT_TOP,
                    e.overhang.label(),
                    egui::FontId::proportional(12.0),
                    Color32::from_rgb(90, 90, 100),
                );
                p.text(
                    rect.min + egui::vec2(cols[5], 2.0),
                    egui::Align2::LEFT_TOP,
                    if e.is_fussy() {
                        "—".to_string()
                    } else {
                        cuts.len().to_string()
                    },
                    egui::FontId::proportional(12.5),
                    name_col,
                );
                p.text(
                    rect.min + egui::vec2(cols[6], 2.0),
                    egui::Align2::LEFT_TOP,
                    if e.is_fussy() {
                        "cuts everywhere".to_string()
                    } else if cuts.is_empty() {
                        "—".to_string()
                    } else {
                        cuts.iter()
                            .take(6)
                            .map(|c| c.to_string())
                            .collect::<Vec<_>>()
                            .join(", ")
                    },
                    mono,
                    Color32::from_rgb(35, 75, 145),
                );
                let mut tip = format!(
                    "{} — reads {}, leaves a {}",
                    e.name,
                    e.site,
                    e.overhang.label().to_lowercase()
                );
                if !e.is_palindromic() {
                    tip.push_str("; reads one strand only, so both strands are searched");
                }
                if e.cuts_away() {
                    tip.push_str("; cuts away from what it reads");
                }
                let twins = enzymes::shares_site(e.name);
                if !twins.is_empty() {
                    tip.push_str(&format!(
                        "\nalso read by {}",
                        twins.iter().take(6).map(|t| t.name).collect::<Vec<_>>().join(", ")
                    ));
                }
                let resp = resp.on_hover_text(tip);
                if resp.clicked() {
                    let on_box = resp
                        .hover_pos()
                        .map(|x| x.x < rect.min.x + cols[2])
                        .unwrap_or(false);
                    if on_box || cuts.is_empty() {
                        toggle = Some(e.name.to_string());
                    } else if let Some(c) = cuts.first() {
                        jump = Some(*c - 1);
                    }
                }
            }
        });
    ui.label(format!(
        "Click a box to use an enzyme in the maps and the gel; click its positions to jump to the cut. Showing {} of {} enzymes.",
        rows.len(),
        enzymes::ENZYMES.len()
    ));
    if let Some(name) = toggle {
        let d = app.doc_mut();
        if d.chosen.contains(&name) {
            d.chosen.remove(&name);
        } else {
            d.chosen.insert(name);
        }
    }
    if let Some(pos) = jump {
        let d = app.doc_mut();
        d.select(pos, (pos + 6).min(d.dna.len()));
        d.tab = Tab::Sequence;
    }
}

// ------------------------------------------------------------ features tab

pub fn features_tab(app: &mut App, ui: &mut egui::Ui) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("Features").strong());
        if ui.button("Add from selection").clicked() {
            app.dialogs.new_feature = true;
        }
        if app.doc().dna.kind.is_nucleic() && ui.button("Detect common parts").clicked() {
            detect_features(app);
        }
    });
    ui.separator();
    let n = app.doc().dna.len();
    let mut delete: Option<usize> = None;
    let mut jump: Option<(usize, usize, usize)> = None;
    let mut edit_feature: Option<usize> = None;
    let mut edits: Vec<(usize, Feature)> = Vec::new();
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("featgrid")
                .striped(true)
                .num_columns(8)
                .spacing([12.0, 5.0])
                .show(ui, |ui| {
                    for h in ["", "Name", "Type", "Start", "End", "Length", "Note", ""] {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    for (i, f) in app.doc().dna.features.iter().enumerate() {
                        let (rr, _) =
                            ui.allocate_exact_size(Vec2::new(14.0, 14.0), Sense::hover());
                        ui.painter().rect_filled(rr, 3.0, feature_color(f));
                        let mut f2 = f.clone();
                        if ui
                            .add_sized(
                                [190.0, 20.0],
                                egui::TextEdit::singleline(&mut f2.name),
                            )
                            .on_hover_text({
                                let mut t = String::new();
                                let pc = f.pieces(n).len();
                                if pc > 1 {
                                    let list: Vec<String> = f
                                        .pieces(n)
                                        .iter()
                                        .map(|p| format!("{}–{}", p.start + 1, p.end))
                                        .collect();
                                    t.push_str(&format!("{} pieces: {}\n", pc, list.join(", ")));
                                }
                                if !f.note.is_empty() {
                                    t.push_str(&format!("note: {}", f.note));
                                }
                                if t.is_empty() {
                                    "double-click edit to add a note".to_string()
                                } else {
                                    t
                                }
                            })
                            .changed()
                        {
                            edits.push((i, f2.clone()));
                        }
                        let mut kind = f2.kind;
                        egui::ComboBox::from_id_salt(("fk", i))
                            .selected_text(kind.label())
                            .width(120.0)
                            .show_ui(ui, |ui| {
                                for k in FeatureKind::all() {
                                    ui.selectable_value(&mut kind, *k, k.label());
                                }
                            });
                        if kind != f2.kind {
                            let mut nf = f2.clone();
                            nf.kind = kind;
                            nf.color = kind.color();
                            edits.push((i, nf));
                        }
                        if ui.link(format!("{}", f.start + 1)).clicked() {
                            jump = Some((i, f.start, f.end));
                        }
                        ui.label(format!("{}", f.end));
                        let pieces = f.pieces(n).len();
                        ui.label(format!(
                            "{} bp {}{}",
                            f.len(n),
                            if f.strand < 0 { "◀" } else { "▶" },
                            if pieces > 1 {
                                format!(" · {pieces} pieces")
                            } else {
                                String::new()
                            }
                        ));
                        let note = note_preview(&f.note);
                        ui.label(
                            RichText::new(if note.chars().count() > 28 {
                                let cut: String = note.chars().take(28).collect();
                                format!("{cut}…")
                            } else {
                                note
                            })
                            .size(11.5)
                            .color(Color32::from_rgb(110, 116, 128)),
                        );
                        ui.horizontal(|ui| {
                            if ui.small_button("edit").clicked() {
                                edit_feature = Some(i);
                            }                            if ui.small_button("flip").clicked() {
                                let mut nf = f.clone();
                                nf.strand = -nf.strand;
                                edits.push((i, nf));
                            }
                            if ui.small_button("delete").clicked() {
                                delete = Some(i);
                            }
                        });
                        ui.end_row();
                    }
                });
            if app.doc().dna.features.is_empty() {
                ui.add_space(12.0);
                ui.label("No features yet. Select part of the sequence and add one.");
            }
        });
    for (i, f) in edits {
        let d = app.doc_mut();
        if i < d.dna.features.len() {
            d.dna.features[i] = f;
            d.dirty = true;
        }
    }
    if let Some(i) = delete {
        let d = app.doc_mut();
        d.snapshot("Deleted a feature");
        d.dna.features.remove(i);
        d.selected_feature = None;
    }
    if let Some((i, s, e)) = jump {
        let d = app.doc_mut();
        d.selected_feature = Some(i);
        d.select(s, e);
        d.tab = Tab::Sequence;
    }
    if let Some(i) = edit_feature {
        app.open_feature_editor(i);
    }
}

/// Mark well known short motifs so an imported bare sequence is not empty.
fn detect_features(app: &mut App) {
    let motifs: &[(&str, &str, FeatureKind)] = &[
        ("TTGACA", "-35 box", FeatureKind::Promoter),
        ("TATAAT", "-10 box", FeatureKind::Promoter),
        ("AGGAGG", "RBS", FeatureKind::Rbs),
        ("TAATACGACTCACTATAG", "T7 promoter", FeatureKind::Promoter),
        ("CAATTGTGAGCGGATAACAATT", "operator", FeatureKind::Misc),
    ];
    let mut added = 0;
    let seq = app.doc().dna.seq.clone();
    let circular = app.doc().dna.circular;
    let mut new_feats = Vec::new();
    for (pat, name, kind) in motifs {
        for p in bio::find_sites(&seq, pat, circular) {
            new_feats.push(Feature::new(name, p, p + pat.len(), 1, *kind));
            added += 1;
        }
    }
    // long ORFs become CDS features
    for o in bio::find_orfs(&seq, circular, 100).into_iter().take(6) {
        new_feats.push(Feature::new(
            &format!("ORF {} aa", o.aa_len),
            o.start.min(seq.len()),
            o.end.min(seq.len()),
            o.strand,
            FeatureKind::Cds,
        ));
        added += 1;
    }
    let d = app.doc_mut();
    d.snapshot(&format!("Detected {} parts", added));
    d.dna.features.extend(new_feats);
    app.status = format!("Added {} detected features", added);
}

// ------------------------------------------------------------- primers tab

pub fn primers_tab(app: &mut App, ui: &mut egui::Ui) {
    if !nucleic_only(app, ui, "Primers") {
        return;
    }
    ui.horizontal(|ui| {
        ui.label(RichText::new("Primers").strong());
        if ui.button("Add from selection").clicked() {
            let s = app.doc().sel_seq();
            if s.len() >= 8 {
                let d = app.doc_mut();
                let i = d.dna.primers.len() + 1;
                d.snapshot("Added a primer");
                d.dna.primers.push(Primer {
                    name: format!("Primer {}", i),
                    seq: s,
                    note: "from the selection".into(),
                    ..Default::default()
                });
            } else {
                app.status = "Select at least 8 bases first.".into();
            }
        }
        if ui.button("Type a primer…").clicked() {
            let i = app.doc().dna.primers.len() + 1;
            app.primer_name = format!("Primer {}", i);
            app.primer_seq.clear();
            app.primer_note.clear();
            app.primer_msg.clear();
            app.dialogs.primer = true;
        }
        if ui.button("Design a pair for the selection").clicked() {
            app.dialogs.design = true;
        }
        if ui.button("Simulate PCR").clicked() {
            app.dialogs.pcr = true;
        }
        ui.separator();
        ui.checkbox(&mut app.view.show_primers, "Show them on the map");
    });
    ui.label(
        RichText::new(
            "A primer binds where its 3' end matches, so a 5' tail (a cloning site, say) is fine. \
             Click a row to light its binding sites up on the map and in the sequence.",
        )
        .size(11.0)
        .color(Color32::from_rgb(120, 126, 138)),
    );
    ui.separator();
    let mut delete: Option<usize> = None;
    let mut use_fwd: Option<String> = None;
    let mut use_rev: Option<String> = None;
    let mut copy: Option<String> = None;
    let mut pick: Option<usize> = None;
    let mut edit: Option<usize> = None;
    let mut goto: Option<(usize, usize)> = None;
    let mut edits: Vec<(usize, Primer)> = Vec::new();
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("primergrid")
                .striped(true)
                .num_columns(10)
                .spacing([12.0, 5.0])
                .show(ui, |ui| {
                    for h in [
                        "",
                        "Name",
                        "Sequence 5' to 3'",
                        "Length",
                        "Tm",
                        "GC%",
                        "Reads",
                        "Binding sites",
                        "Warnings",
                        "",
                    ] {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    let seq = app.doc().dna.seq.clone();
                    let circular = app.doc().dna.circular;
                    let chosen = app.doc().selected_primer;
                    for (i, p) in app.doc().dna.primers.iter().enumerate() {
                        let mut p2 = p.clone();
                        // the colour chip opens the editor, the same way
                        // clicking the primer on the map does
                        let chip = ui.add_sized(
                            [16.0, 18.0],
                            egui::Label::new(
                                RichText::new("■").color(p.colour()).size(15.0)
                            )
                            .sense(Sense::click()),
                        );
                        chip.clone().on_hover_text("this primer's colour — click to edit it");
                        if chip.clicked() || chip.double_clicked() {
                            edit = Some(i);
                        }
                        if ui
                            .add_sized(
                                [150.0, 20.0],
                                egui::TextEdit::singleline(&mut p2.name),
                            )
                            .changed()
                        {
                            edits.push((i, p2.clone()));
                        }
                        let mut shown = p.seq.clone();
                        if ui
                            .add_sized(
                                [230.0, 20.0],
                                egui::TextEdit::singleline(&mut shown)
                                    .font(egui::TextStyle::Monospace),
                            )
                            .changed()
                        {
                            p2.seq = bio::clean_dna(&shown);
                            edits.push((i, p2.clone()));
                        }
                        ui.label(format!("{}", p.seq.len()));
                        ui.label(format!("{:.1} °C", bio::tm(&p.seq)));
                        ui.label(format!("{:.0}", bio::gc_percent(&p.seq)));
                        // which strand it reads; double-click opens the editor
                        let dir_label = p.direction_label();
                        let dir = ui.selectable_label(chosen == Some(i), dir_label);
                        dir.clone().on_hover_text(format!(
                            "reads the {} strand · double-click to edit this primer\n{}",
                            if p.strand < 0 { "bottom" } else { "top" },
                            p.seq
                        ));
                        if dir.double_clicked() {
                            edit = Some(i);
                        }
                        if dir.clicked() {
                            pick = Some(i);
                        }
                        let binds = tools::primer_binds(&seq, circular, &p.seq);
                        let fwd = binds.iter().filter(|b| b.strand > 0).count();
                        let rev = binds.len() - fwd;
                        let first = binds.first().copied();
                        let text = match (fwd, rev) {
                            (0, 0) => "none".to_string(),
                            _ => {
                                let b = first.unwrap();
                                let where_ = format!(
                                    "{}–{} {}",
                                    b.start + 1,
                                    b.end.min(seq.len()),
                                    if b.strand < 0 { "◀" } else { "▶" }
                                );
                                if binds.len() > 1 {
                                    format!("{} (+{} more)", where_, binds.len() - 1)
                                } else {
                                    where_
                                }
                            }
                        };
                        let label = ui.selectable_label(chosen == Some(i), text);
                        if let Some(b) = first {
                            label.clone().on_hover_text(format!(
                                "{} of the 3' end anneals here, {} base tail hangs off, Tm of the \
                                 annealed part {:.1} °C",
                                b.matched,
                                b.tail,
                                b.tm(&seq)
                            ));
                            if label.clicked() {
                                pick = Some(i);
                                goto = Some((b.start, b.end.min(seq.len())));
                            }
                        } else if label.clicked() {
                            pick = Some(i);
                        }
                        let dimer = tools::self_dimer(&p.seq);
                        let hair = tools::hairpin(&p.seq);
                        let mut warn: Vec<String> = Vec::new();
                        if p.seq.len() < 17 {
                            warn.push("short".into());
                        }
                        let t = bio::tm(&p.seq);
                        if t < 50.0 {
                            warn.push("low Tm".into());
                        }
                        if t > 72.0 {
                            warn.push("high Tm".into());
                        }
                        if dimer >= 5 {
                            warn.push(format!("self-dimer {} bp", dimer));
                        }
                        if hair >= 5 {
                            warn.push(format!("hairpin {} bp", hair));
                        }
                        if warn.is_empty() {
                            ui.label(RichText::new("looks fine").color(Color32::from_rgb(40, 120, 70)));
                        } else {
                            ui.label(
                                RichText::new(warn.join(", "))
                                    .color(Color32::from_rgb(170, 90, 30)),
                            );
                        }
                        ui.horizontal(|ui| {
                            if ui.small_button("edit").clicked() {
                                edit = Some(i);
                            }
                            if ui.small_button("copy").clicked() {
                                copy = Some(p.seq.clone());
                            }
                            if ui.small_button("as fwd").clicked() {
                                use_fwd = Some(p.seq.clone());
                            }
                            if ui.small_button("as rev").clicked() {
                                use_rev = Some(p.seq.clone());
                            }
                            if ui.small_button("delete").clicked() {
                                delete = Some(i);
                            }
                        });
                        ui.end_row();
                    }
                });
            if app.doc().dna.primers.is_empty() {
                ui.add_space(12.0);
                ui.label("No primers yet. Select a stretch of sequence and add one, type one in, or design a pair.");
            }
        });
    for (i, p) in edits {
        let d = app.doc_mut();
        if i < d.dna.primers.len() {
            d.dna.primers[i] = p;
            d.dirty = true;
        }
    }
    if let Some(i) = delete {
        let d = app.doc_mut();
        d.snapshot("Deleted a primer");
        d.dna.primers.remove(i);
        if d.selected_primer == Some(i) {
            d.selected_primer = None;
        }
    }
    if let Some(i) = pick {
        let d = app.doc_mut();
        d.selected_primer = if d.selected_primer == Some(i) { None } else { Some(i) };
    }
    if let Some(i) = edit {
        app.open_primer_editor(i);
        app.status = "Editing a primer — name, letters, direction, colour and note.".into();
    }
    if let Some((a, b)) = goto {
        let d = app.doc_mut();
        d.select(a, b);
    }
    if let Some(s) = copy {
        ui.ctx().copy_text(s);
        app.status = "The primer sequence is on the clipboard.".into();
    }
    if let Some(s) = use_fwd {
        app.pcr_fwd = s;
        app.dialogs.pcr = true;
    }
    if let Some(s) = use_rev {
        app.pcr_rev = s;
        app.dialogs.pcr = true;
    }
}

// ----------------------------------------------------------------- ORFs tab

pub fn orfs_tab(app: &mut App, ui: &mut egui::Ui) {
    if !nucleic_only(app, ui, "Reading frame search") {
        return;
    }
    ui.horizontal(|ui| {
        ui.label(RichText::new("Open reading frames").strong());
        ui.label("shortest protein");
        ui.add(egui::DragValue::new(&mut app.orf_min_aa).range(20..=500).suffix(" aa"));
    });
    ui.separator();
    let seq = app.doc().dna.seq.clone();
    let circular = app.doc().dna.circular;
    let orfs = bio::find_orfs(&seq, circular, app.orf_min_aa);
    let mut jump: Option<(usize, usize)> = None;
    let mut add: Option<(usize, usize, i8, usize)> = None;
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.label(format!("{} reading frames of at least {} amino acids", orfs.len(), app.orf_min_aa));
            ui.add_space(6.0);
            egui::Grid::new("orfgrid")
                .striped(true)
                .num_columns(6)
                .spacing([14.0, 4.0])
                .show(ui, |ui| {
                    for h in ["Start", "End", "Strand", "Protein", "Weight", ""] {
                        ui.label(RichText::new(h).strong());
                    }
                    ui.end_row();
                    for o in orfs.iter().take(200) {
                        if ui.link(format!("{}", o.start + 1)).clicked() {
                            jump = Some((o.start, o.end));
                        }
                        ui.label(format!("{}", o.end));
                        ui.label(if o.strand < 0 { "reverse" } else { "forward" });
                        ui.label(format!("{} aa", o.aa_len));
                        let s = if o.strand > 0 {
                            seq.get(o.start..o.end.min(seq.len())).unwrap_or("").to_string()
                        } else {
                            bio::reverse_complement(
                                seq.get(o.start..o.end.min(seq.len())).unwrap_or(""),
                            )
                        };
                        let prot = bio::translate(&s);
                        ui.label(format!("{:.1} kDa", bio::protein_mw_kda(&prot)));
                        if ui.small_button("add as feature").clicked() {
                            add = Some((o.start, o.end, o.strand, o.aa_len));
                        }
                        ui.end_row();
                    }
                });
        });
    if let Some((s, e)) = jump {
        let d = app.doc_mut();
        d.select(s, e.min(d.dna.len()));
        d.tab = Tab::Sequence;
    }
    if let Some((s, e, strand, aa)) = add {
        let d = app.doc_mut();
        d.snapshot("Added an ORF as a feature");
        let n = d.dna.len();
        d.dna.features.push(Feature::new(
            &format!("ORF {} aa", aa),
            s.min(n),
            e.min(n),
            strand,
            FeatureKind::Cds,
        ));
    }
}

// ------------------------------------------------------------------ gel tab

pub fn gel_tab(app: &mut App, ui: &mut egui::Ui) {
    if !nucleic_only(app, ui, "The gel simulation") {
        return;
    }
    ui.horizontal(|ui| {
        ui.label(RichText::new("Agarose gel").strong());
        ui.separator();
        ui.label("ladder");
        egui::ComboBox::from_id_salt("ladder")
            .selected_text(&app.gel_ladder)
            .width(110.0)
            .show_ui(ui, |ui| {
                for l in enzymes::LADDERS {
                    ui.selectable_value(&mut app.gel_ladder, l.to_string(), *l);
                }
            });
        ui.add(egui::Slider::new(&mut app.gel_percent, 0.5..=2.5).text("% agarose"));
        ui.separator();
        ui.label("Lanes come from the enzymes ticked in the Enzymes tab.");
    });
    ui.separator();

    let chosen: Vec<&'static enzymes::Enzyme> = app
        .doc()
        .chosen
        .iter()
        .filter_map(|n| enzymes::by_name(n))
        .collect();

    // build lanes
    let mut lanes: Vec<(String, Vec<usize>)> = Vec::new();
    lanes.push((
        format!("{} ladder", app.gel_ladder),
        enzymes::ladder(&app.gel_ladder),
    ));
    let d = app.doc();
    if d.dna.circular {
        // an uncut circle runs as supercoiled and nicked forms
        lanes.push((
            "uncut".into(),
            vec![(d.dna.len() as f32 * 0.62) as usize, (d.dna.len() as f32 * 1.25) as usize],
        ));
    } else {
        lanes.push(("uncut".into(), vec![d.dna.len()]));
    }
    for e in &chosen {
        let sites = enzymes::digest_sites(&d.dna, &[e]);
        let frags = enzymes::fragments(&d.dna, &sites);
        lanes.push((e.name.to_string(), frags.iter().map(|f| f.len).collect()));
    }
    if chosen.len() > 1 {
        let sites = enzymes::digest_sites(&d.dna, &chosen);
        let frags = enzymes::fragments(&d.dna, &sites);
        let label = if chosen.len() > 2 {
            format!("all {} together", chosen.len())
        } else {
            chosen.iter().map(|e| e.name).collect::<Vec<_>>().join(" + ")
        };
        lanes.push((label, frags.iter().map(|f| f.len).collect()));
    }

    let height = (ui.available_height() - 150.0).max(300.0);
    let width = (lanes.len() as f32 * 96.0 + 80.0).max(ui.available_width().min(900.0));
    let (rect, _) = ui.allocate_exact_size(Vec2::new(width, height), Sense::hover());
    let p = ui.painter_at(rect);
    p.rect_filled(rect, 4.0, Color32::from_rgb(28, 30, 36));

    let max_bp = 12000.0f32;
    let min_bp = 80.0f32;
    let top = rect.top() + 34.0;
    let bottom = rect.bottom() - 18.0;
    let yof = |bp: usize| {
        let bp = (bp as f32).clamp(min_bp, max_bp);
        let t = (max_bp.ln() - bp.ln()) / (max_bp.ln() - min_bp.ln());
        // higher agarose spreads the small fragments further down
        let t = t.powf(1.0 / (0.6 + app.gel_percent * 0.45));
        top + t * (bottom - top)
    };

    let lane_x = |i: usize| rect.left() + 56.0 + i as f32 * 96.0;
    let w = 68.0;
    // first pass: lane backgrounds, wells and titles
    for (i, (name, _)) in lanes.iter().enumerate() {
        let x = lane_x(i);
        let lane_rect =
            Rect::from_min_size(Pos2::new(x, top - 12.0), Vec2::new(w, bottom - top + 20.0));
        p.rect_filled(lane_rect, 2.0, Color32::from_rgb(36, 39, 46));
        p.text(
            Pos2::new(x + w / 2.0, rect.top() + 16.0),
            Align2::CENTER_CENTER,
            name,
            FontId::proportional(11.0),
            Color32::from_rgb(220, 222, 228),
        );
        p.rect_filled(
            Rect::from_min_size(Pos2::new(x + 6.0, top - 10.0), Vec2::new(w - 12.0, 5.0)),
            1.0,
            Color32::from_rgb(60, 64, 74),
        );
    }
    // second pass: bands and their sizes, so no lane paints over a label
    for (i, (_, bands)) in lanes.iter().enumerate() {
        let x = lane_x(i);
        let is_ladder = i == 0;
        let mut sorted = bands.clone();
        sorted.sort_unstable_by(|a, b| b.cmp(a));
        let mut last_label_y = f32::MIN;
        for bp in &sorted {
            if *bp == 0 {
                continue;
            }
            let y = yof(*bp);
            let intensity = if is_ladder {
                200.0
            } else {
                (120.0 + (*bp as f32).sqrt() * 2.2).min(245.0)
            };
            let col = Color32::from_rgb(intensity as u8, 255.min(intensity as u32 + 10) as u8, intensity as u8);
            let band = Rect::from_min_size(Pos2::new(x + 6.0, y - 2.0), Vec2::new(w - 12.0, 4.0));
            p.rect_filled(band, 1.5, col);
            p.rect_filled(
                band.expand2(Vec2::new(0.0, 2.0)),
                2.0,
                Color32::from_rgba_unmultiplied(160, 240, 160, 40),
            );
            if (y - last_label_y).abs() < 10.0 {
                continue;
            }
            last_label_y = y;
            if is_ladder {
                p.text(
                    Pos2::new(x - 4.0, y),
                    Align2::RIGHT_CENTER,
                    format!("{}", bp),
                    FontId::proportional(9.5),
                    Color32::from_rgb(170, 174, 182),
                );
            } else {
                p.text(
                    Pos2::new(x + w + 3.0, y),
                    Align2::LEFT_CENTER,
                    format!("{}", bp),
                    FontId::proportional(9.5),
                    Color32::from_rgb(150, 200, 150),
                );
            }
        }
    }

    ui.add_space(8.0);
    egui::ScrollArea::vertical()
        .id_salt("fragtable")
        .max_height(130.0)
        .auto_shrink([false, false])
        .show(ui, |ui| {
            if app.doc().dna.circular {
                ui.label(format!(
                    "uncut: a {} bp circle runs as supercoiled and nicked forms, so it does not line up with the ladder.",
                    app.doc().dna.len()
                ));
            }
            for (name, bands) in lanes.iter().skip(2) {
                let mut sorted = bands.clone();
                sorted.sort_unstable_by(|a, b| b.cmp(a));
                ui.label(format!(
                    "{}: {} fragment(s) — {}",
                    name,
                    sorted.len(),
                    sorted
                        .iter()
                        .map(|b| format!("{} bp", b))
                        .collect::<Vec<_>>()
                        .join(", ")
                ));
            }
        });
    app.gel_lanes = lanes;
}

// ------------------------------------------------------------- align tab

pub fn align_tab(app: &mut App, ui: &mut egui::Ui) {
    let names: Vec<String> = app.docs.iter().map(|d| d.dna.name.clone()).collect();
    ui.horizontal(|ui| {
        ui.label(RichText::new("Pairwise alignment").strong());
        egui::ComboBox::from_id_salt("aa")
            .selected_text(names.get(app.align_a).cloned().unwrap_or_default())
            .show_ui(ui, |ui| {
                for (i, n) in names.iter().enumerate() {
                    ui.selectable_value(&mut app.align_a, i, n);
                }
            });
        ui.label("against");
        egui::ComboBox::from_id_salt("ab")
            .selected_text(names.get(app.align_b).cloned().unwrap_or_default())
            .show_ui(ui, |ui| {
                for (i, n) in names.iter().enumerate() {
                    ui.selectable_value(&mut app.align_b, i, n);
                }
            });
        if ui.button("Align").clicked() {
            let a = app.docs.get(app.align_a).map(|d| d.dna.seq.clone()).unwrap_or_default();
            let b = app.docs.get(app.align_b).map(|d| d.dna.seq.clone()).unwrap_or_default();
            app.align_result = Some(tools::align(&a, &b));
        }
    });
    ui.separator();
    let Some(r) = app.align_result.clone() else {
        ui.label("Pick two molecules and press Align. Long sequences are trimmed to keep it quick.");
        return;
    };
    ui.label(format!(
        "{:.1}% identity — {} matches, {} mismatches, {} gaps{}",
        r.identity,
        r.matches,
        r.mismatches,
        r.gaps,
        if r.truncated { " (sequences trimmed)" } else { "" }
    ));
    ui.separator();
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            let per = 60usize;
            let a = r.a.as_bytes();
            let b = r.b.as_bytes();
            let mut i = 0;
            while i < a.len() {
                let e = (i + per).min(a.len());
                let la: String = a[i..e].iter().map(|c| *c as char).collect();
                let lb: String = b[i..e.min(b.len())].iter().map(|c| *c as char).collect();
                let bars: String = a[i..e]
                    .iter()
                    .zip(b[i..e.min(b.len())].iter())
                    .map(|(x, y)| if x.eq_ignore_ascii_case(y) { '|' } else { ' ' })
                    .collect();
                ui.label(RichText::new(format!("{:>7}  {}", i + 1, la)).monospace().size(12.0));
                ui.label(RichText::new(format!("{:>7}  {}", "", bars)).monospace().size(12.0).color(Color32::from_rgb(120, 150, 120)));
                ui.label(RichText::new(format!("{:>7}  {}", i + 1, lb)).monospace().size(12.0));
                ui.add_space(6.0);
                i = e;
            }
        });
}

// ----------------------------------------------------------- history tab

pub fn history_tab(app: &mut App, ui: &mut egui::Ui) {
    ui.horizontal(|ui| {
        ui.label(RichText::new("History").strong());
        if ui.button("Undo").clicked() {
            app.doc_mut().do_undo();
        }
        if ui.button("Redo").clicked() {
            app.doc_mut().do_redo();
        }
    });
    ui.separator();
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, |ui| {
            let d = app.doc();
            for (i, h) in d.history.iter().enumerate().rev() {
                ui.label(format!("{:>3}. {}", i + 1, h));
            }
        });
}

// -------------------------------------------------------------- dialogs

pub fn dialogs(app: &mut App, ctx: &egui::Context) {
    pcr_dialog(app, ctx);
    design_dialog(app, ctx);
    clone_dialog(app, ctx);
    assemble_dialog(app, ctx);
    find_dialog(app, ctx);
    goto_dialog(app, ctx);
    feature_dialog(app, ctx);
    insert_dialog(app, ctx);
    paste_dialog(app, ctx);
    translate_dialog(app, ctx);
    stats_dialog(app, ctx);
    about_dialog(app, ctx);
    new_molecule_dialog(app, ctx);
    feature_editor_dialog(app, ctx);
    primer_editor_dialog(app, ctx);
    edit_text_dialog(app, ctx);
    primer_dialog(app, ctx);
}

/// Type a primer in by hand, with its numbers worked out as you go.
fn primer_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.primer;
    let mut added = false;
    egui::Window::new("Add a primer")
        .open(&mut open)
        .default_width(520.0)
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label("Name");
                ui.add_sized([240.0, 22.0], egui::TextEdit::singleline(&mut app.primer_name));
            });
            ui.horizontal(|ui| {
                ui.label("Sequence 5' to 3'");
                ui.add_sized(
                    [330.0, 22.0],
                    egui::TextEdit::singleline(&mut app.primer_seq)
                        .font(egui::TextStyle::Monospace),
                );
            });
            ui.horizontal(|ui| {
                ui.label("Note");
                ui.add_sized([330.0, 22.0], egui::TextEdit::singleline(&mut app.primer_note));
            });
            let clean = bio::clean_dna(&app.primer_seq);
            let dropped = app
                .primer_seq
                .chars()
                .filter(|c| !c.is_whitespace())
                .count()
                .saturating_sub(clean.len());
            ui.separator();
            if clean.is_empty() {
                ui.label("Type or paste the primer. Spaces and line breaks are ignored.");
            } else {
                ui.label(format!(
                    "{} bases · Tm {:.1} °C · GC {:.0}%",
                    clean.len(),
                    bio::tm(&clean),
                    bio::gc_percent(&clean)
                ));
                if dropped > 0 {
                    ui.label(
                        RichText::new(format!("{} letter(s) that are not bases were dropped", dropped))
                            .color(Color32::from_rgb(170, 90, 30)),
                    );
                }
                let seq = app.doc().dna.seq.clone();
                let circular = app.doc().dna.circular;
                let binds = tools::primer_binds(&seq, circular, &clean);
                match binds.first() {
                    None => ui.label("It does not bind this molecule (that is fine for a tail-heavy primer)."),
                    Some(b) => ui.label(format!(
                        "Binds at {}–{} on the {} strand, {} of the 3' end annealing{}",
                        b.start + 1,
                        b.end.min(seq.len()),
                        if b.strand < 0 { "bottom" } else { "top" },
                        b.matched,
                        if binds.len() > 1 {
                            format!(" ({} sites in all)", binds.len())
                        } else {
                            String::new()
                        }
                    )),
                };
                let d = tools::self_dimer(&clean);
                let h = tools::hairpin(&clean);
                if d >= 5 || h >= 5 {
                    let mut w = Vec::new();
                    if d >= 5 {
                        w.push(format!("{} bases of its 3' end pair with another copy", d));
                    }
                    if h >= 5 {
                        w.push(format!("{} bases fold back on themselves", h));
                    }
                    ui.label(RichText::new(w.join("; ")).color(Color32::from_rgb(170, 90, 30)));
                }
            }
            ui.separator();
            ui.horizontal(|ui| {
                if ui
                    .add_enabled(clean.len() >= 8, egui::Button::new("Add it"))
                    .clicked()
                {
                    let name = if app.primer_name.trim().is_empty() {
                        format!("Primer {}", app.doc().dna.primers.len() + 1)
                    } else {
                        app.primer_name.trim().to_string()
                    };
                    let note = app.primer_note.clone();
                    let d = app.doc_mut();
                    d.snapshot("Added a primer");
                    d.dna.primers.push(Primer {
                        name,
                        seq: clean.clone(),
                        note,
                        ..Default::default()
                    });
                    added = true;
                }
                if clean.len() < 8 && !clean.is_empty() {
                    ui.label("at least 8 bases, please");
                }
            });
        });
    if added {
        app.status = "The primer was added.".into();
        open = false;
    }
    app.dialogs.primer = open;
}

/// Asks for a name, the kind of sequence and the sequence itself.
fn new_molecule_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.new_molecule;
    let mut created: Option<Dna> = None;
    egui::Window::new("New molecule")
        .open(&mut open)
        .default_width(620.0)
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label("Name");
                ui.add_sized([240.0, 22.0], egui::TextEdit::singleline(&mut app.new_name));
            });
            ui.horizontal(|ui| {
                ui.label("Kind");
                for k in SeqKind::all() {
                    if ui
                        .selectable_label(app.new_kind == *k, k.label())
                        .clicked()
                    {
                        app.new_kind = *k;
                        if !k.is_nucleic() {
                            app.new_circular = false;
                        }
                    }
                }
                ui.add_enabled(
                    app.new_kind.is_nucleic(),
                    egui::Checkbox::new(&mut app.new_circular, "circular"),
                );
            });
            ui.label(
                RichText::new(match app.new_kind {
                    SeqKind::Dna => "Type or paste DNA bases (A, C, G, T and the ambiguity codes). Numbers, spaces and line breaks are ignored.",
                    SeqKind::Rna => "Type or paste RNA bases (A, C, G, U). Numbers, spaces and line breaks are ignored.",
                    SeqKind::Protein => "Type or paste amino acids in one-letter code. Numbers, spaces and line breaks are ignored.",
                })
                .size(11.5)
                .color(Color32::from_rgb(110, 116, 128)),
            );
            ui.add(
                egui::TextEdit::multiline(&mut app.new_seq)
                    .desired_width(580.0)
                    .desired_rows(9)
                    .hint_text("paste here, or leave empty and type in the sequence view")
                    .font(egui::TextStyle::Monospace),
            );
            let cleaned = app.new_kind.clean(&app.new_seq);
            let dropped = app
                .new_seq
                .chars()
                .filter(|c| c.is_ascii_alphabetic())
                .count()
                - cleaned.len();
            ui.horizontal(|ui| {
                ui.label(format!("{} {}", cleaned.len(), app.new_kind.unit()));
                if app.new_kind.is_nucleic() && !cleaned.is_empty() {
                    ui.label(format!("GC {:.1}%", bio::gc_percent(&cleaned)));
                }
                if dropped > 0 {
                    ui.label(
                        RichText::new(format!(
                            "{} letter(s) are not valid for {} and will be left out",
                            dropped,
                            app.new_kind.label()
                        ))
                        .color(Color32::from_rgb(170, 90, 50)),
                    );
                }
                if ui.button("Guess the kind from the text").clicked() {
                    app.new_kind = bio::detect_kind(&app.new_seq);
                }
            });
            ui.separator();
            ui.horizontal(|ui| {
                if ui.button("Create").clicked() {
                    let mut d = Dna::default();
                    d.name = if app.new_name.trim().is_empty() {
                        "Untitled".to_string()
                    } else {
                        app.new_name.trim().to_string()
                    };
                    d.kind = app.new_kind;
                    d.seq = cleaned.clone();
                    d.circular = app.new_circular && app.new_kind.is_nucleic();
                    d.description = format!("{} entered by hand", app.new_kind.label());
                    created = Some(d);
                }
                if ui.button("Clear").clicked() {
                    app.new_seq.clear();
                }
                ui.label(
                    RichText::new("An empty molecule is fine — you can type straight into the sequence view.")
                        .size(11.0)
                        .color(Color32::from_rgb(130, 136, 148)),
                );
            });
            if !app.new_msg.is_empty() {
                ui.label(&app.new_msg);
            }
        });
    if let Some(d) = created {
        let kind = d.kind;
        let len = d.len();
        app.open_dna(d, None);
        app.doc_mut().tab = Tab::Sequence;
        app.new_seq.clear();
        app.status = format!("New {} molecule with {} {}", kind.label(), len, kind.unit());
        open = false;
    }
    app.dialogs.new_molecule = open;
}

/// Edit the whole sequence as plain text.
fn edit_text_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.edit_text;
    let mut apply = false;
    egui::Window::new("Edit sequence as text")
        .open(&mut open)
        .default_width(620.0)
        .show(ctx, |ui| {
            let kind = app.doc().dna.kind;
            ui.label(format!(
                "{} — {}. Letters outside the {} alphabet are left out when you apply.",
                app.doc().dna.name,
                kind.label(),
                kind.label()
            ));
            egui::ScrollArea::vertical().max_height(360.0).show(ui, |ui| {
                ui.add(
                    egui::TextEdit::multiline(&mut app.edit_text)
                        .desired_width(580.0)
                        .desired_rows(16)
                        .font(egui::TextStyle::Monospace),
                );
            });
            let cleaned = kind.clean(&app.edit_text);
            ui.horizontal(|ui| {
                ui.label(format!("{} {}", cleaned.len(), kind.unit()));
                if ui.button("Apply").clicked() {
                    apply = true;
                }
                ui.label(
                    RichText::new("Features keep their positions, so check them after a big change.")
                        .size(11.0)
                        .color(Color32::from_rgb(130, 136, 148)),
                );
            });
        });
    if apply {
        let cleaned = app.doc().dna.clean(&app.edit_text);
        let d = app.doc_mut();
        d.snapshot("Edited the sequence as text");
        d.dna.seq = cleaned;
        let n = d.dna.len();
        d.dna.features.retain(|f| f.start < n);
        for f in d.dna.features.iter_mut() {
            f.end = f.end.min(n);
        }
        d.clamp_public();
        app.status = "Sequence replaced.".into();
        open = false;
    }
    app.dialogs.edit_text = open;
}

/// Edit one feature: what it is, where its pieces sit, how it is drawn, and a
/// note. The pieces list is what lets a feature be split into several
/// stretches (a spliced gene, a feature with a gap in it).
fn feature_editor_dialog(app: &mut App, ctx: &egui::Context) {
    let Some(i) = app.editing_feature else {
        return;
    };
    if i >= app.doc().dna.features.len() {
        app.editing_feature = None;
        return;
    }
    let n = app.doc().dna.len();
    let unit = app.doc().dna.unit();
    let mut open = true;
    let mut f = app.doc().dna.features[i].clone();
    let before = f.clone();
    let mut delete = false;
    let mut select_in_sequence = false;
    let mut copy_now = false;

    egui::Window::new("Feature")
        .open(&mut open)
        .default_width(470.0)
        .show(ctx, |ui| {
            // ---- what it is -------------------------------------------------
            section_title(ui, "General");
            egui::Grid::new("featedit_general")
                .num_columns(2)
                .spacing([12.0, 7.0])
                .show(ui, |ui| {
                    ui.label("Name");
                    ui.add_sized([280.0, 22.0], egui::TextEdit::singleline(&mut f.name).hint_text("feature name"));
                    ui.end_row();

                    ui.label("Type");
                    egui::ComboBox::from_id_salt("fe_kind")
                        .selected_text(f.kind.label())
                        .width(170.0)
                        .show_ui(ui, |ui| {
                            for k in FeatureKind::all() {
                                ui.selectable_value(&mut f.kind, *k, k.label());
                            }
                        });
                    ui.end_row();
                });

            ui.add_space(6.0);
            // ---- how it is drawn --------------------------------------------
            section_title(ui, "Style");
            ui.horizontal(|ui| {
                ui.label("Shape");
                ui.selectable_value(&mut f.arrow, true, "arrow")
                    .on_hover_text("A bar with a head at the reading end");
                ui.selectable_value(&mut f.arrow, false, "box")
                    .on_hover_text("A plain bar, no head");
            });
            ui.horizontal(|ui| {
                ui.label("Reads");
                ui.selectable_value(&mut f.strand, 1i8, "forward →");
                ui.selectable_value(&mut f.strand, -1i8, "reverse ←");
                if ui.button("flip").clicked() {
                    f.strand = -f.strand;
                }
            });
            ui.horizontal(|ui| {
                ui.label("Colour");
                let mut rgb = [f.color.0, f.color.1, f.color.2];
                if ui.color_edit_button_srgb(&mut rgb).changed() {
                    f.color = (rgb[0], rgb[1], rgb[2]);
                }
                if ui.small_button("use the type's colour").clicked() {
                    f.color = f.kind.color();
                }
            });
            // a quick palette under the picker
            ui.horizontal(|ui| {
                ui.label("");
                for c in SWATCHES {
                    let (r, g, b) = c;
                    let (rect, resp) =
                        ui.allocate_exact_size(Vec2::splat(16.0), Sense::click());
                    ui.painter().rect_filled(
                        rect.shrink(1.5),
                        3.0,
                        Color32::from_rgb(r, g, b),
                    );
                    if f.color == c {
                        ui.painter().rect_stroke(
                            rect,
                            3.0,
                            egui::Stroke::new(1.5, Color32::from_rgb(40, 60, 110)),
                            egui::StrokeKind::Outside,
                        );
                    }
                    if resp.clicked() {
                        f.color = c;
                    }
                }
            });

            ui.add_space(6.0);
            // ---- where it sits, piece by piece ------------------------------
            section_title(ui, "Segments");
            let pieces = f.pieces(n);
            egui::Grid::new("featedit_segments")
                .num_columns(5)
                .spacing([10.0, 6.0])
                .show(ui, |ui| {
                    for h in ["#", "Start", "End", "Length", ""] {
                        ui.label(RichText::new(h).weak().size(11.5));
                    }
                    ui.end_row();
                    for (k, pc) in pieces.iter().enumerate() {
                        ui.label(RichText::new(format!("{}", k + 1)).size(11.5));
                        let mut s1 = pc.start + 1;
                        if ui
                            .add(egui::DragValue::new(&mut s1).range(1..=n.max(1)).speed(2))
                            .on_hover_text("first base of this piece")
                            .changed()
                        {
                            let seg = piece_slot(&mut f, k, &pieces);
                            seg.start = s1.saturating_sub(1);
                        }
                        let mut e1 = pc.end.max(1);
                        if ui
                            .add(egui::DragValue::new(&mut e1).range(1..=n).speed(2))
                            .on_hover_text("last base of this piece")
                            .changed()
                        {
                            let seg = piece_slot(&mut f, k, &pieces);
                            seg.end = e1;
                        }
                        ui.label(RichText::new(format!("{}", pc.end.saturating_sub(pc.start))).size(11.5));
                        let mut remove = false;
                        if pieces.len() > 1 {
                            if ui
                                .small_button("−")
                                .on_hover_text("remove this piece")
                                .clicked()
                            {
                                remove = true;
                            }
                        } else {
                            ui.label("");
                        }
                        ui.end_row();
                        if remove {
                            let rest: Vec<bio::Segment> = pieces
                                .iter()
                                .enumerate()
                                .filter(|(k2, _)| *k2 != k)
                                .map(|(_, p)| *p)
                                .collect();
                            f.set_segments(&rest);
                        }
                    }
                });
            ui.label(format!(
                "{} {} in total, in {} {} · full range {}–{}",
                f.len(n),
                unit,
                f.piece_count(),
                if f.piece_count() == 1 {
                    "piece"
                } else {
                    "pieces"
                },
                f.start + 1,
                f.end
            ));
            ui.horizontal(|ui| {
                if ui
                    .button("+ add a piece")
                    .on_hover_text("a new stretch at the end of the feature")
                    .clicked()
                {
                    let mut segs = f.segments();
                    let last = segs.last().copied().unwrap_or(bio::Segment {
                        start: f.start,
                        end: f.end,
                    });
                    let room = n.saturating_sub(last.end);
                    let take = room.min(30).max(1);
                    segs.push(bio::Segment {
                        start: last.end.min(n.saturating_sub(1)),
                        end: (last.end + take).min(n),
                    });
                    f.set_segments(&segs);
                }
                if ui
                    .button("add the current selection")
                    .on_hover_text("adds whatever range is selected in the sequence as another piece")
                    .clicked()
                {
                    let (a, b) = app.doc().sel();
                    if b > a {
                        let mut segs = f.segments();
                        segs.push(bio::Segment { start: a, end: b });
                        f.set_segments(&segs);
                    }
                }
                if ui
                    .button("join into one piece")
                    .on_hover_text("one stretch from the first piece's start to the last piece's end")
                    .clicked()
                {
                    f.parts.clear();
                }
            });
            if !f.parts.is_empty() {
                if let Some((a, b)) = first_gap(&f, n) {
                    ui.label(
                        RichText::new(format!(
                            "Gap between pieces: {}–{} ({} {})",
                            a + 1,
                            b,
                            b - a,
                            unit
                        ))
                        .size(11.0)
                        .color(Color32::from_rgb(130, 136, 148)),
                    );
                }
            }

            ui.add_space(6.0);
            // ---- what the drawing will look like ----------------------------
            section_title(ui, "Preview");
            preview_feature(ui, &f, n);

            ui.add_space(6.0);
            // ---- a note, shown on the map when you hover the feature --------
            section_title(ui, "Note");
            ui.horizontal_wrapped(|ui| {
                for h in ["annotation:", "primer:", "mutation:", "cite:"] {
                    if ui
                        .small_button(h)
                        .on_hover_text("start the note with this")
                        .clicked()
                    {
                        if !f.note.is_empty() && !f.note.ends_with('\n') {
                            f.note.push('\n');
                        }
                        f.note.push_str(h.trim_end_matches(':'));
                        f.note.push_str(": ");
                    }
                }
            });
            ui.add_sized(
                [440.0, 74.0],
                egui::TextEdit::multiline(&mut f.note)
                    .desired_rows(4)
                    .hint_text("free text: what this feature does, where it came from…"),
            );

            ui.separator();
            ui.horizontal(|ui| {
                if ui.button("Show in the sequence").clicked() {
                    select_in_sequence = true;
                }
                if ui
                    .button("Copy sequence")
                    .on_hover_text("Ctrl+C does the same whenever a feature is selected")
                    .clicked()
                {
                    copy_now = true;
                }
                if ui.button("Set range from selection").clicked() {
                    let (a, b) = app.doc().sel();
                    if b > a {
                        f.parts.clear();
                        f.start = a;
                        f.end = b;
                    }
                }
                if ui
                    .button(RichText::new("Delete").color(Color32::from_rgb(160, 60, 50)))
                    .clicked()
                {
                    delete = true;
                }
            });
            if f.end <= f.start && !app.doc().dna.circular {
                ui.label(
                    RichText::new("The end must come after the start on a linear molecule.")
                        .color(Color32::from_rgb(170, 90, 50)),
                );
            }
            if f.pieces(n).iter().any(|p| p.end <= p.start) {
                ui.label(
                    RichText::new("A piece needs its end after its start.")
                        .color(Color32::from_rgb(170, 90, 50)),
                );
            }
            ui.label(
                RichText::new("Changes apply as you make them; Undo puts them back.")
                    .size(11.0)
                    .color(Color32::from_rgb(130, 136, 148)),
            );
        });

    if delete {
        app.editor_touch();
        let d = app.doc_mut();
        d.dna.features.remove(i);
        d.selected_feature = None;
        app.editing_feature = None;
        app.status = "Feature deleted.".into();
        return;
    }

    let changed = f.name != before.name
        || f.kind != before.kind
        || f.strand != before.strand
        || f.start != before.start
        || f.end != before.end
        || f.color != before.color
        || f.note != before.note
        || f.arrow != before.arrow
        || f.parts != before.parts;
    if changed {
        app.editor_touch();
        if let Some(slot) = app.doc_mut().dna.features.get_mut(i) {
            *slot = f.clone();
        }
    }
    if copy_now {
        app.copy_to_clipboard(ctx);
    }
    if select_in_sequence {
        let (s, e) = (f.start, f.end);
        let d = app.doc_mut();
        d.select(s, e);
        d.tab = Tab::Sequence;
    }
    if !open {
        app.editing_feature = None;
    }
}

/// The note a feature carries, with its first line on one line: used in
/// tooltips and the feature table.
pub fn note_preview(note: &str) -> String {
    note.lines()
        .find(|l| !l.trim().is_empty())
        .unwrap_or("")
        .trim()
        .to_string()
}

/// A small heading inside a dialog.
fn section_title(ui: &mut egui::Ui, text: &str) {
    ui.label(
        RichText::new(text)
            .strong()
            .size(12.5)
            .color(Color32::from_rgb(90, 98, 118)),
    );
}

/// Colours offered in the feature editor, in the order they appear.
const SWATCHES: [(u8, u8, u8); 12] = [
    (66, 133, 244),
    (52, 168, 83),
    (251, 188, 5),
    (234, 67, 53),
    (142, 36, 170),
    (234, 134, 29),
    (0, 150, 136),
    (96, 125, 139),
    (216, 27, 96),
    (69, 90, 100),
    (141, 110, 99),
    (189, 189, 189),
];

/// Which piece the editor is editing. A simple feature has one implied piece
/// and a feature that runs past the end of a round molecule is shown as two,
/// so the list on screen is copied into `parts` before it can be changed.
fn piece_slot<'a>(f: &'a mut bio::Feature, k: usize, pieces: &[bio::Segment]) -> &'a mut bio::Segment {
    if f.parts.len() != pieces.len() {
        f.parts = pieces.to_vec();
    }
    &mut f.parts[k]
}

/// The first gap between two pieces, as (start, end) 0-based.
fn first_gap(f: &bio::Feature, n: usize) -> Option<(usize, usize)> {
    let pieces = f.pieces(n);
    for w in pieces.windows(2) {
        if w[1].start > w[0].end {
            return Some((w[0].end, w[1].start));
        }
    }
    None
}

/// A small drawing of the feature as the map would show it, so the style
/// choices can be seen before closing the dialog. Only the shape and strand
/// picked in the dialog are drawn, never the other one as well.
fn preview_feature(ui: &mut egui::Ui, f: &bio::Feature, n: usize) {
    let (rect, _) = ui.allocate_exact_size(Vec2::new(440.0, 34.0), Sense::hover());
    let p = ui.painter();
    p.rect_filled(rect, 4.0, Color32::from_rgb(250, 250, 252));
    p.rect_stroke(
        rect,
        4.0,
        egui::Stroke::new(1.0, Color32::from_rgb(224, 226, 232)),
        egui::StrokeKind::Inside,
    );
    let pieces = f.pieces(n.max(1));
    let lo = pieces.iter().map(|s| s.start).min().unwrap_or(0);
    let hi = pieces.iter().map(|s| s.end).max().unwrap_or(1).max(lo + 1);
    let span = (hi - lo) as f32;
    let w = (rect.width() - 28.0).max(20.0);
    let xof = |pos: usize| rect.min.x + 14.0 + (pos - lo) as f32 / span * w;
    let top = rect.center().y - 7.0;
    let bottom = rect.center().y + 7.0;
    let one = |a: f32, b: f32| {
        let r = Rect::from_min_max(Pos2::new(a, top), Pos2::new(b, bottom));
        let pts = crate::mapview::bar_points(r, f.strand, f.arrow, 1.0);
        p.add(egui::Shape::Path(egui::epaint::PathShape {
            points: pts.clone(),
            closed: true,
            fill: Color32::from_rgb(f.color.0, f.color.1, f.color.2),
            stroke: egui::epaint::PathStroke::NONE,
        }));
        p.add(egui::Shape::closed_line(
            pts,
            egui::Stroke::new(0.8, Color32::from_rgb(60, 66, 78)),
        ));
    };
    if pieces.len() == 1 {
        one(xof(lo), xof(hi));
    } else {
        for pc in &pieces {
            let a = xof(pc.start);
            one(a, xof(pc.end).max(a + 4.0));
        }
    }
    p.text(
        Pos2::new(rect.max.x - 5.0, rect.min.y + 3.0),
        Align2::RIGHT_TOP,
        format!(
            "{} · {}",
            if f.strand < 0 { "reverse" } else { "forward" },
            if f.arrow { "arrow" } else { "box" }
        ),
        egui::FontId::proportional(10.0),
        Color32::from_rgb(140, 146, 158),
    );
}

/// Edit one primer: its name, letters, which strand it reads, its colour and
/// its note. Opens when a primer is clicked on the map or double-clicked in
/// the primer list.
fn primer_editor_dialog(app: &mut App, ctx: &egui::Context) {
    let Some(i) = app.editing_primer else {
        return;
    };
    if i >= app.doc().dna.primers.len() {
        app.editing_primer = None;
        return;
    }
    let n = app.doc().dna.len();
    let seq = app.doc().dna.seq.clone();
    let circular = app.doc().dna.circular;
    let mut open = true;
    let mut p = app.doc().dna.primers[i].clone();
    let before = p.clone();
    let mut delete = false;
    let mut show_in_sequence = false;
    // the direction may be changed inside the window; the letters are mirrored
    // once, at the end, so typing and flipping never fight each other
    let mut flip_now = false;

    // The letters are typed the way the primer is written, 5' to 3'. Ticking
    // "show it on the strand it reads" mirrors them, so a reverse primer can
    // be read against the template instead.
    let shown_before = p.shown_seq(app.primer_flip);
    let mut shown = shown_before.clone();

    egui::Window::new("Primer")
        .open(&mut open)
        .default_width(460.0)
        .show(ctx, |ui| {
            egui::Grid::new("primeredit")
                .num_columns(2)
                .spacing([12.0, 7.0])
                .show(ui, |ui| {
                    ui.label("Name");
                    ui.add_sized([280.0, 22.0], egui::TextEdit::singleline(&mut p.name));
                    ui.end_row();

                    ui.label("Sequence 5' to 3'");
                    ui.add_sized(
                        [300.0, 22.0],
                        egui::TextEdit::singleline(&mut shown).font(egui::TextStyle::Monospace),
                    );
                    ui.end_row();

                    ui.label("Direction");
                    ui.horizontal(|ui| {
                        let fwd = ui.selectable_label(p.strand >= 0, "forward — reads the top strand");
                        let rev = ui.selectable_label(p.strand < 0, "reverse");
                        // choosing the other way also mirrors the letters, so
                        // the primer still covers the same place
                        if (fwd.clicked() && p.strand < 0) || (rev.clicked() && p.strand >= 0) {
                            p.strand = -p.strand;
                            flip_now = true;
                        }
                    });
                    ui.end_row();

                    ui.label("Show as");
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut app.primer_flip, false, "written 5' to 3'");
                        ui.radio_value(&mut app.primer_flip, true, "on the strand it reads");
                    });
                    ui.end_row();

                    ui.label("Colour");
                    ui.horizontal(|ui| {
                        let mut rgb = [p.color.0, p.color.1, p.color.2];
                        if ui.color_edit_button_srgb(&mut rgb).changed() {
                            p.color = (rgb[0], rgb[1], rgb[2]);
                        }
                        if ui.small_button("use the usual primer colour").clicked() {
                            p.color = bio::PRIMER_RGB;
                        }
                    });
                    ui.end_row();

                    ui.label("Note");
                    ui.add_sized(
                        [300.0, 48.0],
                        egui::TextEdit::multiline(&mut p.note).desired_rows(2),
                    );
                    ui.end_row();
                });

            ui.separator();
            let binds = tools::primer_binds(&seq, circular, &p.seq);
            if binds.is_empty() {
                ui.label(
                    RichText::new("This primer does not anneal anywhere in the molecule yet.")
                        .color(Color32::from_rgb(170, 90, 50)),
                );
            } else {
                for b in binds.iter().take(4) {
                    ui.label(format!(
                        "anneals {}–{} on the {} strand · {} of the 3' end matched, {} base tail · Tm {:.1} °C",
                        b.start + 1,
                        b.end.min(n),
                        if b.strand < 0 { "bottom" } else { "top" },
                        b.matched,
                        b.tail,
                        b.tm(&seq)
                    ));
                }
                if binds.len() > 4 {
                    ui.label(format!("… and {} more places", binds.len() - 4));
                }
            }
            ui.label(format!(
                "{} bases · Tm {:.1} °C · GC {:.0}% · melting curve of the annealed part",
                p.seq.len(),
                bio::tm(&p.seq),
                bio::gc_percent(&p.seq)
            ));

            ui.separator();
            ui.horizontal(|ui| {
                if ui.button("Show in the sequence").clicked() {
                    show_in_sequence = true;
                }
                if ui.button("Copy sequence").clicked() {
                    ctx.copy_text(p.seq.clone());
                }
                if ui.button("Set from the current selection").clicked() {
                    let s = app.doc().sel_seq();
                    if s.len() >= 4 {
                        p.seq = s.clone();
                        // keep the box in step, so the letters aren't written
                        // back over the selection afterwards
                        shown = p.shown_seq(app.primer_flip);
                    }
                }
                if ui.button("Flip direction").clicked() {
                    p.strand = -p.strand;
                    flip_now = true;
                }
                if ui
                    .button(RichText::new("Delete").color(Color32::from_rgb(160, 60, 50)))
                    .clicked()
                {
                    delete = true;
                }
            });
            ui.label(
                RichText::new("Changes apply as you make them; Undo puts them back.")
                    .size(11.0)
                    .color(Color32::from_rgb(130, 136, 148)),
            );
        });

    if delete {
        app.primer_edit_touch();
        let d = app.doc_mut();
        d.dna.primers.remove(i);
        d.selected_primer = None;
        app.editing_primer = None;
        app.status = "Primer deleted.".into();
        return;
    }

    // letters the user typed, mirrored back if they were shown mirrored
    let typed = bio::clean_dna(&shown);
    let letters_changed = typed != bio::clean_dna(&p.shown_seq(app.primer_flip));
    p.seq = if app.primer_flip {
        bio::reverse_complement(&typed)
    } else {
        typed
    };
    if flip_now {
        // the direction was chosen by hand: mirror the letters so the primer
        // still covers the same stretch of template
        p.seq = bio::reverse_complement(&p.seq);
    } else if letters_changed {
        // the letters were edited: let the arrow follow wherever they anneal
        p.sync_direction(&seq, circular);
    }

    if show_in_sequence {
        if let Some(b) = tools::primer_binds(&seq, circular, &p.seq).first().copied() {
            let d = app.doc_mut();
            d.select(b.start, b.end.min(d.dna.len()));
            d.tab = Tab::Sequence;
        } else {
            app.status = "That primer does not anneal in this molecule.".into();
        }
    }

    let changed = p.name != before.name
        || p.seq != before.seq
        || p.strand != before.strand
        || p.color != before.color
        || p.note != before.note;
    if changed {
        app.primer_edit_touch();
        if let Some(slot) = app.doc_mut().dna.primers.get_mut(i) {
            *slot = p.clone();
        }
        app.status = format!("{} updated.", p.name);
    }
    if !open {
        app.editing_primer = None;
    }
}

fn pcr_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.pcr;
    let mut result: Option<Dna> = None;
    egui::Window::new("Simulate PCR")
        .open(&mut open)
        .default_width(520.0)
        .show(ctx, |ui| {
            ui.label(format!(
                "Template: {} ({})",
                app.doc().dna.name,
                app.doc().dna.kind.label()
            ));
            if !app.doc().dna.kind.is_nucleic() {
                ui.label(
                    RichText::new("A protein sequence cannot be a PCR template.")
                        .color(Color32::from_rgb(170, 90, 50)),
                );
            }
            ui.horizontal(|ui| {
                ui.label("Forward primer");
                ui.add(egui::TextEdit::singleline(&mut app.pcr_fwd).desired_width(330.0).font(egui::TextStyle::Monospace));
            });
            ui.horizontal(|ui| {
                ui.label("Reverse primer");
                ui.add(egui::TextEdit::singleline(&mut app.pcr_rev).desired_width(330.0).font(egui::TextStyle::Monospace));
            });
            ui.horizontal(|ui| {
                ui.label(format!("Tm {:.1} °C / {:.1} °C", bio::tm(&app.pcr_fwd), bio::tm(&app.pcr_rev)));
                if ui.button("Use the selection as the forward primer").clicked() {
                    app.pcr_fwd = app.doc().sel_seq();
                }
                if ui.button("… as the reverse primer").clicked() {
                    app.pcr_rev = bio::reverse_complement(&app.doc().sel_seq());
                }
            });
            ui.separator();
            if ui.button("Run the reaction").clicked() {
                match tools::simulate_pcr(&app.doc().dna, &app.pcr_fwd, &app.pcr_rev) {
                    Ok(r) => {
                        app.pcr_msg = format!(
                            "Product: {} bp. Forward primer anneals at {} (Tm {:.1} °C), reverse primer ends at {} (Tm {:.1} °C). {}",
                            r.product.len(),
                            r.fwd_pos + 1,
                            r.fwd_tm,
                            r.rev_pos,
                            r.rev_tm,
                            r.notes.join(" ")
                        );
                        result = Some(r.product);
                    }
                    Err(e) => app.pcr_msg = e,
                }
            }
            if !app.pcr_msg.is_empty() {
                ui.add_space(6.0);
                ui.label(&app.pcr_msg);
            }
        });
    if let Some(p) = result {
        app.open_dna(p, None);
        app.dialogs.pcr = false;
        open = false;
        app.status = "The PCR product opened as a new molecule.".into();
    }
    app.dialogs.pcr = open && app.dialogs.pcr;
}

fn design_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.design;
    egui::Window::new("Design primers")
        .open(&mut open)
        .default_width(520.0)
        .show(ctx, |ui| {
            let (a, b) = app.doc().sel();
            if b <= a {
                ui.label("Select the region you want to amplify first.");
                return;
            }
            ui.label(format!("Region {}–{} ({} bp)", a + 1, b, b - a));
            ui.add(egui::Slider::new(&mut app.design_target_tm, 50.0..=72.0).text("target Tm (°C)"));
            if ui.button("Design a pair").clicked() {
                app.design_result = tools::design_primers(&app.doc().dna, a, b, app.design_target_tm);
            }
            ui.separator();
            let results = app.design_result.clone();
            for p in &results {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(&p.name).strong());
                    ui.label(RichText::new(&p.seq).monospace());
                });
                ui.label(format!(
                    "   {} strand, starts at {}, {} nt, Tm {:.1} °C, GC {:.0}%",
                    if p.strand < 0 { "reverse" } else { "forward" },
                    p.pos + 1,
                    p.seq.len(),
                    p.tm,
                    p.gc
                ));
            }
            if !results.is_empty() && ui.button("Keep these primers").clicked() {
                let d = app.doc_mut();
                d.snapshot("Added designed primers");
                for p in &results {
                    d.dna.primers.push(Primer {
                        name: p.name.clone(),
                        seq: p.seq.clone(),
                        note: format!("designed, Tm {:.1} °C", p.tm),
                        ..Default::default()
                    });
                }
                app.status = "Primers added to the molecule.".into();
            }
        });
    app.dialogs.design = open;
}

fn clone_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.clone;
    let mut product: Option<Dna> = None;
    let names: Vec<String> = app.docs.iter().map(|d| d.dna.name.clone()).collect();
    egui::Window::new("Restriction cloning")
        .open(&mut open)
        .default_width(620.0)
        .show(ctx, |ui| {
            ui.label("Cut a vector and an insert with the same pair of enzymes, then join them.");
            ui.horizontal(|ui| {
                ui.label("Vector");
                egui::ComboBox::from_id_salt("cv")
                    .selected_text(names.get(app.clone_vector).cloned().unwrap_or_default())
                    .show_ui(ui, |ui| {
                        for (i, n) in names.iter().enumerate() {
                            ui.selectable_value(&mut app.clone_vector, i, n);
                        }
                    });
                ui.label("Insert");
                egui::ComboBox::from_id_salt("ci")
                    .selected_text(names.get(app.clone_insert).cloned().unwrap_or_default())
                    .show_ui(ui, |ui| {
                        for (i, n) in names.iter().enumerate() {
                            ui.selectable_value(&mut app.clone_insert, i, n);
                        }
                    });
            });
            ui.horizontal(|ui| {
                ui.label("Enzymes");
                enzyme_picker(ui, "ce1", &mut app.clone_enz_a, &mut app.clone_enz_query);
                enzyme_picker(ui, "ce2", &mut app.clone_enz_b, &mut app.clone_enz_query);
                ui.checkbox(&mut app.clone_flip, "reverse the insert");
            });
            ui.separator();
            let (Some(ea), Some(eb)) = (
                enzymes::by_name(&app.clone_enz_a),
                enzymes::by_name(&app.clone_enz_b),
            ) else {
                ui.label("Pick two enzymes.");
                return;
            };
            let vdna = app.docs[app.clone_vector.min(app.docs.len() - 1)].dna.clone();
            let idna = app.docs[app.clone_insert.min(app.docs.len() - 1)].dna.clone();
            let vfrags: Vec<Fragment> = tools::double_digest(&vdna, ea, eb);
            let ifrags: Vec<Fragment> = tools::double_digest(&idna, ea, eb);
            ui.columns(2, |cols| {
                cols[0].label(RichText::new("Vector fragments").strong());
                for (i, f) in vfrags.iter().enumerate() {
                    let on = app.clone_v_frag == i;
                    if cols[0]
                        .selectable_label(
                            on,
                            format!("{} bp  [{} … {}]", f.len, f.left_enzyme, f.right_enzyme),
                        )
                        .clicked()
                    {
                        app.clone_v_frag = i;
                    }
                }
                cols[1].label(RichText::new("Insert fragments").strong());
                for (i, f) in ifrags.iter().enumerate() {
                    let on = app.clone_i_frag == i;
                    if cols[1]
                        .selectable_label(
                            on,
                            format!("{} bp  [{} … {}]", f.len, f.left_enzyme, f.right_enzyme),
                        )
                        .clicked()
                    {
                        app.clone_i_frag = i;
                    }
                }
            });
            ui.separator();
            if ui.button("Ligate").clicked() {
                if let (Some(vf), Some(inf)) = (
                    vfrags.get(app.clone_v_frag),
                    ifrags.get(app.clone_i_frag),
                ) {
                    let r = tools::restriction_clone(&vdna, vf, &idna, inf, app.clone_flip);
                    app.clone_msg = r.notes.clone();
                    product = Some(r.product);
                } else {
                    app.clone_msg = vec!["Pick one fragment on each side.".into()];
                }
            }
            for m in &app.clone_msg {
                ui.label(m);
            }
        });
    if let Some(p) = product {
        app.open_dna(p, None);
        app.status = "The cloning product opened as a new molecule.".into();
        open = false;
    }
    app.dialogs.clone = open;
}

fn assemble_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.assemble;
    let mut product: Option<Dna> = None;
    egui::Window::new("Assemble fragments")
        .open(&mut open)
        .default_width(520.0)
        .show(ctx, |ui| {
            ui.label("Pieces are joined where their ends share the same sequence, in the order ticked.");
            if app.assemble_pick.len() != app.docs.len() {
                app.assemble_pick = vec![false; app.docs.len()];
            }
            for (i, d) in app.docs.iter().enumerate() {
                let mut v = app.assemble_pick[i];
                if ui
                    .checkbox(
                        &mut v,
                        format!("{} ({} {})", d.dna.name, d.dna.len(), d.dna.unit()),
                    )
                    .changed()
                {
                    app.assemble_pick[i] = v;
                }
            }
            ui.horizontal(|ui| {
                ui.label("shortest shared end");
                ui.add(egui::DragValue::new(&mut app.assemble_overlap).range(10..=60).suffix(" bp"));
                ui.checkbox(&mut app.assemble_circular, "close into a circle");
            });
            if ui.button("Assemble").clicked() {
                let parts: Vec<Dna> = app
                    .docs
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| app.assemble_pick.get(*i).copied().unwrap_or(false))
                    .map(|(_, d)| d.dna.clone())
                    .collect();
                let r = tools::assemble(&parts, app.assemble_overlap, app.assemble_circular);
                app.assemble_msg = r.notes.clone();
                if r.ok {
                    product = Some(r.product);
                }
            }
            for m in &app.assemble_msg {
                ui.label(m);
            }
        });
    if let Some(p) = product {
        app.open_dna(p, None);
        app.status = "The assembled molecule opened in a new tab.".into();
        open = false;
    }
    app.dialogs.assemble = open;
}

fn find_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.find;
    egui::Window::new("Find")
        .open(&mut open)
        .default_width(420.0)
        .show(ctx, |ui| {
            let mut enter = false;
            ui.horizontal(|ui| {
                ui.label("Sequence");
                let r = ui.add(
                    egui::TextEdit::singleline(&mut app.find_text)
                        .desired_width(250.0)
                        .font(egui::TextStyle::Monospace),
                );
                enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            });
            ui.checkbox(&mut app.find_both, "search both strands");
            ui.horizontal(|ui| {
                if ui.button("Find next").clicked() || enter {
                    app.find_next();
                    // searching from the map keeps you on the map
                    if app.doc().tab != Tab::Map {
                        app.doc_mut().tab = Tab::Sequence;
                    }
                }
                if ui.button("Clear highlights").clicked() {
                    app.doc_mut().find_hits.clear();
                }
                if ui.button("Show on the map").clicked() {
                    app.find_next();
                    app.doc_mut().tab = Tab::Map;
                }
            });
            let hits = app.doc().find_hits.len();
            if hits > 0 {
                ui.label(format!(
                    "{} highlighted match(es) — every match is marked on the map, the current one in pink",
                    hits
                ));
            }
        });
    app.dialogs.find = open;
}

fn goto_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.goto;
    egui::Window::new("Go to position")
        .open(&mut open)
        .default_width(320.0)
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label("Base");
                ui.add(egui::TextEdit::singleline(&mut app.goto_text).desired_width(120.0));
                if ui.button("Go").clicked() {
                    if let Ok(v) = app.goto_text.trim().parse::<usize>() {
                        let n = app.doc().dna.len();
                        let p = v.saturating_sub(1).min(n);
                        let d = app.doc_mut();
                        d.select(p, p);
                        d.tab = Tab::Sequence;
                    }
                }
            });
        });
    app.dialogs.goto = open;
}

fn feature_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.new_feature;
    egui::Window::new("New feature")
        .open(&mut open)
        .default_width(400.0)
        .show(ctx, |ui| {
            let (a, b) = app.doc().sel();
            if b <= a {
                ui.label("Select a stretch of sequence first.");
                return;
            }
            ui.label(format!("Covers {}–{} ({} bp)", a + 1, b, b - a));
            ui.horizontal(|ui| {
                ui.label("Name");
                ui.add(egui::TextEdit::singleline(&mut app.feat_name).desired_width(220.0));
            });
            ui.horizontal(|ui| {
                ui.label("Type");
                egui::ComboBox::from_id_salt("nfk")
                    .selected_text(app.feat_kind.label())
                    .show_ui(ui, |ui| {
                        for k in FeatureKind::all() {
                            ui.selectable_value(&mut app.feat_kind, *k, k.label());
                        }
                    });
                ui.selectable_value(&mut app.feat_strand, 1i8, "forward");
                ui.selectable_value(&mut app.feat_strand, -1i8, "reverse");
            });
            if ui.button("Add").clicked() {
                let (name, kind, strand) = (app.feat_name.clone(), app.feat_kind, app.feat_strand);
                let d = app.doc_mut();
                d.snapshot("Added a feature");
                d.dna.features.push(Feature::new(&name, a, b, strand, kind));
                app.dialogs.new_feature = false;
            }
        });
    app.dialogs.new_feature = open && app.dialogs.new_feature;
}

fn insert_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.insert;
    egui::Window::new("Insert sequence")
        .open(&mut open)
        .default_width(480.0)
        .show(ctx, |ui| {
            ui.label("Bases are inserted at the cursor; a selection is replaced.");
            ui.add(
                egui::TextEdit::multiline(&mut app.insert_text)
                    .desired_width(440.0)
                    .desired_rows(5)
                    .font(egui::TextStyle::Monospace),
            );
            if ui.button("Insert").clicked() {
                let t = app.insert_text.clone();
                app.doc_mut().insert_bases(&t);
                app.insert_text.clear();
                app.dialogs.insert = false;
            }
        });
    app.dialogs.insert = open && app.dialogs.insert;
}

fn paste_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.paste_new;
    egui::Window::new("New molecule from pasted text")
        .open(&mut open)
        .default_width(560.0)
        .show(ctx, |ui| {
            ui.label("Paste bare sequence, FASTA or GenBank text.");
            ui.add(
                egui::TextEdit::multiline(&mut app.paste_text)
                    .desired_width(520.0)
                    .desired_rows(10)
                    .font(egui::TextStyle::Monospace),
            );
            ui.horizontal(|ui| {
                if ui.button("Create").clicked() {
                    let list = bio::parse_any(&app.paste_text, "Pasted sequence");
                    if list.is_empty() {
                        app.status = "No sequence found in that text.".into();
                    } else {
                        for d in list {
                            app.open_dna(d, None);
                        }
                        app.paste_text.clear();
                        app.dialogs.paste_new = false;
                    }
                }
                if ui.button("Clear").clicked() {
                    app.paste_text.clear();
                }
            });
        });
    app.dialogs.paste_new = open && app.dialogs.paste_new;
}

fn translate_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.translate;
    egui::Window::new("Translate")
        .open(&mut open)
        .default_width(560.0)
        .show(ctx, |ui| {
            if !app.doc().dna.kind.is_nucleic() {
                ui.label("This molecule is already a protein sequence, so there is nothing to translate.");
                return;
            }
            let sel = app.doc().sel_seq();
            let seq = if sel.len() >= 3 {
                sel
            } else {
                app.doc().dna.seq.clone()
            };
            ui.label(format!("{} bases, six reading frames", seq.len()));
            egui::ScrollArea::vertical().max_height(360.0).show(ui, |ui| {
                for frame in 0..3 {
                    let prot = bio::translate(&seq[frame.min(seq.len())..]);
                    ui.label(RichText::new(format!("Frame +{}", frame + 1)).strong());
                    ui.label(RichText::new(&prot).monospace().size(12.0));
                    ui.label(format!("{:.1} kDa if expressed whole", bio::protein_mw_kda(&prot)));
                    let three: Vec<&str> = prot.chars().take(20).map(bio::aa3).collect();
                    if !three.is_empty() {
                        ui.label(
                            RichText::new(format!("first residues: {}", three.join("-")))
                                .size(11.0)
                                .color(Color32::from_rgb(110, 116, 128)),
                        );
                    }
                    ui.add_space(6.0);
                }
                let rc = bio::reverse_complement(&seq);
                for frame in 0..3 {
                    let prot = bio::translate(&rc[frame.min(rc.len())..]);
                    ui.label(RichText::new(format!("Frame −{}", frame + 1)).strong());
                    ui.label(RichText::new(&prot).monospace().size(12.0));
                    ui.add_space(6.0);
                }
            });
        });
    app.dialogs.translate = open;
}

fn stats_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.stats;
    egui::Window::new("Sequence statistics")
        .open(&mut open)
        .default_width(420.0)
        .show(ctx, |ui| {
            let d = app.doc();
            let c = tools::composition(&d.dna.seq);
            let n = d.dna.len().max(1);
            egui::Grid::new("statgrid").num_columns(2).spacing([20.0, 4.0]).show(ui, |ui| {
                ui.label("Name");
                ui.label(&d.dna.name);
                ui.end_row();
                ui.label("Length");
                ui.label(format!("{} {}", d.dna.len(), d.dna.unit()));
                ui.end_row();
                ui.label("Topology");
                ui.label(if d.dna.circular { "circular" } else { "linear" });
                ui.end_row();
                ui.label("Kind");
                ui.label(d.dna.kind.label());
                ui.end_row();
                if d.dna.kind.is_nucleic() {
                    ui.label("GC content");
                    ui.label(format!("{:.2}%", d.dna.gc_percent()));
                    ui.end_row();
                }
                ui.label("Molecular weight");
                ui.label(format!(
                    "{:.1} kDa{}",
                    d.dna.molecular_weight_kda(),
                    match d.dna.kind {
                        SeqKind::Dna => " (double stranded)",
                        SeqKind::Rna => " (single stranded)",
                        SeqKind::Protein => "",
                    }
                ));
                ui.end_row();
                if d.dna.kind.is_nucleic() {
                    let t_label = if d.dna.kind == SeqKind::Rna { "U" } else { "T" };
                    let t_count = if d.dna.kind == SeqKind::Rna {
                        d.dna.seq.bytes().filter(|b| *b == b'U').count()
                    } else {
                        c.t
                    };
                    for (lab, v) in [("A", c.a), ("C", c.c), ("G", c.g), (t_label, t_count)] {
                        ui.label(lab);
                        ui.label(format!("{} ({:.1}%)", v, v as f32 * 100.0 / n as f32));
                        ui.end_row();
                    }
                }
                ui.label("Features");
                ui.label(format!("{}", d.dna.features.len()));
                ui.end_row();
                ui.label("Primers");
                ui.label(format!("{}", d.dna.primers.len()));
                ui.end_row();
                ui.label("Cut sites found");
                ui.label(format!("{}", d.sites.len()));
                ui.end_row();
            });
        });
    app.dialogs.stats = open;
}

fn about_dialog(app: &mut App, ctx: &egui::Context) {
    let mut open = app.dialogs.about;
    egui::Window::new("About")
        .open(&mut open)
        .default_width(430.0)
        .show(ctx, |ui| {
            ui.label(RichText::new("Plasmid Studio").size(18.0).strong());
            ui.label(format!("Version {}", env!("CARGO_PKG_VERSION")));
            ui.label("A workbench for DNA sequences: circular and linear maps, an editable sequence view, feature and primer tables, restriction enzyme analysis, ORF finding, PCR, cloning, assembly, gel simulation and alignment.");
            ui.add_space(6.0);
            ui.label("Sequences can be read from GenBank, FASTA, plain text and the binary .dna files written by SnapGene, and saved as GenBank, FASTA or a project file.");
            ui.add_space(6.0);
            ui.label("The molecule it opens with is synthetic sample data.");
        });
    app.dialogs.about = open;
}
