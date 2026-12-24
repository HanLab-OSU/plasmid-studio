#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod bio;
mod enzymes;
mod filebrowser;
#[cfg(target_os = "macos")]
mod mac_open;
mod mapview;
mod panels;
mod seqview;
mod snapgene;
mod tools;

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use eframe::egui::{self, Color32, RichText};

use bio::{Dna, Feature, FeatureKind};
use enzymes::Site;

// ---------------------------------------------------------------- app state

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tab {
    Map,
    Sequence,
    Enzymes,
    Features,
    Primers,
    Orfs,
    Gel,
    Align,
    History,
}

impl Tab {
    pub fn all() -> &'static [Tab] {
        &[
            Tab::Map,
            Tab::Sequence,
            Tab::Enzymes,
            Tab::Features,
            Tab::Primers,
            Tab::Orfs,
            Tab::Gel,
            Tab::Align,
            Tab::History,
        ]
    }
    pub fn label(&self) -> &'static str {
        match self {
            Tab::Map => "Map",
            Tab::Sequence => "Sequence",
            Tab::Enzymes => "Enzymes",
            Tab::Features => "Features",
            Tab::Primers => "Primers",
            Tab::Orfs => "ORFs",
            Tab::Gel => "Gel",
            Tab::Align => "Align",
            Tab::History => "History",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EnzymeFilter {
    Unique,
    UpToTwo,
    SixCutters,
    All,
    Custom,
}

impl EnzymeFilter {
    pub fn label(&self) -> &'static str {
        match self {
            EnzymeFilter::Unique => "Unique cutters",
            EnzymeFilter::UpToTwo => "Unique + 2 cutters",
            EnzymeFilter::SixCutters => "Six-base cutters",
            EnzymeFilter::All => "All enzymes",
            EnzymeFilter::Custom => "Chosen enzymes",
        }
    }
}

pub struct Doc {
    pub dna: Dna,
    pub path: Option<PathBuf>,
    pub dirty: bool,
    pub tab: Tab,
    pub cursor: usize,
    pub anchor: usize,
    pub undo: Vec<(Dna, String)>,
    pub redo: Vec<(Dna, String)>,
    pub history: Vec<String>,
    pub filter: EnzymeFilter,
    /// False shows the everyday working set in the enzyme tables; true shows
    /// the whole database.
    pub show_all_enzymes: bool,
    pub chosen: BTreeSet<String>,
    pub sites: Vec<Site>,
    pub sites_dirty: bool,
    pub selected_feature: Option<usize>,
    pub scroll_to: Option<usize>,
    pub linear_view: bool,
    pub zoom: f32,
    pub find_hits: Vec<(usize, usize, i8)>,
    pub selected_primer: Option<usize>,
    /// Set when the zoom changes, so the map scrolls back to the middle.
    pub recenter: bool,
}

impl Doc {
    pub fn new(dna: Dna) -> Self {
        let name = dna.name.clone();
        Doc {
            dna,
            path: None,
            dirty: false,
            tab: Tab::Map,
            cursor: 0,
            anchor: 0,
            undo: Vec::new(),
            redo: Vec::new(),
            history: vec![format!("Opened {}", name)],
            filter: EnzymeFilter::Unique,
            show_all_enzymes: false,
            chosen: BTreeSet::new(),
            sites: Vec::new(),
            sites_dirty: true,
            selected_feature: None,
            scroll_to: None,
            linear_view: false,
            zoom: 1.0,
            find_hits: Vec::new(),
            selected_primer: None,
            recenter: false,
        }
    }

    pub fn sel(&self) -> (usize, usize) {
        (self.anchor.min(self.cursor), self.anchor.max(self.cursor))
    }
    pub fn has_sel(&self) -> bool {
        self.anchor != self.cursor
    }
    pub fn sel_seq(&self) -> String {
        let (a, b) = self.sel();
        self.dna.sub(a, b)
    }
    pub fn select(&mut self, a: usize, b: usize) {
        let n = self.dna.len();
        self.anchor = a.min(n);
        self.cursor = b.min(n);
        self.scroll_to = Some(a);
    }
    pub fn snapshot(&mut self, what: &str) {
        self.undo.push((self.dna.clone(), what.to_string()));
        if self.undo.len() > 100 {
            self.undo.remove(0);
        }
        self.redo.clear();
        self.history.push(what.to_string());
        self.dirty = true;
        self.sites_dirty = true;
    }
    pub fn do_undo(&mut self) {
        if let Some((d, what)) = self.undo.pop() {
            self.redo.push((self.dna.clone(), what.clone()));
            self.dna = d;
            self.history.push(format!("Undid: {}", what));
            self.sites_dirty = true;
            self.clamp();
        }
    }
    pub fn do_redo(&mut self) {
        if let Some((d, what)) = self.redo.pop() {
            self.undo.push((self.dna.clone(), what.clone()));
            self.dna = d;
            self.history.push(format!("Redid: {}", what));
            self.sites_dirty = true;
            self.clamp();
        }
    }
    pub fn clamp_public(&mut self) {
        self.clamp();
    }
    fn clamp(&mut self) {
        let n = self.dna.len();
        self.cursor = self.cursor.min(n);
        self.anchor = self.anchor.min(n);
        if let Some(i) = self.selected_feature {
            if i >= self.dna.features.len() {
                self.selected_feature = None;
            }
        }
    }
    pub fn refresh_sites(&mut self) {
        if self.sites_dirty {
            self.sites = if self.dna.kind.is_nucleic() {
                // the whole database, so the tables and the map can show any
                // enzyme the person asks for
                enzymes::digest_all(&self.dna)
            } else {
                Vec::new()
            };
            self.sites_dirty = false;
        }
    }
    /// Enzymes shown in the map and sequence, after the current filter.
    pub fn visible_enzymes(&self) -> Vec<(&'static enzymes::Enzyme, Vec<&Site>)> {
        // Group the molecule's cut positions by enzyme first (in name order),
        // so the work scales with the sites found rather than with the size of
        // the database.
        let mut grouped: BTreeMap<&'static str, Vec<&Site>> = BTreeMap::new();
        for s in &self.sites {
            grouped.entry(s.enzyme.name).or_default().push(s);
        }
        let mut out: Vec<(&'static enzymes::Enzyme, Vec<&Site>)> = Vec::new();
        for (_name, mine) in grouped {
            let e = mine[0].enzyme;
            if !self.show_all_enzymes && !e.common {
                continue;
            }
            let keep = match self.filter {
                EnzymeFilter::Unique => mine.len() == 1,
                EnzymeFilter::UpToTwo => mine.len() <= 2,
                EnzymeFilter::SixCutters => e.site.len() >= 6 && mine.len() <= 3,
                EnzymeFilter::All => true,
                EnzymeFilter::Custom => self.chosen.contains(e.name),
            };
            if keep {
                out.push((e, mine));
            }
        }
        out
    }
    /// Which enzymes the tables and the maps work from: the everyday set, or
    /// the whole database.
    pub fn enzyme_set(&self) -> Vec<&'static enzymes::Enzyme> {
        if self.show_all_enzymes {
            enzymes::all()
        } else {
            enzymes::everyday()
        }
    }
    /// Insert residues at the cursor, replacing any selection.
    pub fn insert_bases(&mut self, text: &str) {
        let s = self.dna.clean(text);
        if s.is_empty() {
            return;
        }
        self.snapshot(&format!("Inserted {} {}", s.len(), self.dna.unit()));
        let (a, b) = self.sel();
        if b > a {
            self.delete_range_inner(a, b);
        }
        let at = self.cursor.min(self.dna.len());
        self.dna.seq.insert_str(at, &s);
        let shift = s.len();
        for f in &mut self.dna.features {
            if f.start >= at {
                f.start += shift;
            }
            if f.end >= at {
                f.end += shift;
            }
            for p in &mut f.parts {
                if p.start >= at {
                    p.start += shift;
                }
                if p.end >= at {
                    p.end += shift;
                }
            }
        }
        self.cursor = at + shift;
        self.anchor = self.cursor;
    }
    pub fn delete_selection(&mut self) {
        let (a, b) = self.sel();
        if b <= a {
            return;
        }
        self.snapshot(&format!("Deleted {} bp", b - a));
        self.delete_range_inner(a, b);
    }
    pub fn delete_range_inner(&mut self, a: usize, b: usize) {
        let b = b.min(self.dna.len());
        if b <= a {
            return;
        }
        self.dna.seq.replace_range(a..b, "");
        let d = b - a;
        let seq_len = self.dna.len();
        let mut keep = Vec::new();
        for mut f in self.dna.features.drain(..) {
            // trim every piece of the feature, and drop the ones the deletion
            // swallows entirely
            let pieces = f.pieces(seq_len + d);
            let mut survived: Vec<(usize, usize)> = Vec::new();
            for p in pieces {
                let (ps, pe) = (p.start, p.end);
                if pe <= a {
                    survived.push((ps, pe));
                    continue;
                }
                if ps >= b {
                    survived.push((ps - d, pe - d));
                    continue;
                }
                let ns = if ps < a { ps } else { a };
                let ne = if pe > b { pe - d } else { a };
                if ne > ns {
                    survived.push((ns, ne));
                }
            }
            if survived.is_empty() {
                continue;
            }
            // `set_segments` merges pieces that touch, drops the empties and
            // leaves an ordinary feature when a single piece is left
            f.parts = Vec::new();
            f.set_segments(
                &survived
                    .iter()
                    .map(|(s, e)| crate::bio::Segment {
                        start: *s,
                        end: *e,
                    })
                    .collect::<Vec<_>>(),
            );
            keep.push(f);
        }
        self.dna.features = keep;
        self.cursor = a;
        self.anchor = a;
    }
}

#[derive(Default)]
pub struct Dialogs {
    pub new_molecule: bool,
    pub pcr: bool,
    pub design: bool,
    pub clone: bool,
    pub assemble: bool,
    pub find: bool,
    pub goto: bool,
    pub new_feature: bool,
    pub edit_text: bool,
    pub about: bool,
    pub insert: bool,
    pub paste_new: bool,
    pub translate: bool,
    pub stats: bool,
    pub primer: bool,
}

pub struct ViewOpts {
    pub show_complement: bool,
    pub show_translation: bool,
    pub show_enzymes: bool,
    pub show_features: bool,
    pub show_numbers: bool,
    pub show_gc_ring: bool,
    pub show_primers: bool,
    pub show_orf_arrows: bool,
    pub bases_per_line: usize,
    pub colour_bases: bool,
}

impl Default for ViewOpts {
    fn default() -> Self {
        ViewOpts {
            show_complement: true,
            show_translation: true,
            show_enzymes: true,
            show_features: true,
            show_numbers: true,
            show_gc_ring: true,
            show_primers: true,
            show_orf_arrows: false,
            bases_per_line: 90,
            colour_bases: false,
        }
    }
}

pub struct App {
    pub docs: Vec<Doc>,
    pub current: usize,
    pub view: ViewOpts,
    pub dialogs: Dialogs,
    pub status: String,
    pub sidebar: bool,
    // dialog fields
    pub pcr_fwd: String,
    pub pcr_rev: String,
    pub pcr_msg: String,
    pub design_target_tm: f32,
    pub design_result: Vec<tools::DesignedPrimer>,
    pub clone_vector: usize,
    pub clone_insert: usize,
    pub clone_enz_a: String,
    pub clone_enz_b: String,
    /// Letters typed into the enzyme pickers and the enzyme table's search box.
    pub clone_enz_query: String,
    pub enzyme_query: String,
    pub clone_v_frag: usize,
    pub clone_i_frag: usize,
    pub clone_flip: bool,
    pub clone_msg: Vec<String>,
    pub assemble_pick: Vec<bool>,
    pub assemble_overlap: usize,
    pub assemble_circular: bool,
    pub assemble_msg: Vec<String>,
    pub find_text: String,
    pub find_both: bool,
    pub goto_text: String,
    pub feat_name: String,
    pub feat_kind: FeatureKind,
    pub feat_strand: i8,
    pub insert_text: String,
    pub paste_text: String,
    pub align_a: usize,
    pub align_b: usize,
    pub align_result: Option<tools::Alignment>,
    pub gel_ladder: String,
    pub gel_percent: f32,
    pub gel_lanes: Vec<(String, Vec<usize>)>,
    pub orf_min_aa: usize,
    // new molecule dialog
    pub new_name: String,
    pub new_kind: bio::SeqKind,
    pub new_circular: bool,
    pub new_seq: String,
    pub new_msg: String,
    // primer dialog
    pub primer_name: String,
    pub primer_seq: String,
    pub primer_note: String,
    pub primer_msg: String,
    pub edit_text: String,
    /// Which feature the editor window is working on, and whether its first
    /// change has already been put on the undo stack.
    /// True once a real bold typeface is loaded; otherwise text is thickened
    /// by drawing it twice.
    pub bold_font: bool,
    pub editing_feature: Option<usize>,
    pub editor_snapshot: bool,
    /// Which primer the editor window is working on, and whether its own
    /// first change has gone on the undo stack yet.
    pub editing_primer: Option<usize>,
    pub primer_edit_snapshot: bool,
    /// Whether the primer editor is showing the sequence as written, or as it
    /// would look on the strand the primer reads (its mirror image).
    pub primer_flip: bool,
    // file chooser
    pub browser: filebrowser::FileBrowser,
    pub file_dialog_rx: Option<std::sync::mpsc::Receiver<Option<PathBuf>>>,
    pub pending_save_dialog: bool,
    /// A pointer position forced in from the command line, for checking hovers.
    pub fake_pointer: Option<egui::Pos2>,
    // screenshot support
    pub shot_path: Option<PathBuf>,
    pub frames: u32,
    pub shot_requested: bool,
}

impl App {
    pub fn new(cc: &eframe::CreationContext<'_>, shot_path: Option<PathBuf>) -> Self {
        style(&cc.egui_ctx);
        let bold_font = install_bold_font(&cc.egui_ctx);
        let mut docs = vec![Doc::new(bio::demo_plasmid())];
        docs[0].refresh_sites();
        App {
            docs,
            current: 0,
            view: ViewOpts::default(),
            dialogs: Dialogs::default(),
            status: "Ready".into(),
            sidebar: true,
            pcr_fwd: String::new(),
            pcr_rev: String::new(),
            pcr_msg: String::new(),
            design_target_tm: 60.0,
            design_result: Vec::new(),
            clone_vector: 0,
            clone_insert: 0,
            clone_enz_a: "EcoRI".into(),
            clone_enz_b: "HindIII".into(),
            clone_enz_query: String::new(),
            enzyme_query: String::new(),
            clone_v_frag: 0,
            clone_i_frag: 0,
            clone_flip: false,
            clone_msg: Vec::new(),
            assemble_pick: Vec::new(),
            assemble_overlap: 20,
            assemble_circular: true,
            assemble_msg: Vec::new(),
            find_text: String::new(),
            find_both: true,
            goto_text: String::new(),
            feat_name: "New feature".into(),
            feat_kind: FeatureKind::Misc,
            feat_strand: 1,
            insert_text: String::new(),
            paste_text: String::new(),
            align_a: 0,
            align_b: 0,
            align_result: None,
            gel_ladder: "1 kb".into(),
            gel_percent: 1.0,
            gel_lanes: Vec::new(),
            orf_min_aa: 50,
            new_name: "Untitled 1".into(),
            new_kind: bio::SeqKind::Dna,
            new_circular: false,
            new_seq: String::new(),
            new_msg: String::new(),
            primer_name: String::new(),
            primer_seq: String::new(),
            primer_note: String::new(),
            primer_msg: String::new(),
            edit_text: String::new(),
            bold_font,
            editing_feature: None,
            editor_snapshot: false,
            editing_primer: None,
            primer_edit_snapshot: false,
            primer_flip: false,
            browser: filebrowser::FileBrowser::default(),
            file_dialog_rx: None,
            pending_save_dialog: false,
            fake_pointer: None,
            shot_path,
            frames: 0,
            shot_requested: false,
        }
    }

    pub fn doc(&self) -> &Doc {
        &self.docs[self.current.min(self.docs.len() - 1)]
    }
    pub fn doc_mut(&mut self) -> &mut Doc {
        let i = self.current.min(self.docs.len() - 1);
        &mut self.docs[i]
    }

    /// Open the dialog that asks for a name, a kind and the sequence itself.
    pub fn start_new_molecule(&mut self) {
        self.new_name = format!("Untitled {}", self.docs.len() + 1);
        self.new_seq.clear();
        self.new_msg.clear();
        self.new_circular = false;
        self.dialogs.new_molecule = true;
    }

    /// What Ctrl+C should put on the clipboard, and the line to show for it.
    /// A selected feature wins over a plain selection, and a feature on the
    /// reverse strand is copied the way it reads: as its reverse complement.
    pub fn clipboard_payload(&self) -> (String, String) {
        let d = self.doc();
        clipboard_for(&d.dna, d.selected_feature, d.sel())
    }

    /// Ctrl+C (and the Copy menu item).
    pub fn copy_to_clipboard(&mut self, ctx: &egui::Context) {
        let (text, note) = self.clipboard_payload();
        if text.is_empty() {
            self.status = "Nothing is selected, so there is nothing to copy.".into();
            return;
        }
        ctx.copy_text(text);
        self.status = note;
    }

    /// Ctrl+X: copy, then take those bases out.
    fn cut_to_clipboard(&mut self, ctx: &egui::Context) {
        let wraps = self
            .doc()
            .selected_feature
            .and_then(|i| self.doc().dna.features.get(i).map(|f| f.end < f.start))
            .unwrap_or(false);
        if wraps {
            self.copy_to_clipboard(ctx);
            self.status =
                "Copied. This feature runs past the end of the circle, so it was not cut out."
                    .into();
            return;
        }
        // make sure the selection covers the feature before deleting
        if let Some(i) = self.doc().selected_feature {
            if let Some((fs, fe)) = self.doc().dna.features.get(i).map(|f| (f.start, f.end)) {
                let d = self.doc_mut();
                d.anchor = fs;
                d.cursor = fe;
            }
        }
        self.copy_to_clipboard(ctx);
        let (a, b) = self.doc().sel();
        if b > a {
            let note = format!("Cut {} {}", b - a, self.doc().dna.unit());
            self.doc_mut().delete_selection();
            self.doc_mut().selected_feature = None;
            self.status = note;
        }
    }

    /// Open the editor window for one feature.
    pub fn open_feature_editor(&mut self, i: usize) {
        if i < self.doc().dna.features.len() {
            self.editing_feature = Some(i);
            self.editor_snapshot = false;
            self.doc_mut().selected_feature = Some(i);
        }
    }

    /// Open the editor window for one primer.
    pub fn open_primer_editor(&mut self, i: usize) {
        if i < self.doc().dna.primers.len() {
            self.editing_primer = Some(i);
            self.primer_edit_snapshot = false;
            self.primer_flip = false;
            self.doc_mut().selected_primer = Some(i);
        }
    }

    /// Put the molecule on the undo stack the first time the primer editor
    /// changes it.
    pub fn primer_edit_touch(&mut self) {
        if !self.primer_edit_snapshot {
            self.primer_edit_snapshot = true;
            let name = self
                .editing_primer
                .and_then(|i| self.doc().dna.primers.get(i).map(|p| p.name.clone()))
                .unwrap_or_else(|| "a primer".into());
            self.doc_mut().snapshot(&format!("Edited {}", name));
        } else {
            let d = self.doc_mut();
            d.dirty = true;
        }
    }

    /// Put the molecule on the undo stack the first time the editor changes it.
    pub fn editor_touch(&mut self) {
        if !self.editor_snapshot {
            self.editor_snapshot = true;
            let name = self
                .editing_feature
                .and_then(|i| self.doc().dna.features.get(i).map(|f| f.name.clone()))
                .unwrap_or_else(|| "a feature".into());
            self.doc_mut().snapshot(&format!("Edited {}", name));
        } else {
            let d = self.doc_mut();
            d.dirty = true;
        }
    }

    pub fn open_dna(&mut self, dna: Dna, path: Option<PathBuf>) {
        let mut d = Doc::new(dna);
        d.path = path;
        d.refresh_sites();
        self.docs.push(d);
        self.current = self.docs.len() - 1;
    }

    /// Read any file we understand: the binary .dna files, GenBank, FASTA,
    /// plain sequence text, or one of our own project files.
    pub fn read_file(path: &PathBuf) -> Result<Vec<Dna>, String> {
        let name = path
            .file_stem()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| "Sequence".into());
        let bytes = std::fs::read(path).map_err(|e| format!("Could not open the file: {e}"))?;
        if snapgene::looks_like_dna_file(&bytes) {
            return snapgene::parse(&bytes, &name)
                .map(|d| vec![d])
                .map_err(|e| format!("That .dna file could not be read: {e}"));
        }
        let text = String::from_utf8_lossy(&bytes).into_owned();
        if path.extension().map(|e| e == "json").unwrap_or(false) {
            return serde_json::from_str::<Dna>(&text)
                .map(|d| vec![d])
                .map_err(|e| format!("Could not read that project file: {e}"));
        }
        if path.extension().map(|e| e == "dna").unwrap_or(false) {
            return Err(
                "That .dna file does not start with the expected marker, so it may be damaged or made by something else."
                    .into(),
            );
        }
        let list = bio::parse_any(&text, &name);
        if list.is_empty() {
            Err("No sequence found in that file.".into())
        } else {
            Ok(list)
        }
    }

    fn open_file(&mut self) {
        self.browser.show_for_open();
    }

    /// Ask the desktop's own chooser, on a worker thread so the window keeps
    /// drawing while the portal starts up.
    fn system_dialog(&mut self, save: bool, suggested: Option<String>) {
        if self.file_dialog_rx.is_some() {
            self.status = "The system dialog is already open.".into();
            return;
        }
        let (tx, rx) = std::sync::mpsc::channel::<Option<PathBuf>>();
        let start_dir = self.browser.dir.clone();
        let ask = move || {
            let mut d = rfd::FileDialog::new().set_directory(&start_dir);
            if let Some(name) = suggested {
                d = d.set_file_name(name);
            } else {
                d = d
                    .add_filter("Sequence files", filebrowser::KNOWN)
                    .add_filter("All files", &["*"]);
            }
            let picked = if save { d.save_file() } else { d.pick_file() };
            let _ = tx.send(picked);
        };
        // macOS insists its file panel runs on the main thread; elsewhere a
        // worker keeps the window painting while the dialog starts up
        #[cfg(target_os = "macos")]
        ask();
        #[cfg(not(target_os = "macos"))]
        std::thread::spawn(ask);
        self.file_dialog_rx = Some(rx);
        self.pending_save_dialog = save;
        self.status = "Waiting for the system dialog…".into();
    }

    /// Pick up whatever the worker thread chose, without blocking.
    fn poll_system_dialog(&mut self) {
        let Some(rx) = self.file_dialog_rx.as_ref() else {
            return;
        };
        match rx.try_recv() {
            Ok(picked) => {
                self.file_dialog_rx = None;
                let save = self.pending_save_dialog;
                match picked {
                    Some(p) => {
                        if save {
                            let format = self.browser.save_format.clone();
                            self.write_to(&p, &format);
                        } else {
                            self.load_path(p);
                        }
                    }
                    None => self.status = "Nothing chosen.".into(),
                }
            }
            Err(std::sync::mpsc::TryRecvError::Disconnected) => {
                self.file_dialog_rx = None;
                self.status = "The system dialog closed without an answer.".into();
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {}
        }
    }

    pub fn load_path(&mut self, p: PathBuf) {
        match Self::read_file(&p) {
            Ok(list) => {
                let count = list.len();
                for d in list {
                    self.open_dna(d, Some(p.clone()));
                }
                if let Some(parent) = p.parent() {
                    self.browser.go_to(parent.to_path_buf());
                    filebrowser::remember_folder(parent);
                }
                self.status = format!("Opened {} sequence(s) from {}", count, p.display());
            }
            Err(e) => self.status = e,
        }
    }

    fn write_to(&mut self, p: &PathBuf, format: &str) {
        let text = match format {
            "fasta" => bio::write_fasta(&self.doc().dna),
            "json" => serde_json::to_string_pretty(&self.doc().dna).unwrap_or_default(),
            _ => bio::write_genbank(&self.doc().dna),
        };
        match std::fs::write(p, text) {
            Ok(_) => {
                self.status = format!("Saved {}", p.display());
                if let Some(parent) = p.parent() {
                    self.browser.go_to(parent.to_path_buf());
                    filebrowser::remember_folder(parent);
                }
                let d = self.doc_mut();
                d.dirty = false;
                d.path = Some(p.clone());
            }
            Err(e) => self.status = format!("Could not save: {e}"),
        }
    }

    fn save_as(&mut self, format: &str) {
        let name = self.doc().dna.name.clone();
        let ext = match format {
            "fasta" => "fa",
            "json" => "json",
            _ => "gb",
        };
        self.browser
            .show_for_save(format, &format!("{name}.{ext}"));
    }

    fn save(&mut self) {
        let path = self.doc().path.clone();
        match path {
            Some(p) => {
                let ext = p
                    .extension()
                    .map(|e| e.to_string_lossy().to_lowercase())
                    .unwrap_or_default();
                let format = match ext.as_str() {
                    "fa" | "fasta" | "fas" | "fna" => "fasta",
                    "json" => "json",
                    "dna" => {
                        self.status =
                            "Saving back into a .dna file is not supported — use Save as GenBank."
                                .into();
                        self.save_as("genbank");
                        return;
                    }
                    _ => "genbank",
                };
                self.write_to(&p, format);
            }
            None => self.save_as("genbank"),
        }
    }

    pub fn find_next(&mut self) {
        let pat = bio::clean_dna(&self.find_text);
        if pat.is_empty() {
            return;
        }
        let both = self.find_both;
        let d = self.doc_mut();
        let mut hits: Vec<(usize, usize, i8)> = bio::find_sites(&d.dna.seq, &pat, d.dna.circular)
            .into_iter()
            .map(|p| (p, p + pat.len(), 1i8))
            .collect();
        if both {
            let rc = bio::reverse_complement(&pat);
            if rc != pat {
                for p in bio::find_sites(&d.dna.seq, &rc, d.dna.circular) {
                    hits.push((p, p + pat.len(), -1));
                }
            }
        }
        hits.sort();
        d.find_hits = hits.clone();
        let from = d.cursor;
        let next = hits
            .iter()
            .find(|(s, _, _)| *s > from)
            .or_else(|| hits.first())
            .cloned();
        if let Some((s, e, _)) = next {
            d.select(s, e.min(d.dna.len()));
            self.status = format!("{} match(es) for {}", hits.len(), pat);
        } else {
            self.status = format!("No match for {}", pat);
        }
    }
}

/// Read an "x,y" pair from the command line.
fn parse_pos(text: &str) -> Option<egui::Pos2> {
    let (x, y) = text.split_once(',')?;
    Some(egui::Pos2::new(x.trim().parse().ok()?, y.trim().parse().ok()?))
}

/// Name of the bold family, once a bold typeface has been found.
pub const BOLD: &str = "bold";

/// Look for a bold typeface on this machine and register it. Returns false if
/// none was found, in which case callers thicken text by drawing it twice.
fn install_bold_font(ctx: &egui::Context) -> bool {
    const CANDIDATES: &[&str] = &[
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/noto/NotoSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
        "/usr/share/fonts/truetype/freefont/FreeSansBold.ttf",
        "/usr/share/fonts/TTF/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/noto/NotoSans-Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/Library/Fonts/Arial Bold.ttf",
        "C:\\Windows\\Fonts\\arialbd.ttf",
        "C:\\Windows\\Fonts\\segoeuib.ttf",
    ];
    for path in CANDIDATES {
        let Ok(bytes) = std::fs::read(path) else {
            continue;
        };
        let mut fonts = egui::FontDefinitions::default();
        fonts.font_data.insert(
            BOLD.to_owned(),
            std::sync::Arc::new(egui::FontData::from_owned(bytes)),
        );
        fonts
            .families
            .insert(egui::FontFamily::Name(BOLD.into()), vec![BOLD.to_owned()]);
        ctx.set_fonts(fonts);
        return true;
    }
    false
}

fn style(ctx: &egui::Context) {
    let mut style = (*ctx.style()).clone();
    let mut v = egui::Visuals::light();
    v.panel_fill = Color32::from_rgb(242, 243, 245);
    v.window_fill = Color32::from_rgb(250, 250, 251);
    v.extreme_bg_color = Color32::from_rgb(255, 255, 255);
    v.faint_bg_color = Color32::from_rgb(235, 237, 241);
    v.widgets.noninteractive.bg_stroke.color = Color32::from_rgb(205, 208, 214);
    v.widgets.inactive.bg_fill = Color32::from_rgb(230, 232, 236);
    v.widgets.inactive.weak_bg_fill = Color32::from_rgb(234, 236, 240);
    v.widgets.hovered.bg_fill = Color32::from_rgb(214, 224, 240);
    v.widgets.active.bg_fill = Color32::from_rgb(190, 208, 236);
    v.selection.bg_fill = Color32::from_rgb(160, 197, 240);
    v.selection.stroke.color = Color32::from_rgb(40, 80, 140);
    style.visuals = v;
    style.spacing.item_spacing = egui::vec2(6.0, 5.0);
    style.spacing.button_padding = egui::vec2(8.0, 4.0);
    ctx.set_style(style);
}

// ------------------------------------------------------------------ ui frame

impl eframe::App for App {
    /// A pointer position can be fed in from the command line, which is how
    /// hover behaviour is checked when no one is holding the mouse.
    fn raw_input_hook(&mut self, _ctx: &egui::Context, raw_input: &mut egui::RawInput) {
        if let Some(p) = self.fake_pointer {
            raw_input.events.push(egui::Event::PointerMoved(p));
        }
    }

    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        if self.shot_path.is_some() {
            ctx.request_repaint();
        }
        self.frames += 1;

        #[cfg(target_os = "macos")]
        for p in mac_open::take() {
            self.load_path(p);
        }

        self.handle_keys(ctx);
        if self.docs.is_empty() {
            self.docs.push(Doc::new(Dna::default()));
            self.current = 0;
        }
        self.current = self.current.min(self.docs.len() - 1);
        self.doc_mut().refresh_sites();

        self.menu_bar(ctx);
        self.tool_bar(ctx);
        self.status_bar(ctx);
        self.tab_strip(ctx);
        if self.sidebar {
            self.side_panel(ctx);
        }
        self.central(ctx);
        panels::dialogs(self, ctx);
        self.poll_system_dialog();
        if let Some(p) = self.browser.ui(ctx) {
            if filebrowser::is_system_dialog_request(&p) {
                let save = self.browser.mode == filebrowser::Mode::Save;
                let suggested = if save {
                    Some(self.browser.file_name.clone())
                } else {
                    None
                };
                self.system_dialog(save, suggested);
            } else if self.browser.mode == filebrowser::Mode::Open {
                self.load_path(p);
            } else {
                let format = self.browser.save_format.clone();
                self.write_to(&p, &format);
            }
        }

        self.screenshot_step(ctx);
    }
}

impl App {
    fn screenshot_step(&mut self, ctx: &egui::Context) {
        let Some(path) = self.shot_path.clone() else {
            return;
        };
        if self.frames == 118 && !self.shot_requested {
            self.shot_requested = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::default()));
        }
        let image = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { image, .. } => Some(image.clone()),
                _ => None,
            })
        });
        if let Some(img) = image {
            let (w, h) = (img.size[0] as u32, img.size[1] as u32);
            let mut raw: Vec<u8> = Vec::with_capacity((w * h * 4) as usize);
            for p in img.pixels.iter() {
                let a = p.to_array();
                raw.extend_from_slice(&a);
            }
            if let Some(parent) = path.parent() {
                let _ = std::fs::create_dir_all(parent);
            }
            match image::save_buffer(&path, &raw, w, h, image::ExtendedColorType::Rgba8) {
                Ok(_) => eprintln!("Saved screenshot to {}", path.display()),
                Err(e) => eprintln!("Could not save the screenshot: {e}"),
            }
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }

    fn handle_keys(&mut self, ctx: &egui::Context) {
        // The window toolkit turns Ctrl+C / Ctrl+X into their own events rather
        // than key presses, so they are picked up separately here. A text box
        // with the typing cursor in it keeps its own copy behaviour.
        let typing = ctx.memory(|m| m.focused()).is_some();
        let (copy, cut) = ctx.input(|i| {
            (
                i.events.iter().any(|e| matches!(e, egui::Event::Copy)),
                i.events.iter().any(|e| matches!(e, egui::Event::Cut)),
            )
        });
        if !typing {
            if copy {
                self.copy_to_clipboard(ctx);
            } else if cut {
                self.cut_to_clipboard(ctx);
            }
        }
        let (ctrl, keys) = ctx.input(|i| {
            (
                i.modifiers.command,
                i.events
                    .iter()
                    .filter_map(|e| match e {
                        egui::Event::Key {
                            key,
                            pressed: true,
                            modifiers,
                            ..
                        } => Some((*key, *modifiers)),
                        _ => None,
                    })
                    .collect::<Vec<_>>(),
            )
        });
        let _ = ctrl;
        for (key, m) in keys {
            if !m.command {
                continue;
            }
            match key {
                egui::Key::S => self.save(),
                egui::Key::O => self.open_file(),
                egui::Key::F => self.dialogs.find = true,
                egui::Key::G => self.dialogs.goto = true,
                egui::Key::Z => {
                    if m.shift {
                        self.doc_mut().do_redo()
                    } else {
                        self.doc_mut().do_undo()
                    }
                }
                egui::Key::Y => self.doc_mut().do_redo(),
                egui::Key::A => {
                    let n = self.doc().dna.len();
                    self.doc_mut().select(0, n);
                }
                egui::Key::N => {
                    self.start_new_molecule();
                }
                _ => {}
            }
        }
    }

    fn menu_bar(&mut self, ctx: &egui::Context) {
        egui::TopBottomPanel::top("menu").show(ctx, |ui| {
            egui::menu::bar(ui, |ui| {
                ui.menu_button("File", |ui| {
                    if ui.button("New molecule…").clicked() {
                        self.start_new_molecule();
                        ui.close_menu();
                    }
                    if ui.button("Open…").clicked() {
                        self.open_file();
                        ui.close_menu();
                    }
                    if ui.button("Paste sequence as new molecule…").clicked() {
                        self.dialogs.paste_new = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Save").clicked() {
                        self.save();
                        ui.close_menu();
                    }
                    if ui.button("Save as GenBank…").clicked() {
                        self.save_as("genbank");
                        ui.close_menu();
                    }
                    if ui.button("Export FASTA…").clicked() {
                        self.save_as("fasta");
                        ui.close_menu();
                    }
                    if ui.button("Save project file…").clicked() {
                        self.save_as("json");
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Close molecule").clicked() {
                        if self.docs.len() > 1 {
                            let i = self.current;
                            self.docs.remove(i);
                            self.current = self.current.saturating_sub(1);
                        }
                        ui.close_menu();
                    }
                    if ui.button("Quit").clicked() {
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                });
                ui.menu_button("Edit", |ui| {
                    let can_undo = !self.doc().undo.is_empty();
                    let can_redo = !self.doc().redo.is_empty();
                    if ui.add_enabled(can_undo, egui::Button::new("Undo")).clicked() {
                        self.doc_mut().do_undo();
                        ui.close_menu();
                    }
                    if ui.add_enabled(can_redo, egui::Button::new("Redo")).clicked() {
                        self.doc_mut().do_redo();
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui
                        .button("Copy  (Ctrl+C)")
                        .on_hover_text(
                            "Copies the selected feature's sequence, or whatever bases are selected",
                        )
                        .clicked()
                    {
                        self.copy_to_clipboard(ctx);
                        ui.close_menu();
                    }
                    if ui.button("Copy reverse complement").clicked() {
                        let (s, _) = self.clipboard_payload();
                        let rc = bio::reverse_complement(&s);
                        let n = rc.len();
                        ctx.copy_text(rc);
                        self.status = format!("Copied {} {} as reverse complement", n, self.doc().dna.unit());
                        ui.close_menu();
                    }
                    if ui.button("Cut  (Ctrl+X)").clicked() {
                        self.cut_to_clipboard(ctx);
                        ui.close_menu();
                    }
                    if ui.button("Edit the whole sequence as text…").clicked() {
                        self.edit_text = self.doc().dna.seq.clone();
                        self.dialogs.edit_text = true;
                        ui.close_menu();
                    }
                    if ui.button("Insert sequence…").clicked() {
                        self.dialogs.insert = true;
                        ui.close_menu();
                    }
                    if ui.button("Delete selection").clicked() {
                        self.doc_mut().delete_selection();
                        ui.close_menu();
                    }
                    if ui.button("Reverse complement selection").clicked() {
                        let (a, b) = self.doc().sel();
                        if b > a {
                            let rc = bio::reverse_complement(&self.doc().sel_seq());
                            let d = self.doc_mut();
                            d.snapshot("Reverse complemented the selection");
                            d.dna.seq.replace_range(a..b, &rc);
                        }
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Select all").clicked() {
                        let n = self.doc().dna.len();
                        self.doc_mut().select(0, n);
                        ui.close_menu();
                    }
                    if ui.button("Find…").clicked() {
                        self.dialogs.find = true;
                        ui.close_menu();
                    }
                    if ui.button("Go to position…").clicked() {
                        self.dialogs.goto = true;
                        ui.close_menu();
                    }
                });
                ui.menu_button("View", |ui| {
                    for t in Tab::all() {
                        let on = self.doc().tab == *t;
                        if ui.selectable_label(on, t.label()).clicked() {
                            self.doc_mut().tab = *t;
                            ui.close_menu();
                        }
                    }
                    ui.separator();
                    ui.checkbox(&mut self.sidebar, "Molecule list");
                    ui.checkbox(&mut self.view.show_complement, "Complement strand");
                    ui.checkbox(&mut self.view.show_translation, "Translation");
                    ui.checkbox(&mut self.view.show_enzymes, "Enzyme sites");
                    ui.checkbox(&mut self.view.show_features, "Features");
                    ui.checkbox(&mut self.view.show_numbers, "Numbering");
                    ui.checkbox(&mut self.view.colour_bases, "Colour the bases");
                    ui.checkbox(&mut self.view.show_gc_ring, "GC ring on the map");
                    ui.checkbox(&mut self.view.show_primers, "Primer binding sites");
                    ui.separator();
                    ui.horizontal(|ui| {
                        ui.label("Bases per line");
                        ui.add(egui::DragValue::new(&mut self.view.bases_per_line).range(30..=150));
                    });
                });
                ui.menu_button("Enzymes", |ui| {
                    for f in [
                        EnzymeFilter::Unique,
                        EnzymeFilter::UpToTwo,
                        EnzymeFilter::SixCutters,
                        EnzymeFilter::All,
                        EnzymeFilter::Custom,
                    ] {
                        let on = self.doc().filter == f;
                        if ui.selectable_label(on, f.label()).clicked() {
                            self.doc_mut().filter = f;
                            ui.close_menu();
                        }
                    }
                    ui.separator();
                    if ui.button("Choose enzymes…").clicked() {
                        self.doc_mut().tab = Tab::Enzymes;
                        ui.close_menu();
                    }
                    if ui.button("Simulate agarose gel").clicked() {
                        self.doc_mut().tab = Tab::Gel;
                        ui.close_menu();
                    }
                });
                ui.menu_button("Tools", |ui| {
                    if ui.button("Simulate PCR…").clicked() {
                        self.dialogs.pcr = true;
                        ui.close_menu();
                    }
                    if ui.button("Design primers for the selection…").clicked() {
                        self.dialogs.design = true;
                        ui.close_menu();
                    }
                    if ui.button("Restriction cloning…").clicked() {
                        self.dialogs.clone = true;
                        ui.close_menu();
                    }
                    if ui.button("Assemble fragments (overlap based)…").clicked() {
                        self.assemble_pick = vec![false; self.docs.len()];
                        self.dialogs.assemble = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Find ORFs").clicked() {
                        self.doc_mut().tab = Tab::Orfs;
                        ui.close_menu();
                    }
                    if ui.button("Align two molecules").clicked() {
                        self.doc_mut().tab = Tab::Align;
                        ui.close_menu();
                    }
                    if ui.button("Translate selection…").clicked() {
                        self.dialogs.translate = true;
                        ui.close_menu();
                    }
                    if ui.button("Sequence statistics…").clicked() {
                        self.dialogs.stats = true;
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button("Add feature from selection…").clicked() {
                        self.dialogs.new_feature = true;
                        ui.close_menu();
                    }
                    let circ = self.doc().dna.circular;
                    if ui
                        .button(if circ {
                            "Make linear"
                        } else {
                            "Make circular"
                        })
                        .clicked()
                    {
                        let d = self.doc_mut();
                        d.snapshot(if circ { "Made linear" } else { "Made circular" });
                        d.dna.circular = !circ;
                        ui.close_menu();
                    }
                });
                ui.menu_button("Help", |ui| {
                    if ui.button("About this app").clicked() {
                        self.dialogs.about = true;
                        ui.close_menu();
                    }
                });
            });
        });
    }

    fn tool_bar(&mut self, ctx: &egui::Context) {
        egui::TopBottomPanel::top("toolbar").show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                if ui.button("New").clicked() {
                    self.start_new_molecule();
                }
                if ui.button("Open").clicked() {
                    self.open_file();
                }
                if ui.button("Save").clicked() {
                    self.save();
                }
                ui.separator();
                let can_undo = !self.doc().undo.is_empty();
                let can_redo = !self.doc().redo.is_empty();
                if ui.add_enabled(can_undo, egui::Button::new("Undo")).clicked() {
                    self.doc_mut().do_undo();
                }
                if ui.add_enabled(can_redo, egui::Button::new("Redo")).clicked() {
                    self.doc_mut().do_redo();
                }
                ui.separator();
                if ui.button("Find").clicked() {
                    self.dialogs.find = true;
                }
                if ui.button("PCR").clicked() {
                    self.dialogs.pcr = true;
                }
                if ui.button("Cloning").clicked() {
                    self.dialogs.clone = true;
                }
                if ui.button("Gel").clicked() {
                    self.doc_mut().tab = Tab::Gel;
                }
                ui.separator();
                let mut filter = self.doc().filter;
                egui::ComboBox::from_id_salt("enzfilter")
                    .selected_text(filter.label())
                    .width(165.0)
                    .show_ui(ui, |ui| {
                        for f in [
                            EnzymeFilter::Unique,
                            EnzymeFilter::UpToTwo,
                            EnzymeFilter::SixCutters,
                            EnzymeFilter::All,
                            EnzymeFilter::Custom,
                        ] {
                            ui.selectable_value(&mut filter, f, f.label());
                        }
                    });
                if filter != self.doc().filter {
                    self.doc_mut().filter = filter;
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let circ = self.doc().dna.circular;
                    let mut linear_view = self.doc().linear_view;
                    if ui
                        .selectable_label(linear_view, "Linear map")
                        .on_hover_text("Draw the map as a line instead of a circle")
                        .clicked()
                    {
                        linear_view = !linear_view;
                        self.doc_mut().linear_view = linear_view;
                    }
                    ui.label(if circ { "circular" } else { "linear" });
                    let zoom = self.doc().zoom;
                    let mut z = zoom;
                    ui.add(egui::Slider::new(&mut z, 0.5..=2.5).text("zoom").show_value(false));
                    if (z - zoom).abs() > f32::EPSILON {
                        self.doc_mut().zoom = z;
                        self.doc_mut().recenter = true;
                    }
                });
            });
        });
    }

    fn status_bar(&mut self, ctx: &egui::Context) {
        egui::TopBottomPanel::bottom("status").show(ctx, |ui| {
            ui.horizontal(|ui| {
                let d = self.doc();
                let (a, b) = d.sel();
                let n = d.dna.len();
                let unit = d.dna.unit();
                ui.label(RichText::new(format!("{} {}", n, unit)).strong());
                ui.separator();
                ui.label(d.dna.kind.label());
                ui.separator();
                if d.dna.kind.is_nucleic() {
                    ui.label(format!("GC {:.1}%", d.dna.gc_percent()));
                } else {
                    ui.label(format!("{:.1} kDa", d.dna.molecular_weight_kda()));
                }
                ui.separator();
                if b > a {
                    let sel = d.sel_seq();
                    if d.dna.kind.is_nucleic() {
                        ui.label(format!(
                            "selection {}–{} ({} {}, GC {:.1}%, Tm {:.1} °C)",
                            a + 1,
                            b,
                            b - a,
                            unit,
                            bio::gc_percent(&sel),
                            bio::tm(&sel)
                        ));
                    } else {
                        ui.label(format!(
                            "selection {}–{} ({} aa, {:.1} kDa)",
                            a + 1,
                            b,
                            b - a,
                            bio::protein_mw_kda(&sel)
                        ));
                    }
                } else {
                    ui.label(format!("cursor at {}", d.cursor + 1));
                }
                ui.separator();
                ui.label(format!("{} features", d.dna.features.len()));
                ui.separator();
                ui.label(&self.status);
            });
        });
    }

    fn tab_strip(&mut self, ctx: &egui::Context) {
        egui::TopBottomPanel::bottom("tabs").show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 2.0;
                let cur = self.doc().tab;
                for t in Tab::all() {
                    if ui
                        .selectable_label(cur == *t, RichText::new(t.label()).size(13.0))
                        .clicked()
                    {
                        self.doc_mut().tab = *t;
                    }
                }
            });
        });
    }

    fn side_panel(&mut self, ctx: &egui::Context) {
        egui::SidePanel::left("side")
            .default_width(210.0)
            .width_range(160.0..=320.0)
            .show(ctx, |ui| {
                ui.add_space(4.0);
                ui.label(RichText::new("Molecules").strong());
                let mut pick = self.current;
                egui::ScrollArea::vertical()
                    .max_height(170.0)
                    .id_salt("mols")
                    .show(ui, |ui| {
                        for (i, d) in self.docs.iter().enumerate() {
                            let label = format!(
                                "{}{}  ({} {})",
                                d.dna.name,
                                if d.dirty { " *" } else { "" },
                                d.dna.len(),
                                d.dna.unit()
                            );
                            if ui.selectable_label(i == self.current, label).clicked() {
                                pick = i;
                            }
                        }
                    });
                self.current = pick;
                ui.separator();
                ui.label(RichText::new("Features").strong());
                let mut jump: Option<(usize, usize, usize)> = None;
                let mut edit: Option<usize> = None;
                egui::ScrollArea::vertical().id_salt("feats").show(ui, |ui| {
                    let d = self.doc();
                    for (i, f) in d.dna.features.iter().enumerate() {
                        let c = f.color;
                        let col = Color32::from_rgb(c.0, c.1, c.2);
                        let sel = d.selected_feature == Some(i);
                        let resp = ui.horizontal(|ui| {
                            let (r, _) = ui.allocate_exact_size(
                                egui::vec2(10.0, 10.0),
                                egui::Sense::hover(),
                            );
                            ui.painter().rect_filled(r, 2.0, col);
                            ui.selectable_label(
                                sel,
                                RichText::new(format!(
                                    "{} {}",
                                    f.name,
                                    if f.strand < 0 { "◀" } else { "▶" }
                                ))
                                .size(12.0),
                            )
                        });
                        if resp.inner.clicked() {
                            jump = Some((i, f.start, f.end));
                        }
                        if resp.inner.double_clicked() {
                            edit = Some(i);
                        }
                    }
                });
                if let Some((i, s, e)) = jump {
                    let d = self.doc_mut();
                    d.selected_feature = Some(i);
                    d.select(s, e);
                }
                if let Some(i) = edit {
                    self.open_feature_editor(i);
                }
            });
    }

    fn central(&mut self, ctx: &egui::Context) {
        egui::CentralPanel::default().show(ctx, |ui| {
            let tab = self.doc().tab;
            match tab {
                Tab::Map => mapview::show(self, ui),
                Tab::Sequence => seqview::show(self, ui),
                Tab::Enzymes => panels::enzymes_tab(self, ui),
                Tab::Features => panels::features_tab(self, ui),
                Tab::Primers => panels::primers_tab(self, ui),
                Tab::Orfs => panels::orfs_tab(self, ui),
                Tab::Gel => panels::gel_tab(self, ui),
                Tab::Align => panels::align_tab(self, ui),
                Tab::History => panels::history_tab(self, ui),
            }
        });
    }
}

/// What to copy, and the line to show about it. A selected feature wins over a
/// plain selection, and a feature on the reverse strand is copied the way it
/// reads: as its reverse complement.
pub fn clipboard_for(
    dna: &Dna,
    selected_feature: Option<usize>,
    sel: (usize, usize),
) -> (String, String) {
    if let Some(f) = selected_feature.and_then(|i| dna.features.get(i)) {
        let raw = dna.feature_letters(f);
        let reverse = f.strand < 0 && dna.kind.is_nucleic();
        let text = if reverse {
            bio::reverse_complement(&raw)
        } else {
            raw
        };
        if !text.is_empty() {
            let note = format!(
                "Copied {} — {} {}{}{}",
                f.name,
                text.len(),
                dna.unit(),
                if f.piece_count() > 1 {
                    format!(", from {} pieces", f.piece_count())
                } else {
                    String::new()
                },
                if reverse { ", reverse complement" } else { "" }
            );
            return (text, note);
        }
    }
    let (a, b) = sel;
    let text = dna.sub(a, b);
    if text.is_empty() {
        return (String::new(), String::new());
    }
    let note = format!("Copied {}–{} — {} {}", a + 1, b, text.len(), dna.unit());
    (text, note)
}

pub fn feature_color(f: &Feature) -> Color32 {
    Color32::from_rgb(f.color.0, f.color.1, f.color.2)
}

// --------------------------------------------------------------------- main

fn main() -> eframe::Result<()> {
    let mut args = std::env::args().skip(1);
    let mut shot: Option<PathBuf> = None;
    let mut start_tab: Option<String> = None;
    let mut start_zoom: Option<f32> = None;
    let mut pointer: Option<egui::Pos2> = None;
    let mut open_paths: Vec<PathBuf> = Vec::new();
    while let Some(a) = args.next() {
        if a == "--screenshot" {
            shot = args.next().map(PathBuf::from);
        } else if let Some(rest) = a.strip_prefix("--screenshot=") {
            shot = Some(PathBuf::from(rest));
        } else if a == "--tab" {
            start_tab = args.next();
        } else if let Some(rest) = a.strip_prefix("--tab=") {
            start_tab = Some(rest.to_string());
        } else if a == "--pointer" {
            pointer = args.next().and_then(|v| parse_pos(&v));
        } else if let Some(rest) = a.strip_prefix("--pointer=") {
            pointer = parse_pos(rest);
        } else if a == "--zoom" {
            start_zoom = args.next().and_then(|v| v.parse().ok());
        } else if let Some(rest) = a.strip_prefix("--zoom=") {
            start_zoom = rest.parse().ok();
        } else if !a.starts_with('-') {
            open_paths.push(PathBuf::from(a));
        }
    }
    let headless = shot.is_some();
    let mut viewport = egui::ViewportBuilder::default()
        .with_inner_size([1340.0, 860.0])
        .with_min_inner_size([860.0, 560.0])
        .with_title("Plasmid Studio — molecular biology workbench");
    // the same mark the installers use, so the window matches the icon in the
    // taskbar, the start menu and the Applications folder
    if let Ok(img) =
        image::load_from_memory(include_bytes!("../packaging/icons/plasmid-studio-64.png"))
    {
        let img = img.to_rgba8();
        viewport = viewport.with_icon(egui::IconData {
            rgba: img.into_raw(),
            width: 64,
            height: 64,
        });
    }
    if headless {
        viewport = viewport.with_active(false);
        #[cfg(target_os = "windows")]
        {
            viewport = viewport.with_window_level(egui::WindowLevel::AlwaysOnBottom);
        }
    }
    let options = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };
    // Finder's "Open With" and double-click send files as an Apple Event, not
    // on the command line
    #[cfg(target_os = "macos")]
    if !headless {
        mac_open::install();
    }
    eframe::run_native(
        "Plasmid Studio",
        options,
        Box::new(move |cc| {
            let mut app = App::new(cc, shot);
            #[cfg(target_os = "macos")]
            mac_open::set_context(&cc.egui_ctx);
            for p in &open_paths {
                match App::read_file(p) {
                    Ok(list) => {
                        for d in list {
                            app.open_dna(d, Some(p.clone()));
                        }
                    }
                    Err(e) => eprintln!("{}: {}", p.display(), e),
                }
            }
            app.fake_pointer = pointer;
            if let Some(zv) = start_zoom {
                app.doc_mut().zoom = zv.clamp(0.5, 2.5);
                app.doc_mut().recenter = true;
            }
            if let Some(t) = &start_tab {
                let want = t.to_lowercase();
                if want == "linear" {
                    app.doc_mut().tab = Tab::Map;
                    app.doc_mut().linear_view = true;
                }
                if want == "seqfeature" {
                    app.doc_mut().tab = Tab::Sequence;
                    let (fs, fe) = {
                        let f = &app.doc().dna.features[3];
                        (f.start, f.end)
                    };
                    let d = app.doc_mut();
                    d.selected_feature = Some(3);
                    d.select(fs, fe);
                }
                if want == "feature" {
                    app.doc_mut().tab = Tab::Map;
                    app.open_feature_editor(3);
                }
                if want == "featuresplit" {
                    // the feature editor on a split feature: three pieces, no
                    // arrow, a chosen colour and a note
                    app.doc_mut().tab = Tab::Map;
                    {
                        let d = app.doc_mut();
                        let n = d.dna.len();
                        let f = &mut d.dna.features[3];
                        let step = (n / 6).max(12);
                        f.name = "Reporter protein".into();
                        f.arrow = false;
                        f.color = (234, 134, 29);
                        f.note = "two exons; intron removed in the mRNA".into();
                        let segs = vec![
                            bio::Segment {
                                start: f.start,
                                end: f.start + step,
                            },
                            bio::Segment {
                                start: f.start + 2 * step,
                                end: f.start + 3 * step,
                            },
                            bio::Segment {
                                start: f.start + 4 * step,
                                end: f.start + 5 * step,
                            },
                        ];
                        f.set_segments(&segs);
                        d.selected_feature = Some(3);
                    }
                    app.open_feature_editor(3);
                }
                if want == "splitmap" || want == "splitseq" {
                    // the map and the sequence with a split feature drawn on
                    // them, the dialog closed
                    app.doc_mut().tab = if want == "splitmap" {
                        Tab::Map
                    } else {
                        Tab::Sequence
                    };
                    let d = app.doc_mut();
                    let n = d.dna.len();
                    let step = (n / 8).max(12);
                    let f = &mut d.dna.features[3];
                    f.arrow = false;
                    f.color = (142, 36, 170);
                    let segs = vec![
                        bio::Segment {
                            start: f.start,
                            end: f.start + step,
                        },
                        bio::Segment {
                            start: f.start + 3 * step,
                            end: f.start + 5 * step,
                        },
                    ];
                    f.set_segments(&segs);
                    let (fs, fe) = (f.start, f.end);
                    d.selected_feature = Some(3);
                    d.select(fs, fe);
                }
                if want == "primers" {
                    app.doc_mut().tab = Tab::Primers;
                    app.doc_mut().selected_primer = Some(0);
                }
                if want == "primeredit" {
                    // the primer editor, as it looks after a click on a primer
                    app.doc_mut().tab = Tab::Map;
                    app.open_primer_editor(1);
                }
                if want == "primerseq2" {
                    app.doc_mut().tab = Tab::Sequence;
                    app.doc_mut().selected_primer = Some(1);
                    app.doc_mut().select(790, 791);
                }
                if want == "primermap" || want == "primerseq" {
                    app.doc_mut().selected_primer = Some(0);
                    app.doc_mut().tab = if want == "primermap" {
                        Tab::Map
                    } else {
                        Tab::Sequence
                    };
                }
                if want == "find" || want == "findlinear" {
                    app.doc_mut().tab = Tab::Map;
                    app.doc_mut().linear_view = want == "findlinear";
                    app.find_text = "GAATTC".into();
                    app.find_both = true;
                    app.find_next();
                    app.dialogs.find = true;
                }
                if want == "open" {
                    app.browser.show_for_open();
                    if let Ok(d) = std::env::var("BROWSE_DIR") {
                        app.browser.go_to(std::path::PathBuf::from(d));
                    }
                }
                if want == "new" {
                    app.start_new_molecule();
                    app.new_kind = bio::SeqKind::Protein;
                    app.new_seq =
                        "MGSSHHHHHH SSGLVPRGSH MASMTGGQQM GRGSEFMKIA ELVQKLNTLG\nFDVVSTNEEK VFQRLKQ123".into();
                }
                if let Some(tab) = Tab::all()
                    .iter()
                    .find(|x| x.label().to_lowercase() == want)
                {
                    app.doc_mut().tab = *tab;
                    if *tab == Tab::Gel {
                        let picks: Vec<String> = ["EcoRI", "HindIII", "BamHI", "PstI"]
                            .iter()
                            .map(|s| s.to_string())
                            .collect();
                        app.doc_mut().chosen = picks.into_iter().collect();
                    }
                }
            }
            Ok(Box::new(app))
        }),
    )
}

#[cfg(test)]
mod copy_tests {
    use super::*;
    use bio::{Feature, FeatureKind, SeqKind};

    fn plasmid() -> Dna {
        let mut d = Dna::default();
        d.name = "t".into();
        //            0         1         2
        //            0123456789012345678901234
        d.seq = "AAAACCCCGGGGTTTTACGTACGTA".into();
        d.circular = true;
        d.features = vec![
            Feature::new("fwd", 4, 12, 1, FeatureKind::Cds),   // CCCCGGGG
            Feature::new("rev", 12, 16, -1, FeatureKind::Cds), // TTTT -> AAAA
            Feature::new("wrap", 22, 3, 1, FeatureKind::Misc), // GTA + AAA
        ];
        d
    }

    #[test]
    fn a_selected_feature_is_copied_rather_than_the_loose_selection() {
        let d = plasmid();
        let (text, note) = clipboard_for(&d, Some(0), (0, 2));
        assert_eq!(text, "CCCCGGGG");
        assert!(note.contains("fwd"), "{note}");
        assert!(note.contains("8 bp"), "{note}");
    }

    #[test]
    fn a_reverse_feature_is_copied_as_it_reads() {
        let d = plasmid();
        let (text, note) = clipboard_for(&d, Some(1), (0, 0));
        assert_eq!(text, "AAAA");
        assert!(note.contains("reverse complement"), "{note}");
    }

    #[test]
    fn a_feature_that_runs_past_the_end_still_copies_whole() {
        let d = plasmid();
        let (text, _) = clipboard_for(&d, Some(2), (0, 0));
        assert_eq!(text, "GTAAAA");
    }

    #[test]
    fn with_no_feature_the_plain_selection_is_copied() {
        let d = plasmid();
        let (text, note) = clipboard_for(&d, None, (4, 8));
        assert_eq!(text, "CCCC");
        assert!(note.contains("5–8"), "{note}");
    }

    #[test]
    fn nothing_selected_copies_nothing() {
        let d = plasmid();
        let (text, note) = clipboard_for(&d, None, (6, 6));
        assert!(text.is_empty());
        assert!(note.is_empty());
    }

    #[test]
    fn a_protein_feature_is_never_reverse_complemented() {
        let mut d = Dna::default();
        d.kind = SeqKind::Protein;
        d.seq = "MKVLWQPSEI".into();
        d.features = vec![Feature::new("domain", 2, 6, -1, FeatureKind::Misc)];
        let (text, note) = clipboard_for(&d, Some(0), (0, 0));
        assert_eq!(text, "VLWQ");
        assert!(note.contains("4 aa"), "{note}");
        assert!(!note.contains("reverse"), "{note}");
    }

    #[test]
    fn a_split_feature_copies_its_pieces_joined() {
        let mut d = plasmid();
        let mut f = Feature::new("split", 4, 16, 1, FeatureKind::Cds);
        f.set_segments(&[
            bio::Segment { start: 4, end: 8 },
            bio::Segment { start: 12, end: 16 },
        ]);
        d.features.push(f);
        let (text, note) = clipboard_for(&d, Some(d.features.len() - 1), (0, 0));
        assert_eq!(text, "CCCCTTTT");
        assert!(note.contains("2 pieces"), "{note}");
    }
}

#[cfg(test)]
mod edit_tests {
    use super::*;
    use bio::{Feature, FeatureKind, SeqKind};

    fn doc() -> Doc {
        let mut d = Doc::new(Dna {
            kind: SeqKind::Dna,
            name: "t".into(),
            //            0         1         2         3
            //            01234567890123456789012345678901234
            seq: "AAAACCCCGGGGAAAACCCC".into(),
            circular: false,
            features: Vec::new(),
            primers: Vec::new(),
            description: String::new(),
        });
        let mut f = Feature::new("split", 2, 16, 1, FeatureKind::Cds);
        f.set_segments(&[
            bio::Segment { start: 2, end: 6 },
            bio::Segment { start: 10, end: 16 },
        ]);
        d.dna.features.push(f);
        d
    }

    #[test]
    fn deleting_inside_a_piece_shortens_only_that_piece() {
        let mut d = doc();
        // remove letters 3..5, which sit inside the first piece
        d.delete_range_inner(3, 5);
        let f = &d.dna.features[0];
        assert_eq!(f.piece_count(), 2);
        assert_eq!(f.segments()[0], bio::Segment { start: 2, end: 4 });
        assert_eq!(f.segments()[1], bio::Segment { start: 8, end: 14 });
    }

    #[test]
    fn deleting_the_gap_between_two_pieces_merges_them() {
        let mut d = doc();
        // remove letters 6..11: the second piece moves up against the first,
        // so the feature is one ordinary stretch again
        d.delete_range_inner(6, 11);
        let f = &d.dna.features[0];
        assert_eq!(f.piece_count(), 1);
        assert!(f.parts.is_empty());
        assert_eq!((f.start, f.end), (2, 11));
        assert_eq!(d.dna.sub(f.start, f.end), "AACCGAAAA");
    }

    #[test]
    fn typing_at_the_start_shifts_every_piece() {
        let mut d = doc();
        d.cursor = 0;
        d.anchor = 0;
        d.insert_bases("TT");
        let f = &d.dna.features[0];
        assert_eq!(f.segments()[0], bio::Segment { start: 4, end: 8 });
        assert_eq!(f.segments()[1], bio::Segment { start: 12, end: 18 });
        assert_eq!((f.start, f.end), (4, 18));
    }
}
