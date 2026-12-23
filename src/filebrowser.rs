//! A quick built-in file chooser.
//!
//! The desktop's own dialog has to start a separate portal service, which can
//! take seconds and freezes the window while it happens. This browser lists a
//! folder straight from disk, so it appears at once; the system dialog is still
//! one button away and now runs off the drawing thread.

use std::path::{Path, PathBuf};
use std::time::SystemTime;

use eframe::egui::{self, Color32, RichText};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Mode {
    Open,
    /// Save, carrying the format key used by the saver.
    Save,
}

pub struct Entry {
    pub name: String,
    pub path: PathBuf,
    pub is_dir: bool,
    pub size: u64,
    pub modified: Option<SystemTime>,
}

pub struct FileBrowser {
    pub open: bool,
    pub mode: Mode,
    /// Which format a save should use ("genbank", "fasta", "json").
    pub save_format: String,
    pub dir: PathBuf,
    pub entries: Vec<Entry>,
    loaded: Option<PathBuf>,
    pub selected: Option<usize>,
    pub file_name: String,
    pub path_text: String,
    pub show_hidden: bool,
    pub only_sequences: bool,
    pub error: String,
}

/// Extensions the app knows how to read.
pub const KNOWN: &[&str] = &[
    "dna", "gb", "gbk", "genbank", "ape", "fa", "fasta", "fas", "fna", "seq", "txt", "json",
];

/// Where the app keeps the handful of things it remembers between runs.
pub fn settings_path() -> PathBuf {
    let base = if cfg!(windows) {
        std::env::var_os("APPDATA")
            .map(PathBuf::from)
            .unwrap_or_else(|| dirs_home().join("AppData").join("Roaming"))
    } else if cfg!(target_os = "macos") {
        dirs_home().join("Library").join("Application Support")
    } else {
        std::env::var_os("XDG_CONFIG_HOME")
            .map(PathBuf::from)
            .unwrap_or_else(|| dirs_home().join(".config"))
    };
    base.join("plasmid-studio").join("settings.json")
}

/// The folder Open should start in: the one last used, if it is still there.
pub fn last_folder() -> Option<PathBuf> {
    let text = std::fs::read_to_string(settings_path()).ok()?;
    let v: serde_json::Value = serde_json::from_str(&text).ok()?;
    let dir = PathBuf::from(v.get("last_folder")?.as_str()?);
    dir.is_dir().then_some(dir)
}

/// Remember the folder a file was just opened from or saved into.
pub fn remember_folder(dir: &std::path::Path) {
    if !dir.is_dir() {
        return;
    }
    let path = settings_path();
    let mut v: serde_json::Value = std::fs::read_to_string(&path)
        .ok()
        .and_then(|t| serde_json::from_str(&t).ok())
        .unwrap_or_else(|| serde_json::json!({}));
    v["last_folder"] = serde_json::Value::String(dir.to_string_lossy().into_owned());
    if let Some(parent) = path.parent() {
        let _ = std::fs::create_dir_all(parent);
    }
    if let Ok(text) = serde_json::to_string_pretty(&v) {
        let _ = std::fs::write(&path, text);
    }
}

impl Default for FileBrowser {
    fn default() -> Self {
        // start where the last file came from, falling back to home
        let dir = last_folder().unwrap_or_else(dirs_home);
        FileBrowser {
            open: false,
            mode: Mode::Open,
            save_format: "genbank".into(),
            path_text: dir.to_string_lossy().into_owned(),
            dir,
            entries: Vec::new(),
            loaded: None,
            selected: None,
            file_name: String::new(),
            show_hidden: false,
            only_sequences: true,
            error: String::new(),
        }
    }
}

pub fn dirs_home() -> PathBuf {
    // HOME on Linux and macOS, USERPROFILE (or HOMEDRIVE+HOMEPATH) on Windows
    std::env::var_os("HOME")
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("USERPROFILE").map(PathBuf::from))
        .or_else(|| {
            let drive = std::env::var_os("HOMEDRIVE")?;
            let path = std::env::var_os("HOMEPATH")?;
            let mut p = PathBuf::from(drive);
            p.push(PathBuf::from(path));
            Some(p)
        })
        .or_else(|| std::env::current_dir().ok())
        .unwrap_or_else(|| PathBuf::from(std::path::MAIN_SEPARATOR_STR))
}

fn shortcut(name: &str) -> Option<PathBuf> {
    let p = dirs_home().join(name);
    if p.is_dir() {
        Some(p)
    } else {
        None
    }
}

fn pretty_size(n: u64) -> String {
    if n < 1024 {
        format!("{} B", n)
    } else if n < 1024 * 1024 {
        format!("{:.1} kB", n as f64 / 1024.0)
    } else {
        format!("{:.1} MB", n as f64 / (1024.0 * 1024.0))
    }
}

fn age(t: Option<SystemTime>) -> String {
    let Some(t) = t else {
        return String::new();
    };
    let Ok(d) = SystemTime::now().duration_since(t) else {
        return "just now".into();
    };
    let s = d.as_secs();
    if s < 90 {
        "just now".into()
    } else if s < 3600 {
        format!("{} min ago", s / 60)
    } else if s < 86400 {
        format!("{} h ago", s / 3600)
    } else {
        format!("{} days ago", s / 86400)
    }
}

impl FileBrowser {
    pub fn show_for_open(&mut self) {
        self.mode = Mode::Open;
        self.open = true;
        self.error.clear();
        self.selected = None;
        self.reload();
    }

    pub fn show_for_save(&mut self, format: &str, suggested_name: &str) {
        self.mode = Mode::Save;
        self.save_format = format.to_string();
        self.file_name = suggested_name.to_string();
        self.open = true;
        self.error.clear();
        self.selected = None;
        self.reload();
    }

    pub fn go_to(&mut self, dir: PathBuf) {
        self.dir = dir;
        self.path_text = self.dir.to_string_lossy().into_owned();
        self.selected = None;
        self.reload();
    }

    pub fn reload(&mut self) {
        self.loaded = None;
    }

    fn ensure_loaded(&mut self) {
        if self.loaded.as_deref() == Some(self.dir.as_path()) {
            return;
        }
        self.entries.clear();
        self.error.clear();
        match std::fs::read_dir(&self.dir) {
            Ok(rd) => {
                for e in rd.flatten().take(20_000) {
                    let path = e.path();
                    let name = e.file_name().to_string_lossy().into_owned();
                    let md = e.metadata().ok();
                    let is_dir = md.as_ref().map(|m| m.is_dir()).unwrap_or(false);
                    self.entries.push(Entry {
                        name,
                        path,
                        is_dir,
                        size: md.as_ref().map(|m| m.len()).unwrap_or(0),
                        modified: md.and_then(|m| m.modified().ok()),
                    });
                }
                self.entries.sort_by(|a, b| {
                    b.is_dir
                        .cmp(&a.is_dir)
                        .then_with(|| a.name.to_lowercase().cmp(&b.name.to_lowercase()))
                });
            }
            Err(e) => self.error = format!("Could not list that folder: {e}"),
        }
        self.loaded = Some(self.dir.clone());
    }

    fn visible(&self) -> Vec<usize> {
        self.entries
            .iter()
            .enumerate()
            .filter(|(_, e)| self.show_hidden || !e.name.starts_with('.'))
            .filter(|(_, e)| {
                if e.is_dir || !self.only_sequences {
                    return true;
                }
                match e.path.extension().and_then(|x| x.to_str()) {
                    Some(ext) => KNOWN.contains(&ext.to_lowercase().as_str()),
                    None => false,
                }
            })
            .map(|(i, _)| i)
            .collect()
    }

    /// Draws the window. Returns a path once the person has chosen one.
    pub fn ui(&mut self, ctx: &egui::Context) -> Option<PathBuf> {
        if !self.open {
            return None;
        }
        self.ensure_loaded();
        let mut chosen: Option<PathBuf> = None;
        let mut keep_open = true;
        let title = if self.mode == Mode::Open {
            "Open a sequence file"
        } else {
            "Save as"
        };
        let mut go_dir: Option<PathBuf> = None;
        let mut use_system = false;

        egui::Window::new(title)
            .open(&mut keep_open)
            .default_width(720.0)
            .default_height(480.0)
            .collapsible(false)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    if ui.button("Up").clicked() {
                        if let Some(p) = self.dir.parent() {
                            go_dir = Some(p.to_path_buf());
                        }
                    }
                    if ui.button("Home").clicked() {
                        go_dir = Some(dirs_home());
                    }
                    for name in ["Documents", "Downloads", "Desktop"] {
                        if let Some(p) = shortcut(name) {
                            if ui.button(name).clicked() {
                                go_dir = Some(p);
                            }
                        }
                    }
                    if ui.button("Refresh").clicked() {
                        self.reload();
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Folder");
                    let r = ui.add(
                        egui::TextEdit::singleline(&mut self.path_text)
                            .desired_width(ui.available_width() - 70.0),
                    );
                    let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                    if ui.button("Go").clicked() || enter {
                        let p = PathBuf::from(shellish(&self.path_text));
                        if p.is_dir() {
                            go_dir = Some(p);
                        } else if p.is_file() {
                            chosen = Some(p);
                        } else {
                            self.error = "No folder or file with that name.".into();
                        }
                    }
                });
                ui.separator();

                let rows = self.visible();
                let row_h = 20.0;
                let list_h = (ui.available_height() - 86.0).max(140.0);
                egui::ScrollArea::vertical()
                    .max_height(list_h)
                    .auto_shrink([false, false])
                    .show_rows(ui, row_h, rows.len(), |ui, range| {
                        let width = ui.available_width();
                        for vi in range {
                            let i = rows[vi];
                            let e = &self.entries[i];
                            let selected = self.selected == Some(i);
                            let (rect, resp) = ui.allocate_exact_size(
                                egui::vec2(width, row_h),
                                egui::Sense::click(),
                            );
                            let p = ui.painter_at(rect);
                            if selected {
                                p.rect_filled(rect, 2.0, Color32::from_rgb(190, 215, 245));
                            } else if resp.hovered() {
                                p.rect_filled(rect, 2.0, Color32::from_rgb(234, 238, 244));
                            }
                            let name = if e.is_dir {
                                format!("{}/", e.name)
                            } else {
                                e.name.clone()
                            };
                            p.text(
                                rect.left_center() + egui::vec2(8.0, 0.0),
                                egui::Align2::LEFT_CENTER,
                                name,
                                egui::FontId::proportional(13.0),
                                if e.is_dir {
                                    Color32::from_rgb(35, 75, 145)
                                } else {
                                    Color32::from_rgb(35, 40, 50)
                                },
                            );
                            if !e.is_dir {
                                p.text(
                                    rect.right_center() - egui::vec2(104.0, 0.0),
                                    egui::Align2::RIGHT_CENTER,
                                    pretty_size(e.size),
                                    egui::FontId::proportional(11.0),
                                    Color32::from_rgb(130, 136, 148),
                                );
                            }
                            p.text(
                                rect.right_center() - egui::vec2(8.0, 0.0),
                                egui::Align2::RIGHT_CENTER,
                                age(e.modified),
                                egui::FontId::proportional(11.0),
                                Color32::from_rgb(150, 156, 168),
                            );
                            if resp.clicked() {
                                self.selected = Some(i);
                                if !e.is_dir {
                                    self.file_name = e.name.clone();
                                }
                            }
                            if resp.double_clicked() {
                                if e.is_dir {
                                    go_dir = Some(e.path.clone());
                                } else {
                                    chosen = Some(e.path.clone());
                                }
                            }
                        }
                    });

                ui.separator();
                ui.horizontal(|ui| {
                    ui.checkbox(&mut self.only_sequences, "only sequence files");
                    if ui.checkbox(&mut self.show_hidden, "hidden files").changed() {
                        self.selected = None;
                    }
                    ui.label(
                        RichText::new(format!("{} item(s)", rows.len()))
                            .size(11.0)
                            .color(Color32::from_rgb(140, 146, 158)),
                    );
                });
                if self.mode == Mode::Save {
                    ui.horizontal(|ui| {
                        ui.label("File name");
                        ui.add(
                            egui::TextEdit::singleline(&mut self.file_name)
                                .desired_width(320.0),
                        );
                    });
                }
                if !self.error.is_empty() {
                    ui.label(RichText::new(&self.error).color(Color32::from_rgb(170, 70, 50)));
                }
                ui.horizontal(|ui| {
                    let action = if self.mode == Mode::Open { "Open" } else { "Save" };
                    if ui.button(action).clicked() {
                        match self.mode {
                            Mode::Open => {
                                if let Some(i) = self.selected {
                                    let e = &self.entries[i];
                                    if e.is_dir {
                                        go_dir = Some(e.path.clone());
                                    } else {
                                        chosen = Some(e.path.clone());
                                    }
                                } else {
                                    self.error = "Pick a file from the list first.".into();
                                }
                            }
                            Mode::Save => {
                                let name = self.file_name.trim();
                                if name.is_empty() {
                                    self.error = "Give the file a name.".into();
                                } else {
                                    chosen = Some(self.dir.join(name));
                                }
                            }
                        }
                    }
                    if ui.button("Cancel").clicked() {
                        self.open = false;
                    }
                    if ui
                        .button("Use the system dialog…")
                        .on_hover_text(
                            "The desktop's own chooser. It can take a few seconds to appear.",
                        )
                        .clicked()
                    {
                        use_system = true;
                    }
                });
            });

        if let Some(d) = go_dir {
            self.go_to(d);
        }
        if !keep_open {
            self.open = false;
        }
        if use_system {
            self.open = false;
            return Some(PathBuf::from(SYSTEM_DIALOG_MARKER));
        }
        if chosen.is_some() {
            self.open = false;
        }
        chosen
    }
}

/// Returned instead of a real path when the person asks for the system dialog.
pub const SYSTEM_DIALOG_MARKER: &str = "\u{0}use-system-dialog";

pub fn is_system_dialog_request(p: &Path) -> bool {
    p.as_os_str() == SYSTEM_DIALOG_MARKER
}

fn shellish(s: &str) -> String {
    let s = s.trim();
    if let Some(rest) = s.strip_prefix('~') {
        return format!("{}{}", dirs_home().to_string_lossy(), rest);
    }
    s.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn home_shorthand_expands() {
        let home = dirs_home().to_string_lossy().into_owned();
        assert_eq!(shellish("~/Documents"), format!("{home}/Documents"));
        assert_eq!(shellish(" x "), "x");
    }

    #[test]
    fn listing_a_crowded_folder_is_quick() {
        // a folder with plenty in it, wherever this test is running
        let big = if cfg!(windows) {
            PathBuf::from("C:\\Windows\\System32")
        } else {
            PathBuf::from("/usr/bin")
        };
        if !big.is_dir() {
            return;
        }
        let mut b = FileBrowser::default();
        b.go_to(big);
        let t = std::time::Instant::now();
        b.ensure_loaded();
        let ms = t.elapsed().as_millis();
        assert!(b.entries.len() > 50, "expected a crowded folder");
        assert!(ms < 1500, "listing took {ms} ms");
    }

    #[test]
    #[cfg(all(unix, not(target_os = "macos")))]
    fn the_last_folder_is_remembered() {
        let tmp = std::env::temp_dir().join(format!("plasmid-studio-test-{}", std::process::id()));
        let folder = tmp.join("sequences");
        std::fs::create_dir_all(&folder).unwrap();
        std::env::set_var("XDG_CONFIG_HOME", tmp.join("config"));
        remember_folder(&folder);
        assert_eq!(last_folder(), Some(folder.clone()));
        // a folder that has gone away is not offered again
        std::fs::remove_dir_all(&folder).unwrap();
        assert_eq!(last_folder(), None);
        std::fs::remove_dir_all(&tmp).ok();
        std::env::remove_var("XDG_CONFIG_HOME");
    }

    #[test]
    fn sizes_read_sensibly() {
        assert_eq!(pretty_size(512), "512 B");
        assert_eq!(pretty_size(2048), "2.0 kB");
        assert_eq!(pretty_size(5 * 1024 * 1024), "5.0 MB");
    }

    #[test]
    fn the_filter_keeps_folders_and_known_files() {
        let mut b = FileBrowser::default();
        b.entries = vec![
            Entry { name: "sub".into(), path: "/x/sub".into(), is_dir: true, size: 0, modified: None },
            Entry { name: "a.dna".into(), path: "/x/a.dna".into(), is_dir: false, size: 1, modified: None },
            Entry { name: "b.GB".into(), path: "/x/b.GB".into(), is_dir: false, size: 1, modified: None },
            Entry { name: "c.pdf".into(), path: "/x/c.pdf".into(), is_dir: false, size: 1, modified: None },
            Entry { name: ".hidden.fa".into(), path: "/x/.hidden.fa".into(), is_dir: false, size: 1, modified: None },
        ];
        b.only_sequences = true;
        b.show_hidden = false;
        assert_eq!(b.visible(), vec![0, 1, 2]);
        b.show_hidden = true;
        assert_eq!(b.visible(), vec![0, 1, 2, 4]);
        b.only_sequences = false;
        assert_eq!(b.visible().len(), 5);
    }
}
