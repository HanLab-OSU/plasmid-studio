//! Restriction enzymes, digests and fragment maths.
//!
//! The enzyme list itself is the whole public restriction enzyme database,
//! written out into `enzyme_catalogue.rs`; this file holds the types, the
//! lookups and the cutting maths.

use std::collections::HashMap;
use std::sync::OnceLock;

use crate::bio::{find_sites, Dna};

#[derive(Clone, Copy, Debug)]
pub struct Enzyme {
    pub name: &'static str,
    /// Recognition site, IUPAC codes allowed.
    pub site: &'static str,
    /// Cut offset in the top strand, measured from the start of the site.
    pub cut_top: i32,
    /// Cut offset in the bottom strand, measured from the start of the site.
    pub cut_bottom: i32,
    /// What kind of end the cut leaves.
    pub overhang: Overhang,
    /// True for the everyday working set, so the tables can start small and
    /// still reach the rest of the database on request.
    pub common: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Overhang {
    FivePrime,
    ThreePrime,
    Blunt,
}

impl Overhang {
    pub fn label(&self) -> &'static str {
        match self {
            Overhang::FivePrime => "5' overhang",
            Overhang::ThreePrime => "3' overhang",
            Overhang::Blunt => "blunt",
        }
    }
}

impl Enzyme {
    pub fn overhang_len(&self) -> i32 {
        (self.cut_bottom - self.cut_top).abs()
    }
    /// Display form with the cut marked, e.g. G^AATTC.
    pub fn display_site(&self) -> String {
        let mut s = String::new();
        for (i, c) in self.site.chars().enumerate() {
            if i as i32 == self.cut_top {
                s.push('^');
            }
            s.push(c);
        }
        if self.cut_top >= self.site.len() as i32 {
            s.push_str(&format!("({}/{})", self.cut_top, self.cut_bottom));
        }
        s
    }
    pub fn is_palindromic(&self) -> bool {
        let rc = crate::bio::reverse_complement(self.site);
        rc == self.site
    }
    /// How far from the site the enzyme cuts, which matters for the rare
    /// enzymes that bite some way away from what they recognise.
    pub fn cuts_away(&self) -> bool {
        let n = self.site.len() as i32;
        self.cut_top < 0 || self.cut_bottom < 0 || self.cut_top > n || self.cut_bottom > n
    }
    /// Reads only one or two letters, so it cuts at nearly every base: worth
    /// listing, useless as a map marker.
    pub fn is_fussy(&self) -> bool {
        self.site.chars().filter(|c| "ACGT".contains(*c)).count() < 3
    }
}

/// The whole database: every enzyme in it that has a known recognition site
/// and a known cut position.
#[path = "enzyme_catalogue.rs"]
mod catalogue;

pub use catalogue::{ENZYMES, SOURCE};

/// How many catalogue names were left out of the table because the database
/// gives no usable cut position for them.
pub const SKIPPED_NAMES: usize = catalogue::SKIPPED;

/// How many enzymes there are, and how many of those are the everyday set.
pub fn counts() -> (usize, usize) {
    (
        ENZYMES.len(),
        ENZYMES.iter().filter(|e| e.common).count(),
    )
}

/// Name -> enzyme, built once. Keyed in lower case so a name typed by hand
/// still finds its enzyme.
fn index() -> &'static HashMap<String, &'static Enzyme> {
    static IDX: OnceLock<HashMap<String, &'static Enzyme>> = OnceLock::new();
    IDX.get_or_init(|| {
        let mut m: HashMap<String, &'static Enzyme> = HashMap::with_capacity(ENZYMES.len());
        for e in ENZYMES {
            // the first spelling wins, as in the database's own order
            m.entry(e.name.to_ascii_lowercase()).or_insert(e);
        }
        m
    })
}

pub fn by_name(name: &str) -> Option<&'static Enzyme> {
    index().get(&name.trim().to_ascii_lowercase()).copied()
}

/// Enzymes in the database that read exactly the same letters — other names
/// for the same recognition site. Built once, keyed by site.
fn site_index() -> &'static HashMap<String, Vec<&'static Enzyme>> {
    static IDX: OnceLock<HashMap<String, Vec<&'static Enzyme>>> = OnceLock::new();
    IDX.get_or_init(|| {
        let mut m: HashMap<String, Vec<&'static Enzyme>> = HashMap::new();
        for e in ENZYMES {
            m.entry(e.site.to_string()).or_default().push(e);
        }
        m
    })
}

/// Other enzymes that read the same letters as `name`.
pub fn shares_site(name: &str) -> Vec<&'static Enzyme> {
    let Some(e) = by_name(name) else {
        return Vec::new();
    };
    site_index()
        .get(e.site)
        .map(|v| v.iter().copied().filter(|o| o.name != e.name).collect())
        .unwrap_or_default()
}

/// The everyday working set, in name order.
pub fn everyday() -> Vec<&'static Enzyme> {
    ENZYMES.iter().filter(|e| e.common).collect()
}

/// Every enzyme, in name order.
pub fn all() -> Vec<&'static Enzyme> {
    ENZYMES.iter().collect()
}

/// Enzymes whose name or recognition site contains `what`, case insensitive.
/// An empty `what` gives the whole list.
pub fn matching(what: &str, only_common: bool) -> Vec<&'static Enzyme> {
    let w = what.trim().to_ascii_uppercase();
    ENZYMES
        .iter()
        .filter(|e| !only_common || e.common)
        .filter(|e| {
            w.is_empty()
                || e.name.to_ascii_uppercase().contains(&w)
                || e.site.contains(&w)
        })
        .collect()
}

#[derive(Clone, Debug)]
pub struct Site {
    pub enzyme: &'static Enzyme,
    /// Start of the recognition sequence (0-based).
    pub pos: usize,
    /// Top-strand cut coordinate (0-based, between pos-1 and pos).
    pub cut: usize,
    pub strand: i8,
}

/// All sites for the chosen enzymes.
pub fn digest_sites(d: &Dna, enzymes: &[&'static Enzyme]) -> Vec<Site> {
    let n = d.len();
    let mut out = Vec::new();
    if n == 0 {
        return out;
    }
    for e in enzymes {
        // an enzyme with a site longer than the molecule can never find it
        if e.site.len() > n && !d.circular {
            continue;
        }
        let mut hits: Vec<(usize, i8)> = find_sites(&d.seq, e.site, d.circular)
            .into_iter()
            .map(|p| (p, 1i8))
            .collect();
        if !e.is_palindromic() {
            let rc = crate::bio::reverse_complement(e.site);
            for p in find_sites(&d.seq, &rc, d.circular) {
                hits.push((p, -1));
            }
        }
        for (p, strand) in hits {
            let cut = if strand > 0 {
                (p as i32 + e.cut_top).rem_euclid(n as i32) as usize
            } else {
                // reverse-strand site: cut mirrored across the site
                let site_len = e.site.len() as i32;
                (p as i32 + site_len - e.cut_top).rem_euclid(n as i32) as usize
            };
            out.push(Site {
                enzyme: e,
                pos: p,
                cut,
                strand,
            });
        }
    }
    out.sort_by_key(|s| (s.cut, s.enzyme.name));
    out.dedup_by(|a, b| a.cut == b.cut && a.enzyme.name == b.enzyme.name);
    out
}

/// Every site in the molecule, from the whole database. A handful of entries
/// in the database read one or two letters and cut some way away from what
/// they read; those are left out of the automatic scan, because they would
/// mark a cut at nearly every base. They are still listed in the table.
pub fn digest_all(d: &Dna) -> Vec<Site> {
    digest_sites(d, &all().into_iter().filter(|e| !e.is_fussy()).collect::<Vec<_>>())
}

#[derive(Clone, Debug)]
pub struct Fragment {
    pub start: usize,
    pub end: usize,
    pub len: usize,
    pub left_enzyme: String,
    pub right_enzyme: String,
}

/// Fragments produced by cutting at the given sites.
pub fn fragments(d: &Dna, sites: &[Site]) -> Vec<Fragment> {
    let n = d.len();
    let mut cuts: Vec<(usize, String)> = sites
        .iter()
        .map(|s| (s.cut, s.enzyme.name.to_string()))
        .collect();
    cuts.sort_by_key(|c| c.0);
    cuts.dedup_by_key(|c| c.0);
    let mut out = Vec::new();
    if n == 0 {
        return out;
    }
    if cuts.is_empty() {
        out.push(Fragment {
            start: 0,
            end: n,
            len: n,
            left_enzyme: if d.circular { "uncut".into() } else { "end".into() },
            right_enzyme: if d.circular { "uncut".into() } else { "end".into() },
        });
    } else if d.circular {
        let mut prev = cuts[0].0;
        let mut prev_e = cuts[0].1.clone();
        for (c, e) in cuts.iter().skip(1) {
            out.push(Fragment {
                start: prev,
                end: *c,
                len: c.saturating_sub(prev),
                left_enzyme: prev_e.clone(),
                right_enzyme: e.clone(),
            });
            prev = *c;
            prev_e = e.clone();
        }
        out.push(Fragment {
            start: prev,
            end: cuts[0].0 + n,
            len: cuts[0].0 + n - prev,
            left_enzyme: prev_e,
            right_enzyme: cuts[0].1.clone(),
        });
    } else {
        let mut prev = 0usize;
        let mut prev_e = String::from("end");
        for (c, e) in &cuts {
            out.push(Fragment {
                start: prev,
                end: *c,
                len: c.saturating_sub(prev),
                left_enzyme: prev_e.clone(),
                right_enzyme: e.clone(),
            });
            prev = *c;
            prev_e = e.clone();
        }
        out.push(Fragment {
            start: prev,
            end: n,
            len: n - prev,
            left_enzyme: prev_e,
            right_enzyme: "end".into(),
        });
    }
    out.retain(|f| f.len > 0);
    out
}

/// Standard-looking size ladders for the gel view.
pub fn ladder(name: &str) -> Vec<usize> {
    match name {
        "100 bp" => vec![100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1500],
        "1 kb plus" => vec![
            100, 200, 300, 400, 500, 650, 850, 1000, 1650, 2000, 3000, 4000, 5000, 6000, 8000,
            10000, 12000,
        ],
        _ => vec![
            250, 500, 750, 1000, 1500, 2000, 2500, 3000, 4000, 5000, 6000, 8000, 10000,
        ],
    }
}

pub const LADDERS: &[&str] = &["1 kb", "1 kb plus", "100 bp"];

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bio::demo_plasmid;

    #[test]
    fn the_database_is_loaded() {
        let (total, everyday) = counts();
        assert!(total > 700, "the whole database should be in here");
        assert!(everyday > 60 && everyday < total);
        // every entry has a site and a sane cut
        for e in ENZYMES {
            assert!(!e.site.is_empty(), "{} has no site", e.name);
            assert!(!e.name.is_empty());
        }
    }

    #[test]
    fn every_entry_is_usable() {
        // no duplicate names, and the end type agrees with the cut offsets
        let mut names: std::collections::BTreeSet<&str> = std::collections::BTreeSet::new();
        for e in ENZYMES {
            assert!(names.insert(e.name), "{} listed twice", e.name);
            let gap = (e.cut_bottom - e.cut_top).abs();
            match e.overhang {
                Overhang::Blunt => assert_eq!(gap, 0, "{} is not blunt", e.name),
                _ => assert!(gap > 0, "{} has no overhang but is not blunt", e.name),
            }
        }
    }

    #[test]
    fn the_old_hand_picked_set_is_all_still_here() {
        for n in [
            "EcoRI", "BamHI", "HindIII", "NotI", "KpnI", "PstI", "SmaI", "NheI", "XhoI", "BbsI",
            "BsaI", "BsmBI", "AgeI", "AscI", "PmeI", "SbfI", "EcoRV", "ClaI", "SacI", "SalI",
        ] {
            assert!(by_name(n).is_some(), "{n} went missing");
        }
    }

    #[test]
    fn cut_offsets_come_through_from_the_database() {
        // checked against the published values for these enzymes
        let e = by_name("EcoRI").unwrap();
        assert_eq!((e.site, e.cut_top, e.cut_bottom), ("GAATTC", 1, 5));
        assert_eq!(e.overhang, Overhang::FivePrime);
        let k = by_name("KpnI").unwrap();
        assert_eq!((k.site, k.cut_top, k.cut_bottom), ("GGTACC", 5, 1));
        assert_eq!(k.overhang, Overhang::ThreePrime);
        let s = by_name("SmaI").unwrap();
        assert_eq!((s.cut_top, s.cut_bottom), (3, 3));
        assert_eq!(s.overhang, Overhang::Blunt);
        // one that cuts away from what it reads
        let b = by_name("BsmAI").unwrap();
        assert_eq!((b.site, b.cut_top, b.cut_bottom), ("GTCTC", 6, 10));
        assert!(b.cuts_away());
        // type IIS enzymes bite a set distance beyond their site
        let f = by_name("FokI").unwrap();
        assert_eq!((f.site, f.cut_top, f.cut_bottom), ("GGATG", 14, 18));
        let bbs = by_name("BbsI").unwrap();
        assert_eq!((bbs.site, bbs.cut_top, bbs.cut_bottom), ("GAAGAC", 8, 12));
    }

    #[test]
    fn names_are_found_whatever_the_capitals() {
        assert_eq!(by_name("ecori").unwrap().name, "EcoRI");
        assert_eq!(by_name("  EcoRI ").unwrap().name, "EcoRI");
        assert!(by_name("EcoR1").is_none());
    }

    #[test]
    fn searching_covers_the_rare_names_too() {
        let rare = matching("BsmAI", true);
        assert!(rare.is_empty(), "not in the everyday set");
        let found = matching("BsmAI", false);
        assert_eq!(found.len(), 1);
        // searching by site finds every enzyme that reads the same letters
        let same = matching("GAATTC", false);
        assert!(same.iter().any(|e| e.name == "EcoRI"));
    }

    #[test]
    fn a_site_on_one_strand_only_is_still_found() {
        // BsmAI reads GTCTC, which is not its own mirror image, so the other
        // strand has to be searched too
        let mut d = demo_plasmid();
        d.circular = false;
        d.seq = "AAAAAGAGACCAAAAAAAAAGTCTCAAAAAAA".to_string();
        let sites = digest_sites(&d, &[by_name("BsmAI").unwrap()]);
        assert_eq!(sites.len(), 2, "one site on each strand");
        assert!(sites.iter().any(|s| s.strand > 0));
        assert!(sites.iter().any(|s| s.strand < 0));
    }

    #[test]
    fn an_enzyme_cutting_away_from_its_site_gives_a_fragment() {
        // BsaI reads GGTCTC and cuts 7 and 11 letters along, the trick used to
        // build DNA pieces to order
        let site = "GGTCTC";
        let seq = format!("AAAAAAAA{site}AAAAAAAACCCCCCCCC");
        let mut d = demo_plasmid();
        d.circular = false;
        d.seq = seq.clone();
        let sites = digest_sites(&d, &[by_name("BsaI").unwrap()]);
        assert_eq!(sites.len(), 1);
        let frags = fragments(&d, &sites);
        assert_eq!(frags.len(), 2);
        // the enzyme reads 6 letters and bites 1 letter past them, so the
        // first piece is 8 spare letters + 6 read + 1 = 15 long
        assert_eq!(sites[0].cut, 15);
        assert_eq!(frags[0].len, 15);
        assert_eq!(frags[0].len + frags[1].len, seq.len());
    }

    #[test]
    fn the_whole_database_is_searched_and_stays_fast() {
        let d = demo_plasmid();
        let t = std::time::Instant::now();
        let sites = digest_all(&d);
        let took = t.elapsed();
        // the demo plasmid has the usual suspects, from either strand
        let names: Vec<&str> = sites.iter().map(|s| s.enzyme.name).collect();
        assert!(names.contains(&"EcoRI"));
        assert!(names.contains(&"BamHI"));
        // enzymes that read a letter or two are listed but not scanned for,
        // or every other base would be marked as a cut
        assert!(by_name("AbaSI").is_some(), "still in the table");
        assert!(by_name("AbaSI").unwrap().is_fussy());
        assert!(!names.contains(&"AbaSI"), "but not scanned automatically");
        assert!(names.contains(&"RsaI"), "four-letter sites are scanned");
        assert!(
            took.as_millis() < 900,
            "searching {} enzymes took {:?} for {} bases",
            ENZYMES.len(),
            took,
            d.len()
        );
    }
}
