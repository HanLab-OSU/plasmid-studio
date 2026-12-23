//! Sequence model, file formats and molecular-biology calculations.

use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub enum FeatureKind {
    Cds,
    Gene,
    Promoter,
    Terminator,
    Rbs,
    Origin,
    PrimerBind,
    Misc,
}

impl FeatureKind {
    pub fn all() -> &'static [FeatureKind] {
        use FeatureKind::*;
        &[Cds, Gene, Promoter, Terminator, Rbs, Origin, PrimerBind, Misc]
    }
    pub fn label(&self) -> &'static str {
        match self {
            FeatureKind::Cds => "CDS",
            FeatureKind::Gene => "gene",
            FeatureKind::Promoter => "promoter",
            FeatureKind::Terminator => "terminator",
            FeatureKind::Rbs => "RBS",
            FeatureKind::Origin => "rep_origin",
            FeatureKind::PrimerBind => "primer_bind",
            FeatureKind::Misc => "misc_feature",
        }
    }
    pub fn from_label(s: &str) -> FeatureKind {
        match s {
            "CDS" => FeatureKind::Cds,
            "gene" => FeatureKind::Gene,
            "promoter" => FeatureKind::Promoter,
            "terminator" => FeatureKind::Terminator,
            "RBS" => FeatureKind::Rbs,
            "rep_origin" | "oriT" => FeatureKind::Origin,
            "primer_bind" => FeatureKind::PrimerBind,
            _ => FeatureKind::Misc,
        }
    }
    /// Default fill colour as (r, g, b).
    pub fn color(&self) -> (u8, u8, u8) {
        match self {
            FeatureKind::Cds => (120, 170, 220),
            FeatureKind::Gene => (150, 200, 150),
            FeatureKind::Promoter => (235, 190, 110),
            FeatureKind::Terminator => (210, 130, 130),
            FeatureKind::Rbs => (200, 170, 215),
            FeatureKind::Origin => (140, 205, 205),
            FeatureKind::PrimerBind => (180, 180, 185),
            FeatureKind::Misc => (195, 195, 160),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Segment {
    /// 0-based inclusive start.
    pub start: usize,
    /// 0-based exclusive end (may be < start on a circular molecule: wraps).
    pub end: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Feature {
    pub name: String,
    /// 0-based inclusive start.
    pub start: usize,
    /// 0-based exclusive end (may be < start on a circular molecule: wraps).
    pub end: usize,
    /// 1 = forward, -1 = reverse.
    pub strand: i8,
    pub kind: FeatureKind,
    pub note: String,
    pub color: (u8, u8, u8),
    /// The pieces this feature is made of, when it is split into separate
    /// stretches (a spliced gene, a feature with a gap in it). Empty means one
    /// piece running from `start` to `end`.
    #[serde(default)]
    pub parts: Vec<Segment>,
    /// Whether the drawing shows the arrow head at the reading end. Off gives
    /// a plain bar.
    #[serde(default = "default_arrow")]
    pub arrow: bool,
}

fn default_arrow() -> bool {
    true
}

impl Feature {
    pub fn new(name: &str, start: usize, end: usize, strand: i8, kind: FeatureKind) -> Self {
        Feature {
            name: name.to_string(),
            start,
            end,
            strand,
            kind,
            note: String::new(),
            color: kind.color(),
            parts: Vec::new(),
            arrow: true,
        }
    }
    /// The stretches this feature covers: one piece for an ordinary feature,
    /// several for a split one.
    pub fn segments(&self) -> Vec<Segment> {
        if self.parts.is_empty() {
            vec![Segment {
                start: self.start,
                end: self.end,
            }]
        } else {
            self.parts.clone()
        }
    }
    /// How many pieces the feature is made of.
    pub fn piece_count(&self) -> usize {
        self.segments().len()
    }
    /// Replace the pieces, keeping `start` and `end` in step with them. One
    /// piece that matches the whole range clears the split, so an ordinary
    /// feature stays simple.
    pub fn set_segments(&mut self, segs: &[Segment]) {
        let mut sorted: Vec<Segment> = segs.iter().filter(|s| s.end > s.start).cloned().collect();
        sorted.sort_by_key(|s| s.start);
        // pieces that touch or overlap become one
        let mut segs: Vec<Segment> = Vec::new();
        for s in sorted {
            match segs.last_mut() {
                Some(last) if s.start <= last.end => last.end = last.end.max(s.end),
                _ => segs.push(s),
            }
        }
        if segs.is_empty() {
            self.parts.clear();
            return;
        }
        self.start = segs.iter().map(|s| s.start).min().unwrap();
        self.end = segs.iter().map(|s| s.end).max().unwrap();
        if segs.len() == 1 && segs[0].start == self.start && segs[0].end == self.end {
            self.parts.clear();
        } else {
            self.parts = segs;
        }
    }
    /// The pieces laid out so that none of them runs past the end of the
    /// molecule: a piece that wraps comes back as two.
    pub fn pieces(&self, seq_len: usize) -> Vec<Segment> {
        let mut out: Vec<Segment> = Vec::new();
        for s in self.segments() {
            if s.end >= s.start {
                if s.end > s.start {
                    out.push(s);
                }
            } else if seq_len > 0 {
                if s.start < seq_len {
                    out.push(Segment {
                        start: s.start,
                        end: seq_len,
                    });
                }
                if s.end > 0 {
                    out.push(Segment { start: 0, end: s.end });
                }
            }
        }
        out.sort_by_key(|s| s.start);
        out
    }
    pub fn len(&self, seq_len: usize) -> usize {
        self.segments()
            .iter()
            .map(|s| {
                if s.end >= s.start {
                    s.end - s.start
                } else {
                    seq_len.saturating_sub(s.start) + s.end
                }
            })
            .sum()
    }
    /// Does this feature cover base index `i`?
    pub fn covers(&self, i: usize, seq_len: usize) -> bool {
        self.segments().iter().any(|s| {
            if s.end >= s.start {
                i >= s.start && i < s.end
            } else {
                (i >= s.start && i < seq_len) || i < s.end
            }
        })
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Primer {
    pub name: String,
    pub seq: String,
    pub note: String,
    /// 1 = reads with the top strand, -1 = with the bottom. The arrow on the
    /// map points the way it reads.
    #[serde(default = "default_strand")]
    pub strand: i8,
    #[serde(default = "default_primer_colour")]
    pub color: (u8, u8, u8),
}

fn default_strand() -> i8 {
    1
}
fn default_primer_colour() -> (u8, u8, u8) {
    PRIMER_RGB
}

/// The colour a new primer starts with; the map and the sequence view both
/// draw primers in it unless the primer has its own.
pub const PRIMER_RGB: (u8, u8, u8) = (126, 58, 176);

impl Default for Primer {
    fn default() -> Self {
        Primer {
            name: "Primer".into(),
            seq: String::new(),
            note: String::new(),
            strand: 1,
            color: PRIMER_RGB,
        }
    }
}

impl Primer {
    pub fn new(name: &str, seq: &str) -> Self {
        Primer {
            name: name.to_string(),
            seq: seq.to_string(),
            ..Default::default()
        }
    }
    pub fn reverse(name: &str, seq: &str) -> Self {
        Primer {
            strand: -1,
            ..Self::new(name, seq)
        }
    }
    /// Which way the primer reads, in words.
    pub fn direction_label(&self) -> &'static str {
        if self.strand < 0 {
            "reverse"
        } else {
            "forward"
        }
    }
    /// The sequence as written 5' to 3', or its mirror image if the direction
    /// was flipped in the editor.
    pub fn shown_seq(&self, flip: bool) -> String {
        if flip {
            crate::bio::reverse_complement(&self.seq)
        } else {
            self.seq.clone()
        }
    }
    /// Turn the primer round: it then reads the other strand and its letters
    /// are the mirror image, so it still covers the same stretch of template.
    pub fn flip_direction(&mut self) {
        self.strand = -self.strand;
        self.seq = crate::bio::reverse_complement(&self.seq);
    }
    /// Take the direction from where the letters actually anneal, so the
    /// primer and the arrow drawn for it always agree.
    pub fn sync_direction(&mut self, template: &str, circular: bool) {
        if let Some(b) = crate::tools::primer_binds(template, circular, &self.seq).first() {
            self.strand = b.strand;
        }
    }
    pub fn colour(&self) -> eframe::egui::Color32 {
        eframe::egui::Color32::from_rgb(self.color.0, self.color.1, self.color.2)
    }
}

/// What kind of sequence a molecule holds.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub enum SeqKind {
    Dna,
    Rna,
    Protein,
}

impl Default for SeqKind {
    fn default() -> Self {
        SeqKind::Dna
    }
}

impl SeqKind {
    pub fn all() -> &'static [SeqKind] {
        &[SeqKind::Dna, SeqKind::Rna, SeqKind::Protein]
    }
    pub fn label(&self) -> &'static str {
        match self {
            SeqKind::Dna => "DNA",
            SeqKind::Rna => "RNA",
            SeqKind::Protein => "Protein",
        }
    }
    pub fn unit(&self) -> &'static str {
        match self {
            SeqKind::Protein => "aa",
            _ => "bp",
        }
    }
    pub fn is_nucleic(&self) -> bool {
        !matches!(self, SeqKind::Protein)
    }
    /// Letters this kind accepts when typing or pasting.
    pub fn alphabet(&self) -> &'static str {
        match self {
            SeqKind::Dna => "ACGTNRYKMSWBDHV",
            SeqKind::Rna => "ACGUNRYKMSWBDHV",
            SeqKind::Protein => "ACDEFGHIKLMNPQRSTVWYBZXU*",
        }
    }
    pub fn accepts(&self, c: char) -> bool {
        self.alphabet().contains(c.to_ascii_uppercase())
    }
    /// Keep only the letters this kind allows, upper-cased.
    pub fn clean(&self, input: &str) -> String {
        input
            .chars()
            .map(|c| c.to_ascii_uppercase())
            .filter(|c| self.accepts(*c))
            .collect()
    }
}

/// Guess whether pasted text is protein or nucleic acid.
pub fn detect_kind(seq: &str) -> SeqKind {
    let letters: Vec<char> = seq
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .map(|c| c.to_ascii_uppercase())
        .collect();
    if letters.is_empty() {
        return SeqKind::Dna;
    }
    let acgtun = letters
        .iter()
        .filter(|c| matches!(c, 'A' | 'C' | 'G' | 'T' | 'U' | 'N'))
        .count();
    if acgtun * 10 < letters.len() * 9 {
        return SeqKind::Protein;
    }
    let u = letters.iter().filter(|c| **c == 'U').count();
    let t = letters.iter().filter(|c| **c == 'T').count();
    if u > t {
        SeqKind::Rna
    } else {
        SeqKind::Dna
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Dna {
    pub name: String,
    pub seq: String,
    pub circular: bool,
    pub features: Vec<Feature>,
    pub primers: Vec<Primer>,
    pub description: String,
    #[serde(default)]
    pub kind: SeqKind,
}

impl Default for Dna {
    fn default() -> Self {
        Dna {
            name: "Untitled".into(),
            seq: String::new(),
            circular: false,
            features: Vec::new(),
            primers: Vec::new(),
            description: String::new(),
            kind: SeqKind::Dna,
        }
    }
}

impl Dna {
    pub fn len(&self) -> usize {
        self.seq.len()
    }
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }
    pub fn bases(&self) -> &[u8] {
        self.seq.as_bytes()
    }
    pub fn gc_percent(&self) -> f32 {
        gc_percent(&self.seq)
    }
    /// Sequence between start..end, wrapping on circular molecules.
    pub fn sub(&self, start: usize, end: usize) -> String {
        let b = self.seq.as_bytes();
        if b.is_empty() {
            return String::new();
        }
        let n = b.len();
        let mut out = String::new();
        if end >= start {
            for i in start..end.min(n) {
                out.push(b[i] as char);
            }
        } else {
            for i in start..n {
                out.push(b[i] as char);
            }
            for i in 0..end.min(n) {
                out.push(b[i] as char);
            }
        }
        out
    }
    pub fn molecular_weight_kda(&self) -> f64 {
        match self.kind {
            // ~650 Da per base pair for dsDNA, ~340 Da per base for single stranded RNA.
            SeqKind::Dna => self.len() as f64 * 650.0 / 1000.0,
            SeqKind::Rna => self.len() as f64 * 340.0 / 1000.0,
            SeqKind::Protein => protein_mw_kda(&self.seq),
        }
    }
    pub fn unit(&self) -> &'static str {
        self.kind.unit()
    }
    /// Keep only letters valid for this molecule's kind.
    pub fn clean(&self, text: &str) -> String {
        self.kind.clean(text)
    }
    /// The letters a feature covers, joined across its pieces in order.
    pub fn feature_letters(&self, f: &Feature) -> String {
        let n = self.len();
        let mut out = String::new();
        let mut pieces = f.pieces(n);
        // a feature that runs past the end of a round molecule is read from
        // its own start, so the piece sitting there comes first
        pieces.sort_by_key(|p| {
            if p.start >= f.start {
                (0, p.start)
            } else {
                (1, p.start)
            }
        });
        for pc in pieces {
            out.push_str(&self.sub(pc.start, pc.end));
        }
        out
    }
}

pub fn clean_dna(input: &str) -> String {
    input
        .chars()
        .filter(|c| c.is_ascii_alphabetic())
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

pub fn gc_percent(seq: &str) -> f32 {
    if seq.is_empty() {
        return 0.0;
    }
    let gc = seq
        .bytes()
        .filter(|b| matches!(b.to_ascii_uppercase(), b'G' | b'C' | b'S'))
        .count();
    gc as f32 * 100.0 / seq.len() as f32
}

pub fn complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'U' => b'A',
        b'G' => b'C',
        b'C' => b'G',
        b'R' => b'Y',
        b'Y' => b'R',
        b'S' => b'S',
        b'W' => b'W',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        _ => b'N',
    }
}

pub fn reverse_complement(seq: &str) -> String {
    seq.bytes().rev().map(|b| complement(b) as char).collect()
}

pub fn codon_to_aa(codon: &[u8]) -> char {
    if codon.len() < 3 {
        return 'X';
    }
    let c: Vec<u8> = codon
        .iter()
        .map(|b| {
            let u = b.to_ascii_uppercase();
            if u == b'U' {
                b'T'
            } else {
                u
            }
        })
        .collect();
    let key = [c[0], c[1], c[2]];
    const TABLE: &[(&[u8; 3], char)] = &[
        (b"TTT", 'F'), (b"TTC", 'F'), (b"TTA", 'L'), (b"TTG", 'L'),
        (b"CTT", 'L'), (b"CTC", 'L'), (b"CTA", 'L'), (b"CTG", 'L'),
        (b"ATT", 'I'), (b"ATC", 'I'), (b"ATA", 'I'), (b"ATG", 'M'),
        (b"GTT", 'V'), (b"GTC", 'V'), (b"GTA", 'V'), (b"GTG", 'V'),
        (b"TCT", 'S'), (b"TCC", 'S'), (b"TCA", 'S'), (b"TCG", 'S'),
        (b"CCT", 'P'), (b"CCC", 'P'), (b"CCA", 'P'), (b"CCG", 'P'),
        (b"ACT", 'T'), (b"ACC", 'T'), (b"ACA", 'T'), (b"ACG", 'T'),
        (b"GCT", 'A'), (b"GCC", 'A'), (b"GCA", 'A'), (b"GCG", 'A'),
        (b"TAT", 'Y'), (b"TAC", 'Y'), (b"TAA", '*'), (b"TAG", '*'),
        (b"CAT", 'H'), (b"CAC", 'H'), (b"CAA", 'Q'), (b"CAG", 'Q'),
        (b"AAT", 'N'), (b"AAC", 'N'), (b"AAA", 'K'), (b"AAG", 'K'),
        (b"GAT", 'D'), (b"GAC", 'D'), (b"GAA", 'E'), (b"GAG", 'E'),
        (b"TGT", 'C'), (b"TGC", 'C'), (b"TGA", '*'), (b"TGG", 'W'),
        (b"CGT", 'R'), (b"CGC", 'R'), (b"CGA", 'R'), (b"CGG", 'R'),
        (b"AGT", 'S'), (b"AGC", 'S'), (b"AGA", 'R'), (b"AGG", 'R'),
        (b"GGT", 'G'), (b"GGC", 'G'), (b"GGA", 'G'), (b"GGG", 'G'),
    ];
    for (k, aa) in TABLE {
        if **k == key {
            return *aa;
        }
    }
    'X'
}

pub fn translate(seq: &str) -> String {
    let b = seq.as_bytes();
    let mut out = String::new();
    let mut i = 0;
    while i + 3 <= b.len() {
        out.push(codon_to_aa(&b[i..i + 3]));
        i += 3;
    }
    out
}

/// Amino-acid three letter code, for the protein view.
pub fn aa3(c: char) -> &'static str {
    match c {
        'A' => "Ala", 'R' => "Arg", 'N' => "Asn", 'D' => "Asp", 'C' => "Cys",
        'Q' => "Gln", 'E' => "Glu", 'G' => "Gly", 'H' => "His", 'I' => "Ile",
        'L' => "Leu", 'K' => "Lys", 'M' => "Met", 'F' => "Phe", 'P' => "Pro",
        'S' => "Ser", 'T' => "Thr", 'W' => "Trp", 'Y' => "Tyr", 'V' => "Val",
        '*' => "***",
        _ => "Xaa",
    }
}

/// Average residue masses (Da) for a quick protein weight.
pub fn protein_mw_kda(prot: &str) -> f64 {
    let mass = |c: char| -> f64 {
        match c {
            'A' => 71.08, 'R' => 156.19, 'N' => 114.10, 'D' => 115.09, 'C' => 103.14,
            'Q' => 128.13, 'E' => 129.12, 'G' => 57.05, 'H' => 137.14, 'I' => 113.16,
            'L' => 113.16, 'K' => 128.17, 'M' => 131.19, 'F' => 147.18, 'P' => 97.12,
            'S' => 87.08, 'T' => 101.10, 'W' => 186.21, 'Y' => 163.18, 'V' => 99.13,
            _ => 0.0,
        }
    };
    let sum: f64 = prot.chars().filter(|c| *c != '*').map(mass).sum();
    if sum == 0.0 {
        0.0
    } else {
        (sum + 18.02) / 1000.0
    }
}

/// Melting temperature: Wallace rule for short oligos, GC formula above 13 nt.
pub fn tm(seq: &str) -> f32 {
    let s = clean_dna(seq);
    let n = s.len();
    if n == 0 {
        return 0.0;
    }
    let gc = s
        .bytes()
        .filter(|b| matches!(b, b'G' | b'C'))
        .count() as f32;
    if n < 14 {
        let at = n as f32 - gc;
        2.0 * at + 4.0 * gc
    } else {
        64.9 + 41.0 * (gc - 16.4) / n as f32
    }
}

#[derive(Clone, Debug)]
pub struct Orf {
    pub start: usize,
    pub end: usize,
    pub strand: i8,
    pub frame: i8,
    pub aa_len: usize,
}

/// Open reading frames: ATG .. stop, on both strands.
pub fn find_orfs(seq: &str, circular: bool, min_aa: usize) -> Vec<Orf> {
    let mut out = Vec::new();
    let fwd = if circular {
        format!("{}{}", seq, &seq[..seq.len().min(3000)])
    } else {
        seq.to_string()
    };
    let n = seq.len();
    scan_orfs(fwd.as_bytes(), n, 1, min_aa, &mut out);
    let rc = reverse_complement(&fwd);
    let mut rev = Vec::new();
    scan_orfs(rc.as_bytes(), n, -1, min_aa, &mut rev);
    let total = rc.len();
    for o in rev {
        // map back to forward coordinates
        let start = (total - o.end) % n.max(1);
        let end = (total - o.start) % n.max(1);
        out.push(Orf {
            start,
            end,
            strand: -1,
            frame: o.frame,
            aa_len: o.aa_len,
        });
    }
    out.sort_by_key(|o| std::cmp::Reverse(o.aa_len));
    out.truncate(400);
    out
}

fn scan_orfs(b: &[u8], real_len: usize, strand: i8, min_aa: usize, out: &mut Vec<Orf>) {
    if real_len == 0 {
        return;
    }
    for frame in 0..3usize {
        let mut i = frame;
        let mut start: Option<usize> = None;
        while i + 3 <= b.len() {
            let aa = codon_to_aa(&b[i..i + 3]);
            if start.is_none() && aa == 'M' {
                if i < real_len {
                    start = Some(i);
                }
            } else if let Some(s) = start {
                if aa == '*' {
                    let aa_len = (i - s) / 3;
                    if aa_len >= min_aa {
                        out.push(Orf {
                            start: s,
                            end: i + 3,
                            strand,
                            frame: (frame as i8 + 1) * strand.signum(),
                            aa_len,
                        });
                    }
                    start = None;
                }
            }
            i += 3;
        }
    }
}

/// IUPAC-aware base match (pattern base vs sequence base).
pub fn iupac_match(pat: u8, base: u8) -> bool {
    let p = pat.to_ascii_uppercase();
    let b = base.to_ascii_uppercase();
    let set: &[u8] = match p {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'S' => b"GC",
        b'W' => b"AT",
        b'K' => b"GT",
        b'M' => b"AC",
        b'B' => b"CGT",
        b'D' => b"AGT",
        b'H' => b"ACT",
        b'V' => b"ACG",
        _ => b"ACGT",
    };
    set.contains(&b)
}

/// All positions where `pattern` matches, with wrap-around on circular
/// molecules. Letters may be IUPAC codes: R means A or G, N any base, and so
/// on, which is how the enzyme database writes many of its sites.
pub fn find_sites(seq: &str, pattern: &str, circular: bool) -> Vec<usize> {
    let b = seq.as_bytes();
    let p = pattern.as_bytes();
    let n = b.len();
    let mut hits = Vec::new();
    if n == 0 || p.is_empty() {
        return hits;
    }
    if p.len() > n && !circular {
        return hits;
    }
    let last = if circular { n } else { n + 1 - p.len() };
    'outer: for start in 0..last {
        for (k, &pc) in p.iter().enumerate() {
            let bc = b[(start + k) % n];
            if !iupac_match(pc, bc) {
                continue 'outer;
            }
        }
        hits.push(start);
    }
    hits
}

// ---------------------------------------------------------------- file formats

pub fn parse_fasta(text: &str) -> Vec<Dna> {
    let mut out = Vec::new();
    let mut cur: Option<Dna> = None;
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            if let Some(d) = cur.take() {
                out.push(d);
            }
            let mut d = Dna::default();
            let h = h.trim();
            d.name = h.split_whitespace().next().unwrap_or("Sequence").to_string();
            d.description = h.to_string();
            cur = Some(d);
        } else if let Some(d) = cur.as_mut() {
            d.seq.push_str(&clean_dna(line));
        }
    }
    if let Some(d) = cur {
        out.push(d);
    }
    for d in out.iter_mut() {
        d.kind = detect_kind(&d.seq);
    }
    out
}

pub fn write_fasta(d: &Dna) -> String {
    let mut s = format!(">{} {} {}\n", d.name, d.len(), d.unit());
    for chunk in d.seq.as_bytes().chunks(70) {
        s.push_str(std::str::from_utf8(chunk).unwrap_or(""));
        s.push('\n');
    }
    s
}

/// A pragmatic GenBank flat-file reader: LOCUS, DEFINITION, FEATURES, ORIGIN.
pub fn parse_genbank(text: &str) -> Vec<Dna> {
    let mut out = Vec::new();
    for record in text.split("//\n") {
        if record.trim().is_empty() {
            continue;
        }
        let mut d = Dna::default();
        let mut in_features = false;
        let mut in_origin = false;
        let mut pending: Option<Feature> = None;
        for line in record.lines() {
            if line.starts_with("LOCUS") {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() > 1 {
                    d.name = parts[1].to_string();
                }
                if line.contains("circular") {
                    d.circular = true;
                }
                if line.contains(" RNA") {
                    d.kind = SeqKind::Rna;
                } else if line.contains(" aa") || line.contains(" PRT") {
                    d.kind = SeqKind::Protein;
                }
                in_features = false;
                in_origin = false;
            } else if line.starts_with("DEFINITION") {
                d.description = line[10..].trim().to_string();
            } else if line.starts_with("COMMENT") {
                let rest = line[7..].trim();
                if let Some(p) = rest.strip_prefix("primer ") {
                    let mut it = p.split_whitespace();
                    if let (Some(name), Some(seq)) = (it.next(), it.next()) {
                        d.primers.push(Primer {
                            name: name.replace('_', " "),
                            seq: clean_dna(seq),
                            note: String::new(),
                            ..Default::default()
                        });
                    }
                }
            } else if line.starts_with("FEATURES") {
                in_features = true;
            } else if line.starts_with("ORIGIN") {
                if let Some(f) = pending.take() {
                    d.features.push(f);
                }
                in_features = false;
                in_origin = true;
            } else if in_origin {
                d.seq.push_str(&clean_dna(line));
            } else if in_features {
                if line.len() > 21 && !line.starts_with("     /") && line.starts_with("     ") && !line[5..6].eq(" ")
                {
                    if let Some(f) = pending.take() {
                        d.features.push(f);
                    }
                    let key = line[5..21].trim().to_string();
                    let loc = line[21..].trim().to_string();
                    if let Some((start, end, strand, parts)) = parse_location(&loc) {
                        let kind = FeatureKind::from_label(&key);
                        let mut f = Feature::new(&key, start, end, strand, kind);
                        f.name = key;
                        f.parts = parts;
                        pending = Some(f);
                    }
                } else if let Some(f) = pending.as_mut() {
                    let t = line.trim();
                    if let Some(v) = t.strip_prefix("/arrow=") {
                        let v = v.trim_matches('"').to_ascii_lowercase();
                        f.arrow = !(v == "no" || v == "false" || v == "0");
                    }
                    for key in ["/label=", "/gene=", "/product=", "/note="] {
                        if let Some(v) = t.strip_prefix(key) {
                            let v = v.trim_matches('"').to_string();
                            if key == "/note=" {
                                f.note = v;
                            } else if f.name == f.kind.label() || f.name.is_empty() {
                                f.name = v;
                            }
                            break;
                        }
                    }
                }
            }
        }
        if let Some(f) = pending {
            d.features.push(f);
        }
        if !d.seq.is_empty() {
            if d.kind == SeqKind::Dna {
                d.kind = detect_kind(&d.seq);
            }
            out.push(d);
        }
    }
    out
}

fn parse_location(loc: &str) -> Option<(usize, usize, i8, Vec<Segment>)> {
    let mut strand = 1i8;
    let mut s = loc.trim().to_string();
    if s.starts_with("complement(") {
        strand = -1;
        s = s.trim_start_matches("complement(").trim_end_matches(')').to_string();
    }
    // a joined location is one feature made of several stretches; the pieces
    // are kept so the split survives a file round trip
    let ranges: Vec<&str> = if let Some(inner) = s
        .strip_prefix("join(")
        .map(|x| x.trim_end_matches(')'))
    {
        inner.split(',').collect()
    } else {
        vec![s.as_str()]
    };
    let mut pieces: Vec<Segment> = Vec::new();
    for r in ranges {
        let r = r.replace('<', "").replace('>', "");
        let (a, b) = if let Some((a, b)) = r.split_once("..") {
            (a.trim(), b.trim())
        } else {
            (r.trim(), r.trim())
        };
        let a: usize = a.parse().ok()?;
        let b: usize = b.parse().ok()?;
        pieces.push(Segment {
            start: a.saturating_sub(1),
            end: b,
        });
    }
    let first = pieces.first()?.start;
    let last = pieces.iter().map(|p| p.end).max()?;
    if pieces.len() == 1 {
        pieces.clear();
    }
    Some((first, last, strand, pieces))
}

pub fn write_genbank(d: &Dna) -> String {
    let mut s = String::new();
    s.push_str(&format!(
        "LOCUS       {:<16} {} {}    {:<7} {}\n",
        d.name,
        d.len(),
        d.unit(),
        match d.kind {
            SeqKind::Dna => "DNA",
            SeqKind::Rna => "RNA",
            SeqKind::Protein => "PRT",
        },
        if d.circular { "circular" } else { "linear  " }
    ));
    s.push_str(&format!(
        "DEFINITION  {}\n",
        if d.description.is_empty() { &d.name } else { &d.description }
    ));
    for p in &d.primers {
        s.push_str(&format!("COMMENT     primer {} {}\n", p.name.replace(' ', "_"), p.seq));
    }
    s.push_str("FEATURES             Location/Qualifiers\n");
    for f in &d.features {
        let pieces = f.pieces(d.len());
        let one = |p: &Segment| format!("{}..{}", p.start + 1, p.end);
        let body = if pieces.len() > 1 {
            format!(
                "join({})",
                pieces.iter().map(one).collect::<Vec<_>>().join(",")
            )
        } else {
            pieces.first().map(one).unwrap_or_else(|| format!("{}..{}", f.start + 1, f.end))
        };
        let loc = if f.strand < 0 {
            format!("complement({})", body)
        } else {
            body
        };
        s.push_str(&format!("     {:<16}{}\n", f.kind.label(), loc));
        s.push_str(&format!("                     /label=\"{}\"\n", f.name));
        if !f.arrow {
            s.push_str("                     /arrow=no\n");
        }
        if !f.note.is_empty() {
            s.push_str(&format!("                     /note=\"{}\"\n", f.note));
        }
    }
    s.push_str("ORIGIN\n");
    let b = d.seq.as_bytes();
    let mut i = 0;
    while i < b.len() {
        let end = (i + 60).min(b.len());
        s.push_str(&format!("{:>9}", i + 1));
        let mut j = i;
        while j < end {
            let k = (j + 10).min(end);
            s.push(' ');
            s.push_str(&std::str::from_utf8(&b[j..k]).unwrap_or("").to_lowercase());
            j = k;
        }
        s.push('\n');
        i = end;
    }
    s.push_str("//\n");
    s
}

/// Detect the format of a pasted or opened text block and read it.
pub fn parse_any(text: &str, fallback_name: &str) -> Vec<Dna> {
    let t = text.trim_start();
    if t.starts_with("LOCUS") || t.contains("\nORIGIN") {
        let v = parse_genbank(text);
        if !v.is_empty() {
            return v;
        }
    }
    if t.starts_with('>') {
        return parse_fasta(text);
    }
    let seq = clean_dna(text);
    if seq.is_empty() {
        return Vec::new();
    }
    let mut d = Dna::default();
    d.name = fallback_name.to_string();
    d.kind = detect_kind(&seq);
    d.seq = d.kind.clean(&seq);
    vec![d]
}

// ---------------------------------------------------------------- demo molecule

/// Deterministic pseudo-random generator so the sample plasmid is always the same.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed | 1)
    }
    pub fn next_u32(&mut self) -> u32 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        (x >> 32) as u32
    }
    pub fn below(&mut self, n: u32) -> u32 {
        self.next_u32() % n.max(1)
    }
}

fn random_stretch(rng: &mut Rng, n: usize, gc_bias: f32) -> String {
    let mut s = String::with_capacity(n);
    for _ in 0..n {
        let r = rng.below(1000) as f32 / 1000.0;
        s.push(if r < gc_bias / 2.0 {
            'G'
        } else if r < gc_bias {
            'C'
        } else if r < gc_bias + (1.0 - gc_bias) / 2.0 {
            'A'
        } else {
            'T'
        });
    }
    s
}

fn random_orf(rng: &mut Rng, aa: usize) -> String {
    let codons = [
        "GCT", "GCC", "CGT", "AAC", "GAT", "TGC", "CAG", "GAA", "GGT", "CAT", "ATC", "CTG",
        "AAA", "ATG", "TTC", "CCG", "AGC", "ACC", "TGG", "TAC", "GTG",
    ];
    let mut s = String::from("ATG");
    for _ in 1..aa.saturating_sub(1) {
        s.push_str(codons[rng.below(codons.len() as u32) as usize]);
    }
    s.push_str("TAA");
    s
}

/// A synthetic demo plasmid with the parts a cloning vector usually has.
pub fn demo_plasmid() -> Dna {
    let mut rng = Rng::new(0x5EED_1234);
    let mut seq = String::new();
    let mut features: Vec<Feature> = Vec::new();

    let mut push = |seq: &mut String, s: &str| {
        let at = seq.len();
        seq.push_str(s);
        at
    };

    // backbone spacer
    push(&mut seq, &random_stretch(&mut rng, 180, 0.46));

    // promoter
    let p = push(&mut seq, "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATT");
    features.push(Feature::new("P_lac-like promoter", p, seq.len(), 1, FeatureKind::Promoter));

    // RBS
    let r = push(&mut seq, "AGGAGGACAGCTAAG");
    features.push(Feature::new("RBS", r, seq.len(), 1, FeatureKind::Rbs));

    // multiple cloning site with real enzyme sites
    let m = push(
        &mut seq,
        "GAATTCGAGCTCGGTACCCGGGGATCCTCTAGAGTCGACCTGCAGGCATGCAAGCTT",
    );
    features.push(Feature::new("MCS", m, seq.len(), 1, FeatureKind::Misc));

    // reporter CDS
    let c = push(&mut seq, &random_orf(&mut rng, 239));
    let mut cds = Feature::new("Reporter protein", c, seq.len(), 1, FeatureKind::Cds);
    cds.note = "synthetic coding sequence for the demo molecule".into();
    features.push(cds);

    // terminator
    let t = push(&mut seq, "CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG");
    features.push(Feature::new("T_term", t, seq.len(), 1, FeatureKind::Terminator));

    push(&mut seq, &random_stretch(&mut rng, 260, 0.48));

    // resistance marker on the reverse strand
    let a = push(&mut seq, &random_orf(&mut rng, 286));
    features.push(Feature::new("MarkerR", a, seq.len(), -1, FeatureKind::Cds));

    push(&mut seq, &random_stretch(&mut rng, 120, 0.44));

    // origin of replication
    let o = push(&mut seq, &random_stretch(&mut rng, 589, 0.53));
    features.push(Feature::new("ori", o, seq.len(), 1, FeatureKind::Origin));

    push(&mut seq, &random_stretch(&mut rng, 430, 0.47));

    // a second marker
    let k = push(&mut seq, &random_orf(&mut rng, 264));
    features.push(Feature::new("SelectionR", k, seq.len(), 1, FeatureKind::Gene));

    push(&mut seq, &random_stretch(&mut rng, 520, 0.45));
    // a couple of unique sites further round the circle
    push(&mut seq, "GCGGCCGCATTTAAATACGCGTAGATCTCCCGGGAAGCTTT");
    push(&mut seq, &random_stretch(&mut rng, 610, 0.5));

    let mut d = Dna {
        kind: SeqKind::Dna,
        name: "pDemo-1".into(),
        seq,
        circular: true,
        features,
        primers: Vec::new(),
        description: "Synthetic demonstration plasmid".into(),
    };
    let fwd_seq = d.sub(140, 162);
    d.primers
        .push(Primer::new("Fwd screening primer", &fwd_seq));
    d.primers[0].note = "anneals upstream of the promoter".into();
    let rev_seq = reverse_complement(&d.sub(820, 842));
    d.primers
        .push(Primer::reverse("Rev screening primer", &rev_seq));
    d.primers[1].note = "anneals downstream of the insert".into();
    d
}

#[cfg(test)]
mod split_feature_tests {
    use super::*;

    fn base() -> Dna {
        let mut d = Dna::default();
        d.name = "t".into();
        //            0         1         2         3
        //            01234567890123456789012345678901234
        d.seq = "AAAACCCCGGGGAAAACCCC".into();
        d.circular = false;
        d
    }

    #[test]
    fn a_plain_feature_is_one_piece() {
        let f = Feature::new("x", 4, 12, 1, FeatureKind::Cds);
        assert_eq!(f.piece_count(), 1);
        assert_eq!(f.segments(), vec![Segment { start: 4, end: 12 }]);
        assert_eq!(f.len(20), 8);
        assert!(f.covers(6, 20));
        assert!(!f.covers(12, 20));
    }

    #[test]
    fn setting_pieces_keeps_the_feature_in_order() {
        let mut f = Feature::new("x", 4, 12, 1, FeatureKind::Cds);
        f.set_segments(&[
            Segment { start: 14, end: 18 },
            Segment { start: 2, end: 6 },
            Segment { start: 8, end: 8 },
        ]);
        assert_eq!(f.piece_count(), 2);
        assert_eq!(f.start, 2);
        assert_eq!(f.end, 18);
        assert_eq!(f.len(20), 8);
        // the gap in the middle is not part of the feature
        assert!(!f.covers(10, 20));
        assert!(f.covers(15, 20));
    }

    #[test]
    fn pieces_wrap_around_a_round_molecule() {
        let mut d = base();
        d.circular = true;
        let mut f = Feature::new("wrap", 16, 4, 1, FeatureKind::Cds);
        f.set_segments(&[Segment { start: 16, end: 20 }, Segment { start: 0, end: 4 }]);
        assert_eq!(f.len(20), 8);
        assert_eq!(d.feature_letters(&f).len(), 8);
    }

    #[test]
    fn joined_pieces_are_written_and_read_back() {
        let mut d = base();
        let mut f = Feature::new("spliced", 2, 16, 1, FeatureKind::Cds);
        f.set_segments(&[
            Segment { start: 2, end: 6 },
            Segment { start: 10, end: 16 },
        ]);
        f.note = "two exons".into();
        d.features.push(f);
        let text = write_genbank(&d);
        assert!(text.contains("join(3..6,11..16)"), "{text}");
        let back = parse_genbank(&text);
        assert_eq!(back.len(), 1);
        let back = back.into_iter().next().unwrap();
        assert_eq!(back.features.len(), 1);
        let g = &back.features[0];
        assert_eq!(g.piece_count(), 2);
        assert_eq!(g.segments()[0], Segment { start: 2, end: 6 });
        assert_eq!(g.segments()[1], Segment { start: 10, end: 16 });
        assert_eq!((g.start, g.end), (2, 16));
        assert_eq!(g.note, "two exons");
    }

    #[test]
    fn a_split_feature_reads_as_one_letter_string() {
        let mut d = base();
        // letters 0..4 then 12..16: four Cs from the first piece, four As from
        // the second
        let mut f = Feature::new("j", 0, 16, 1, FeatureKind::Cds);
        f.set_segments(&[
            Segment { start: 4, end: 8 },
            Segment { start: 12, end: 16 },
        ]);
        d.features.push(f.clone());
        assert_eq!(d.feature_letters(&f), "CCCCAAAA");
    }
}
