//! Simulations: PCR, restriction cloning, Gibson-style assembly, alignment,
//! primer design and sequence statistics.

use crate::bio::{clean_dna, reverse_complement, tm, Dna, Feature, FeatureKind};
use crate::enzymes::{digest_sites, fragments, Enzyme, Fragment};

// ----------------------------------------------------------------------- PCR

#[derive(Clone, Debug)]
pub struct PcrResult {
    pub product: Dna,
    pub fwd_pos: usize,
    pub rev_pos: usize,
    pub fwd_tm: f32,
    pub rev_tm: f32,
    pub notes: Vec<String>,
}

fn anneal_pos(template: &str, primer: &str, circular: bool) -> Option<(usize, usize, usize)> {
    // Returns (binding start, binding end, matched length) using the primer's 3' end.
    let p = clean_dna(primer);
    if p.len() < 8 {
        return None;
    }
    for k in (10..=p.len()).rev() {
        let tail = &p[p.len() - k..];
        let hits = crate::bio::find_sites(template, tail, circular);
        if hits.len() == 1 {
            let start = hits[0];
            return Some((start, start + k, k));
        }
        if hits.len() > 1 {
            // ambiguous at this length; a longer match was already tried
            continue;
        }
    }
    None
}

// ------------------------------------------------------------------- primers

/// Where a primer sits on a molecule. The 3' end has to match base for base;
/// a 5' tail is allowed to hang off, as it does after adding a cloning site.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bind {
    /// first base of the annealed stretch, on the top strand
    pub start: usize,
    /// one past the last annealed base
    pub end: usize,
    /// 1 when the primer reads along the top strand, -1 along the bottom
    pub strand: i8,
    /// how many bases of the primer's 3' end anneal here
    pub matched: usize,
    /// bases of the 5' end that hang off as a tail
    pub tail: usize,
}

impl Bind {
    /// Melting temperature of the part that really anneals.
    pub fn tm(&self, seq: &str) -> f32 {
        let s = &seq.as_bytes()[self.start.min(seq.len())..self.end.min(seq.len())];
        tm(&String::from_utf8_lossy(s))
    }
}

/// Every place a primer can sit, longest 3' match first. A primer with a
/// 5' tail still binds, and both strands are searched.
pub fn primer_binds(seq: &str, circular: bool, primer: &str) -> Vec<Bind> {
    let p = clean_dna(primer);
    let mut out: Vec<Bind> = Vec::new();
    if p.len() < 8 || seq.is_empty() {
        return out;
    }
    let shortest = 10.min(p.len());
    // forward: the 3' end of the primer matches the top strand
    for k in (shortest..=p.len()).rev() {
        let tail = &p[p.len() - k..];
        let hits = crate::bio::find_sites(seq, tail, circular);
        if !hits.is_empty() {
            for s in hits {
                out.push(Bind {
                    start: s,
                    end: s + k,
                    strand: 1,
                    matched: k,
                    tail: p.len() - k,
                });
            }
            break;
        }
    }
    // reverse: the 3' end matches the bottom strand, so look for its complement
    let rc = reverse_complement(&p);
    for k in (shortest..=rc.len()).rev() {
        let head = &rc[..k];
        let hits = crate::bio::find_sites(seq, head, circular);
        if !hits.is_empty() {
            for s in hits {
                out.push(Bind {
                    start: s,
                    end: s + k,
                    strand: -1,
                    matched: k,
                    tail: p.len() - k,
                });
            }
            break;
        }
    }
    out.sort_by_key(|b| (b.start, b.strand));
    out
}

/// The longest stretch of the primer's 3' end that can pair with another copy
/// of the same primer. Anything from about 5 bases upward is worth knowing.
pub fn self_dimer(primer: &str) -> usize {
    let p = clean_dna(primer);
    if p.len() < 6 {
        return 0;
    }
    let rc = reverse_complement(&p);
    for k in (4..=10.min(p.len())).rev() {
        if rc.contains(&p[p.len() - k..]) {
            return k;
        }
    }
    0
}

/// The longest stretch of the primer's 3' end that folds back onto itself.
/// Needs four spare bases for the loop, so only real hairpins are reported.
pub fn hairpin(primer: &str) -> usize {
    let p = clean_dna(primer);
    if p.len() < 12 {
        return 0;
    }
    for k in (4..=8.min(p.len() / 3)).rev() {
        let foot = reverse_complement(&p[p.len() - k..]);
        let room = p.len().saturating_sub(k + 4);
        if room > k && p[..room].contains(&foot) {
            return k;
        }
    }
    0
}

pub fn simulate_pcr(template: &Dna, fwd: &str, rev: &str) -> Result<PcrResult, String> {
    let fwd = clean_dna(fwd);
    let rev = clean_dna(rev);
    if fwd.len() < 10 || rev.len() < 10 {
        return Err("Both primers need at least 10 bases.".into());
    }
    let n = template.len();
    if n == 0 {
        return Err("The template has no sequence.".into());
    }
    let (f_start, f_end, f_match) = anneal_pos(&template.seq, &fwd, template.circular)
        .ok_or("The forward primer does not have a unique binding site.")?;
    let rev_rc = reverse_complement(&rev);
    let (r_start, r_end, r_match) = anneal_pos(&template.seq, &rev_rc, template.circular)
        .map(|(s, e, k)| (s, e, k))
        .ok_or("The reverse primer does not have a unique binding site.")?;

    // Product spans the forward primer's 5' end to the reverse primer's 5' end.
    let inner_start = f_end.min(n);
    let inner_end = r_start;
    let inner = if inner_end >= inner_start {
        template.sub(inner_start, inner_end)
    } else if template.circular {
        template.sub(inner_start, inner_end)
    } else {
        return Err("The primers point away from each other on this linear template.".into());
    };
    let product_seq = format!("{}{}{}", fwd, inner, reverse_complement(&rev));
    let mut product = Dna {
        kind: template.kind,
        name: format!("{} PCR product", template.name),
        seq: product_seq,
        circular: false,
        features: Vec::new(),
        primers: Vec::new(),
        description: format!("Amplified from {}", template.name),
    };
    // carry over features that fall inside the amplicon
    let offset_start = f_start;
    let span = product.len();
    for f in &template.features {
        let rel_start = (f.start + n - offset_start) % n;
        let rel_end = (f.end + n - offset_start) % n;
        if rel_start < span && rel_end <= span && rel_end > rel_start {
            let mut nf = f.clone();
            nf.start = rel_start;
            nf.end = rel_end;
            product.features.push(nf);
        }
    }
    product.features.push(Feature::new(
        "Fwd primer",
        0,
        fwd.len(),
        1,
        FeatureKind::PrimerBind,
    ));
    let plen = product.len();
    product.features.push(Feature::new(
        "Rev primer",
        plen.saturating_sub(rev.len()),
        plen,
        -1,
        FeatureKind::PrimerBind,
    ));

    let mut notes = Vec::new();
    if f_match < fwd.len() {
        notes.push(format!(
            "Forward primer: {} of {} bases anneal; the 5' tail is added to the product.",
            f_match,
            fwd.len()
        ));
    }
    if r_match < rev.len() {
        notes.push(format!(
            "Reverse primer: {} of {} bases anneal; the 5' tail is added to the product.",
            r_match,
            rev.len()
        ));
    }
    let dtm = (tm(&fwd) - tm(&rev)).abs();
    if dtm > 5.0 {
        notes.push(format!(
            "Primer melting temperatures differ by {:.1} °C — under 5 °C is kinder.",
            dtm
        ));
    }
    Ok(PcrResult {
        product,
        fwd_pos: f_start,
        rev_pos: r_end,
        fwd_tm: tm(&fwd),
        rev_tm: tm(&rev),
        notes,
    })
}

// ------------------------------------------------------------ primer design

#[derive(Clone, Debug)]
pub struct DesignedPrimer {
    pub name: String,
    pub seq: String,
    pub tm: f32,
    pub gc: f32,
    pub pos: usize,
    pub strand: i8,
}

/// Pick a primer pair flanking a region, aiming for a target melting temperature.
pub fn design_primers(d: &Dna, start: usize, end: usize, target_tm: f32) -> Vec<DesignedPrimer> {
    let mut out = Vec::new();
    if d.is_empty() || end <= start {
        return out;
    }
    let pick = |from: usize, forward: bool| -> Option<(String, usize)> {
        let mut best: Option<(f32, String, usize)> = None;
        for len in 18..=30usize {
            let (s, pos) = if forward {
                (d.sub(from, (from + len).min(d.len())), from)
            } else {
                let b = from.saturating_sub(len);
                (reverse_complement(&d.sub(b, from)), b)
            };
            if s.len() < len {
                break;
            }
            let t = tm(&s);
            let ends_gc = s
                .as_bytes()
                .last()
                .map(|b| *b == b'G' || *b == b'C')
                .unwrap_or(false);
            let score = (t - target_tm).abs() - if ends_gc { 1.5 } else { 0.0 };
            if best.as_ref().map(|(bs, _, _)| score < *bs).unwrap_or(true) {
                best = Some((score, s, pos));
            }
        }
        best.map(|(_, s, p)| (s, p))
    };
    if let Some((s, p)) = pick(start, true) {
        out.push(DesignedPrimer {
            name: format!("{}_F", d.name),
            tm: tm(&s),
            gc: crate::bio::gc_percent(&s),
            seq: s,
            pos: p,
            strand: 1,
        });
    }
    if let Some((s, p)) = pick(end, false) {
        out.push(DesignedPrimer {
            name: format!("{}_R", d.name),
            tm: tm(&s),
            gc: crate::bio::gc_percent(&s),
            seq: s,
            pos: p,
            strand: -1,
        });
    }
    out
}

// -------------------------------------------------------- restriction cloning

#[derive(Clone, Debug)]
pub struct CloneResult {
    pub product: Dna,
    pub notes: Vec<String>,
}

fn overhang_of(e: &Enzyme, seq_after_cut: &str) -> String {
    let l = e.overhang_len() as usize;
    if l == 0 {
        return String::from("blunt");
    }
    seq_after_cut.chars().take(l).collect()
}

/// Cut a molecule with two enzymes and return the fragments, in order.
pub fn double_digest(d: &Dna, a: &'static Enzyme, b: &'static Enzyme) -> Vec<Fragment> {
    let sites = digest_sites(d, &[a, b]);
    fragments(d, &sites)
}

/// Ligate an insert fragment into a vector fragment, keeping the features.
pub fn restriction_clone(
    vector: &Dna,
    v_frag: &Fragment,
    insert: &Dna,
    i_frag: &Fragment,
    flip_insert: bool,
) -> CloneResult {
    let v_seq = vector.sub(v_frag.start, v_frag.end);
    let mut i_seq = insert.sub(i_frag.start, i_frag.end);
    if flip_insert {
        i_seq = reverse_complement(&i_seq);
    }
    let mut notes = Vec::new();
    let v_left = overhang_of_name(&v_frag.left_enzyme, &v_seq);
    let i_left = overhang_of_name(&i_frag.left_enzyme, &i_seq);
    if v_frag.right_enzyme != i_frag.left_enzyme && v_frag.left_enzyme != i_frag.right_enzyme {
        notes.push(format!(
            "Ends differ ({} / {} on the vector, {} / {} on the insert) — check that the overhangs are compatible.",
            v_frag.left_enzyme, v_frag.right_enzyme, i_frag.left_enzyme, i_frag.right_enzyme
        ));
    }
    let _ = (v_left, i_left);
    let seq = format!("{}{}", v_seq, i_seq);
    let mut product = Dna {
        kind: vector.kind,
        name: format!("{} + {}", vector.name, insert.name),
        seq,
        circular: true,
        features: Vec::new(),
        primers: vector.primers.clone(),
        description: format!("{} cloned into {}", insert.name, vector.name),
    };
    // Features from the vector fragment.
    let vn = vector.len();
    for f in &vector.features {
        if let Some((s, e)) = shifted(f.start, f.end, v_frag.start, v_frag.len, vn) {
            let mut nf = f.clone();
            nf.start = s;
            nf.end = e;
            product.features.push(nf);
        }
    }
    let inn = insert.len();
    let off = v_seq.len();
    for f in &insert.features {
        if let Some((s, e)) = shifted(f.start, f.end, i_frag.start, i_frag.len, inn) {
            let mut nf = f.clone();
            if flip_insert {
                let l = i_seq.len();
                nf.start = off + l - e;
                nf.end = off + l - s;
                nf.strand = -nf.strand;
            } else {
                nf.start = off + s;
                nf.end = off + e;
            }
            product.features.push(nf);
        }
    }
    notes.push(format!(
        "Product is a {} bp circle: {} bp of vector plus a {} bp insert{}.",
        product.len(),
        v_seq.len(),
        i_seq.len(),
        if flip_insert { ", reversed" } else { "" }
    ));
    CloneResult { product, notes }
}

fn overhang_of_name(name: &str, seq: &str) -> String {
    match crate::enzymes::by_name(name) {
        Some(e) => overhang_of(e, seq),
        None => "end".into(),
    }
}

fn shifted(
    fstart: usize,
    fend: usize,
    frag_start: usize,
    frag_len: usize,
    n: usize,
) -> Option<(usize, usize)> {
    if n == 0 {
        return None;
    }
    let s = (fstart + n - frag_start) % n;
    let e = (fend + n - frag_start) % n;
    if s < frag_len && e <= frag_len && e > s {
        Some((s, e))
    } else {
        None
    }
}

// ----------------------------------------------------------- Gibson assembly

#[derive(Clone, Debug)]
pub struct AssemblyResult {
    pub product: Dna,
    pub notes: Vec<String>,
    pub ok: bool,
}

fn overlap_len(a: &str, b: &str, min: usize) -> Option<usize> {
    let max = a.len().min(b.len()).min(120);
    for k in (min..=max).rev() {
        if a[a.len() - k..].eq_ignore_ascii_case(&b[..k]) {
            return Some(k);
        }
    }
    None
}

/// Join fragments through shared end sequences, in the order given.
pub fn assemble(parts: &[Dna], min_overlap: usize, circular: bool) -> AssemblyResult {
    let mut notes = Vec::new();
    let mut ok = true;
    if parts.is_empty() {
        return AssemblyResult {
            product: Dna::default(),
            notes: vec!["Nothing selected to assemble.".into()],
            ok: false,
        };
    }
    let mut seq = parts[0].seq.clone();
    let mut features: Vec<Feature> = parts[0]
        .features
        .iter()
        .cloned()
        .collect();
    for part in &parts[1..] {
        match overlap_len(&seq, &part.seq, min_overlap) {
            Some(k) => {
                let off = seq.len() - k;
                notes.push(format!(
                    "{} joins with a {} bp shared end.",
                    part.name, k
                ));
                seq.push_str(&part.seq[k..]);
                for f in &part.features {
                    let mut nf = f.clone();
                    nf.start += off;
                    nf.end += off;
                    features.push(nf);
                }
            }
            None => {
                ok = false;
                notes.push(format!(
                    "{} shares no end of at least {} bp with the piece before it.",
                    part.name, min_overlap
                ));
                let off = seq.len();
                seq.push_str(&part.seq);
                for f in &part.features {
                    let mut nf = f.clone();
                    nf.start += off;
                    nf.end += off;
                    features.push(nf);
                }
            }
        }
    }
    if circular {
        match overlap_len(&seq.clone(), &seq.clone(), min_overlap).filter(|k| *k < seq.len()) {
            Some(k) => {
                notes.push(format!("The ends close the circle with a {} bp shared end.", k));
                let newlen = seq.len() - k;
                seq.truncate(newlen);
                features.retain(|f| f.end <= newlen);
            }
            None => {
                ok = false;
                notes.push(format!(
                    "The two outer ends share less than {} bp, so the circle does not close.",
                    min_overlap
                ));
            }
        }
    }
    let product = Dna {
        kind: parts.first().map(|p| p.kind).unwrap_or_default(),
        name: "Assembly product".into(),
        seq,
        circular,
        features,
        primers: Vec::new(),
        description: format!("Assembled from {} pieces", parts.len()),
    };
    AssemblyResult { product, notes, ok }
}

// -------------------------------------------------------------- alignment

#[derive(Clone, Debug, Default)]
pub struct Alignment {
    pub a: String,
    pub b: String,
    pub identity: f32,
    pub matches: usize,
    pub gaps: usize,
    pub mismatches: usize,
    pub truncated: bool,
}

/// Needleman-Wunsch global alignment of two sequences.
pub fn align(a: &str, b: &str) -> Alignment {
    const CAP: usize = 2200;
    let truncated = a.len() > CAP || b.len() > CAP;
    let a: Vec<u8> = a.bytes().take(CAP).collect();
    let b: Vec<u8> = b.bytes().take(CAP).collect();
    let (n, m) = (a.len(), b.len());
    if n == 0 || m == 0 {
        return Alignment {
            truncated,
            ..Default::default()
        };
    }
    let (match_s, mis_s, gap_s) = (2i32, -1i32, -2i32);
    let w = m + 1;
    let mut score = vec![0i32; (n + 1) * w];
    let mut trace = vec![0u8; (n + 1) * w]; // 1 diag, 2 up (gap in b), 3 left (gap in a)
    for j in 1..=m {
        score[j] = gap_s * j as i32;
        trace[j] = 3;
    }
    for i in 1..=n {
        score[i * w] = gap_s * i as i32;
        trace[i * w] = 2;
    }
    for i in 1..=n {
        for j in 1..=m {
            let d = score[(i - 1) * w + j - 1]
                + if a[i - 1].eq_ignore_ascii_case(&b[j - 1]) {
                    match_s
                } else {
                    mis_s
                };
            let u = score[(i - 1) * w + j] + gap_s;
            let l = score[i * w + j - 1] + gap_s;
            let (best, t) = if d >= u && d >= l {
                (d, 1u8)
            } else if u >= l {
                (u, 2u8)
            } else {
                (l, 3u8)
            };
            score[i * w + j] = best;
            trace[i * w + j] = t;
        }
    }
    let (mut i, mut j) = (n, m);
    let (mut ra, mut rb) = (Vec::new(), Vec::new());
    while i > 0 || j > 0 {
        let t = trace[i * w + j];
        match t {
            1 => {
                ra.push(a[i - 1]);
                rb.push(b[j - 1]);
                i -= 1;
                j -= 1;
            }
            2 => {
                ra.push(a[i - 1]);
                rb.push(b'-');
                i -= 1;
            }
            _ => {
                ra.push(b'-');
                rb.push(b[j - 1]);
                if j == 0 {
                    break;
                }
                j -= 1;
            }
        }
    }
    ra.reverse();
    rb.reverse();
    let mut matches = 0;
    let mut gaps = 0;
    let mut mismatches = 0;
    for (x, y) in ra.iter().zip(rb.iter()) {
        if *x == b'-' || *y == b'-' {
            gaps += 1;
        } else if x.eq_ignore_ascii_case(y) {
            matches += 1;
        } else {
            mismatches += 1;
        }
    }
    let total = ra.len().max(1);
    Alignment {
        a: String::from_utf8_lossy(&ra).to_string(),
        b: String::from_utf8_lossy(&rb).to_string(),
        identity: matches as f32 * 100.0 / total as f32,
        matches,
        gaps,
        mismatches,
        truncated,
    }
}

// -------------------------------------------------------------- statistics

pub struct Composition {
    pub a: usize,
    pub c: usize,
    pub g: usize,
    pub t: usize,
    pub other: usize,
}

pub fn composition(seq: &str) -> Composition {
    let mut c = Composition {
        a: 0,
        c: 0,
        g: 0,
        t: 0,
        other: 0,
    };
    for b in seq.bytes() {
        match b.to_ascii_uppercase() {
            b'A' => c.a += 1,
            b'C' => c.c += 1,
            b'G' => c.g += 1,
            b'T' => c.t += 1,
            _ => c.other += 1,
        }
    }
    c
}

/// GC fraction in a sliding window, for the map's GC trace.
pub fn gc_window(seq: &str, windows: usize) -> Vec<f32> {
    let n = seq.len();
    if n == 0 || windows == 0 {
        return Vec::new();
    }
    let step = (n as f32 / windows as f32).max(1.0);
    let b = seq.as_bytes();
    (0..windows)
        .map(|i| {
            let s = (i as f32 * step) as usize;
            let e = ((i as f32 + 1.0) * step) as usize;
            let e = e.min(n).max(s + 1);
            let gc = b[s..e]
                .iter()
                .filter(|x| matches!(x.to_ascii_uppercase(), b'G' | b'C'))
                .count();
            gc as f32 / (e - s) as f32
        })
        .collect()
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::bio::{demo_plasmid, parse_genbank, write_genbank, Dna};
    use crate::enzymes::{by_name, digest_sites, fragments};

    fn linear(seq: &str) -> Dna {
        Dna {
            name: "t".into(),
            seq: seq.into(),
            circular: false,
            ..Default::default()
        }
    }

    #[test]
    fn a_primer_binds_on_the_strand_it_reads() {
        let d = demo_plasmid();
        let site = d.sub(300, 322);
        let binds = primer_binds(&d.seq, d.circular, &site);
        assert!(binds.iter().any(|b| b.strand == 1 && b.start == 300));
        let rev = crate::bio::reverse_complement(&site);
        let binds = primer_binds(&d.seq, d.circular, &rev);
        assert!(
            binds.iter().any(|b| b.strand == -1 && b.end == 322),
            "the reverse primer should anneal over the same stretch"
        );
    }

    #[test]
    fn a_tailed_primer_still_finds_its_site() {
        let d = demo_plasmid();
        let primer = format!("GGGGAATTCGGG{}", d.sub(1000, 1022));
        let binds = primer_binds(&d.seq, d.circular, &primer);
        let b = binds.iter().find(|b| b.strand == 1).expect("no binding site");
        assert_eq!(b.start, 1000);
        assert_eq!(b.tail, 12, "the 5' tail hangs off the template");
        assert!(b.tm(&d.seq) > 30.0);
    }

    #[test]
    fn a_primer_that_pairs_with_itself_is_flagged() {
        assert!(self_dimer("ACGTACGTACGTACGT") >= 4);
        assert_eq!(self_dimer("AAAAAAAAAAAACAAA"), 0);
    }

    #[test]
    fn ecori_cuts_where_expected() {
        let d = linear("AAAAGAATTCAAAA");
        let e = by_name("EcoRI").unwrap();
        let s = digest_sites(&d, &[e]);
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].pos, 4);
        assert_eq!(s[0].cut, 5); // G^AATTC
        let f = fragments(&d, &s);
        assert_eq!(f.iter().map(|f| f.len).collect::<Vec<_>>(), vec![5, 9]);
    }

    #[test]
    fn circular_fragments_sum_to_length() {
        let d = demo_plasmid();
        let es: Vec<_> = ["EcoRI", "BamHI", "HindIII"]
            .iter()
            .filter_map(|n| by_name(n))
            .collect();
        let s = digest_sites(&d, &es);
        let f = fragments(&d, &s);
        assert_eq!(f.iter().map(|x| x.len).sum::<usize>(), d.len());
    }

    #[test]
    fn pcr_product_matches_template_region() {
        let d = demo_plasmid();
        let fwd = d.sub(200, 222);
        let rev = crate::bio::reverse_complement(&d.sub(900, 922));
        let r = simulate_pcr(&d, &fwd, &rev).expect("product");
        assert_eq!(r.product.len(), 722);
        assert_eq!(r.product.seq, d.sub(200, 922));
    }

    #[test]
    fn translation_reads_the_standard_code() {
        assert_eq!(crate::bio::translate("ATGGCTTAA"), "MA*");
    }

    #[test]
    fn genbank_round_trip_keeps_sequence_and_features() {
        let d = demo_plasmid();
        let text = write_genbank(&d);
        let back = parse_genbank(&text);
        assert_eq!(back.len(), 1);
        assert_eq!(back[0].seq, d.seq);
        assert!(back[0].circular);
        assert_eq!(back[0].features.len(), d.features.len());
        assert_eq!(back[0].primers.len(), d.primers.len());
        assert_eq!(back[0].features[0].start, d.features[0].start);
    }

    #[test]
    fn a_primer_turned_round_still_covers_the_same_place() {
        let d = demo_plasmid();
        let before = primer_binds(&d.seq, d.circular, &d.primers[1].seq)
            .first()
            .copied()
            .unwrap();
        let mut p = d.primers[1].clone();
        assert!(p.strand < 0, "the demo reverse primer reads backwards");
        p.flip_direction();
        assert!(p.strand > 0);
        let after = primer_binds(&d.seq, d.circular, &p.seq)
            .first()
            .copied()
            .unwrap();
        assert_eq!(before.start, after.start);
        assert_eq!(before.end, after.end);
    }

    #[test]
    fn an_edited_primer_takes_its_direction_from_where_it_anneals() {
        let d = demo_plasmid();
        // the mirror image of a forward primer's letters anneals to the other
        // strand, and the editor follows it
        let mut p = d.primers[0].clone();
        assert!(p.strand > 0);
        p.seq = crate::bio::reverse_complement(&p.seq);
        p.sync_direction(&d.seq, d.circular);
        assert!(p.strand < 0);
    }

    #[test]
    fn primer_direction_and_colour_survive_a_project_round_trip() {
        let d = demo_plasmid();
        let text = serde_json::to_string(&d).unwrap();
        let back: crate::bio::Dna = serde_json::from_str(&text).unwrap();
        assert_eq!(back.primers.len(), d.primers.len());
        assert_eq!(back.primers[1].strand, -1);
        assert_eq!(back.primers[0].color, d.primers[0].color);
    }

    #[test]
    fn assembly_joins_on_shared_ends() {
        let a = linear("AAAACCCCGGGGTTTTACGTACGTACGTAC");
        let b = linear("ACGTACGTACGTACTTTTTTGGGGGGCCCC");
        let r = assemble(&[a, b], 10, false);
        assert!(r.ok, "{:?}", r.notes);
        assert_eq!(r.product.len(), 46);
    }

    #[test]
    fn each_kind_keeps_only_its_own_letters() {
        use crate::bio::SeqKind;
        assert_eq!(SeqKind::Dna.clean("acg t-123u"), "ACGT");
        assert_eq!(SeqKind::Rna.clean("acg u T!"), "ACGU");
        assert_eq!(SeqKind::Protein.clean("mkv  ljz*7"), "MKVLJZ*".replace('J', ""));
    }

    #[test]
    fn pasted_text_is_recognised_as_dna_rna_or_protein() {
        use crate::bio::{detect_kind, SeqKind};
        assert_eq!(detect_kind("ATGGCCTTAGGCAT"), SeqKind::Dna);
        assert_eq!(detect_kind("AUGGCCUUAGGCAU"), SeqKind::Rna);
        assert_eq!(detect_kind("MKVLWQPSEIYRHF"), SeqKind::Protein);
    }

    #[test]
    fn protein_molecules_survive_a_file_round_trip() {
        use crate::bio::{parse_any, SeqKind};
        let mut d = Dna::default();
        d.name = "p1".into();
        d.kind = SeqKind::Protein;
        d.seq = "MKVLWQPSEIYRHFGGADEK".into();
        let text = write_genbank(&d);
        let back = parse_any(&text, "x");
        assert_eq!(back[0].kind, SeqKind::Protein);
        assert_eq!(back[0].seq, d.seq);
    }

    #[test]
    fn rna_translates_with_the_same_code_as_dna() {
        assert_eq!(crate::bio::translate("AUGGCUUAA"), "MA*");
    }

    #[test]
    fn alignment_of_identical_sequences_is_perfect() {
        let s = "ACGTACGTAAGGCCTTACGT";
        let r = align(s, s);
        assert!((r.identity - 100.0).abs() < 0.01);
        assert_eq!(r.gaps, 0);
    }

    #[test]
    fn orfs_are_found_on_both_strands() {
        let fwd = "TTTATGAAACCCGGGTAATTT";
        let orfs = crate::bio::find_orfs(fwd, false, 2);
        assert!(orfs.iter().any(|o| o.strand > 0 && o.start == 3));
        let rc = crate::bio::reverse_complement(fwd);
        let orfs = crate::bio::find_orfs(&rc, false, 2);
        assert!(orfs.iter().any(|o| o.strand < 0));
    }
}
