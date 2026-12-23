//! Reader for the binary `.dna` files that the original program writes.
//!
//! The file is a flat run of packets. Each packet is one byte of packet type,
//! four bytes of big-endian length, then that many bytes of payload:
//!
//! ```text
//! +------+------------+------------------+
//! | type | length u32 | payload          |
//! +------+------------+------------------+
//! ```
//!
//! The packets this reader understands:
//!
//! | type | holds                                                      |
//! |------|------------------------------------------------------------|
//! | 0x09 | the cookie: the ASCII marker and the format version        |
//! | 0x00 | the DNA sequence: one flags byte, then the bases           |
//! | 0x15 | a protein sequence (in the protein flavour of the file)    |
//! | 0x0A | the features, as XML                                       |
//! | 0x05 | the primers, as XML                                        |
//! | 0x06 | the notes, as XML                                          |
//!
//! Anything else is skipped, so a file with extra packets still opens.

use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;

use crate::bio::{Dna, Feature, FeatureKind, Primer, Segment, SeqKind};

const COOKIE: &[u8] = b"SnapGene";

/// Does this look like one of those binary files?
pub fn looks_like_dna_file(bytes: &[u8]) -> bool {
    if bytes.len() < 14 || bytes[0] != 0x09 {
        return false;
    }
    let len = u32::from_be_bytes([bytes[1], bytes[2], bytes[3], bytes[4]]) as usize;
    len >= 8 && bytes.len() >= 5 + 8 && &bytes[5..13] == COOKIE
}

struct Packet<'a> {
    kind: u8,
    data: &'a [u8],
}

fn packets(bytes: &[u8]) -> Result<Vec<Packet<'_>>, String> {
    let mut out = Vec::new();
    let mut i = 0usize;
    while i + 5 <= bytes.len() {
        let kind = bytes[i];
        let len = u32::from_be_bytes([bytes[i + 1], bytes[i + 2], bytes[i + 3], bytes[i + 4]])
            as usize;
        let start = i + 5;
        let end = start
            .checked_add(len)
            .ok_or_else(|| "The file says a packet is longer than the file is.".to_string())?;
        if end > bytes.len() {
            // A truncated tail: keep what was read so far rather than failing outright.
            break;
        }
        out.push(Packet {
            kind,
            data: &bytes[start..end],
        });
        i = end;
    }
    if out.is_empty() {
        return Err("No packets found — this is not one of those files.".into());
    }
    Ok(out)
}

/// Read one molecule out of the bytes of a `.dna` file.
pub fn parse(bytes: &[u8], fallback_name: &str) -> Result<Dna, String> {
    if !looks_like_dna_file(bytes) {
        return Err("This file does not start with the expected marker.".into());
    }
    let packets = packets(bytes)?;
    let mut d = Dna::default();
    d.name = fallback_name.to_string();
    let mut have_sequence = false;

    for p in &packets {
        match p.kind {
            0x00 => {
                if p.data.is_empty() {
                    continue;
                }
                let flags = p.data[0];
                d.circular = flags & 0x01 != 0;
                d.seq = String::from_utf8_lossy(&p.data[1..])
                    .chars()
                    .filter(|c| c.is_ascii_alphabetic())
                    .map(|c| c.to_ascii_uppercase())
                    .collect();
                d.kind = if d.seq.bytes().filter(|b| *b == b'U').count()
                    > d.seq.bytes().filter(|b| *b == b'T').count()
                {
                    SeqKind::Rna
                } else {
                    SeqKind::Dna
                };
                have_sequence = true;
            }
            0x15 => {
                if have_sequence {
                    continue;
                }
                d.seq = String::from_utf8_lossy(p.data)
                    .chars()
                    .filter(|c| c.is_ascii_alphabetic() || *c == '*')
                    .map(|c| c.to_ascii_uppercase())
                    .collect();
                d.kind = SeqKind::Protein;
                d.circular = false;
                have_sequence = true;
            }
            0x0A => {
                let xml = String::from_utf8_lossy(p.data);
                d.features.extend(parse_features(&xml));
            }
            0x05 => {
                let xml = String::from_utf8_lossy(p.data);
                d.primers.extend(parse_primers(&xml));
            }
            0x06 => {
                let xml = String::from_utf8_lossy(p.data);
                let (desc, label) = parse_notes(&xml);
                if !desc.is_empty() {
                    d.description = desc;
                }
                if !label.is_empty() {
                    d.name = label;
                }
            }
            _ => {}
        }
    }

    if !have_sequence {
        return Err("The file holds no sequence packet.".into());
    }
    let n = d.seq.len();
    d.features.retain(|f| f.start < n);
    for f in d.features.iter_mut() {
        f.end = f.end.min(n);
    }
    Ok(d)
}

fn attr(e: &BytesStart<'_>, name: &str) -> Option<String> {
    for a in e.attributes().flatten() {
        if a.key.as_ref() == name.as_bytes() {
            return Some(a.unescape_value().ok()?.into_owned());
        }
    }
    None
}

fn hex_colour(s: &str) -> Option<(u8, u8, u8)> {
    let s = s.trim().trim_start_matches('#');
    if s.len() != 6 {
        return None;
    }
    let r = u8::from_str_radix(&s[0..2], 16).ok()?;
    let g = u8::from_str_radix(&s[2..4], 16).ok()?;
    let b = u8::from_str_radix(&s[4..6], 16).ok()?;
    Some((r, g, b))
}

/// "123-456" (1-based, both ends included) to a 0-based half-open pair.
fn range_of(s: &str) -> Option<(usize, usize)> {
    let (a, b) = s.split_once('-')?;
    let a: usize = a.trim().parse().ok()?;
    let b: usize = b.trim().parse().ok()?;
    Some((a.saturating_sub(1), b))
}

fn kind_from_type(t: &str) -> FeatureKind {
    match t {
        "CDS" => FeatureKind::Cds,
        "gene" => FeatureKind::Gene,
        "promoter" => FeatureKind::Promoter,
        "terminator" => FeatureKind::Terminator,
        "RBS" | "ribosome_binding_site" => FeatureKind::Rbs,
        "rep_origin" | "oriT" => FeatureKind::Origin,
        "primer_bind" => FeatureKind::PrimerBind,
        _ => FeatureKind::Misc,
    }
}

fn parse_features(xml: &str) -> Vec<Feature> {
    let mut out = Vec::new();
    let mut reader = Reader::from_str(xml);
    reader.config_mut().trim_text(true);

    let mut cur: Option<Feature> = None;
    let mut spans: Vec<(usize, usize)> = Vec::new();
    let mut colour: Option<(u8, u8, u8)> = None;
    let mut q_name = String::new();
    let mut label_from_q: Option<String> = None;

    let finish = |cur: &mut Option<Feature>,
                  spans: &mut Vec<(usize, usize)>,
                  colour: &mut Option<(u8, u8, u8)>,
                  label_from_q: &mut Option<String>,
                  out: &mut Vec<Feature>| {
        if let Some(mut f) = cur.take() {
            if let Some(start) = spans.iter().map(|s| s.0).min() {
                f.start = start;
                f.end = spans.iter().map(|s| s.1).max().unwrap_or(start);
            }
            // more than one stretch means a split feature: keep the pieces
            let segs: Vec<Segment> = spans
                .iter()
                .filter(|(s, e)| e > s)
                .map(|(s, e)| Segment {
                    start: *s,
                    end: *e,
                })
                .collect();
            if segs.len() > 1 {
                f.parts = segs;
            }
            if let Some(c) = *colour {
                f.color = c;
            }
            if f.name.is_empty() {
                if let Some(l) = label_from_q.clone() {
                    f.name = l;
                }
            }
            if f.name.is_empty() {
                f.name = f.kind.label().to_string();
            }
            if f.end > f.start {
                out.push(f);
            }
        }
        spans.clear();
        *colour = None;
        *label_from_q = None;
    };

    let mut buf = Vec::new();
    loop {
        match reader.read_event_into(&mut buf) {
            Ok(Event::Start(e)) | Ok(Event::Empty(e)) => {
                let name = e.name().as_ref().to_vec();
                match name.as_slice() {
                    b"Feature" => {
                        finish(&mut cur, &mut spans, &mut colour, &mut label_from_q, &mut out);
                        let ftype = attr(&e, "type").unwrap_or_else(|| "misc_feature".into());
                        let kind = kind_from_type(&ftype);
                        let strand = match attr(&e, "directionality").as_deref() {
                            Some("2") => -1i8,
                            _ => 1i8,
                        };
                        let mut f = Feature::new("", 0, 0, strand, kind);
                        f.name = attr(&e, "name").unwrap_or_default();
                        f.note = ftype;
                        cur = Some(f);
                    }
                    b"Segment" => {
                        if let Some(r) = attr(&e, "range").and_then(|r| range_of(&r)) {
                            spans.push(r);
                        }
                        if colour.is_none() {
                            colour = attr(&e, "color").and_then(|c| hex_colour(&c));
                        }
                    }
                    b"Q" => {
                        q_name = attr(&e, "name").unwrap_or_default();
                    }
                    b"V" => {
                        if q_name == "label" || q_name == "note" || q_name == "gene" {
                            if let Some(t) = attr(&e, "text") {
                                if q_name == "label" && label_from_q.is_none() {
                                    label_from_q = Some(t);
                                } else if let Some(f) = cur.as_mut() {
                                    if f.note.is_empty() {
                                        f.note = t;
                                    }
                                }
                            }
                        }
                    }
                    _ => {}
                }
            }
            Ok(Event::Eof) => break,
            Ok(_) => {}
            Err(_) => break,
        }
        buf.clear();
    }
    finish(&mut cur, &mut spans, &mut colour, &mut label_from_q, &mut out);
    out
}

fn parse_primers(xml: &str) -> Vec<Primer> {
    let mut out = Vec::new();
    let mut reader = Reader::from_str(xml);
    reader.config_mut().trim_text(true);
    let mut buf = Vec::new();
    loop {
        match reader.read_event_into(&mut buf) {
            Ok(Event::Start(e)) | Ok(Event::Empty(e)) => {
                if e.name().as_ref() == b"Primer" {
                    let seq = attr(&e, "sequence").unwrap_or_default();
                    if seq.is_empty() {
                        continue;
                    }
                    out.push(Primer {
                        name: attr(&e, "name").unwrap_or_else(|| "Primer".into()),
                        seq: seq.to_ascii_uppercase(),
                        note: attr(&e, "description").unwrap_or_default(),
                        ..Default::default()
                    });
                }
            }
            Ok(Event::Eof) => break,
            Ok(_) => {}
            Err(_) => break,
        }
        buf.clear();
    }
    out
}

/// Returns (description, map label).
fn parse_notes(xml: &str) -> (String, String) {
    let mut reader = Reader::from_str(xml);
    reader.config_mut().trim_text(true);
    let mut buf = Vec::new();
    let mut tag = String::new();
    let mut description = String::new();
    let mut label = String::new();
    loop {
        match reader.read_event_into(&mut buf) {
            Ok(Event::Start(e)) => {
                tag = String::from_utf8_lossy(e.name().as_ref()).into_owned();
            }
            Ok(Event::Text(t)) => {
                let text = t.unescape().map(|s| s.into_owned()).unwrap_or_default();
                match tag.as_str() {
                    "Description" if description.is_empty() => description = text,
                    "CustomMapLabel" | "Name" if label.is_empty() => label = text,
                    _ => {}
                }
            }
            Ok(Event::End(_)) => tag.clear(),
            Ok(Event::Eof) => break,
            Ok(_) => {}
            Err(_) => break,
        }
        buf.clear();
    }
    // Strip the HTML the description sometimes carries.
    let description = strip_markup(&description);
    (description, label)
}

fn strip_markup(s: &str) -> String {
    let mut out = String::new();
    let mut in_tag = false;
    for c in s.chars() {
        match c {
            '<' => in_tag = true,
            '>' => in_tag = false,
            _ if !in_tag => out.push(c),
            _ => {}
        }
    }
    out.trim().to_string()
}

// ----------------------------------------------------------------- testing

/// Build a file in the same layout, used by the tests and by "save a copy".
pub fn write(d: &Dna) -> Vec<u8> {
    let mut out = Vec::new();
    let mut packet = |kind: u8, payload: &[u8], out: &mut Vec<u8>| {
        out.push(kind);
        out.extend_from_slice(&(payload.len() as u32).to_be_bytes());
        out.extend_from_slice(payload);
    };

    // cookie: marker, file type, export version, import version
    let mut cookie = Vec::new();
    cookie.extend_from_slice(COOKIE);
    cookie.extend_from_slice(&1u16.to_be_bytes());
    cookie.extend_from_slice(&14u16.to_be_bytes());
    cookie.extend_from_slice(&14u16.to_be_bytes());
    packet(0x09, &cookie, &mut out);

    if d.kind == SeqKind::Protein {
        packet(0x15, d.seq.as_bytes(), &mut out);
    } else {
        let mut dna = Vec::new();
        dna.push(if d.circular { 0x01 } else { 0x00 });
        dna.extend_from_slice(d.seq.as_bytes());
        packet(0x00, &dna, &mut out);
    }

    let mut feats = String::from("<Features>");
    for f in &d.features {
        feats.push_str(&format!(
            "<Feature name=\"{}\" type=\"{}\" directionality=\"{}\">",
            escape(&f.name),
            f.kind.label(),
            if f.strand < 0 { 2 } else { 1 }
        ));
        // a split feature writes one stretch per piece
        for pc in f.pieces(d.len()) {
            feats.push_str(&format!(
                "<Segment range=\"{}-{}\" color=\"#{:02x}{:02x}{:02x}\" type=\"standard\"/>",
                pc.start + 1,
                pc.end,
                f.color.0,
                f.color.1,
                f.color.2
            ));
        }
        feats.push_str("</Feature>");
    }
    feats.push_str("</Features>");
    packet(0x0A, feats.as_bytes(), &mut out);

    let mut prim = String::from("<Primers>");
    for p in &d.primers {
        prim.push_str(&format!(
            "<Primer name=\"{}\" sequence=\"{}\" description=\"{}\"/>",
            escape(&p.name),
            escape(&p.seq),
            escape(&p.note)
        ));
    }
    prim.push_str("</Primers>");
    packet(0x05, prim.as_bytes(), &mut out);

    let notes = format!(
        "<Notes><Description>{}</Description><CustomMapLabel>{}</CustomMapLabel></Notes>",
        escape(&d.description),
        escape(&d.name)
    );
    packet(0x06, notes.as_bytes(), &mut out);
    out
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_back_a_file_in_the_same_layout() {
        let mut d = crate::bio::demo_plasmid();
        d.description = "a <b>demo</b> & test".into();
        let bytes = write(&d);
        assert!(looks_like_dna_file(&bytes));
        let back = parse(&bytes, "ignored").expect("parsed");
        assert_eq!(back.seq, d.seq);
        assert!(back.circular);
        assert_eq!(back.name, d.name);
        assert_eq!(back.features.len(), d.features.len());
        assert_eq!(back.features[0].name, d.features[0].name);
        assert_eq!(back.features[0].start, d.features[0].start);
        assert_eq!(back.features[0].end, d.features[0].end);
        assert_eq!(back.primers.len(), d.primers.len());
        assert_eq!(back.description, "a demo & test");
    }

    #[test]
    fn reverse_features_and_colours_survive() {
        let xml = r##"<Features>
          <Feature name="MarkerR" type="CDS" directionality="2">
            <Segment range="101-400" color="#ff9900" type="standard"/>
            <Q name="label"><V text="Marker protein"/></Q>
          </Feature>
          <Feature type="promoter" directionality="1">
            <Segment range="10-40" color="#33cc33" type="standard"/>
            <Q name="label"><V text="P_test"/></Q>
          </Feature>
        </Features>"##;
        let f = parse_features(xml);
        assert_eq!(f.len(), 2);
        assert_eq!(f[0].name, "MarkerR");
        assert_eq!(f[0].strand, -1);
        assert_eq!(f[0].start, 100);
        assert_eq!(f[0].end, 400);
        assert_eq!(f[0].color, (0xff, 0x99, 0x00));
        // a feature with no name attribute falls back to its label qualifier
        assert_eq!(f[1].name, "P_test");
        assert_eq!(f[1].kind, FeatureKind::Promoter);
    }

    #[test]
    fn a_multi_part_feature_spans_all_its_segments() {
        let xml = r##"<Features><Feature name="split" type="CDS" directionality="1">
            <Segment range="10-20" color="#000000" type="standard"/>
            <Segment range="51-80" color="#000000" type="standard"/>
          </Feature></Features>"##;
        let f = parse_features(xml);
        assert_eq!((f[0].start, f[0].end), (9, 80));
    }

    #[test]
    fn protein_flavour_is_recognised() {
        let mut d = crate::bio::Dna::default();
        d.kind = SeqKind::Protein;
        d.seq = "MKVLWQ".into();
        d.name = "p".into();
        let bytes = write(&d);
        let back = parse(&bytes, "x").unwrap();
        assert_eq!(back.kind, SeqKind::Protein);
        assert_eq!(back.seq, "MKVLWQ");
    }

    /// Writes a sample file when SAMPLE_DNA_PATH is set, so the reader can be
    /// tried end to end from the app itself.
    #[test]
    fn write_a_sample_file_when_asked() {
        if let Ok(path) = std::env::var("SAMPLE_DNA_PATH") {
            let d = crate::bio::demo_plasmid();
            std::fs::write(path, write(&d)).expect("wrote the sample");
        }
    }

    #[test]
    fn rubbish_is_refused_politely() {
        assert!(parse(b"not a real file at all", "x").is_err());
        assert!(!looks_like_dna_file(b">fasta\nACGT\n"));
    }

    #[test]
    fn a_truncated_file_still_yields_what_it_can() {
        let d = crate::bio::demo_plasmid();
        let bytes = write(&d);
        let cut = bytes.len() - 40;
        let back = parse(&bytes[..cut], "x").expect("partial parse");
        assert_eq!(back.seq, d.seq);
    }
}
