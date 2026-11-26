//! Single-pass GFF3 (and GTF) parser. Only `CDS` features are kept, grouped into
//! transcripts by their `Parent` attribute (GFF3), `transcript_id` (GTF) or, failing
//! those, their own `ID`.
//!
//! Grouping does not depend on line order: CDS lines of one transcript may be
//! interleaved with exons, UTRs or other transcripts.

use crate::dna;
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::io::BufRead;

/// Strand of a feature.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Strand {
    Forward,
    Reverse,
    /// `.` or `?`; treated as forward when extracting sequence.
    Unknown,
}

impl Strand {
    pub fn symbol(self) -> u8 {
        match self {
            Strand::Forward => b'+',
            Strand::Reverse => b'-',
            Strand::Unknown => b'.',
        }
    }
}

/// One CDS line: 1-based, inclusive coordinates and its phase (column 8).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Segment {
    pub start: usize,
    pub end: usize,
    /// Bases to skip at the 5' end (in the direction of transcription) to reach the
    /// first complete codon. `None` for `.`.
    pub phase: Option<u8>,
}

#[allow(clippy::len_without_is_empty)] // a segment always has length >= 1
impl Segment {
    pub fn len(&self) -> usize {
        self.end - self.start + 1
    }

    /// Append this segment's sequence, oriented 5'->3' for `strand`, to `out`.
    pub fn extract_into(&self, contig: &[u8], strand: Strand, out: &mut Vec<u8>) {
        let s = &contig[self.start - 1..self.end];
        match strand {
            Strand::Reverse => dna::revcomp_into(s, out),
            _ => out.extend_from_slice(s),
        }
    }
}

/// The CDS segments sharing one parent.
#[derive(Clone, Debug)]
pub struct Transcript {
    pub id: String,
    /// Index into [`Annotation::seqids`].
    pub seqid: u32,
    pub strand: Strand,
    /// Sorted by genomic start.
    pub segments: Vec<Segment>,
}

impl Transcript {
    /// Lowest start coordinate (1-based).
    pub fn start(&self) -> usize {
        self.segments[0].start
    }

    /// Highest end coordinate (1-based, inclusive).
    pub fn end(&self) -> usize {
        self.segments.iter().map(|s| s.end).max().unwrap_or(0)
    }

    /// Total CDS length.
    pub fn cds_len(&self) -> usize {
        self.segments.iter().map(Segment::len).sum()
    }

    /// Segments in transcription (5'->3') order.
    pub fn segments_5to3(&self) -> impl Iterator<Item = &Segment> {
        let n = self.segments.len();
        let rev = self.strand == Strand::Reverse;
        (0..n).map(move |k| &self.segments[if rev { n - 1 - k } else { k }])
    }

    /// Phase of the 5'-most segment (0 when unspecified).
    pub fn five_prime_phase(&self) -> usize {
        self.segments_5to3()
            .next()
            .and_then(|s| s.phase)
            .unwrap_or(0) as usize
    }

    /// Do all segments lie within a contig of length `len`?
    pub fn fits(&self, len: usize) -> bool {
        self.segments.iter().all(|s| s.end <= len)
    }

    /// Write the spliced CDS, 5'->3', into `out` (cleared first).
    /// The caller must check [`Transcript::fits`] first.
    pub fn splice_into(&self, contig: &[u8], out: &mut Vec<u8>) {
        out.clear();
        out.reserve(self.cds_len());
        for s in self.segments_5to3() {
            s.extract_into(contig, self.strand, out);
        }
    }
}

/// Counters collected while parsing, for warnings.
#[derive(Default, Debug, Clone)]
pub struct ParseReport {
    pub lines: usize,
    pub cds_lines: usize,
    pub unknown_strand: usize,
    /// CDS lines with no Parent / transcript_id / ID (named seqid:start-end).
    pub unnamed: usize,
    /// CDS lines with several comma-separated parents.
    pub multi_parent: usize,
    /// Parent IDs reused on another sequence or strand (kept as separate transcripts).
    pub split_ids: usize,
}

/// All CDS-bearing transcripts of a GFF, indexed by sequence.
#[derive(Default, Debug)]
pub struct Annotation {
    /// Sequence IDs in order of first appearance on a CDS line.
    pub seqids: Vec<String>,
    /// Transcript indices per sequence, in order of first appearance.
    pub by_seqid: Vec<Vec<u32>>,
    pub transcripts: Vec<Transcript>,
    pub report: ParseReport,
    seqid_map: HashMap<Vec<u8>, u32>,
}

impl Annotation {
    pub fn seqid_index(&self, name: &str) -> Option<u32> {
        self.seqid_map.get(name.as_bytes()).copied()
    }
}

struct Builder {
    ann: Annotation,
    keys: HashMap<Vec<u8>, u32>,
}

impl Builder {
    fn seqid(&mut self, name: &[u8]) -> u32 {
        if let Some(&i) = self.ann.seqid_map.get(name) {
            return i;
        }
        let i = self.ann.seqids.len() as u32;
        self.ann
            .seqids
            .push(String::from_utf8_lossy(name).into_owned());
        self.ann.by_seqid.push(Vec::new());
        self.ann.seqid_map.insert(name.to_vec(), i);
        i
    }

    fn new_transcript(&mut self, key: Vec<u8>, id: &[u8], seqid: u32, strand: Strand) -> u32 {
        let t = self.ann.transcripts.len() as u32;
        self.ann.transcripts.push(Transcript {
            id: String::from_utf8_lossy(id).into_owned(),
            seqid,
            strand,
            segments: Vec::with_capacity(4),
        });
        self.ann.by_seqid[seqid as usize].push(t);
        self.keys.insert(key, t);
        t
    }

    fn add(&mut self, id: &[u8], seqid: u32, strand: Strand, seg: Segment) {
        let t = match self.keys.get(id) {
            Some(&t) => {
                let tr = &self.ann.transcripts[t as usize];
                if tr.seqid == seqid && tr.strand == strand {
                    t
                } else {
                    // same parent on another sequence/strand: keep it apart
                    let mut alt = id.to_vec();
                    alt.push(0);
                    alt.extend_from_slice(&seqid.to_le_bytes());
                    alt.push(strand.symbol());
                    match self.keys.get(&alt) {
                        Some(&t) => t,
                        None => {
                            self.ann.report.split_ids += 1;
                            self.new_transcript(alt, id, seqid, strand)
                        }
                    }
                }
            }
            None => self.new_transcript(id.to_vec(), id, seqid, strand),
        };
        self.ann.transcripts[t as usize].segments.push(seg);
    }
}

fn trim(mut s: &[u8]) -> &[u8] {
    while let [b' ' | b'\t' | b'\r' | b'\n', rest @ ..] = s {
        s = rest;
    }
    while let [rest @ .., b' ' | b'\t' | b'\r' | b'\n'] = s {
        s = rest;
    }
    s
}

fn parse_pos(s: &[u8]) -> Option<usize> {
    if s.is_empty() || s.len() > 19 {
        return None;
    }
    let mut v = 0usize;
    for &b in s {
        if !b.is_ascii_digit() {
            return None;
        }
        v = v * 10 + (b - b'0') as usize;
    }
    Some(v)
}

/// The transcript key(s) of a CDS line, from its attribute column.
enum Key<'a> {
    Parents(&'a [u8]),
    Single(&'a [u8]),
    None,
}

fn transcript_key(attrs: &[u8]) -> Key<'_> {
    let mut id = None;
    let mut gtf = None;
    for field in attrs.split(|&b| b == b';') {
        let f = trim(field);
        if let Some(v) = f.strip_prefix(b"Parent=") {
            return Key::Parents(v);
        } else if let Some(v) = f.strip_prefix(b"transcript_id ") {
            let v = trim(v);
            gtf = Some(v.strip_prefix(b"\"").unwrap_or(v));
            gtf = gtf.map(|v| v.strip_suffix(b"\"").unwrap_or(v));
        } else if let Some(v) = f.strip_prefix(b"ID=") {
            id = Some(v);
        }
    }
    match gtf.or(id) {
        Some(v) if !v.is_empty() => Key::Single(v),
        _ => Key::None,
    }
}

/// Parse a GFF3/GTF stream, keeping CDS features. Parsing stops at a `##FASTA`
/// directive.
pub fn parse<R: BufRead>(mut r: R) -> Result<Annotation> {
    let mut b = Builder {
        ann: Annotation::default(),
        keys: HashMap::new(),
    };
    let mut line = Vec::with_capacity(4096);
    let mut lineno = 0usize;
    let mut last_seqid: Vec<u8> = Vec::new();
    let mut last_sidx = u32::MAX;

    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        lineno += 1;
        let mut l = &line[..];
        while let [rest @ .., b'\n' | b'\r'] = l {
            l = rest;
        }
        if l.is_empty() {
            continue;
        }
        if l[0] == b'#' {
            if l.starts_with(b"##FASTA") {
                break;
            }
            continue;
        }
        let mut cols = l.splitn(9, |&c| c == b'\t');
        let seqid = cols.next().unwrap_or_default();
        let _source = cols.next();
        match cols.next() {
            Some(b"CDS") => {}
            Some(_) => continue,
            None => bail!("GFF line {lineno}: fewer than 3 tab-separated columns"),
        }
        b.ann.report.cds_lines += 1;
        let (Some(start), Some(end), Some(_score), Some(strand), Some(phase)) = (
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
            cols.next(),
        ) else {
            bail!("GFF line {lineno}: CDS line has fewer than 8 tab-separated columns");
        };
        let attrs = cols.next().unwrap_or_default();

        let (Some(start), Some(end)) = (parse_pos(start), parse_pos(end)) else {
            bail!("GFF line {lineno}: start/end are not positive integers");
        };
        if start == 0 || start > end {
            bail!("GFF line {lineno}: invalid coordinates {start}-{end} (GFF is 1-based, start <= end)");
        }
        let strand = match strand {
            b"+" => Strand::Forward,
            b"-" => Strand::Reverse,
            _ => {
                b.ann.report.unknown_strand += 1;
                Strand::Unknown
            }
        };
        let phase = match phase {
            b"0" => Some(0),
            b"1" => Some(1),
            b"2" => Some(2),
            b"." => None,
            p => bail!(
                "GFF line {lineno}: invalid CDS phase '{}'",
                String::from_utf8_lossy(p)
            ),
        };
        let seg = Segment { start, end, phase };

        let sidx = if last_sidx != u32::MAX && seqid == last_seqid.as_slice() {
            last_sidx
        } else {
            last_sidx = b.seqid(seqid);
            last_seqid.clear();
            last_seqid.extend_from_slice(seqid);
            last_sidx
        };

        match transcript_key(attrs) {
            Key::Parents(ps) => {
                if ps.contains(&b',') {
                    b.ann.report.multi_parent += 1;
                }
                for p in ps.split(|&c| c == b',').filter(|p| !p.is_empty()) {
                    b.add(p, sidx, strand, seg);
                }
            }
            Key::Single(id) => b.add(id, sidx, strand, seg),
            Key::None => {
                b.ann.report.unnamed += 1;
                let name = format!("{}:{}-{}", String::from_utf8_lossy(seqid), start, end);
                b.add(name.as_bytes(), sidx, strand, seg);
            }
        }
    }
    b.ann.report.lines = lineno;

    for t in &mut b.ann.transcripts {
        t.segments.sort_unstable();
        t.segments.dedup();
    }
    Ok(b.ann)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ids(a: &Annotation) -> Vec<(&str, &str, usize)> {
        a.transcripts
            .iter()
            .map(|t| {
                (
                    a.seqids[t.seqid as usize].as_str(),
                    t.id.as_str(),
                    t.segments.len(),
                )
            })
            .collect()
    }

    #[test]
    fn groups_by_parent_regardless_of_order_and_ids() {
        let gff = b"##gff-version 3
chr1\t.\tgene\t1\t100\t.\t+\t.\tID=g1
chr1\t.\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1
chr1\t.\texon\t1\t10\t.\t+\t.\tParent=t1
chr1\t.\tCDS\t1\t10\t.\t+\t0\tID=t1.cds1;Parent=t1
chr1\t.\texon\t20\t30\t.\t+\t.\tParent=t1
chr2\t.\tCDS\t5\t9\t.\t-\t0\tID=x;Parent=t2
chr1\t.\tCDS\t20\t30\t.\t+\t2\tID=t1.cds2;Parent=t1
###
";
        let a = parse(&gff[..]).unwrap();
        assert_eq!(ids(&a), [("chr1", "t1", 2), ("chr2", "t2", 1)]);
        assert_eq!(a.report.cds_lines, 3);
        assert_eq!(a.transcripts[0].segments[1].phase, Some(2));
    }

    #[test]
    fn gtf_multi_parent_and_unnamed() {
        let gff = b"c\tx\tCDS\t1\t3\t.\t+\t0\tgene_id \"g\"; transcript_id \"tA\";
c\tx\tCDS\t7\t9\t.\t+\t0\tgene_id \"g\"; transcript_id \"tA\";
c\tx\tCDS\t11\t13\t.\t-\t.\tParent=p1,p2
c\tx\tCDS\t21\t23\t.\t.\t.\tNote=nothing
##FASTA
>c
ACGT
";
        let a = parse(&gff[..]).unwrap();
        assert_eq!(
            ids(&a),
            [
                ("c", "tA", 2),
                ("c", "p1", 1),
                ("c", "p2", 1),
                ("c", "c:21-23", 1)
            ]
        );
        assert_eq!(a.report.multi_parent, 1);
        assert_eq!(a.report.unnamed, 1);
        assert_eq!(a.report.unknown_strand, 1);
    }

    #[test]
    fn same_parent_on_two_sequences_is_split() {
        let gff = b"a\t.\tCDS\t1\t3\t.\t+\t0\tParent=t\nb\t.\tCDS\t1\t3\t.\t+\t0\tParent=t\n";
        let a = parse(&gff[..]).unwrap();
        assert_eq!(ids(&a), [("a", "t", 1), ("b", "t", 1)]);
        assert_eq!(a.report.split_ids, 1);
    }

    #[test]
    fn rejects_bad_lines() {
        assert!(parse(&b"a\t.\tCDS\t0\t3\t.\t+\t0\tParent=t\n"[..]).is_err());
        assert!(parse(&b"a\t.\tCDS\t5\t3\t.\t+\t0\tParent=t\n"[..]).is_err());
        assert!(parse(&b"a\t.\tCDS\t1\t3\t.\t+\t3\tParent=t\n"[..]).is_err());
        assert!(parse(&b"a\t.\tCDS\t1\t3\n"[..]).is_err());
    }

    #[test]
    fn splices_reverse_strand_in_transcription_order() {
        //            1234567890
        let contig = b"AAACCCGGGTTTACG";
        let gff = b"c\t.\tCDS\t1\t3\t.\t-\t0\tParent=t\nc\t.\tCDS\t7\t9\t.\t-\t0\tParent=t\n";
        let a = parse(&gff[..]).unwrap();
        let mut out = Vec::new();
        a.transcripts[0].splice_into(contig, &mut out);
        // revcomp(GGG) + revcomp(AAA)
        assert_eq!(out, b"CCCTTT");
    }
}
