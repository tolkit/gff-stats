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
    /// Index into [`Annotation::genes`].
    pub gene: u32,
    /// Index into [`Annotation::seqids`].
    pub seqid: u32,
    pub strand: Strand,
    /// Genetic code from a `transl_table=N` attribute on the transcript's CDS lines.
    pub transl_table: Option<u8>,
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
    /// Genes with transcripts on more than one sequence.
    pub split_genes: usize,
}

/// All CDS-bearing transcripts of a GFF, indexed by sequence.
#[derive(Default, Debug)]
pub struct Annotation {
    /// Sequence IDs in order of first appearance on a CDS line.
    pub seqids: Vec<String>,
    /// Transcript indices per sequence, in order of first appearance.
    pub by_seqid: Vec<Vec<u32>>,
    pub transcripts: Vec<Transcript>,
    /// Gene IDs, in order of first appearance among the transcripts.
    pub genes: Vec<String>,
    pub report: ParseReport,
    seqid_map: HashMap<Vec<u8>, u32>,
}

/// Feature types that are never the parent of a transcript; their lines are
/// skipped without reading attributes.
const LEAF_TYPES: &[&[u8]] = &[
    b"exon",
    b"five_prime_UTR",
    b"three_prime_UTR",
    b"UTR",
    b"5UTR",
    b"3UTR",
    b"start_codon",
    b"stop_codon",
    b"intron",
    b"cDNA_match",
    b"match_part",
];

/// `gene`, `pseudogene`, `ncRNA_gene`, `protein_coding_gene`... but not
/// `V_gene_segment` and friends, which are transcript-level in NCBI files.
fn is_gene_type(t: &[u8]) -> bool {
    t == b"gene" || t == b"pseudogene" || t.ends_with(b"_gene")
}

impl Annotation {
    pub fn seqid_index(&self, name: &str) -> Option<u32> {
        self.seqid_map.get(name.as_bytes()).copied()
    }
}

struct Builder {
    ann: Annotation,
    keys: HashMap<Vec<u8>, u32>,
    /// ID -> (first Parent, is a gene type), for non-CDS features with both.
    parents: HashMap<Vec<u8>, (Vec<u8>, bool)>,
    /// GTF gene_id per transcript.
    gtf_gene: Vec<Option<Vec<u8>>>,
}

/// Follow Parent links up from `id` to the first gene-typed feature, or to the
/// top of the hierarchy. A transcript with no recorded parent is its own gene.
fn resolve_gene<'a>(parents: &'a HashMap<Vec<u8>, (Vec<u8>, bool)>, id: &'a [u8]) -> &'a [u8] {
    let mut cur = id;
    for _ in 0..32 {
        match parents.get(cur) {
            None | Some((_, true)) => return cur,
            Some((p, false)) => cur = p,
        }
    }
    cur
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
            gene: u32::MAX,
            seqid,
            strand,
            transl_table: None,
            segments: Vec::with_capacity(4),
        });
        self.gtf_gene.push(None);
        self.ann.by_seqid[seqid as usize].push(t);
        self.keys.insert(key, t);
        t
    }

    /// Record the ID -> Parent link of a non-CDS feature.
    fn add_parent_link(&mut self, ftype: &[u8], attrs: &[u8]) {
        let (mut id, mut parent) = (None, None);
        for field in attrs.split(|&b| b == b';') {
            let f = trim(field);
            if let Some(v) = f.strip_prefix(b"ID=") {
                id = Some(v);
            } else if let Some(v) = f.strip_prefix(b"Parent=") {
                parent = v.split(|&c| c == b',').next();
            }
        }
        if let (Some(id), Some(p)) = (id, parent) {
            if !id.is_empty() && !p.is_empty() && !self.parents.contains_key(id) {
                self.parents
                    .insert(id.to_vec(), (p.to_vec(), is_gene_type(ftype)));
            }
        }
    }

    /// Give every transcript a gene: GTF gene_id, else the gene found by
    /// following Parent links.
    fn resolve_genes(&mut self) {
        let mut index: HashMap<Vec<u8>, u32> = HashMap::new();
        let mut gene_seqid: Vec<u32> = Vec::new();
        let mut split: Vec<bool> = Vec::new();
        for (i, t) in self.ann.transcripts.iter_mut().enumerate() {
            let name: &[u8] = match &self.gtf_gene[i] {
                Some(g) => g,
                None => resolve_gene(&self.parents, t.id.as_bytes()),
            };
            let g = match index.get(name) {
                Some(&g) => g,
                None => {
                    let g = self.ann.genes.len() as u32;
                    self.ann
                        .genes
                        .push(String::from_utf8_lossy(name).into_owned());
                    index.insert(name.to_vec(), g);
                    gene_seqid.push(t.seqid);
                    split.push(false);
                    g
                }
            };
            if gene_seqid[g as usize] != t.seqid && !split[g as usize] {
                split[g as usize] = true;
                self.ann.report.split_genes += 1;
            }
            t.gene = g;
        }
    }

    fn add(&mut self, id: &[u8], attrs: &CdsAttrs, seqid: u32, strand: Strand, seg: Segment) {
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
        if let Some(g) = attrs.gene.filter(|g| !g.is_empty()) {
            self.gtf_gene[t as usize].get_or_insert_with(|| g.to_vec());
        }
        let tr = &mut self.ann.transcripts[t as usize];
        if tr.transl_table.is_none() {
            tr.transl_table = attrs.transl_table;
        }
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

fn gtf_value(v: &[u8]) -> &[u8] {
    let v = trim(v);
    let v = v.strip_prefix(b"\"").unwrap_or(v);
    v.strip_suffix(b"\"").unwrap_or(v)
}

/// What a CDS line's attributes say about its transcript.
struct CdsAttrs<'a> {
    key: Key<'a>,
    /// GTF gene_id.
    gene: Option<&'a [u8]>,
    /// `transl_table=N` (NCBI GFF3).
    transl_table: Option<u8>,
}

/// Read a CDS line's attribute column.
fn cds_attrs(attrs: &[u8]) -> Result<CdsAttrs<'_>, String> {
    let mut id = None;
    let mut parent = None;
    let mut gtf = None;
    let mut gene = None;
    let mut table = None;
    for field in attrs.split(|&b| b == b';') {
        let f = trim(field);
        if let Some(v) = f.strip_prefix(b"Parent=") {
            parent = Some(v);
        } else if let Some(v) = f.strip_prefix(b"transcript_id ") {
            gtf = Some(gtf_value(v));
        } else if let Some(v) = f.strip_prefix(b"gene_id ") {
            gene = Some(gtf_value(v));
        } else if let Some(v) = f.strip_prefix(b"ID=") {
            id = Some(v);
        } else if let Some(v) = f.strip_prefix(b"transl_table=") {
            let n = parse_pos(v)
                .filter(|&n| n <= 255)
                .ok_or_else(|| format!("invalid transl_table '{}'", String::from_utf8_lossy(v)))?;
            table = Some(n as u8);
        }
    }
    let key = match (parent, gtf.or(id)) {
        (Some(p), _) => Key::Parents(p),
        (None, Some(v)) if !v.is_empty() => Key::Single(v),
        _ => Key::None,
    };
    Ok(CdsAttrs {
        key,
        gene,
        transl_table: table,
    })
}

/// Parse a GFF3/GTF stream, keeping CDS features. Parsing stops at a `##FASTA`
/// directive.
pub fn parse<R: BufRead>(mut r: R) -> Result<Annotation> {
    let mut b = Builder {
        ann: Annotation::default(),
        keys: HashMap::new(),
        parents: HashMap::new(),
        gtf_gene: Vec::new(),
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
            Some(ftype) => {
                if !LEAF_TYPES.contains(&ftype) {
                    if let Some(attrs) = cols.nth(5) {
                        b.add_parent_link(ftype, attrs);
                    }
                }
                continue;
            }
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

        let a = cds_attrs(attrs).map_err(|e| anyhow::anyhow!("GFF line {lineno}: {e}"))?;
        match a.key {
            Key::Parents(ps) => {
                if ps.contains(&b',') {
                    b.ann.report.multi_parent += 1;
                }
                for p in ps.split(|&c| c == b',').filter(|p| !p.is_empty()) {
                    b.add(p, &a, sidx, strand, seg);
                }
            }
            Key::Single(id) => b.add(id, &a, sidx, strand, seg),
            Key::None => {
                b.ann.report.unnamed += 1;
                let name = format!("{}:{}-{}", String::from_utf8_lossy(seqid), start, end);
                b.add(name.as_bytes(), &a, sidx, strand, seg);
            }
        }
    }
    b.ann.report.lines = lineno;

    for t in &mut b.ann.transcripts {
        t.segments.sort_unstable();
        t.segments.dedup();
    }
    b.resolve_genes();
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

    fn genes(a: &Annotation) -> Vec<(&str, &str)> {
        a.transcripts
            .iter()
            .map(|t| (t.id.as_str(), a.genes[t.gene as usize].as_str()))
            .collect()
    }

    #[test]
    fn resolves_genes_through_parent_links() {
        let gff = b"c\t.\tgene\t1\t100\t.\t+\t.\tID=g1
c\t.\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g1
c\t.\tCDS\t1\t9\t.\t+\t0\tParent=t1
c\t.\tCDS\t1\t9\t.\t+\t0\tParent=t2
c\t.\tmRNA\t1\t100\t.\t+\t.\tID=t2;Parent=g1
c\t.\tCDS\t20\t28\t.\t+\t0\tParent=gX
c\t.\tCDS\t30\t38\t.\t+\t0\tParent=orphan
c\t.\tgene\t40\t90\t.\t+\t.\tID=g3
c\t.\tV_gene_segment\t40\t90\t.\t+\t.\tID=seg;Parent=g3
c\t.\texon\t40\t90\t.\t+\t.\tID=e1;Parent=seg
c\t.\tCDS\t40\t48\t.\t+\t0\tParent=seg
c\t.\tgene\t50\t90\t.\t+\t.\tID=g4;Parent=operon1
c\t.\tmRNA\t50\t90\t.\t+\t.\tID=t4;Parent=g4
c\t.\tCDS\t50\t58\t.\t+\t0\tParent=t4
";
        let a = parse(&gff[..]).unwrap();
        assert_eq!(
            genes(&a),
            [
                ("t1", "g1"),
                ("t2", "g1"), // mRNA line after its CDS
                ("gX", "gX"), // CDS parented by a gene directly
                ("orphan", "orphan"),
                ("seg", "g3"), // walks past V_gene_segment
                ("t4", "g4"),  // stops at the gene, not the operon
            ]
        );
        assert_eq!(a.genes, ["g1", "gX", "orphan", "g3", "g4"]);
    }

    #[test]
    fn gtf_gene_id_and_split_genes() {
        let gtf = b"a\tx\tCDS\t1\t3\t.\t+\t0\tgene_id \"G\"; transcript_id \"T1\";
b\tx\tCDS\t1\t3\t.\t+\t0\tgene_id \"G\"; transcript_id \"T2\";
";
        let a = parse(&gtf[..]).unwrap();
        assert_eq!(genes(&a), [("T1", "G"), ("T2", "G")]);
        assert_eq!(a.report.split_genes, 1);
    }

    #[test]
    fn transl_table_attribute() {
        let gff = b"MT\t.\tCDS\t1\t9\t.\t+\t0\tParent=cox1;transl_table=5
MT\t.\tCDS\t20\t28\t.\t+\t0\tParent=cox1
c\t.\tCDS\t1\t9\t.\t+\t0\tParent=n1
";
        let a = parse(&gff[..]).unwrap();
        let t: Vec<Option<u8>> = a.transcripts.iter().map(|t| t.transl_table).collect();
        assert_eq!(t, [Some(5), None]);
        assert!(parse(&b"c\t.\tCDS\t1\t9\t.\t+\t0\tParent=x;transl_table=five\n"[..]).is_err());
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
