//! Single-pass GFF3 (and GTF) parser. Only `CDS` features are kept, grouped into
//! transcripts by their `Parent` attribute (GFF3), `transcript_id` (GTF) or, failing
//! those, their own `ID`.
//!
//! Grouping does not depend on line order: CDS lines of one transcript may be
//! interleaved with exons, UTRs or other transcripts. Segments are joined in
//! `exon_number` order when every CDS line of a transcript has a distinct one, so
//! trans-spliced genes (exons out of genomic order, or on both strands) are
//! assembled correctly; otherwise in coordinate order.

use crate::dna;
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::io::BufRead;

/// Strand of a feature.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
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

/// Sequences by annotation index: a batch of FASTA records, or a single contig.
pub trait Seqs {
    /// The sequence with index `seqid` in [`Annotation::seqids`], if available.
    fn get(&self, seqid: u32) -> Option<&[u8]>;
}

/// A single contig answers for every index: enough for transcripts on one sequence.
impl Seqs for [u8] {
    fn get(&self, _: u32) -> Option<&[u8]> {
        Some(self)
    }
}

impl<const N: usize> Seqs for [u8; N] {
    fn get(&self, _: u32) -> Option<&[u8]> {
        Some(self)
    }
}

impl Seqs for Vec<u8> {
    fn get(&self, _: u32) -> Option<&[u8]> {
        Some(self)
    }
}

/// One CDS line: 1-based, inclusive coordinates, phase (column 8), strand, its
/// `exon_number` attribute if it has one, and its sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Segment {
    pub start: usize,
    pub end: usize,
    /// Bases to skip at the 5' end (in the direction of transcription) to reach the
    /// first complete codon. `None` for `.`.
    pub phase: Option<u8>,
    pub strand: Strand,
    /// Position in transcription order (`exon_number`).
    pub rank: Option<u32>,
    /// Index into [`Annotation::seqids`]; differs from the transcript's for exons on
    /// another sequence.
    pub seqid: u32,
    /// On a circular sequence (`Is_circular=true` in the GFF, or
    /// [`ParseOptions::circular`]): `end` may exceed the sequence length, up to twice
    /// it, for a segment that crosses the origin (the GFF3 convention).
    pub circular: bool,
}

#[allow(clippy::len_without_is_empty)] // a segment always has length >= 1
impl Segment {
    pub fn len(&self) -> usize {
        self.end - self.start + 1
    }

    /// Does the segment lie within a sequence of length `len` (wrapping past the
    /// origin if the sequence is circular)?
    pub fn fits(&self, len: usize) -> bool {
        self.end <= len || (self.circular && self.end <= 2 * len && self.len() <= len)
    }

    /// The segment's bases as one or two forward ranges of 1-based positions within
    /// `1..=len` (two when it crosses the origin). The caller checks [`Segment::fits`].
    pub fn pieces(&self, len: usize) -> ([(usize, usize); 2], usize) {
        if self.end <= len {
            ([(self.start, self.end), (0, 0)], 1)
        } else if self.start > len {
            ([(self.start - len, self.end - len), (0, 0)], 1)
        } else {
            ([(self.start, len), (1, self.end - len)], 2)
        }
    }

    /// Append this segment's sequence, oriented 5'->3' on its strand, to `out`.
    /// `contig` is the segment's sequence; the caller checks [`Segment::fits`].
    pub fn extract_into(&self, contig: &[u8], out: &mut Vec<u8>) {
        let (p, n) = self.pieces(contig.len());
        if self.strand == Strand::Reverse {
            for &(a, b) in p[..n].iter().rev() {
                dna::revcomp_into(&contig[a - 1..b], out);
            }
        } else {
            for &(a, b) in &p[..n] {
                out.extend_from_slice(&contig[a - 1..b]);
            }
        }
    }

    /// Offset (5'->3') of genomic position `pos` within the segment, if it holds it.
    /// On a circular sequence of length `len`, `pos` and `pos + len` are the same base.
    pub fn offset_of(&self, pos: usize, len: usize) -> Option<usize> {
        let q = if pos < self.start && self.circular {
            pos + len
        } else {
            pos
        };
        (self.start <= q && q <= self.end).then(|| {
            if self.strand == Strand::Reverse {
                self.end - q
            } else {
                q - self.start
            }
        })
    }
}

/// An RNA edit in a transcript's CDS: its sequence and genomic position (1-based)
/// and the base before and after editing, in the transcript's sense (`C` -> `T`
/// for C-to-U).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Edit {
    pub pos: usize,
    pub from: u8,
    pub to: u8,
    pub seqid: u32,
}

/// The CDS segments sharing one parent.
#[derive(Clone, Debug)]
pub struct Transcript {
    pub id: String,
    /// Index into [`Annotation::genes`].
    pub gene: u32,
    /// Index into [`Annotation::seqids`]: the sequence the transcript is reported
    /// on (for exons on several sequences, that of the first exon).
    pub seqid: u32,
    /// Strand of the segments; `Unknown` also for a trans-spliced transcript with
    /// segments on both strands.
    pub strand: Strand,
    /// Genetic code from a `transl_table=N` attribute on the transcript's CDS lines.
    pub transl_table: Option<u8>,
    /// In transcription (5'->3') order: by `exon_number` when every segment has a
    /// distinct one, otherwise by coordinate (descending on the minus strand).
    pub segments: Vec<Segment>,
    /// RNA edits inside the CDS (only read with [`ParseOptions::edits`]), by position.
    pub edits: Vec<Edit>,
}

impl Transcript {
    /// Lowest start coordinate (1-based).
    pub fn start(&self) -> usize {
        self.segments.iter().map(|s| s.start).min().unwrap_or(0)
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
        self.segments.iter()
    }

    /// Lowest start and highest end of the segments on the transcript's own
    /// sequence (all segments, unless it has exons on several sequences).
    pub fn home_extent(&self) -> (usize, usize) {
        let home = self.segments.iter().filter(|s| s.seqid == self.seqid);
        let start = home.clone().map(|s| s.start).min().unwrap_or(0);
        (start, home.map(|s| s.end).max().unwrap_or(0))
    }

    /// Does the transcript have exons on more than one sequence?
    pub fn multi_sequence(&self) -> bool {
        self.segments.iter().any(|s| s.seqid != self.seqid)
    }

    /// Phase of the 5'-most segment (0 when unspecified).
    pub fn five_prime_phase(&self) -> usize {
        self.segments_5to3()
            .next()
            .and_then(|s| s.phase)
            .unwrap_or(0) as usize
    }

    /// Are all segments' sequences available, and does each segment fit its
    /// sequence (wrapping on circular ones)?
    pub fn fits<S: Seqs + ?Sized>(&self, seqs: &S) -> bool {
        self.segments
            .iter()
            .all(|s| seqs.get(s.seqid).is_some_and(|c| s.fits(c.len())))
    }

    /// Does a segment cross (or lie past) the origin of a circular sequence?
    pub fn wraps<S: Seqs + ?Sized>(&self, seqs: &S) -> bool {
        self.segments
            .iter()
            .any(|s| seqs.get(s.seqid).is_some_and(|c| s.end > c.len()))
    }

    /// Write the spliced CDS, 5'->3', into `out` (cleared first).
    /// The caller must check [`Transcript::fits`] first.
    pub fn splice_into<S: Seqs + ?Sized>(&self, seqs: &S, out: &mut Vec<u8>) {
        out.clear();
        out.reserve(self.cds_len());
        for s in self.segments_5to3() {
            s.extract_into(seqs.get(s.seqid).expect("checked by fits"), out);
        }
        if !self.edits.is_empty() {
            self.apply_edits(seqs, out);
        }
    }

    /// Write segment `k` (index into `segments`), with its edits, into `out`
    /// (cleared first).
    pub fn segment_into<S: Seqs + ?Sized>(&self, k: usize, seqs: &S, out: &mut Vec<u8>) {
        out.clear();
        let s = &self.segments[k];
        let contig = seqs.get(s.seqid).expect("checked by fits");
        s.extract_into(contig, out);
        for e in self.edits.iter().filter(|e| e.seqid == s.seqid) {
            if let Some(i) = s.offset_of(e.pos, contig.len()) {
                edit_base(&mut out[i], e);
            }
        }
    }

    /// Offset of edit `e` in the spliced CDS, if a segment holds it.
    fn cds_offset<S: Seqs + ?Sized>(&self, e: &Edit, seqs: &S) -> Option<usize> {
        let mut acc = 0;
        for s in &self.segments {
            if s.seqid == e.seqid {
                if let Some(i) = s.offset_of(e.pos, seqs.get(s.seqid)?.len()) {
                    return Some(acc + i);
                }
            }
            acc += s.len();
        }
        None
    }

    /// Apply the edits to this transcript's spliced CDS.
    fn apply_edits<S: Seqs + ?Sized>(&self, seqs: &S, cds: &mut [u8]) {
        for e in &self.edits {
            if let Some(b) = self.cds_offset(e, seqs).and_then(|i| cds.get_mut(i)) {
                edit_base(b, e);
            }
        }
    }

    /// How many edits match the genome (the transcript-sense base is
    /// `edited_from`) and how many do not; only matching edits are applied.
    pub fn check_edits<S: Seqs + ?Sized>(&self, seqs: &S) -> (usize, usize) {
        let mut ok = 0;
        for e in &self.edits {
            let Some(contig) = seqs.get(e.seqid) else {
                continue;
            };
            let len = contig.len();
            let s = self
                .segments
                .iter()
                .find(|s| s.seqid == e.seqid && s.offset_of(e.pos, len).is_some());
            let (Some(s), true) = (s, len > 0) else {
                continue;
            };
            let g = contig[(e.pos - 1) % len];
            let b = if s.strand == Strand::Reverse {
                dna::COMPLEMENT[g as usize]
            } else {
                g
            };
            ok += (b.to_ascii_uppercase() == e.from) as usize;
        }
        (ok, self.edits.len() - ok)
    }
}

/// Replace `b` by the edited base if it is the base the edit expects.
fn edit_base(b: &mut u8, e: &Edit) {
    if b.to_ascii_uppercase() == e.from {
        *b = if b.is_ascii_lowercase() {
            e.to.to_ascii_lowercase()
        } else {
            e.to
        };
    }
}

/// What to read besides CDS lines.
#[derive(Clone, Copy, Debug, Default)]
pub struct ParseOptions {
    /// Read RNA edits: features of any type with `edited_from=` and `edited_to=`
    /// attributes (as poa writes them on `sequence_alteration` lines), attached to
    /// the transcript whose CDS `ID` (or transcript ID) is their `Parent`.
    pub edits: bool,
    /// Treat every sequence as circular, not just those a feature marks with
    /// `Is_circular=true`.
    pub circular: bool,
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
    /// Parent IDs reused on another sequence, or with CDS on both strands but no
    /// `exon_number` on every line (kept as separate transcripts).
    pub split_ids: usize,
    /// Transcripts joined in `exon_number` order with segments on both strands.
    pub mixed_strand: usize,
    /// Transcripts on one strand whose `exon_number` order is not coordinate order.
    pub reordered: usize,
    /// Transcripts joined in `exon_number` order from exons on several sequences.
    pub cross_sequence: usize,
    /// Sequences marked `Is_circular=true` (that carry CDS).
    pub circular_seqs: usize,
    /// Edit features read (with [`ParseOptions::edits`]).
    pub edits: usize,
    /// ... attached to at least one transcript.
    pub edits_attached: usize,
    /// Edit lines that could not be read (not one base, no strand, bad bases).
    pub edits_bad: usize,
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
    /// CDS `ID` -> transcripts (only with edits).
    cds_ids: HashMap<Vec<u8>, Vec<u32>>,
    edits: Vec<RawEdit>,
    /// Sequences marked `Is_circular=true`.
    circular: std::collections::HashSet<Vec<u8>>,
    /// Sequence lengths from `##sequence-region` lines and `region` features.
    lengths: HashMap<Vec<u8>, usize>,
}

/// An edit line before it is attached to transcripts.
struct RawEdit {
    seqid: Vec<u8>,
    pos: usize,
    strand: Strand,
    parent: Vec<u8>,
    edit: Edit,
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

/// Does every segment have an `exon_number`, all different?
fn ranked(segs: &[Segment]) -> bool {
    let mut r = Vec::with_capacity(segs.len());
    for s in segs {
        match s.rank {
            Some(x) => r.push(x),
            None => return false,
        }
    }
    r.sort_unstable();
    r.windows(2).all(|w| w[0] != w[1])
}

/// Coordinate-sorted segments of one strand into transcription order.
fn coordinate_order(segs: &mut [Segment]) {
    segs.sort_unstable_by_key(|s| (s.start, s.end));
    if segs.first().is_some_and(|s| s.strand == Strand::Reverse) {
        segs.reverse();
    }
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
            edits: Vec::new(),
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

    /// Join the per-sequence parts of a parent (see [`Builder::add`]) into one
    /// transcript when every CDS line across them has a distinct `exon_number`: a
    /// trans-spliced gene with exons on several sequences (multipartite plant
    /// mitogenomes). It is reported on the sequence of its first exon.
    fn merge_across_sequences(&mut self) {
        let mut parts: HashMap<&str, Vec<usize>> = HashMap::new();
        for (i, t) in self.ann.transcripts.iter().enumerate() {
            parts.entry(t.id.as_str()).or_default().push(i);
        }
        let mut groups: Vec<Vec<usize>> = parts.into_values().filter(|v| v.len() > 1).collect();
        if groups.is_empty() {
            return;
        }
        groups.sort_unstable();
        let mut dead = vec![false; self.ann.transcripts.len()];
        for g in groups {
            let all: Vec<Segment> = g
                .iter()
                .flat_map(|&i| self.ann.transcripts[i].segments.iter().copied())
                .collect();
            if !ranked(&all) {
                continue;
            }
            let first = all.iter().min_by_key(|s| s.rank).expect("non-empty").seqid;
            let home = *g
                .iter()
                .find(|&&i| self.ann.transcripts[i].seqid == first)
                .expect("a part on each sequence");
            for &i in &g {
                if i != home {
                    dead[i] = true;
                    if self.gtf_gene[home].is_none() {
                        self.gtf_gene[home] = self.gtf_gene[i].take();
                    }
                }
            }
            self.ann.transcripts[home].segments = all;
            self.ann.report.cross_sequence += 1;
            self.ann.report.split_ids -= g.len() - 1;
        }
        // drop the merged-away parts and renumber
        let mut new_index = vec![u32::MAX; dead.len()];
        let mut k = 0u32;
        for (i, d) in dead.iter().enumerate() {
            if !d {
                new_index[i] = k;
                k += 1;
            }
        }
        let mut i = 0;
        self.ann.transcripts.retain(|_| {
            i += 1;
            !dead[i - 1]
        });
        let mut i = 0;
        self.gtf_gene.retain(|_| {
            i += 1;
            !dead[i - 1]
        });
        for list in &mut self.ann.by_seqid {
            list.retain(|&t| !dead[t as usize]);
            for t in list.iter_mut() {
                *t = new_index[*t as usize];
            }
        }
        // a CDS ID of a merged-away part names the merged transcript, which edits
        // find again by transcript ID
        for v in self.cds_ids.values_mut() {
            v.retain(|&t| !dead[t as usize]);
            for t in v.iter_mut() {
                *t = new_index[*t as usize];
            }
        }
    }

    /// Put each transcript's segments in transcription order: by `exon_number` when
    /// every segment has a distinct one (which may mix strands: trans-splicing),
    /// else by coordinate. A transcript on both strands without exon numbers is
    /// split into one transcript per strand.
    fn order_segments(&mut self) {
        let n = self.ann.transcripts.len();
        for i in 0..n {
            let t = &mut self.ann.transcripts[i];
            t.segments.sort_unstable();
            t.segments.dedup();
            let first = t.segments[0].strand;
            let single = t.segments.iter().all(|s| s.strand == first);
            if ranked(&t.segments) {
                let mut coord = t.segments.clone();
                coordinate_order(&mut coord);
                t.segments.sort_by_key(|s| s.rank);
                let one_seq = t.segments.iter().all(|s| s.seqid == t.seqid);
                if single && !one_seq {
                    t.strand = first;
                } else if single {
                    t.strand = first;
                    self.ann.report.reordered += (coord != t.segments) as usize;
                } else {
                    t.strand = Strand::Unknown;
                    self.ann.report.mixed_strand += 1;
                }
                continue;
            }
            if single {
                t.strand = first;
                coordinate_order(&mut t.segments);
                continue;
            }
            // both strands, no usable exon numbers: one transcript per strand,
            // keeping the strand seen first on this transcript's index
            let keep = t.strand;
            let all = std::mem::take(&mut t.segments);
            let (seqid, id, table) = (t.seqid, t.id.clone(), t.transl_table);
            let mut strands: Vec<Strand> = all.iter().map(|s| s.strand).collect();
            strands.sort_unstable();
            strands.dedup();
            let slot = &mut self.ann.by_seqid[seqid as usize];
            let mut at = slot
                .iter()
                .position(|&x| x as usize == i)
                .unwrap_or(slot.len() - 1);
            for strand in strands {
                let mut segs: Vec<Segment> =
                    all.iter().filter(|s| s.strand == strand).copied().collect();
                coordinate_order(&mut segs);
                if strand == keep {
                    let t = &mut self.ann.transcripts[i];
                    t.segments = segs;
                    t.strand = strand;
                    continue;
                }
                let k = self.ann.transcripts.len() as u32;
                self.ann.transcripts.push(Transcript {
                    id: id.clone(),
                    gene: u32::MAX,
                    seqid,
                    strand,
                    transl_table: table,
                    segments: segs,
                    edits: Vec::new(),
                });
                self.gtf_gene.push(self.gtf_gene[i].clone());
                at += 1;
                self.ann.by_seqid[seqid as usize].insert(at, k);
                self.ann.report.split_ids += 1;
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

    fn add(
        &mut self,
        id: &[u8],
        attrs: &CdsAttrs,
        seqid: u32,
        strand: Strand,
        seg: Segment,
    ) -> u32 {
        let t = match self.keys.get(id) {
            Some(&t) => {
                let tr = &self.ann.transcripts[t as usize];
                if tr.seqid == seqid {
                    t
                } else {
                    // same parent on another sequence: keep it apart
                    let mut alt = id.to_vec();
                    alt.push(0);
                    alt.extend_from_slice(&seqid.to_le_bytes());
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
        t
    }

    /// Read an edit line (start, end, strand and attribute columns).
    fn add_edit(&mut self, seqid: &[u8], start: &[u8], end: &[u8], strand: &[u8], attrs: &[u8]) {
        self.ann.report.edits += 1;
        let (mut parent, mut from, mut to) = (None, None, None);
        for field in attrs.split(|&b| b == b';') {
            let f = trim(field);
            if let Some(v) = f.strip_prefix(b"Parent=") {
                parent = v.split(|&c| c == b',').next();
            } else if let Some(v) = f.strip_prefix(b"edited_from=") {
                from = edit_letter(v);
            } else if let Some(v) = f.strip_prefix(b"edited_to=") {
                to = edit_letter(v);
            }
        }
        let strand = match strand {
            b"+" => Some(Strand::Forward),
            b"-" => Some(Strand::Reverse),
            _ => None,
        };
        match (parse_pos(start), parse_pos(end), strand, parent, from, to) {
            (Some(a), Some(b), Some(strand), Some(p), Some(from), Some(to)) if a == b && a > 0 => {
                self.edits.push(RawEdit {
                    seqid: seqid.to_vec(),
                    pos: a,
                    strand,
                    parent: p.to_vec(),
                    edit: Edit {
                        pos: a,
                        from,
                        to,
                        seqid: u32::MAX,
                    },
                });
            }
            _ => self.ann.report.edits_bad += 1,
        }
    }

    /// Attach edits to the transcripts whose CDS ID or transcript ID is their
    /// Parent, and whose segment on the edit's strand contains the position.
    fn attach_edits(&mut self) {
        let mut by_id: HashMap<&[u8], Vec<u32>> = HashMap::new();
        for (i, t) in self.ann.transcripts.iter().enumerate() {
            by_id.entry(t.id.as_bytes()).or_default().push(i as u32);
        }
        let mut targets: Vec<(u32, Edit)> = Vec::new();
        for e in &self.edits {
            let Some(&sidx) = self.ann.seqid_map.get(&e.seqid) else {
                continue;
            };
            // transcript IDs the parent names: CDS ID -> its transcripts, or itself
            let mut names: Vec<&[u8]> = self
                .cds_ids
                .get(&e.parent)
                .into_iter()
                .flatten()
                .map(|&t| self.ann.transcripts[t as usize].id.as_bytes())
                .collect();
            names.push(&e.parent);
            names.sort_unstable();
            names.dedup();
            let before = targets.len();
            for name in names {
                for &t in by_id.get(name).into_iter().flatten() {
                    let tr = &self.ann.transcripts[t as usize];
                    let len = self.lengths.get(&e.seqid).copied().unwrap_or(0);
                    // an edit on a circular sequence may be written past the origin
                    // (pos + len) or not; store it in its segment's coordinates
                    let at = tr.segments.iter().find_map(|s| {
                        let ok = s.seqid == sidx && s.strand == e.strand;
                        [e.pos, e.pos + len]
                            .into_iter()
                            .find(|&q| ok && s.start <= q && q <= s.end)
                    });
                    if let Some(pos) = at {
                        targets.push((
                            t,
                            Edit {
                                pos,
                                seqid: sidx,
                                ..e.edit
                            },
                        ));
                    }
                }
            }
            self.ann.report.edits_attached += (targets.len() > before) as usize;
        }
        for (t, e) in targets {
            self.ann.transcripts[t as usize].edits.push(e);
        }
        for t in &mut self.ann.transcripts {
            t.edits.sort_unstable();
            t.edits.dedup();
        }
    }
}

/// A base letter of an edit (`U` read as `T`).
fn edit_letter(v: &[u8]) -> Option<u8> {
    match trim(v) {
        [b] if b"ACGTUacgtu".contains(b) => Some(match b.to_ascii_uppercase() {
            b'U' => b'T',
            x => x,
        }),
        _ => None,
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
    /// The CDS line's own `ID`.
    id: Option<&'a [u8]>,
    /// GTF gene_id.
    gene: Option<&'a [u8]>,
    /// `transl_table=N` (NCBI GFF3).
    transl_table: Option<u8>,
    /// `exon_number=N` (GFF3) or `exon_number "N"` (GTF).
    rank: Option<u32>,
}

/// Read a CDS line's attribute column.
fn cds_attrs(attrs: &[u8]) -> Result<CdsAttrs<'_>, String> {
    let mut id = None;
    let mut parent = None;
    let mut gtf = None;
    let mut gene = None;
    let mut table = None;
    let mut rank = None;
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
        } else if let Some(v) = f
            .strip_prefix(b"exon_number=")
            .or_else(|| f.strip_prefix(b"exon_number "))
        {
            rank = parse_pos(gtf_value(v)).and_then(|n| u32::try_from(n).ok());
        }
    }
    let key = match (parent, gtf.or(id)) {
        (Some(p), _) => Key::Parents(p),
        (None, Some(v)) if !v.is_empty() => Key::Single(v),
        _ => Key::None,
    };
    Ok(CdsAttrs {
        key,
        id,
        gene,
        transl_table: table,
        rank,
    })
}

/// Parse a GFF3/GTF stream, keeping CDS features. Parsing stops at a `##FASTA`
/// directive.
pub fn parse<R: BufRead>(r: R) -> Result<Annotation> {
    parse_with(r, ParseOptions::default())
}

/// [`parse`], optionally reading RNA edits too.
pub fn parse_with<R: BufRead>(mut r: R, opts: ParseOptions) -> Result<Annotation> {
    let mut b = Builder {
        ann: Annotation::default(),
        keys: HashMap::new(),
        parents: HashMap::new(),
        gtf_gene: Vec::new(),
        cds_ids: HashMap::new(),
        edits: Vec::new(),
        circular: Default::default(),
        lengths: HashMap::new(),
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
            if let Some(rest) = l.strip_prefix(b"##sequence-region") {
                let f: Vec<&[u8]> = rest
                    .split(|c| c.is_ascii_whitespace())
                    .filter(|x| !x.is_empty())
                    .collect();
                if let (Some(name), Some(end)) = (f.first(), f.get(2).and_then(|e| parse_pos(e))) {
                    b.lengths.entry(name.to_vec()).or_insert(end);
                }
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
                    let (start, end) = (cols.next(), cols.next());
                    let (_score, strand, _phase) = (cols.next(), cols.next(), cols.next());
                    if let Some(attrs) = cols.next() {
                        if attrs.windows(16).any(|w| w == b"Is_circular=true") {
                            b.circular.insert(seqid.to_vec());
                            if let Some(e) = end.and_then(parse_pos) {
                                b.lengths.entry(seqid.to_vec()).or_insert(e);
                            }
                        }
                        b.add_parent_link(ftype, attrs);
                        if opts.edits && attrs.windows(10).any(|w| w == b"edited_to=") {
                            b.add_edit(
                                seqid,
                                start.unwrap_or_default(),
                                end.unwrap_or_default(),
                                strand.unwrap_or_default(),
                                attrs,
                            );
                        }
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

        let sidx = if last_sidx != u32::MAX && seqid == last_seqid.as_slice() {
            last_sidx
        } else {
            last_sidx = b.seqid(seqid);
            last_seqid.clear();
            last_seqid.extend_from_slice(seqid);
            last_sidx
        };

        let a = cds_attrs(attrs).map_err(|e| anyhow::anyhow!("GFF line {lineno}: {e}"))?;
        let seg = Segment {
            start,
            end,
            phase,
            strand,
            rank: a.rank,
            seqid: sidx,
            circular: false,
        };
        match a.key {
            Key::Parents(ps) => {
                if ps.contains(&b',') {
                    b.ann.report.multi_parent += 1;
                }
                for p in ps.split(|&c| c == b',').filter(|p| !p.is_empty()) {
                    let t = b.add(p, &a, sidx, strand, seg);
                    if let (true, Some(id)) = (opts.edits, a.id) {
                        b.cds_ids.entry(id.to_vec()).or_default().push(t);
                    }
                }
            }
            Key::Single(id) => {
                b.add(id, &a, sidx, strand, seg);
            }
            Key::None => {
                b.ann.report.unnamed += 1;
                let name = format!("{}:{}-{}", String::from_utf8_lossy(seqid), start, end);
                b.add(name.as_bytes(), &a, sidx, strand, seg);
            }
        }
    }
    b.ann.report.lines = lineno;

    b.merge_across_sequences();
    b.order_segments();
    let circ: Vec<bool> = b
        .ann
        .seqids
        .iter()
        .map(|n| opts.circular || b.circular.contains(n.as_bytes()))
        .collect();
    b.ann.report.circular_seqs = circ.iter().filter(|&&c| c).count();
    for t in &mut b.ann.transcripts {
        for s in &mut t.segments {
            s.circular = circ[s.seqid as usize];
        }
    }
    if opts.edits {
        b.attach_edits();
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

    fn spliced(gff: &[u8], contig: &[u8]) -> (Vec<Vec<u8>>, ParseReport, Vec<Strand>) {
        let a = parse(gff).unwrap();
        let mut seqs = Vec::new();
        for t in &a.transcripts {
            let mut out = Vec::new();
            t.splice_into(contig, &mut out);
            seqs.push(out);
        }
        let strands = a.transcripts.iter().map(|t| t.strand).collect();
        (seqs, a.report, strands)
    }

    #[test]
    fn trans_spliced_exons_on_both_strands() {
        // exon 1 (+) at 1-6 = ATG GCC; exon 2 (-) at 13-18 = revcomp(TTATCC) = GGA TAA
        let contig = b"ATGGCCnnnnnnTTATCC";
        let gff = b"c\t.\tCDS\t13\t18\t.\t-\t0\tParent=t;exon_number=2
c\t.\tCDS\t1\t6\t.\t+\t0\tParent=t;exon_number=1
";
        let (seqs, r, strands) = spliced(gff, contig);
        assert_eq!(seqs, [b"ATGGCCGGATAA".to_vec()]);
        assert_eq!(strands, [Strand::Unknown]);
        assert_eq!((r.mixed_strand, r.split_ids), (1, 0));
        // the same in GTF
        let gtf =
            b"c\tx\tCDS\t13\t18\t.\t-\t0\tgene_id \"g\"; transcript_id \"t\"; exon_number \"2\";
c\tx\tCDS\t1\t6\t.\t+\t0\tgene_id \"g\"; transcript_id \"t\"; exon_number \"1\";
";
        assert_eq!(spliced(gtf, contig).0, seqs);
        // without exon numbers: one transcript per strand, as before
        let plain = b"c\t.\tCDS\t1\t6\t.\t+\t0\tParent=t\nc\t.\tCDS\t13\t18\t.\t-\t0\tParent=t\n";
        let (seqs, r, strands) = spliced(plain, contig);
        assert_eq!(seqs, [b"ATGGCC".to_vec(), b"GGATAA".to_vec()]);
        assert_eq!(strands, [Strand::Forward, Strand::Reverse]);
        assert_eq!((r.mixed_strand, r.split_ids), (0, 1));
    }

    #[test]
    fn exon_number_order_beats_coordinate_order() {
        // minus strand, but exon 1 lies upstream of exon 2 in the genome (as in
        // plant mitochondrial nad5): exon 1 = revcomp(GGCCAT) = ATG GCC at 1-6,
        // exon 2 = revcomp(TTATCC) = GGA TAA at 13-18
        let contig = b"GGCCATnnnnnnTTATCC";
        let gff = b"c\t.\tCDS\t1\t6\t.\t-\t0\tParent=t;exon_number=1
c\t.\tCDS\t13\t18\t.\t-\t0\tParent=t;exon_number=2
";
        let (seqs, r, strands) = spliced(gff, contig);
        assert_eq!(seqs, [b"ATGGCCGGATAA".to_vec()]);
        assert_eq!(strands, [Strand::Reverse]);
        assert_eq!(r.reordered, 1);
        // coordinate order joins them the other way round
        let plain = b"c\t.\tCDS\t1\t6\t.\t-\t0\tParent=t\nc\t.\tCDS\t13\t18\t.\t-\t0\tParent=t\n";
        assert_eq!(spliced(plain, contig).0, [b"GGATAAATGGCC".to_vec()]);
        // numbers that agree with coordinate order change nothing
        let agree = b"c\t.\tCDS\t1\t6\t.\t-\t0\tParent=t;exon_number=2
c\t.\tCDS\t13\t18\t.\t-\t0\tParent=t;exon_number=1
";
        let (seqs, r, _) = spliced(agree, contig);
        assert_eq!(seqs, [b"GGATAAATGGCC".to_vec()]);
        assert_eq!(r.reordered, 0);
        // duplicate numbers fall back to coordinate order
        let dup = b"c\t.\tCDS\t1\t6\t.\t-\t0\tParent=t;exon_number=1
c\t.\tCDS\t13\t18\t.\t-\t0\tParent=t;exon_number=1
";
        assert_eq!(spliced(dup, contig).0, [b"GGATAAATGGCC".to_vec()]);
    }

    #[test]
    fn rna_edits_are_applied_in_the_transcripts_sense() {
        let edits = ParseOptions {
            edits: true,
            ..Default::default()
        };
        // ACG TTT CGG TAA (T F R *); C-to-U at 2 and 7 gives ATG TTT TGG TAA
        // (M F W *); the edit at 5 expects C but the genome has T
        let contig = b"ACGTTTCGGTAA";
        let gff = b"c\t.\tmRNA\t1\t12\t.\t+\t.\tID=t
c\t.\tCDS\t1\t6\t.\t+\t0\tID=cds-t;Parent=t
c\t.\tCDS\t7\t12\t.\t+\t0\tID=cds-t;Parent=t
c\t.\tsequence_alteration\t2\t2\t.\t+\t.\tID=e1;Parent=cds-t;edited_from=C;edited_to=T
c\t.\tsequence_alteration\t7\t7\t.\t+\t.\tID=e2;Parent=t;edited_from=C;edited_to=U
c\t.\tsequence_alteration\t5\t5\t.\t+\t.\tID=e3;Parent=cds-t;edited_from=C;edited_to=T
c\t.\tsequence_alteration\t3\t3\t.\t+\t.\tID=e4;Parent=other;edited_from=G;edited_to=A
";
        let a = parse_with(&gff[..], edits).unwrap();
        let t = &a.transcripts[0];
        let mut out = Vec::new();
        t.splice_into(contig, &mut out);
        assert_eq!(out, b"ATGTTTTGGTAA");
        assert_eq!(t.check_edits(contig), (2, 1));
        assert_eq!((a.report.edits, a.report.edits_attached), (4, 3));
        // per CDS line: the second segment carries the edit at 7
        t.segment_into(1, contig, &mut out);
        assert_eq!(out, b"TGGTAA");
        // without the option, edits are not read
        let plain = parse(&gff[..]).unwrap();
        plain.transcripts[0].splice_into(contig, &mut out);
        assert_eq!(out, contig);
        assert_eq!(plain.report.edits, 0);

        // the same transcript on the minus strand: edits at genomic 11 and 6 (G)
        let contig = b"TTACCGAAACGT";
        let gff = b"c\t.\tCDS\t1\t12\t.\t-\t0\tID=cds-r;Parent=r
c\t.\tsequence_alteration\t11\t11\t.\t-\t.\tParent=cds-r;edited_from=C;edited_to=T
c\t.\tsequence_alteration\t6\t6\t.\t-\t.\tParent=cds-r;edited_from=C;edited_to=T
c\t.\tsequence_alteration\t4\t4\t.\t+\t.\tParent=cds-r;edited_from=C;edited_to=T
";
        let a = parse_with(&gff[..], edits).unwrap();
        a.transcripts[0].splice_into(contig, &mut out);
        assert_eq!(out, b"ATGTTTTGGTAA");
        // the '+' edit is not on the CDS's strand
        assert_eq!((a.report.edits, a.report.edits_attached), (3, 2));
    }

    /// Sequences by index, for transcripts on several of them.
    struct Two<'a>(&'a [u8], &'a [u8]);
    impl Seqs for Two<'_> {
        fn get(&self, seqid: u32) -> Option<&[u8]> {
            [self.0, self.1].get(seqid as usize).copied()
        }
    }

    #[test]
    fn circular_sequences_wrap_at_the_origin() {
        // 12 bp: GGC TAA nnn ATG; the CDS 10-18 reads ATG (10-12), GGC (1-3), TAA (4-6)
        let contig = b"GGCTAAnnnATG";
        let gff = b"##sequence-region c 1 12
c\t.\tregion\t1\t12\t.\t+\t.\tID=r;Is_circular=true
c\t.\tCDS\t10\t18\t.\t+\t0\tID=cds-t;Parent=t
c\t.\tsequence_alteration\t3\t3\t.\t+\t.\tParent=cds-t;edited_from=C;edited_to=T
";
        let a = parse(&gff[..]).unwrap();
        assert_eq!(a.report.circular_seqs, 1);
        let t = &a.transcripts[0];
        assert!(t.fits(contig) && t.wraps(contig));
        let mut out = Vec::new();
        t.splice_into(contig, &mut out);
        assert_eq!(out, b"ATGGGCTAA");
        // the edit is written at 3, the CDS covers it as 15
        let e = parse_with(
            &gff[..],
            ParseOptions {
                edits: true,
                ..Default::default()
            },
        )
        .unwrap();
        e.transcripts[0].splice_into(contig, &mut out);
        assert_eq!(out, b"ATGGGTTAA");
        assert_eq!(e.transcripts[0].edits[0].pos, 15);
        assert_eq!(e.transcripts[0].check_edits(contig), (1, 0));
        // not circular: out of bounds, unless every sequence is declared circular
        let plain = b"c\t.\tCDS\t10\t18\t.\t+\t0\tParent=t\n";
        assert!(!parse(&plain[..]).unwrap().transcripts[0].fits(contig));
        let all = parse_with(
            &plain[..],
            ParseOptions {
                circular: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(all.transcripts[0].fits(contig));
        // a segment wholly past the origin, and a minus-strand one across it
        let past = b"c\t.\tCDS\t13\t18\t.\t+\t0\tParent=t\n";
        let p = parse_with(
            &past[..],
            ParseOptions {
                circular: true,
                ..Default::default()
            },
        )
        .unwrap();
        p.transcripts[0].splice_into(contig, &mut out);
        assert_eq!(out, b"GGCTAA");
        let minus = b"GCCCATnnnTTA";
        let m = b"c\t.\tCDS\t10\t18\t.\t-\t0\tParent=t\n";
        let m = parse_with(
            &m[..],
            ParseOptions {
                circular: true,
                ..Default::default()
            },
        )
        .unwrap();
        m.transcripts[0].splice_into(minus, &mut out);
        assert_eq!(out, b"ATGGGCTAA");
        // no segment may be longer than the sequence
        let long = b"c\t.\tCDS\t1\t13\t.\t+\t0\tParent=t\n";
        let l = parse_with(
            &long[..],
            ParseOptions {
                circular: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(!l.transcripts[0].fits(contig));
    }

    #[test]
    fn exons_on_two_sequences_are_joined_by_exon_number() {
        // exon 1 (+) on a: ATG GCC; exon 2 (-) on b at 4-9: revcomp(TTATCC) = GGA TAA
        let (sa, sb) = (&b"ATGGCCnnn"[..], &b"nnnTTATCCn"[..]);
        let gff = b"b\t.\tCDS\t4\t9\t.\t-\t0\tParent=t;exon_number=2
a\t.\tCDS\t1\t6\t.\t+\t0\tParent=t;exon_number=1
a\t.\tCDS\t1\t3\t.\t+\t0\tParent=u
";
        let a = parse(&gff[..]).unwrap();
        assert_eq!(a.seqids, ["b", "a"]);
        assert_eq!(a.transcripts.len(), 2);
        let t = &a.transcripts[0];
        // reported on the sequence of exon 1
        assert_eq!(
            (t.id.as_str(), a.seqids[t.seqid as usize].as_str()),
            ("t", "a")
        );
        assert!(t.multi_sequence());
        assert_eq!((a.report.cross_sequence, a.report.split_ids), (1, 0));
        assert_eq!(a.by_seqid, [vec![], vec![0, 1]]);
        let seqs = Two(sb, sa);
        let mut out = Vec::new();
        t.splice_into(&seqs, &mut out);
        assert_eq!(out, b"ATGGCCGGATAA");
        // a missing sequence: does not fit
        assert!(!t.fits(&Two(sb, &b""[..])) || !t.fits(&Two(&b""[..], sa)));
        // without exon numbers: one transcript per sequence, as before
        let plain = b"b\t.\tCDS\t4\t9\t.\t-\t0\tParent=t\na\t.\tCDS\t1\t6\t.\t+\t0\tParent=t\n";
        let p = parse(&plain[..]).unwrap();
        assert_eq!(
            (
                p.transcripts.len(),
                p.report.split_ids,
                p.report.cross_sequence
            ),
            (2, 1, 0)
        );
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
