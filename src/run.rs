//! The `stat` and `seq` pipelines.
//!
//! The GFF is parsed once into an [`Annotation`]. The FASTA is then streamed: each
//! record is handed to a worker thread, which processes every transcript on that
//! sequence into an output chunk. Chunks are written in FASTA order, so output is
//! deterministic and at most about `threads` sequences are held in memory.

use crate::dna::{self, GeneticCode};
use crate::fasta;
use crate::gff::{Annotation, Strand, Transcript};
use crate::stats::{push_ratio, push_uint, CdsStats, Composition, Degeneracy};
use crate::usage;
use anyhow::Result;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Write};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

/// What happened during a run, for the summary printed on stderr.
#[derive(Default, Debug)]
pub struct Summary {
    /// Transcripts processed.
    pub transcripts: usize,
    /// Rows (stat) or records (seq) written.
    pub records: usize,
    /// Transcripts skipped because a CDS extends past the end of its sequence.
    pub out_of_bounds: usize,
    /// Spliced transcripts whose length after the 5' phase is not a multiple of 3.
    pub not_mod3: usize,
    /// Transcripts with stop codons before the last codon (in their genetic code).
    pub internal_stops: usize,
    /// GFF sequences that never appeared in the FASTA, with their transcript counts.
    pub missing: Vec<(String, usize)>,
    /// FASTA records seen more than once (only the first is used).
    pub duplicate_records: usize,
    /// Genes seen (counted per sequence; only computed for `stat` or `--longest`).
    pub genes: usize,
    /// Genes where `--longest` chose a shorter intact isoform over a longer one
    /// with internal stops or a partial codon.
    pub longest_overrides: usize,
    /// Sequences where most transcripts have internal stops: (seqid, transcripts
    /// with internal stops, transcripts, genetic code used).
    pub stop_heavy: Vec<(String, usize, usize, u8)>,
    /// RNA edits applied (summed over transcripts), and edits not applied because
    /// the genome base is not `edited_from`.
    pub edits_applied: usize,
    pub edit_mismatches: usize,
}

/// Sequences flagged by [`note_stops`].
pub(crate) type StopHeavy = Mutex<Vec<(String, usize, usize, u8)>>;

#[derive(Default)]
struct Tally {
    transcripts: AtomicUsize,
    records: AtomicUsize,
    out_of_bounds: AtomicUsize,
    not_mod3: AtomicUsize,
    internal_stops: AtomicUsize,
    genes: AtomicUsize,
    longest_overrides: AtomicUsize,
    stop_heavy: StopHeavy,
}

impl Tally {
    fn add(c: &AtomicUsize, n: usize) {
        if n > 0 {
            c.fetch_add(n, Relaxed);
        }
    }
}

struct Ordered<'w, W> {
    next: usize,
    pending: BTreeMap<usize, Vec<u8>>,
    out: &'w mut W,
    err: Option<anyhow::Error>,
}

/// Stream `fasta`; for each record that carries transcripts (or every record, with
/// `all_records`), call `work` with the sequence name, the sequence and its
/// transcript indices, and write what it appends to the buffer, in FASTA order.
pub(crate) fn process<R, W, F>(
    ann: &Annotation,
    fasta: R,
    threads: usize,
    all_records: bool,
    out: &mut W,
    work: F,
) -> Result<Summary>
where
    R: BufRead + Send,
    W: Write + Send,
    F: Fn(&str, &[u8], &[u32], &mut Vec<u8>) + Sync,
{
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()?;
    let seen: Vec<AtomicBool> = (0..ann.seqids.len())
        .map(|_| AtomicBool::new(false))
        .collect();
    let duplicates = AtomicUsize::new(0);
    let has_edits = ann.transcripts.iter().any(|t| !t.edits.is_empty());
    let (edits_ok, edits_bad) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let state = Mutex::new(Ordered {
        next: 0,
        pending: BTreeMap::new(),
        out,
        err: None,
    });

    pool.install(|| {
        fasta::Reader::new(fasta)
            .enumerate()
            .par_bridge()
            .for_each(|(i, rec)| {
                let mut buf = Vec::new();
                match rec {
                    Ok(rec) => match ann.seqid_index(&rec.id) {
                        Some(s) => {
                            if seen[s as usize].swap(true, Relaxed) {
                                duplicates.fetch_add(1, Relaxed);
                            } else {
                                let tids = &ann.by_seqid[s as usize];
                                if has_edits {
                                    for &t in tids {
                                        let t = &ann.transcripts[t as usize];
                                        if t.fits(rec.seq.len()) {
                                            let (ok, bad) = t.check_edits(&rec.seq);
                                            edits_ok.fetch_add(ok, Relaxed);
                                            edits_bad.fetch_add(bad, Relaxed);
                                        }
                                    }
                                }
                                work(&ann.seqids[s as usize], &rec.seq, tids, &mut buf);
                            }
                        }
                        None if all_records => work(&rec.id, &rec.seq, &[], &mut buf),
                        None => {}
                    },
                    Err(e) => {
                        let mut st = state.lock().unwrap();
                        st.err.get_or_insert(e.context("reading FASTA"));
                    }
                }
                let mut st = state.lock().unwrap();
                st.pending.insert(i, buf);
                loop {
                    let n = st.next;
                    let Some(chunk) = st.pending.remove(&n) else {
                        break;
                    };
                    if st.err.is_none() {
                        if let Err(e) = st.out.write_all(&chunk) {
                            st.err = Some(anyhow::Error::from(e).context("writing output"));
                        }
                    }
                    st.next += 1;
                }
            })
    });

    let st = state.into_inner().unwrap();
    if let Some(e) = st.err {
        return Err(e);
    }
    st.out.flush()?;

    let missing = seen
        .iter()
        .enumerate()
        .filter(|(_, s)| !s.load(Relaxed))
        .map(|(i, _)| (ann.seqids[i].clone(), ann.by_seqid[i].len()))
        .collect();
    Ok(Summary {
        missing,
        duplicate_records: duplicates.into_inner(),
        edits_applied: edits_ok.into_inner(),
        edit_mismatches: edits_bad.into_inner(),
        ..Default::default()
    })
}

fn finish(mut s: Summary, t: Tally) -> Summary {
    s.transcripts = t.transcripts.into_inner();
    s.records = t.records.into_inner();
    s.out_of_bounds = t.out_of_bounds.into_inner();
    s.not_mod3 = t.not_mod3.into_inner();
    s.internal_stops = t.internal_stops.into_inner();
    s.genes = t.genes.into_inner();
    s.longest_overrides = t.longest_overrides.into_inner();
    s.stop_heavy = t.stop_heavy.into_inner().unwrap();
    s.stop_heavy.sort();
    s
}

/// Note a sequence where most transcripts have internal stops: probably a
/// mitochondrial or other sequence that needs a different genetic code.
pub(crate) fn note_stops(
    heavy: &StopHeavy,
    seqid: &str,
    stops: usize,
    done: usize,
    code: &GeneticCode,
) {
    if done >= 3 && 2 * stops > done {
        heavy
            .lock()
            .unwrap()
            .push((seqid.to_string(), stops, done, code.id));
    }
}

/// Which genetic code each transcript uses: a per-sequence override, else the
/// transcript's `transl_table` attribute, else the default.
#[derive(Clone, Debug)]
pub struct Codes {
    default: &'static GeneticCode,
    /// Overrides by sequence index of the annotation.
    per_seq: Vec<Option<&'static GeneticCode>>,
    /// Override sequence names that are not in the annotation.
    pub unknown_seqs: Vec<String>,
}

impl Codes {
    /// `default` and `overrides` are NCBI table numbers. Fails on unsupported
    /// tables, including any `transl_table` attribute in the annotation.
    pub fn new(ann: &Annotation, default: u8, overrides: &[(String, u8)]) -> Result<Self> {
        let get = |id: u8, what: &str| {
            dna::genetic_code(id).ok_or_else(|| {
                let ids: Vec<String> = dna::genetic_codes()
                    .iter()
                    .map(|c| c.id.to_string())
                    .collect();
                anyhow::anyhow!(
                    "genetic code {id} ({what}) is not supported; available: {}",
                    ids.join(", ")
                )
            })
        };
        let default = get(default, "--table")?;
        let mut per_seq = vec![None; ann.seqids.len()];
        let mut unknown_seqs = Vec::new();
        for (name, id) in overrides {
            let code = get(*id, &format!("--seq-table {name}={id}"))?;
            match ann.seqid_index(name) {
                Some(i) => per_seq[i as usize] = Some(code),
                None => unknown_seqs.push(name.clone()),
            }
        }
        let mut attr: Vec<u8> = ann
            .transcripts
            .iter()
            .filter_map(|t| t.transl_table)
            .collect();
        attr.sort_unstable();
        attr.dedup();
        for id in attr {
            get(id, "transl_table attribute in the GFF")?;
        }
        Ok(Codes {
            default,
            per_seq,
            unknown_seqs,
        })
    }

    /// The standard code for everything (except `transl_table` attributes).
    pub fn standard(ann: &Annotation) -> Self {
        Codes::new(ann, 1, &[]).expect("table 1 exists")
    }

    /// The code used for transcript `t`.
    pub fn for_transcript(&self, t: &Transcript) -> &'static GeneticCode {
        if let Some(c) = self.per_seq.get(t.seqid as usize).copied().flatten() {
            return c;
        }
        t.transl_table
            .and_then(dna::genetic_code)
            .unwrap_or(self.default)
    }
}

/// The isoform `--longest` keeps for each gene among the transcripts `tids` of one
/// sequence: the longest CDS among *intact* isoforms (no internal stop codons and a
/// whole number of codons after the 5' phase), or the longest overall if none is
/// intact. Ties go to the first in GFF order.
///
/// Returns a keep flag per entry of `tids`, the number of genes, and the number of
/// genes where a shorter intact isoform was preferred to a longer broken one.
pub fn select_longest(
    ann: &Annotation,
    contig: &[u8],
    tids: &[u32],
    codes: &Codes,
    cds: &mut Vec<u8>,
) -> (Vec<bool>, usize, usize) {
    // gene -> (position in tids, (intact, length), longest length of any isoform)
    let mut best: HashMap<u32, (usize, (bool, usize), usize)> = HashMap::new();
    for (k, &ti) in tids.iter().enumerate() {
        let t = &ann.transcripts[ti as usize];
        if !t.fits(contig.len()) {
            continue;
        }
        t.splice_into(contig, cds);
        let s = CdsStats::compute(cds, t.five_prime_phase());
        let key = (s.is_intact(codes.for_transcript(t)), t.cds_len());
        best.entry(t.gene)
            .and_modify(|b| {
                if key > b.1 {
                    b.0 = k;
                    b.1 = key;
                }
                b.2 = b.2.max(key.1);
            })
            .or_insert((k, key, key.1));
    }
    let mut keep = vec![false; tids.len()];
    let mut overrides = 0;
    for &(k, (_, len), longest) in best.values() {
        keep[k] = true;
        overrides += (len < longest) as usize;
    }
    (keep, best.len(), overrides)
}

/// Options for [`stat`].
#[derive(Clone, Debug)]
pub struct StatOptions {
    /// One row per transcript (spliced CDS) rather than per CDS line.
    pub spliced: bool,
    pub degeneracy: Degeneracy,
    /// Only report the isoform [`select_longest`] keeps for each gene.
    pub longest: bool,
    pub codes: Codes,
    pub threads: usize,
}

/// Header line of the `stat` table.
pub fn stat_header(deg: Degeneracy) -> String {
    let d = deg.label();
    let mut cols: Vec<String> = vec![
        "fasta_id".into(),
        "attr_id".into(),
        "start".into(),
        "end".into(),
    ];
    for s in ["gc_per", "at_per", "gc_skew", "at_skew"] {
        cols.push(format!("{d}_deg_{s}"));
    }
    for s in [
        "gc_per", "at_per", "gc_skew", "at_skew", "gc3_per", "at3_per", "gc3_skew", "at3_skew",
        "strand", "n_cds", "cds_len", "n_codons", "gc1_per", "gc2_per",
    ] {
        cols.push(s.into());
    }
    cols.push(format!("n_{d}"));
    for s in [
        "internal_stops",
        "gene_id",
        "longest",
        "gc3s",
        "enc_wright",
        "enc_sun",
        "enc_expected",
        "transl_table",
        "sites_0fold",
        "sites_2fold",
        "sites_3fold",
        "sites_4fold",
    ] {
        cols.push(s.into());
    }
    cols.join("\t") + "\n"
}

fn push_comp4(buf: &mut Vec<u8>, c: &Composition) {
    for v in [c.gc(), c.at(), c.gc_skew(), c.at_skew()] {
        buf.push(b'\t');
        push_ratio(buf, v);
    }
}

/// One row of the `stat` table.
struct Row<'a> {
    seqid: &'a str,
    t: &'a Transcript,
    gene: &'a str,
    code: &'a GeneticCode,
    start: usize,
    end: usize,
    /// The transcript's strand, or the segment's in per-CDS mode.
    strand: Strand,
    n_cds: usize,
    longest: bool,
}

fn stat_row(buf: &mut Vec<u8>, r: &Row, s: &CdsStats, deg: Degeneracy) {
    let code = r.code;
    buf.extend_from_slice(r.seqid.as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(r.t.id.as_bytes());
    buf.push(b'\t');
    push_uint(buf, r.start as u64);
    buf.push(b'\t');
    push_uint(buf, r.end as u64);
    let four = s.degenerate_third(deg, code);
    push_comp4(buf, &four);
    push_comp4(buf, &s.whole());
    push_comp4(buf, &s.pos[2]);
    buf.push(b'\t');
    buf.push(r.strand.symbol());
    for v in [r.n_cds, s.len, s.n_codons] {
        buf.push(b'\t');
        push_uint(buf, v as u64);
    }
    buf.push(b'\t');
    push_ratio(buf, s.pos[0].gc());
    buf.push(b'\t');
    push_ratio(buf, s.pos[1].gc());
    buf.push(b'\t');
    push_uint(buf, four.acgt());
    buf.push(b'\t');
    push_uint(buf, s.internal_stops(code) as u64);
    buf.push(b'\t');
    buf.extend_from_slice(r.gene.as_bytes());
    buf.extend_from_slice(if r.longest { b"\t1" } else { b"\t0" });
    let gc3s = usage::gc3s(&s.codons, code);
    for v in [
        gc3s,
        usage::enc_wright(&s.codons, code),
        Some(usage::enc_sun(&s.codons, code)),
        gc3s.map(usage::enc_expected),
    ] {
        buf.push(b'\t');
        push_ratio(buf, v);
    }
    buf.push(b'\t');
    push_uint(buf, code.id as u64);
    let sites = s.site_classes(code);
    for k in [0, 2, 3, 4] {
        buf.push(b'\t');
        push_uint(buf, sites[k]);
    }
    buf.push(b'\n');
}

/// Compute per-transcript (or per-CDS) statistics and write them as TSV.
pub fn stat<R, W>(ann: &Annotation, fasta: R, opts: &StatOptions, out: &mut W) -> Result<Summary>
where
    R: BufRead + Send,
    W: Write + Send,
{
    out.write_all(stat_header(opts.degeneracy).as_bytes())?;
    let tally = Tally::default();
    let summary = process(
        ann,
        fasta,
        opts.threads,
        false,
        out,
        |seqid, contig, tids, buf| {
            let mut cds = Vec::new();
            let (keep, genes, overrides) = select_longest(ann, contig, tids, &opts.codes, &mut cds);
            let (mut done, mut rows, mut oob, mut nm3, mut stops) = (0, 0, 0, 0, 0);
            let mut last_code = None;
            for (k, &ti) in tids.iter().enumerate() {
                let t = &ann.transcripts[ti as usize];
                if !t.fits(contig.len()) {
                    oob += 1;
                    continue;
                }
                if opts.longest && !keep[k] {
                    continue;
                }
                done += 1;
                let code = opts.codes.for_transcript(t);
                last_code = Some(code);
                let mut row = Row {
                    seqid,
                    t,
                    gene: &ann.genes[t.gene as usize],
                    code,
                    start: t.start(),
                    end: t.end(),
                    strand: t.strand,
                    n_cds: t.segments.len(),
                    longest: keep[k],
                };
                if opts.spliced {
                    t.splice_into(contig, &mut cds);
                    let s = CdsStats::compute(&cds, t.five_prime_phase());
                    nm3 += (s.trailing != 0) as usize;
                    stops += (s.internal_stops(code) > 0) as usize;
                    stat_row(buf, &row, &s, opts.degeneracy);
                    rows += 1;
                } else {
                    let mut any_stop = false;
                    row.n_cds = 1;
                    for (k, seg) in t.segments.iter().enumerate() {
                        t.segment_into(k, contig, &mut cds);
                        let s = CdsStats::compute(&cds, seg.phase.unwrap_or(0) as usize);
                        any_stop |= s.internal_stops(code) > 0;
                        row.start = seg.start;
                        row.end = seg.end;
                        row.strand = seg.strand;
                        stat_row(buf, &row, &s, opts.degeneracy);
                        rows += 1;
                    }
                    stops += any_stop as usize;
                }
            }
            if let Some(code) = last_code {
                note_stops(&tally.stop_heavy, seqid, stops, done, code);
            }
            Tally::add(&tally.transcripts, done);
            Tally::add(&tally.records, rows);
            Tally::add(&tally.out_of_bounds, oob);
            Tally::add(&tally.not_mod3, nm3);
            Tally::add(&tally.internal_stops, stops);
            Tally::add(&tally.genes, genes);
            Tally::add(&tally.longest_overrides, overrides);
        },
    )?;
    Ok(finish(summary, tally))
}

/// Options for [`seq`].
#[derive(Clone, Debug)]
pub struct SeqOptions {
    /// One record per transcript (spliced CDS) rather than per CDS line.
    pub spliced: bool,
    /// Translate (one terminal stop removed). Either way, output starts at the
    /// first complete codon (the 5' phase bases are dropped).
    pub protein: bool,
    /// Only write the isoform [`select_longest`] keeps for each gene.
    pub longest: bool,
    pub codes: Codes,
    pub threads: usize,
}

#[allow(clippy::too_many_arguments)]
fn fasta_header(
    buf: &mut Vec<u8>,
    id: &str,
    suffix: Option<usize>,
    gene: &str,
    seqid: &str,
    start: usize,
    end: usize,
    strand: Strand,
) {
    buf.push(b'>');
    buf.extend_from_slice(id.as_bytes());
    if let Some(k) = suffix {
        buf.extend_from_slice(b"_cds");
        push_uint(buf, k as u64);
    }
    buf.extend_from_slice(b" gene=");
    buf.extend_from_slice(gene.as_bytes());
    buf.push(b' ');
    buf.extend_from_slice(seqid.as_bytes());
    buf.push(b':');
    push_uint(buf, start as u64);
    buf.push(b'-');
    push_uint(buf, end as u64);
    buf.push(b'(');
    buf.push(strand.symbol());
    buf.extend_from_slice(b")\n");
}

/// Append the record body; returns whether the translation has internal stops.
fn fasta_body(buf: &mut Vec<u8>, cds: &[u8], phase: usize, protein: Option<&GeneticCode>) -> bool {
    let cds = &cds[phase.min(cds.len())..];
    match protein {
        Some(code) => {
            let start = buf.len();
            code.translate_into(cds, buf);
            let stops = buf[start..].iter().filter(|&&a| a == b'*').count();
            let terminal = buf.len() > start && buf[buf.len() - 1] == b'*';
            if terminal {
                buf.pop();
            }
            buf.push(b'\n');
            stops > terminal as usize
        }
        None => {
            // like gffread -x: start at the first complete codon
            buf.extend_from_slice(cds);
            buf.push(b'\n');
            false
        }
    }
}

/// Write CDS (or their translations) as FASTA.
pub fn seq<R, W>(ann: &Annotation, fasta: R, opts: &SeqOptions, out: &mut W) -> Result<Summary>
where
    R: BufRead + Send,
    W: Write + Send,
{
    let tally = Tally::default();
    let summary = process(
        ann,
        fasta,
        opts.threads,
        false,
        out,
        |seqid, contig, tids, buf| {
            let mut cds = Vec::new();
            let keep = if opts.longest {
                let (keep, genes, overrides) =
                    select_longest(ann, contig, tids, &opts.codes, &mut cds);
                Tally::add(&tally.genes, genes);
                Tally::add(&tally.longest_overrides, overrides);
                keep
            } else {
                vec![true; tids.len()]
            };
            let (mut done, mut recs, mut oob, mut nm3, mut stops) = (0, 0, 0, 0, 0);
            let mut last_code = None;
            for (k, &ti) in tids.iter().enumerate() {
                let t = &ann.transcripts[ti as usize];
                if !t.fits(contig.len()) {
                    oob += 1;
                    continue;
                }
                if !keep[k] {
                    continue;
                }
                done += 1;
                let code = opts.codes.for_transcript(t);
                last_code = Some(code);
                let protein = opts.protein.then_some(code);
                let gene = &ann.genes[t.gene as usize];
                if opts.spliced {
                    t.splice_into(contig, &mut cds);
                    let phase = t.five_prime_phase();
                    nm3 += ((cds.len().saturating_sub(phase)) % 3 != 0) as usize;
                    fasta_header(buf, &t.id, None, gene, seqid, t.start(), t.end(), t.strand);
                    stops += fasta_body(buf, &cds, phase, protein) as usize;
                    recs += 1;
                } else {
                    let mut any_stop = false;
                    for (k, seg) in t.segments.iter().enumerate() {
                        t.segment_into(k, contig, &mut cds);
                        fasta_header(
                            buf,
                            &t.id,
                            Some(k + 1),
                            gene,
                            seqid,
                            seg.start,
                            seg.end,
                            seg.strand,
                        );
                        any_stop |= fasta_body(buf, &cds, seg.phase.unwrap_or(0) as usize, protein);
                        recs += 1;
                    }
                    stops += any_stop as usize;
                }
            }
            if let (Some(code), true) = (last_code, opts.protein) {
                note_stops(&tally.stop_heavy, seqid, stops, done, code);
            }
            Tally::add(&tally.transcripts, done);
            Tally::add(&tally.records, recs);
            Tally::add(&tally.out_of_bounds, oob);
            Tally::add(&tally.not_mod3, nm3);
            Tally::add(&tally.internal_stops, stops);
        },
    )?;
    Ok(finish(summary, tally))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gff;

    // chr1 (1-based):
    //   t1 (+): CDS 1-6 "ATGGCC" (phase 0), CDS 11-19 "GGATTATAA" (phase 0)
    //   t2 (-): CDS 21-26 and 31-36, 5' phase 1 on the 31-36 segment
    //   t3 (+): CDS 40-200, out of bounds
    const FA: &[u8] =
        b">chr1 test\nATGGCCnnnnGGATTATAAc\nTTACGAaaaaCGCATT\n>chrX\nACGT\n>chr2\nATGAAATGA\n";
    const GFF: &[u8] = b"##gff-version 3
chr1\t.\tmRNA\t1\t19\t.\t+\t.\tID=t1
chr1\t.\tCDS\t11\t19\t.\t+\t0\tID=c2;Parent=t1
chr1\t.\tCDS\t1\t6\t.\t+\t0\tID=c1;Parent=t1
chr1\t.\tCDS\t21\t26\t.\t-\t0\tParent=t2
chr1\t.\tCDS\t31\t36\t.\t-\t1\tParent=t2
chr1\t.\tCDS\t40\t200\t.\t+\t0\tParent=t3
chr2\t.\tCDS\t1\t9\t.\t+\t0\tParent=t4
chr9\t.\tCDS\t1\t9\t.\t+\t0\tParent=t5
";

    // Gene G has three isoforms on chrI:
    //   a: 1-9            ATG AAA TAA                (9 bp, intact)
    //   b: 1-18           ATG AAA TAA GCC GGC TAA    (18 bp, internal stop)
    //   c: 1-6 + 10-18    ATG AAA GCC GGC TAA        (15 bp, intact) <- kept
    // Gene H has two identical isoforms h1, h2 (19-27, ATG TTT TGA): h1 is kept.
    const ISO_FA: &[u8] = b">chrI\nATGAAATAAGCCGGCTAAATGTTTTGA\n";
    const ISO_GFF: &[u8] = b"chrI\t.\tgene\t1\t18\t.\t+\t.\tID=G
chrI\t.\tmRNA\t1\t9\t.\t+\t.\tID=a;Parent=G
chrI\t.\tCDS\t1\t9\t.\t+\t0\tParent=a
chrI\t.\tmRNA\t1\t18\t.\t+\t.\tID=b;Parent=G
chrI\t.\tCDS\t1\t18\t.\t+\t0\tParent=b
chrI\t.\tmRNA\t1\t18\t.\t+\t.\tID=c;Parent=G
chrI\t.\tCDS\t1\t6\t.\t+\t0\tParent=c
chrI\t.\tCDS\t10\t18\t.\t+\t0\tParent=c
chrI\t.\tgene\t19\t27\t.\t+\t.\tID=H
chrI\t.\tmRNA\t19\t27\t.\t+\t.\tID=h1;Parent=H
chrI\t.\tCDS\t19\t27\t.\t+\t0\tParent=h1
chrI\t.\tmRNA\t19\t27\t.\t+\t.\tID=h2;Parent=H
chrI\t.\tCDS\t19\t27\t.\t+\t0\tParent=h2
";

    fn seq_out(spliced: bool, protein: bool) -> (String, Summary) {
        let ann = gff::parse(GFF).unwrap();
        let mut out = Vec::new();
        let opts = SeqOptions {
            spliced,
            protein,
            longest: false,
            codes: Codes::standard(&ann),
            threads: 2,
        };
        let s = seq(&ann, FA, &opts, &mut out).unwrap();
        (String::from_utf8(out).unwrap(), s)
    }

    fn stat_table(
        gff: &[u8],
        fa: &[u8],
        spliced: bool,
        longest: bool,
    ) -> (Vec<Vec<String>>, Summary) {
        let ann = gff::parse(gff).unwrap();
        let mut out = Vec::new();
        let opts = StatOptions {
            spliced,
            degeneracy: Degeneracy::Fourfold,
            longest,
            codes: Codes::standard(&ann),
            threads: 3,
        };
        let s = stat(&ann, fa, &opts, &mut out).unwrap();
        let rows = String::from_utf8(out)
            .unwrap()
            .lines()
            .map(|l| l.split('\t').map(String::from).collect())
            .collect();
        (rows, s)
    }

    #[test]
    fn spliced_nucleotide_and_protein() {
        let (nt, s) = seq_out(true, false);
        // t2: revcomp(CGCATT)=AATGCG + revcomp(TTACGA)=TCGTAA -> AATGCGTCGTAA,
        // minus one base of 5' phase
        assert_eq!(
            nt,
            ">t1 gene=t1 chr1:1-19(+)\nATGGCCGGATTATAA\n>t2 gene=t2 chr1:21-36(-)\nATGCGTCGTAA\n>t4 gene=t4 chr2:1-9(+)\nATGAAATGA\n"
        );
        assert_eq!(s.transcripts, 3);
        assert_eq!(s.out_of_bounds, 1);
        assert_eq!(s.missing, vec![("chr9".to_string(), 1)]);
        // t2 has length 12, phase 1 -> 11 bases, not a multiple of 3
        assert_eq!(s.not_mod3, 1);
        let (aa, _) = seq_out(true, true);
        // t2 from offset 1: ATG CGT CGT AA -> MRR
        assert_eq!(
            aa,
            ">t1 gene=t1 chr1:1-19(+)\nMAGL\n>t2 gene=t2 chr1:21-36(-)\nMRR\n>t4 gene=t4 chr2:1-9(+)\nMK\n"
        );
    }

    #[test]
    fn unspliced_records_are_in_transcription_order() {
        let (nt, s) = seq_out(false, false);
        assert!(nt.starts_with(">t1_cds1 gene=t1 chr1:1-6(+)\nATGGCC\n>t1_cds2 gene=t1 chr1:11-19(+)\nGGATTATAA\n>t2_cds1 gene=t2 chr1:31-36(-)\nATGCG\n>t2_cds2 gene=t2 chr1:21-26(-)\nTCGTAA\n"));
        assert_eq!(s.records, 5);
    }

    #[test]
    fn stat_rows() {
        let (lines, _) = stat_table(GFF, FA, true, false);
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[0].len(), 35);
        assert_eq!(lines[0][4], "four_fold_deg_gc_per");
        let t1 = &lines[1];
        assert_eq!(&t1[..4], ["chr1", "t1", "1", "19"]);
        // ATG GCC GGA TTA TAA: four-fold GCC, GGA -> C, A
        assert_eq!(t1[4], "0.500000");
        // whole: G+C = 6 of 15
        assert_eq!(t1[8], "0.400000");
        // third positions G C A A A
        assert_eq!(t1[12], "0.400000");
        assert_eq!(&t1[16..20], ["+", "2", "15", "5"]);
        assert_eq!(&t1[22..26], ["2", "0", "t1", "1"]);
        // synonymous codons GCC GGA TTA: GC3s 1/3; no two-fold amino acid, so
        // Wright's ENC is undefined; expected ENC 2 + 1/3 + 29/(1/9 + 4/9)
        assert_eq!(
            &t1[26..31],
            ["0.333333", "NA", "55.171429", "54.533333", "1"]
        );
        // site classes: ATG 000, GCC 004, GGA 004, TTA 202 (TAA has none)
        assert_eq!(&t1[31..], ["8", "2", "0", "2"]);
        assert_eq!(t1[22], t1[34]); // four-fold sites = four-fold codons
        let t2 = &lines[2];
        assert_eq!(&t2[..4], ["chr1", "t2", "21", "36"]);
        assert_eq!(&t2[16..20], ["-", "2", "12", "3"]);
        // chr2: ATG AAA TGA, no four-fold codons -> NA
        assert_eq!(lines[3][4], "NA");
    }

    #[test]
    fn site_classes_per_cds_line() {
        let (lines, _) = stat_table(GFF, FA, false, false);
        // t1 per CDS line: ATG GCC, then GGA TTA TAA
        assert_eq!(&lines[1][1..4], ["t1", "1", "6"]);
        assert_eq!(&lines[1][31..], ["5", "0", "0", "1"]);
        assert_eq!(&lines[2][31..], ["3", "2", "0", "1"]);
    }

    #[test]
    fn longest_prefers_intact_isoforms() {
        let (all, s) = stat_table(ISO_GFF, ISO_FA, true, false);
        let flags: Vec<(&str, &str, &str)> = all[1..]
            .iter()
            .map(|r| (r[1].as_str(), r[24].as_str(), r[25].as_str()))
            .collect();
        assert_eq!(
            flags,
            [
                ("a", "G", "0"),
                ("b", "G", "0"),
                ("c", "G", "1"),
                ("h1", "H", "1"),
                ("h2", "H", "0")
            ]
        );
        assert_eq!((s.genes, s.longest_overrides), (2, 1));

        let (kept, s) = stat_table(ISO_GFF, ISO_FA, false, true);
        let ids: Vec<&str> = kept[1..].iter().map(|r| r[1].as_str()).collect();
        assert_eq!(ids, ["c", "c", "h1"]); // per-CDS rows of the kept isoforms
        assert_eq!(s.transcripts, 2);

        let ann = gff::parse(ISO_GFF).unwrap();
        let mut out = Vec::new();
        let opts = SeqOptions {
            spliced: true,
            protein: true,
            longest: true,
            codes: Codes::standard(&ann),
            threads: 1,
        };
        seq(&ann, ISO_FA, &opts, &mut out).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            ">c gene=G chrI:1-18(+)\nMKAG\n>h1 gene=H chrI:19-27(+)\nMF\n"
        );
    }

    #[test]
    fn longest_falls_back_to_longest_broken_isoform() {
        // only b (internal stop) and a shorter broken isoform d (partial codon)
        let gff = b"chrI\t.\tCDS\t1\t18\t.\t+\t0\tParent=b;gene=x
chrI\t.\tCDS\t1\t10\t.\t+\t0\tParent=d
chrI\t.\tmRNA\t1\t18\t.\t+\t.\tID=b;Parent=G
chrI\t.\tmRNA\t1\t10\t.\t+\t.\tID=d;Parent=G
";
        let (kept, s) = stat_table(gff, ISO_FA, true, true);
        let ids: Vec<&str> = kept[1..].iter().map(|r| r[1].as_str()).collect();
        assert_eq!(ids, ["b"]);
        assert_eq!(s.longest_overrides, 0);
    }

    #[test]
    fn output_is_identical_with_any_thread_count() {
        let ann = gff::parse(GFF).unwrap();
        let run = |threads| {
            let mut out = Vec::new();
            let opts = StatOptions {
                spliced: false,
                degeneracy: Degeneracy::Sixfold,
                longest: false,
                codes: Codes::standard(&ann),
                threads,
            };
            stat(&ann, FA, &opts, &mut out).unwrap();
            out
        };
        let one = run(1);
        for t in [2, 4, 8] {
            assert_eq!(run(t), one);
        }
    }

    #[test]
    fn genetic_codes_per_sequence_and_attribute() {
        // ATG TGA TGG AGA TAA: TGA internal stop in table 1, Trp in 2 and 5;
        // AGA is Arg in 1, Ser in 5 and a stop in 2
        let fa = b">nuc\nATGTGATGGAGATAA\n>MT\nATGTGATGGAGATAA\n>MT2\nATGTGATGGAGATAA\n";
        let gff = b"nuc\t.\tCDS\t1\t15\t.\t+\t0\tParent=n
MT\t.\tCDS\t1\t15\t.\t+\t0\tParent=m
MT2\t.\tCDS\t1\t15\t.\t+\t0\tParent=v;transl_table=2
";
        let ann = gff::parse(&gff[..]).unwrap();
        let codes = Codes::new(&ann, 1, &[("MT".into(), 5), ("chrQ".into(), 2)]).unwrap();
        assert_eq!(codes.unknown_seqs, ["chrQ"]);
        let mut out = Vec::new();
        let opts = SeqOptions {
            spliced: true,
            protein: true,
            longest: false,
            codes: codes.clone(),
            threads: 2,
        };
        let s = seq(&ann, &fa[..], &opts, &mut out).unwrap();
        let prots: Vec<String> = String::from_utf8(out)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('>'))
            .map(String::from)
            .collect();
        assert_eq!(prots, ["M*WR", "MWWS", "MWW*"]);
        assert_eq!(s.internal_stops, 2);

        let mut out = Vec::new();
        let opts = StatOptions {
            spliced: true,
            degeneracy: Degeneracy::Fourfold,
            longest: false,
            codes,
            threads: 1,
        };
        stat(&ann, &fa[..], &opts, &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let rows: Vec<Vec<&str>> = out
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        let col = |r: &Vec<&str>, i: usize| r[i].to_string();
        // internal_stops and transl_table columns
        assert_eq!(
            rows.iter()
                .map(|r| (col(r, 23), col(r, 30)))
                .collect::<Vec<_>>(),
            [
                ("1".into(), "1".into()),
                ("0".into(), "5".into()),
                ("1".into(), "2".into())
            ]
        );
        // site classes follow the code: AGA is Arg (2-fold first and third
        // positions) in 1, four-fold Ser in 5, a stop in 2; ATR Met and TGR Trp
        // give 2-fold third positions in 2 and 5
        assert_eq!(
            rows.iter().map(|r| r[31..].join(",")).collect::<Vec<_>>(),
            ["7,2,0,0", "8,3,0,1", "6,3,0,0"]
        );
        // an unsupported table is an error
        assert!(Codes::new(&ann, 7, &[]).is_err());
        let bad =
            gff::parse(&b"nuc\t.\tCDS\t1\t9\t.\t+\t0\tParent=n;transl_table=99\n"[..]).unwrap();
        assert!(Codes::new(&bad, 1, &[]).is_err());
    }

    #[test]
    fn flags_sequences_where_most_transcripts_have_stops() {
        let fa = b">MT\nATGTGATAAATGTGATAAATGTGATAA\n";
        let gff = b"MT\t.\tCDS\t1\t9\t.\t+\t0\tParent=a
MT\t.\tCDS\t10\t18\t.\t+\t0\tParent=b
MT\t.\tCDS\t19\t27\t.\t+\t0\tParent=c
";
        let ann = gff::parse(&gff[..]).unwrap();
        let run = |codes| {
            let opts = StatOptions {
                spliced: true,
                degeneracy: Degeneracy::Fourfold,
                longest: false,
                codes,
                threads: 1,
            };
            stat(&ann, &fa[..], &opts, &mut Vec::new()).unwrap()
        };
        assert_eq!(
            run(Codes::standard(&ann)).stop_heavy,
            [("MT".to_string(), 3, 3, 1)]
        );
        let mt = Codes::new(&ann, 1, &[("MT".into(), 5)]).unwrap();
        assert!(run(mt).stop_heavy.is_empty());
    }
}
