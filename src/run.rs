//! The `stat` and `seq` pipelines.
//!
//! The GFF is parsed once into an [`Annotation`]. The FASTA is then streamed: each
//! record is handed to a worker thread, which processes every transcript on that
//! sequence into an output chunk. Chunks are written in FASTA order, so output is
//! deterministic and at most about `threads` sequences are held in memory.

use crate::dna;
use crate::fasta;
use crate::gff::{Annotation, Strand, Transcript};
use crate::stats::{push_ratio, push_uint, CdsStats, Composition, Degeneracy};
use anyhow::Result;
use rayon::prelude::*;
use std::collections::BTreeMap;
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
    /// Transcripts with stop codons before the last codon (standard code).
    pub internal_stops: usize,
    /// GFF sequences that never appeared in the FASTA, with their transcript counts.
    pub missing: Vec<(String, usize)>,
    /// FASTA records seen more than once (only the first is used).
    pub duplicate_records: usize,
}

#[derive(Default)]
struct Tally {
    transcripts: AtomicUsize,
    records: AtomicUsize,
    out_of_bounds: AtomicUsize,
    not_mod3: AtomicUsize,
    internal_stops: AtomicUsize,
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

/// Stream `fasta`; for each record that carries transcripts, call `work` with the
/// sequence name, the sequence and its transcript indices, and write what it
/// appends to the buffer, in FASTA order.
fn process<R, W, F>(
    ann: &Annotation,
    fasta: R,
    threads: usize,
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
                    Ok(rec) => {
                        if let Some(s) = ann.seqid_index(&rec.id) {
                            if seen[s as usize].swap(true, Relaxed) {
                                duplicates.fetch_add(1, Relaxed);
                            } else {
                                work(
                                    &ann.seqids[s as usize],
                                    &rec.seq,
                                    &ann.by_seqid[s as usize],
                                    &mut buf,
                                );
                            }
                        }
                    }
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
        ..Default::default()
    })
}

fn finish(mut s: Summary, t: Tally) -> Summary {
    s.transcripts = t.transcripts.into_inner();
    s.records = t.records.into_inner();
    s.out_of_bounds = t.out_of_bounds.into_inner();
    s.not_mod3 = t.not_mod3.into_inner();
    s.internal_stops = t.internal_stops.into_inner();
    s
}

/// Options for [`stat`].
#[derive(Clone, Copy, Debug)]
pub struct StatOptions {
    /// One row per transcript (spliced CDS) rather than per CDS line.
    pub spliced: bool,
    pub degeneracy: Degeneracy,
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
    cols.push("internal_stops".into());
    cols.join("\t") + "\n"
}

fn push_comp4(buf: &mut Vec<u8>, c: &Composition) {
    for v in [c.gc(), c.at(), c.gc_skew(), c.at_skew()] {
        buf.push(b'\t');
        push_ratio(buf, v);
    }
}

#[allow(clippy::too_many_arguments)]
fn stat_row(
    buf: &mut Vec<u8>,
    seqid: &str,
    t: &Transcript,
    start: usize,
    end: usize,
    n_cds: usize,
    s: &CdsStats,
    deg: Degeneracy,
) {
    buf.extend_from_slice(seqid.as_bytes());
    buf.push(b'\t');
    buf.extend_from_slice(t.id.as_bytes());
    buf.push(b'\t');
    push_uint(buf, start as u64);
    buf.push(b'\t');
    push_uint(buf, end as u64);
    let four = s.degenerate_third(deg);
    push_comp4(buf, &four);
    push_comp4(buf, &s.whole());
    push_comp4(buf, &s.pos[2]);
    buf.push(b'\t');
    buf.push(t.strand.symbol());
    for v in [n_cds, s.len, s.n_codons] {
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
    push_uint(buf, s.internal_stops as u64);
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
    let summary = process(ann, fasta, opts.threads, out, |seqid, contig, tids, buf| {
        let mut cds = Vec::new();
        let (mut done, mut rows, mut oob, mut nm3, mut stops) = (0, 0, 0, 0, 0);
        for &ti in tids {
            let t = &ann.transcripts[ti as usize];
            if !t.fits(contig.len()) {
                oob += 1;
                continue;
            }
            done += 1;
            if opts.spliced {
                t.splice_into(contig, &mut cds);
                let s = CdsStats::compute(&cds, t.five_prime_phase());
                nm3 += (s.trailing != 0) as usize;
                stops += (s.internal_stops > 0) as usize;
                stat_row(
                    buf,
                    seqid,
                    t,
                    t.start(),
                    t.end(),
                    t.segments.len(),
                    &s,
                    opts.degeneracy,
                );
                rows += 1;
            } else {
                let mut any_stop = false;
                for seg in t.segments_5to3() {
                    cds.clear();
                    seg.extract_into(contig, t.strand, &mut cds);
                    let s = CdsStats::compute(&cds, seg.phase.unwrap_or(0) as usize);
                    any_stop |= s.internal_stops > 0;
                    stat_row(buf, seqid, t, seg.start, seg.end, 1, &s, opts.degeneracy);
                    rows += 1;
                }
                stops += any_stop as usize;
            }
        }
        Tally::add(&tally.transcripts, done);
        Tally::add(&tally.records, rows);
        Tally::add(&tally.out_of_bounds, oob);
        Tally::add(&tally.not_mod3, nm3);
        Tally::add(&tally.internal_stops, stops);
    })?;
    Ok(finish(summary, tally))
}

/// Options for [`seq`].
#[derive(Clone, Copy, Debug)]
pub struct SeqOptions {
    /// One record per transcript (spliced CDS) rather than per CDS line.
    pub spliced: bool,
    /// Translate (standard code; one terminal stop removed). Either way, output
    /// starts at the first complete codon (the 5' phase bases are dropped).
    pub protein: bool,
    pub threads: usize,
}

fn fasta_header(
    buf: &mut Vec<u8>,
    id: &str,
    suffix: Option<usize>,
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

fn fasta_body(buf: &mut Vec<u8>, cds: &[u8], phase: usize, protein: bool) -> bool {
    if protein {
        let start = buf.len();
        dna::translate_into(&cds[phase.min(cds.len())..], buf);
        let stops = buf[start..].iter().filter(|&&a| a == b'*').count();
        if buf.len() > start && buf[buf.len() - 1] == b'*' {
            buf.pop();
            buf.push(b'\n');
            return stops > 1;
        }
        buf.push(b'\n');
        stops > 0
    } else {
        // like gffread -x: start at the first complete codon
        buf.extend_from_slice(&cds[phase.min(cds.len())..]);
        buf.push(b'\n');
        false
    }
}

/// Write CDS (or their translations) as FASTA.
pub fn seq<R, W>(ann: &Annotation, fasta: R, opts: &SeqOptions, out: &mut W) -> Result<Summary>
where
    R: BufRead + Send,
    W: Write + Send,
{
    let tally = Tally::default();
    let summary = process(ann, fasta, opts.threads, out, |seqid, contig, tids, buf| {
        let mut cds = Vec::new();
        let (mut done, mut recs, mut oob, mut nm3, mut stops) = (0, 0, 0, 0, 0);
        for &ti in tids {
            let t = &ann.transcripts[ti as usize];
            if !t.fits(contig.len()) {
                oob += 1;
                continue;
            }
            done += 1;
            if opts.spliced {
                t.splice_into(contig, &mut cds);
                let phase = t.five_prime_phase();
                nm3 += ((cds.len().saturating_sub(phase)) % 3 != 0) as usize;
                fasta_header(buf, &t.id, None, seqid, t.start(), t.end(), t.strand);
                stops += fasta_body(buf, &cds, phase, opts.protein) as usize;
                recs += 1;
            } else {
                let mut any_stop = false;
                for (k, seg) in t.segments_5to3().enumerate() {
                    cds.clear();
                    seg.extract_into(contig, t.strand, &mut cds);
                    fasta_header(buf, &t.id, Some(k + 1), seqid, seg.start, seg.end, t.strand);
                    any_stop |=
                        fasta_body(buf, &cds, seg.phase.unwrap_or(0) as usize, opts.protein);
                    recs += 1;
                }
                stops += any_stop as usize;
            }
        }
        Tally::add(&tally.transcripts, done);
        Tally::add(&tally.records, recs);
        Tally::add(&tally.out_of_bounds, oob);
        Tally::add(&tally.not_mod3, nm3);
        Tally::add(&tally.internal_stops, stops);
    })?;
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

    fn seq_out(spliced: bool, protein: bool) -> (String, Summary) {
        let ann = gff::parse(GFF).unwrap();
        let mut out = Vec::new();
        let s = seq(
            &ann,
            FA,
            &SeqOptions {
                spliced,
                protein,
                threads: 2,
            },
            &mut out,
        )
        .unwrap();
        (String::from_utf8(out).unwrap(), s)
    }

    #[test]
    fn spliced_nucleotide_and_protein() {
        let (nt, s) = seq_out(true, false);
        // t2: revcomp(CGCATT)=AATGCG + revcomp(TTACGA)=TCGTAA -> AATGCGTCGTAA,
        // minus one base of 5' phase
        assert_eq!(
            nt,
            ">t1 chr1:1-19(+)\nATGGCCGGATTATAA\n>t2 chr1:21-36(-)\nATGCGTCGTAA\n>t4 chr2:1-9(+)\nATGAAATGA\n"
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
            ">t1 chr1:1-19(+)\nMAGL\n>t2 chr1:21-36(-)\nMRR\n>t4 chr2:1-9(+)\nMK\n"
        );
    }

    #[test]
    fn unspliced_records_are_in_transcription_order() {
        let (nt, s) = seq_out(false, false);
        assert!(nt.starts_with(">t1_cds1 chr1:1-6(+)\nATGGCC\n>t1_cds2 chr1:11-19(+)\nGGATTATAA\n>t2_cds1 chr1:31-36(-)\nATGCG\n>t2_cds2 chr1:21-26(-)\nTCGTAA\n"));
        assert_eq!(s.records, 5);
    }

    #[test]
    fn stat_rows() {
        let ann = gff::parse(GFF).unwrap();
        let mut out = Vec::new();
        let opts = StatOptions {
            spliced: true,
            degeneracy: Degeneracy::Fourfold,
            threads: 3,
        };
        stat(&ann, FA, &opts, &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let lines: Vec<Vec<&str>> = out.lines().map(|l| l.split('\t').collect()).collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[0].len(), 24);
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
        assert_eq!(t1[22], "2");
        assert_eq!(t1[23], "0");
        let t2 = &lines[2];
        assert_eq!(&t2[..4], ["chr1", "t2", "21", "36"]);
        assert_eq!(&t2[16..20], ["-", "2", "12", "3"]);
        // chr2: ATG AAA TGA, no four-fold codons -> NA
        assert_eq!(lines[3][4], "NA");
    }

    #[test]
    fn output_is_identical_with_any_thread_count() {
        let ann = gff::parse(GFF).unwrap();
        let run = |threads| {
            let mut out = Vec::new();
            let opts = StatOptions {
                spliced: false,
                degeneracy: Degeneracy::Sixfold,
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
}
