//! Per-sequence and per-window summaries of coding-sequence composition.
//!
//! Each gene contributes one isoform (the one [`select_longest`] keeps), so genes
//! with many isoforms are not counted several times. Statistics are pooled over
//! sites: every base of a CDS is counted in the window that contains its genomic
//! coordinate, so a gene that crosses a window boundary contributes to both
//! windows, and nothing is dropped.

use crate::dna;
use crate::fasta::FastaSource;
use crate::gff::{Annotation, Strand, Transcript};
use crate::run::{process, select_longest, Batch, Codes, Summary};
use crate::stats::{push_ratio, push_uint, Composition, Degeneracy};
use anyhow::{bail, Result};
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// Options for [`summary`].
#[derive(Clone, Debug)]
pub struct SummaryOptions {
    /// Window size in bases; `None` for one row per sequence.
    pub window: Option<usize>,
    pub degeneracy: Degeneracy,
    pub codes: Codes,
    pub threads: usize,
}

/// Counts for one window.
#[derive(Clone, Default)]
struct Bin {
    /// All bases of the sequence in the window.
    genome: Composition,
    /// CDS bases in the window.
    cds: Composition,
    /// Codon positions 1-3 (complete codons only).
    pos: [Composition; 3],
    /// Third positions of degenerate codons.
    deg: Composition,
    /// Genes with CDS bases in the window.
    genes: u32,
}

/// Header line of the `summary` table.
pub fn summary_header(deg: Degeneracy) -> String {
    let d = deg.label();
    [
        "seqid",
        "start",
        "end",
        "seq_len",
        "rel_pos",
        "acgt_bp",
        "genome_gc",
        "n_genes",
        "cds_bp",
        "gc_per",
        "gc1_per",
        "gc2_per",
        "gc3_per",
        &format!("{d}_deg_gc_per"),
        &format!("n_{d}"),
        "gc3_skew",
        "at3_skew",
    ]
    .join("\t")
        + "\n"
}

fn tab_ratio(buf: &mut Vec<u8>, v: Option<f64>) {
    buf.push(b'\t');
    push_ratio(buf, v);
}

fn tab_uint(buf: &mut Vec<u8>, v: u64) {
    buf.push(b'\t');
    push_uint(buf, v);
}

/// The bin of each base of `t`'s spliced CDS (5'->3'): `offsets[m]` plus the
/// window index on the base's sequence, held by batch member `m`. Bases past the
/// origin of a circular sequence fall in the window of their wrapped position.
/// Filled run by run, so there is no division per base.
fn bins_of_bases(
    t: &Transcript,
    batch: &Batch,
    windows: &[usize],
    offsets: &[usize],
    out: &mut Vec<u32>,
) {
    out.clear();
    for s in t.segments_5to3() {
        let mi = batch.member_of(s.seqid).expect("checked by fits");
        let (len, window, off) = (batch.members[mi].seq.len(), windows[mi], offsets[mi]);
        let (pieces, n) = s.pieces(len);
        let rev = s.strand == Strand::Reverse;
        for k in 0..n {
            let (a, b) = pieces[if rev { n - 1 - k } else { k }];
            if s.strand == Strand::Reverse {
                let mut p = b;
                while p >= a {
                    let w = (p - 1) / window;
                    let k = p - (w * window + 1).max(a) + 1;
                    out.extend(std::iter::repeat_n((off + w) as u32, k));
                    p -= k;
                }
            } else {
                let mut p = a;
                while p <= b {
                    let w = (p - 1) / window;
                    let k = ((w + 1) * window).min(b) - p + 1;
                    out.extend(std::iter::repeat_n((off + w) as u32, k));
                    p += k;
                }
            }
        }
    }
}

/// Count the bins of every sequence in `batch`: per member, its bins and window
/// size; and the number of genes.
fn count_bins(
    ann: &Annotation,
    batch: &Batch,
    window: Option<usize>,
    deg: Degeneracy,
    codes: &Codes,
) -> (Vec<Vec<Bin>>, Vec<usize>, usize) {
    let windows: Vec<usize> = batch
        .members
        .iter()
        .map(|m| window.unwrap_or(m.seq.len()).min(m.seq.len()).max(1))
        .collect();
    let mut bins: Vec<Bin> = Vec::new();
    let mut offsets = Vec::with_capacity(windows.len());
    for (m, &w) in batch.members.iter().zip(&windows) {
        offsets.push(bins.len());
        for chunk in m.seq.chunks(w) {
            bins.push(Bin {
                genome: Composition::of(chunk),
                ..Default::default()
            });
        }
    }

    let mut cds = Vec::new();
    let mut win = Vec::new();
    let mut genes = 0;
    for m in &batch.members {
        let (keep, g, _) = select_longest(ann, batch, m.tids, codes, &mut cds);
        genes += g;
        for (k, &ti) in m.tids.iter().enumerate() {
            if !keep[k] {
                continue;
            }
            let t = &ann.transcripts[ti as usize];
            let set = deg.codons(codes.for_transcript(t));
            t.splice_into(batch, &mut cds);
            bins_of_bases(t, batch, &windows, &offsets, &mut win);
            debug_assert_eq!(win.len(), cds.len());

            let mut last = u32::MAX;
            for (&b, &w) in cds.iter().zip(&win) {
                bins[w as usize].cds.add(b);
                // a gene enters each window it touches once (on a circular
                // sequence it may wrap into the first window)
                if w != last {
                    bins[w as usize].genes += 1;
                    last = w;
                }
            }
            let start = t.five_prime_phase().min(cds.len());
            let (codons, _) = cds[start..].as_chunks::<3>();
            let (wins, _) = win[start..].as_chunks::<3>();
            for (&[a, b, c], &[wa, wb, wc]) in codons.iter().zip(wins) {
                bins[wa as usize].pos[0].add(a);
                bins[wb as usize].pos[1].add(b);
                bins[wc as usize].pos[2].add(c);
                if let Some(i) = dna::codon_index(a, b, c) {
                    if set[i] {
                        bins[wc as usize].deg.add(c);
                    }
                }
            }
        }
    }
    let mut per = Vec::with_capacity(offsets.len());
    for i in (0..offsets.len()).rev() {
        per.push(bins.split_off(offsets[i]));
    }
    per.reverse();
    (per, windows, genes)
}

/// Write one row per sequence (or per window) summarising CDS composition.
pub fn summary<R, W>(
    ann: &Annotation,
    fasta: R,
    opts: &SummaryOptions,
    out: &mut W,
) -> Result<Summary>
where
    R: FastaSource,
    W: Write + Send,
{
    if opts.window == Some(0) {
        bail!("window size must be at least 1");
    }
    out.write_all(summary_header(opts.degeneracy).as_bytes())?;
    let rows = AtomicUsize::new(0);
    let genes = AtomicUsize::new(0);
    let out_of_bounds = AtomicUsize::new(0);
    let mut s = process(ann, fasta, opts.threads, true, out, |batch, bufs| {
        let (bins, windows, g) = count_bins(ann, batch, opts.window, opts.degeneracy, &opts.codes);
        genes.fetch_add(g, Relaxed);
        for (mi, (m, buf)) in batch.members.iter().zip(bufs.iter_mut()).enumerate() {
            let (seqid, len, window) = (m.name, m.seq.len(), windows[mi]);
            if len == 0 {
                continue;
            }
            let oob = m
                .tids
                .iter()
                .filter(|&&t| !ann.transcripts[t as usize].fits(batch))
                .count();
            out_of_bounds.fetch_add(oob, Relaxed);
            rows.fetch_add(bins[mi].len(), Relaxed);
            for (b, bin) in bins[mi].iter().enumerate() {
                let start = b * window + 1;
                let end = ((b + 1) * window).min(len);
                buf.extend_from_slice(seqid.as_bytes());
                tab_uint(buf, start as u64);
                tab_uint(buf, end as u64);
                tab_uint(buf, len as u64);
                tab_ratio(buf, Some((start + end) as f64 / 2.0 / len as f64));
                tab_uint(buf, bin.genome.acgt());
                tab_ratio(buf, bin.genome.gc());
                tab_uint(buf, bin.genes as u64);
                tab_uint(buf, bin.cds.acgt() + bin.cds.other());
                tab_ratio(buf, bin.cds.gc());
                tab_ratio(buf, bin.pos[0].gc());
                tab_ratio(buf, bin.pos[1].gc());
                tab_ratio(buf, bin.pos[2].gc());
                tab_ratio(buf, bin.deg.gc());
                tab_uint(buf, bin.deg.acgt());
                tab_ratio(buf, bin.pos[2].gc_skew());
                tab_ratio(buf, bin.pos[2].at_skew());
                buf.push(b'\n');
            }
        }
    })?;
    s.records = rows.into_inner();
    s.genes = genes.into_inner();
    s.transcripts = s.genes;
    s.out_of_bounds = out_of_bounds.into_inner();
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gff;

    // c1 (25 bp): ATGGCCGGGT nnnnn ACGTTTGCCA
    // gene g1: t1 = CDS 1-6 + 22-24 (ATG GCC GCC, 9 bp, intact) is kept over the
    // shorter t1b = CDS 1-6.
    const FA: &[u8] = b">c1\nATGGCCGGGTnnnnnACGTTTGCCA\n>empty\nACGTACGTAC\n";
    const GFF: &[u8] = b"c1\t.\tgene\t1\t25\t.\t+\t.\tID=g1
c1\t.\tmRNA\t1\t25\t.\t+\t.\tID=t1;Parent=g1
c1\t.\tCDS\t1\t6\t.\t+\t0\tParent=t1
c1\t.\tCDS\t22\t24\t.\t+\t0\tParent=t1
c1\t.\tmRNA\t1\t6\t.\t+\t.\tID=t1b;Parent=g1
c1\t.\tCDS\t1\t6\t.\t+\t0\tParent=t1b
";

    fn table(window: Option<usize>) -> Vec<Vec<String>> {
        let ann = gff::parse(GFF).unwrap();
        let mut out = Vec::new();
        let opts = SummaryOptions {
            window,
            degeneracy: Degeneracy::Fourfold,
            codes: Codes::standard(&ann),
            threads: 2,
        };
        summary(&ann, FA, &opts, &mut out).unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .map(|l| l.split('\t').map(String::from).collect())
            .collect()
    }

    #[test]
    fn per_sequence_rows_include_gene_free_sequences() {
        let t = table(None);
        assert_eq!(t.len(), 3);
        assert_eq!(t[0].len(), 17);
        // c1: one gene (t1, 9 bp); genome: 20 ACGT bases, 12 of them G/C
        assert_eq!(
            &t[1][..9],
            ["c1", "1", "25", "25", "0.520000", "20", "0.600000", "1", "9"]
        );
        // ATGGCCGCC: GC 7/9; third positions G C C; GCC twice is four-fold
        assert_eq!(t[1][9], "0.777778");
        assert_eq!(t[1][12], "1.000000");
        assert_eq!(&t[1][13..15], ["1.000000", "2"]);
        // "empty" has no genes: NA for CDS statistics
        assert_eq!(
            &t[2][..9],
            ["empty", "1", "10", "10", "0.550000", "10", "0.500000", "0", "0"]
        );
        assert_eq!(t[2][9], "NA");
    }

    #[test]
    fn windows_split_genes_by_site() {
        let t = table(Some(10));
        let c1: Vec<&Vec<String>> = t.iter().filter(|r| r[0] == "c1").collect();
        assert_eq!(c1.len(), 3);
        // window 1-10: CDS 1-6 (ATG GCC)
        assert_eq!(&c1[0][1..3], ["1", "10"]);
        assert_eq!(&c1[0][7..9], ["1", "6"]);
        assert_eq!(c1[0][12], "1.000000"); // third positions G, C
                                           // window 11-20: no CDS
        assert_eq!(&c1[1][7..9], ["0", "0"]);
        assert_eq!(c1[1][12], "NA");
        // window 21-25: the third codon, GCC at 22-24
        assert_eq!(&c1[2][1..3], ["21", "25"]);
        assert_eq!(&c1[2][7..9], ["1", "3"]);
        assert_eq!(&c1[2][13..15], ["1.000000", "1"]);
        assert_eq!(c1[2][4], "0.920000"); // midpoint 23 of 25
                                          // windows sum to the per-sequence counts
        let total: u64 = c1.iter().map(|r| r[8].parse::<u64>().unwrap()).sum();
        assert_eq!(total, 9);
    }

    fn rows(fa: &[u8], gff: &[u8], window: Option<usize>) -> Vec<Vec<String>> {
        let ann = gff::parse(gff).unwrap();
        let mut out = Vec::new();
        let opts = SummaryOptions {
            window,
            degeneracy: Degeneracy::Fourfold,
            codes: Codes::standard(&ann),
            threads: 2,
        };
        summary(&ann, fa, &opts, &mut out).unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .skip(1)
            .map(|l| l.split('\t').map(String::from).collect())
            .collect()
    }

    #[test]
    fn bases_count_on_their_own_sequence_and_wrap_at_the_origin() {
        // t: exon 1 on a (6 bp), exon 2 on b (6 bp)
        let fa = b">a\nATGGCCnnn\n>b\nnnnTTATCCn\n";
        let gff = b"b\t.\tCDS\t4\t9\t.\t-\t0\tParent=t;exon_number=2
a\t.\tCDS\t1\t6\t.\t+\t0\tParent=t;exon_number=1
";
        let r = rows(fa, gff, None);
        let got: Vec<(&str, &str, &str)> = r
            .iter()
            .map(|x| (x[0].as_str(), x[7].as_str(), x[8].as_str()))
            .collect();
        assert_eq!(got, [("a", "1", "6"), ("b", "1", "6")]);
        // circular, windows of 6: GGC TAA (1-6) in the first, ATG (10-12) in the second
        let fa = b">c\nGGCTAAnnnATG\n";
        let gff = b"c\t.\tregion\t1\t12\t.\t+\t.\tIs_circular=true
c\t.\tCDS\t10\t18\t.\t+\t0\tParent=t
";
        let r = rows(fa, gff, Some(6));
        let got: Vec<(&str, &str, &str)> = r
            .iter()
            .map(|x| (x[1].as_str(), x[7].as_str(), x[8].as_str()))
            .collect();
        assert_eq!(got, [("1", "1", "6"), ("7", "1", "3")]);
    }

    #[test]
    fn reverse_strand_codons_land_in_their_genomic_window() {
        // CDS 4-9 on '-': revcomp(GCCGGG) = CCCGGC -> codons CCC (bases 9,8,7)
        // and GGC (bases 6,5,4); with window 6, CCC is in 7-12, GGC in 1-6
        let gff = b"c1\t.\tCDS\t4\t9\t.\t-\t0\tParent=r\n";
        let ann = gff::parse(&gff[..]).unwrap();
        let mut out = Vec::new();
        let opts = SummaryOptions {
            window: Some(6),
            degeneracy: Degeneracy::Fourfold,
            codes: Codes::standard(&ann),
            threads: 1,
        };
        summary(&ann, FA, &opts, &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let rows: Vec<Vec<&str>> = out
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        // window 1-6 gets GGC: third base C; four-fold (Gly)
        assert_eq!(
            (rows[0][8], rows[0][12], rows[0][14]),
            ("3", "1.000000", "1")
        );
        // window 7-12 gets CCC: four-fold (Pro)
        assert_eq!(
            (rows[1][8], rows[1][12], rows[1][14]),
            ("3", "1.000000", "1")
        );
        // both windows count the gene
        assert_eq!((rows[0][7], rows[1][7]), ("1", "1"));
    }
}
