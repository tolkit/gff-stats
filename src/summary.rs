//! Per-sequence and per-window summaries of coding-sequence composition.
//!
//! Each gene contributes one isoform (the one [`select_longest`] keeps), so genes
//! with many isoforms are not counted several times. Statistics are pooled over
//! sites: every base of a CDS is counted in the window that contains its genomic
//! coordinate, so a gene that crosses a window boundary contributes to both
//! windows, and nothing is dropped.

use crate::dna;
use crate::gff::{Annotation, Strand, Transcript};
use crate::run::{process, select_longest, Codes, Summary};
use crate::stats::{push_ratio, push_uint, Composition, Degeneracy};
use anyhow::{bail, Result};
use std::io::{BufRead, Write};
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

/// The window index of each base of `t`'s spliced CDS (5'->3'), filled run by run
/// so there is no division per base.
fn window_of_bases(t: &Transcript, window: usize, out: &mut Vec<u32>) {
    out.clear();
    for s in t.segments_5to3() {
        if t.strand == Strand::Reverse {
            let mut p = s.end;
            while p >= s.start {
                let b = (p - 1) / window;
                let n = p - (b * window + 1).max(s.start) + 1;
                out.extend(std::iter::repeat_n(b as u32, n));
                p -= n;
            }
        } else {
            let mut p = s.start;
            while p <= s.end {
                let b = (p - 1) / window;
                let n = ((b + 1) * window).min(s.end) - p + 1;
                out.extend(std::iter::repeat_n(b as u32, n));
                p += n;
            }
        }
    }
}

/// Count the bins of one sequence.
fn count_bins(
    ann: &Annotation,
    contig: &[u8],
    tids: &[u32],
    window: usize,
    deg: Degeneracy,
    codes: &Codes,
) -> (Vec<Bin>, usize) {
    let len = contig.len();
    let mut bins = vec![Bin::default(); len.div_ceil(window)];
    for (b, chunk) in contig.chunks(window).enumerate() {
        bins[b].genome = Composition::of(chunk);
    }

    let mut cds = Vec::new();
    let mut win = Vec::new();
    let (keep, genes, _) = select_longest(ann, contig, tids, codes, &mut cds);
    for (k, &ti) in tids.iter().enumerate() {
        if !keep[k] {
            continue;
        }
        let t = &ann.transcripts[ti as usize];
        let set = deg.codons(codes.for_transcript(t));
        t.splice_into(contig, &mut cds);
        window_of_bases(t, window, &mut win);
        debug_assert_eq!(win.len(), cds.len());

        let mut last = u32::MAX;
        for (&b, &w) in cds.iter().zip(&win) {
            bins[w as usize].cds.add(b);
            // windows are monotonic along a CDS, so each is entered once per gene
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
    (bins, genes)
}

/// Write one row per sequence (or per window) summarising CDS composition.
pub fn summary<R, W>(
    ann: &Annotation,
    fasta: R,
    opts: &SummaryOptions,
    out: &mut W,
) -> Result<Summary>
where
    R: BufRead + Send,
    W: Write + Send,
{
    if opts.window == Some(0) {
        bail!("window size must be at least 1");
    }
    out.write_all(summary_header(opts.degeneracy).as_bytes())?;
    let rows = AtomicUsize::new(0);
    let genes = AtomicUsize::new(0);
    let out_of_bounds = AtomicUsize::new(0);
    let mut s = process(
        ann,
        fasta,
        opts.threads,
        true,
        out,
        |seqid, contig, tids, buf| {
            let len = contig.len();
            if len == 0 {
                return;
            }
            let oob = tids
                .iter()
                .filter(|&&t| !ann.transcripts[t as usize].fits(len))
                .count();
            out_of_bounds.fetch_add(oob, Relaxed);
            let window = opts.window.unwrap_or(len).min(len);
            let (bins, g) = count_bins(ann, contig, tids, window, opts.degeneracy, &opts.codes);
            genes.fetch_add(g, Relaxed);
            rows.fetch_add(bins.len(), Relaxed);
            for (b, bin) in bins.iter().enumerate() {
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
        },
    )?;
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
