//! Per-site degeneracy of coding positions, written as BED.
//!
//! Each position of each complete sense codon is classified by how many of the
//! four bases there encode the same amino acid in the transcript's genetic code:
//! 0-fold (every change is nonsynonymous), 2-, 3- or 4-fold. Sites are keyed by
//! genomic coordinate, so a base covered by several CDS (isoforms, or overlapping
//! genes on either strand) is written once, with the lowest class any of them
//! gives it: a site is four-fold only if it is four-fold in every reading frame
//! that covers it.

use crate::dna::{self, GeneticCode};
use crate::gff::{Annotation, Strand, Transcript};
use crate::run::{note_stops, process, select_longest, Codes, StopHeavy, Summary};
use crate::stats::push_uint;
use anyhow::{ensure, Result};
use std::io::{BufRead, Write};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

/// Options for [`sites`].
#[derive(Clone, Debug)]
pub struct SiteOptions {
    /// Classes to write, indexed by class (0, 2, 3, 4; index 1 is unused).
    pub folds: [bool; 5],
    /// Only use the isoform [`select_longest`] keeps for each gene.
    pub longest: bool,
    /// Also use transcripts with internal stop codons (left out by default:
    /// their frame, or genetic code, is probably wrong).
    pub keep_stops: bool,
    /// Leave out sites whose class differs between the CDS covering them,
    /// instead of writing the lowest class.
    pub drop_conflicts: bool,
    /// Merge adjacent sites with the same class, genes and strand into one interval.
    pub merge: bool,
    pub codes: Codes,
    pub threads: usize,
}

/// Site counts from [`sites`], indexed by class (0, 2, 3, 4).
#[derive(Default, Debug, Clone, PartialEq)]
pub struct SiteCounts {
    /// Classified genomic sites, before `folds` and `drop_conflicts` apply.
    pub classified: [u64; 5],
    /// Sites written (BED lines can hold several with `merge`).
    pub written: [u64; 5],
    /// Sites in CDS of more than one gene.
    pub shared: u64,
    /// Sites whose class differs between the CDS covering them.
    pub conflicts: u64,
    /// Transcripts with internal stops that were left out.
    pub stops_skipped: usize,
}

impl SiteCounts {
    fn merge(&mut self, o: &SiteCounts) {
        for k in 0..5 {
            self.classified[k] += o.classified[k];
            self.written[k] += o.written[k];
        }
        self.shared += o.shared;
        self.conflicts += o.conflicts;
        self.stops_skipped += o.stops_skipped;
    }
}

/// Header line of the BED (bedtools and bcftools skip `#` lines).
pub const SITES_HEADER: &str = "#seqid\tstart\tend\tgene\tfold\tstrand\n";

// A site is packed into a u64 as position (35 bits, sequences up to 34 Gb) |
// index of its transcript in the sequence's list (24 bits) | strand of its CDS
// segment (2 bits) | class (3 bits), so sorting the keys groups the CDS covering
// each base, in GFF order.
const STRAND_SHIFT: u32 = 3;
const LOCAL_SHIFT: u32 = 5;
const LOCAL_BITS: u32 = 24;
const LOCAL_MASK: u64 = (1 << LOCAL_BITS) - 1;
const POS_SHIFT: u32 = 29;
const STRAND_SYMBOL: [u8; 3] = *b"+-.";

fn strand_code(s: Strand) -> u64 {
    match s {
        Strand::Forward => 0,
        Strand::Reverse => 1,
        Strand::Unknown => 2,
    }
}

/// For each base of `t`'s spliced CDS, 5'->3': its 0-based genomic coordinate
/// shifted left by 2, or'd with the strand code of its segment (segments of a
/// trans-spliced transcript can be on different strands).
fn genomic_positions(t: &Transcript, out: &mut Vec<u64>) {
    out.clear();
    for s in t.segments_5to3() {
        let code = strand_code(s.strand);
        let r = ((s.start as u64 - 1)..(s.end as u64)).map(|p| (p << 2) | code);
        if s.strand == Strand::Reverse {
            out.extend(r.rev());
        } else {
            out.extend(r);
        }
    }
}

/// The classified sites of one sequence, as sorted keys.
#[derive(Default)]
struct Collected {
    keys: Vec<u64>,
    /// Transcripts that fit the sequence (and were kept by --longest).
    done: usize,
    /// ... of which with internal stops.
    stops: usize,
    /// ... of which left out.
    skipped: usize,
    out_of_bounds: usize,
    genes: usize,
    overrides: usize,
    code: Option<&'static GeneticCode>,
}

fn collect(ann: &Annotation, contig: &[u8], tids: &[u32], opts: &SiteOptions) -> Collected {
    let mut c = Collected::default();
    let mut cds = Vec::new();
    let keep = if opts.longest {
        let (keep, genes, overrides) = select_longest(ann, contig, tids, &opts.codes, &mut cds);
        c.genes = genes;
        c.overrides = overrides;
        Some(keep)
    } else {
        None
    };
    let mut pos = Vec::new();
    for (k, &ti) in tids.iter().enumerate() {
        let t = &ann.transcripts[ti as usize];
        if !t.fits(contig.len()) {
            c.out_of_bounds += 1;
            continue;
        }
        if keep.as_ref().is_some_and(|keep| !keep[k]) {
            continue;
        }
        c.done += 1;
        let code = opts.codes.for_transcript(t);
        c.code = Some(code);
        t.splice_into(contig, &mut cds);
        genomic_positions(t, &mut pos);
        let phase = t.five_prime_phase().min(cds.len());
        let (codons, _) = cds[phase..].as_chunks::<3>();
        let (sites, _) = pos[phase..].as_chunks::<3>();
        let internal = codons[..codons.len().saturating_sub(1)]
            .iter()
            .any(|&[a, b, x]| dna::codon_index(a, b, x).is_some_and(|i| code.is_stop(i)));
        if internal {
            c.stops += 1;
            if !opts.keep_stops {
                c.skipped += 1;
                continue;
            }
        }
        let run = c.keys.len();
        let local = (k as u64) << LOCAL_SHIFT;
        for (&[a, b, x], p) in codons.iter().zip(sites) {
            let Some(i) = dna::codon_index(a, b, x) else {
                continue;
            };
            if code.is_stop(i) {
                continue;
            }
            let f = &code.fold[i];
            for j in 0..3 {
                let (pos, strand) = (p[j] >> 2, p[j] & 3);
                c.keys
                    .push((pos << POS_SHIFT) | local | (strand << STRAND_SHIFT) | f[j] as u64);
            }
        }
        // ascending runs per transcript make the (stable, run-adaptive) sort cheap
        if t.strand == Strand::Reverse {
            c.keys[run..].reverse();
        }
    }
    c.keys.sort();
    c
}

/// A BED interval waiting to be written (or extended, with `merge`).
struct Pending {
    start: u64,
    end: u64,
    fold: u8,
    strand: u8,
    genes: Vec<u32>,
}

impl Pending {
    fn write(&self, buf: &mut Vec<u8>, seqid: &str, ann: &Annotation) {
        buf.extend_from_slice(seqid.as_bytes());
        buf.push(b'\t');
        push_uint(buf, self.start);
        buf.push(b'\t');
        push_uint(buf, self.end);
        buf.push(b'\t');
        for (k, &g) in self.genes.iter().enumerate() {
            if k > 0 {
                buf.push(b',');
            }
            buf.extend_from_slice(ann.genes[g as usize].as_bytes());
        }
        buf.push(b'\t');
        buf.push(b'0' + self.fold);
        buf.push(b'\t');
        buf.push(self.strand);
        buf.push(b'\n');
    }
}

/// Collapse sorted keys to one class per genomic site and write BED lines;
/// returns the number of lines.
fn write_sites(
    ann: &Annotation,
    seqid: &str,
    tids: &[u32],
    keys: &[u64],
    opts: &SiteOptions,
    counts: &mut SiteCounts,
    buf: &mut Vec<u8>,
) -> usize {
    let mut lines = 0;
    let mut pending: Option<Pending> = None;
    let mut genes: Vec<u32> = Vec::new();
    let mut i = 0;
    while i < keys.len() {
        let p = keys[i] >> POS_SHIFT;
        let (mut lo, mut hi) = (u8::MAX, 0u8);
        let mut strand = 0u8;
        genes.clear();
        while i < keys.len() && keys[i] >> POS_SHIFT == p {
            let f = (keys[i] & 7) as u8;
            lo = lo.min(f);
            hi = hi.max(f);
            let t =
                &ann.transcripts[tids[((keys[i] >> LOCAL_SHIFT) & LOCAL_MASK) as usize] as usize];
            if !genes.contains(&t.gene) {
                genes.push(t.gene);
            }
            let s = STRAND_SYMBOL[((keys[i] >> STRAND_SHIFT) & 3) as usize];
            strand = if strand == 0 || strand == s { s } else { b'.' };
            i += 1;
        }
        counts.classified[lo as usize] += 1;
        counts.shared += (genes.len() > 1) as u64;
        if lo != hi {
            counts.conflicts += 1;
            if opts.drop_conflicts {
                continue;
            }
        }
        if !opts.folds[lo as usize] {
            continue;
        }
        counts.written[lo as usize] += 1;
        if let Some(iv) = &mut pending {
            if opts.merge
                && iv.end == p
                && iv.fold == lo
                && iv.strand == strand
                && iv.genes == genes
            {
                iv.end += 1;
                continue;
            }
            iv.write(buf, seqid, ann);
            lines += 1;
            iv.start = p;
            iv.end = p + 1;
            iv.fold = lo;
            iv.strand = strand;
            std::mem::swap(&mut iv.genes, &mut genes);
        } else {
            pending = Some(Pending {
                start: p,
                end: p + 1,
                fold: lo,
                strand,
                genes: std::mem::take(&mut genes),
            });
        }
    }
    if let Some(iv) = &pending {
        iv.write(buf, seqid, ann);
        lines += 1;
    }
    lines
}

/// Write the degeneracy class of every coding site as BED (0-based, half-open),
/// sorted by position within each sequence, sequences in FASTA order.
pub fn sites<R, W>(
    ann: &Annotation,
    fasta: R,
    opts: &SiteOptions,
    out: &mut W,
) -> Result<(Summary, SiteCounts)>
where
    R: BufRead + Send,
    W: Write + Send,
{
    ensure!(
        ann.by_seqid.iter().all(|t| (t.len() as u64) <= LOCAL_MASK),
        "too many transcripts on one sequence"
    );
    out.write_all(SITES_HEADER.as_bytes())?;
    let total = Mutex::new(SiteCounts::default());
    let heavy = StopHeavy::default();
    let (transcripts, lines, oob, stops, genes, overrides) = Default::default();
    let add = |a: &AtomicUsize, n: usize| {
        a.fetch_add(n, Relaxed);
    };
    let mut s = process(
        ann,
        fasta,
        opts.threads,
        false,
        out,
        |seqid, contig, tids, buf| {
            if (contig.len() as u64) >= 1 << (64 - POS_SHIFT) {
                // coordinates would not fit the keys; nothing that large exists
                add(&oob, tids.len());
                return;
            }
            let c = collect(ann, contig, tids, opts);
            if let Some(code) = c.code {
                note_stops(&heavy, seqid, c.stops, c.done, code);
            }
            let mut counts = SiteCounts {
                stops_skipped: c.skipped,
                ..Default::default()
            };
            let n = write_sites(ann, seqid, tids, &c.keys, opts, &mut counts, buf);
            total.lock().unwrap().merge(&counts);
            add(&transcripts, c.done - c.skipped);
            add(&lines, n);
            add(&oob, c.out_of_bounds);
            add(&stops, c.stops);
            add(&genes, c.genes);
            add(&overrides, c.overrides);
        },
    )?;
    let into = |a: AtomicUsize| a.into_inner();
    s.transcripts = into(transcripts);
    s.records = into(lines);
    s.out_of_bounds = into(oob);
    s.internal_stops = into(stops);
    s.genes = into(genes);
    s.longest_overrides = into(overrides);
    s.stop_heavy = heavy.into_inner().unwrap();
    s.stop_heavy.sort();
    Ok((s, total.into_inner().unwrap()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gff;

    fn opts(ann: &Annotation) -> SiteOptions {
        SiteOptions {
            folds: [true; 5],
            longest: false,
            keep_stops: false,
            drop_conflicts: false,
            merge: false,
            codes: Codes::standard(ann),
            threads: 2,
        }
    }

    fn run(fa: &[u8], gff: &[u8], f: impl Fn(&mut SiteOptions)) -> (Vec<String>, SiteCounts) {
        let ann = gff::parse(gff).unwrap();
        let mut o = opts(&ann);
        f(&mut o);
        let mut out = Vec::new();
        let (_, c) = sites(&ann, fa, &o, &mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        assert!(out.starts_with(SITES_HEADER));
        (out.lines().skip(1).map(String::from).collect(), c)
    }

    // ATG GCC TTA GGG TAA at 1-15
    const FA: &[u8] = b">c\nATGGCCTTAGGGTAAccccc\n";

    #[test]
    fn forward_sites_and_classes() {
        let gff = b"c\t.\tCDS\t1\t15\t.\t+\t0\tID=cds1;Parent=t1\n";
        let (lines, c) = run(FA, gff, |_| {});
        // 12 classified sites; the stop codon has none
        assert_eq!(lines.len(), 12);
        assert_eq!(lines[0], "c\t0\t1\tt1\t0\t+");
        let folds: String = lines
            .iter()
            .map(|l| l.split('\t').nth(4).unwrap())
            .collect();
        // ATG 000, GCC 004, TTA 202 (CTA Leu; TTG Leu), GGG 004
        assert_eq!(folds, "000004202004");
        assert_eq!(c.classified, [8, 0, 2, 0, 2]);
        assert_eq!(lines[11], "c\t11\t12\tt1\t4\t+");
    }

    #[test]
    fn filter_and_merge() {
        let gff = b"c\t.\tCDS\t1\t15\t.\t+\t0\tParent=t1\n";
        let (lines, c) = run(FA, gff, |o| {
            o.folds = [true, false, false, false, false];
            o.merge = true;
        });
        // 0-fold: 1-3 (ATG), 4-5 (GC), 8 (T of TTA), 10-11 (GG)
        assert_eq!(
            lines,
            [
                "c\t0\t5\tt1\t0\t+",
                "c\t7\t8\tt1\t0\t+",
                "c\t9\t11\tt1\t0\t+"
            ]
        );
        assert_eq!(c.written, [8, 0, 0, 0, 0]);
    }

    #[test]
    fn reverse_strand_split_codon_maps_to_genome() {
        // '-' CDS 9-11 and 1-4 (intron 5-8) on ACGTnnnnGCA: the spliced CDS is
        // revcomp(GCA) + revcomp(ACGT) = TGC ACG T. TGC (Cys) sits at genomic
        // 11, 10, 9 with classes 0, 0, 2 (TGT Cys); ACG (Thr) at 4, 3, 2 with
        // 0, 0, 4; the T from base 1 is a partial codon.
        let fa = b">c2\nACGTnnnnGCAnn\n";
        let gff = b"c2\t.\tCDS\t9\t11\t.\t-\t0\tParent=r\nc2\t.\tCDS\t1\t4\t.\t-\t0\tParent=r\n";
        let (lines, _) = run(fa, gff, |_| {});
        let cols: Vec<(String, String)> = lines
            .iter()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[1].to_string(), f[4].to_string())
            })
            .collect();
        let want = [
            ("1", "4"),
            ("2", "0"),
            ("3", "0"),
            ("8", "2"),
            ("9", "0"),
            ("10", "0"),
        ];
        let want: Vec<(String, String)> = want
            .iter()
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect();
        assert_eq!(cols, want);
        assert!(lines.iter().all(|l| l.ends_with("\tr\t0\t-")
            || l.ends_with("\tr\t4\t-")
            || l.ends_with("\tr\t2\t-")));
    }

    #[test]
    fn overlapping_genes_get_the_lowest_class() {
        // GCC GCC on '+' (1-6), and on '-' 1-6: revcomp GGCGGC -> GGC GGC
        // '+': 0 0 4 0 0 4; '-' codon GGC at 6,5,4 -> 0,0,4 and at 3,2,1 -> 0,0,4
        // so genomic 1..6 get '-' classes 4,0,0,4,0,0 (1-based)
        let fa = b">c\nGCCGCCaaa\n";
        let gff = b"c\t.\tCDS\t1\t6\t.\t+\t0\tParent=a\nc\t.\tCDS\t1\t6\t.\t-\t0\tParent=b\n";
        let (lines, c) = run(fa, gff, |_| {});
        assert_eq!(lines.len(), 6);
        // minimum of (0,0,4,0,0,4) and (4,0,0,4,0,0): all zero-fold
        assert!(lines.iter().all(|l| l.ends_with("\ta,b\t0\t.")));
        assert_eq!(c.shared, 6);
        assert_eq!(c.conflicts, 4);
        let (lines, c) = run(fa, gff, |o| o.drop_conflicts = true);
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], "c\t1\t2\ta,b\t0\t.");
        assert_eq!(c.written, [2, 0, 0, 0, 0]);
    }

    #[test]
    fn isoforms_share_sites_and_longest() {
        // gene g: t1 = 1-15 (5 codons), t2 = 1-9; sites 1-9 are written once
        let gff = b"c\t.\tgene\t1\t15\t.\t+\t.\tID=g
c\t.\tmRNA\t1\t15\t.\t+\t.\tID=t1;Parent=g
c\t.\tCDS\t1\t15\t.\t+\t0\tParent=t1
c\t.\tmRNA\t1\t9\t.\t+\t.\tID=t2;Parent=g
c\t.\tCDS\t1\t9\t.\t+\t0\tParent=t2
";
        let (lines, c) = run(FA, gff, |_| {});
        assert_eq!(lines.len(), 12);
        assert!(lines.iter().all(|l| l.split('\t').nth(3) == Some("g")));
        assert_eq!((c.shared, c.conflicts), (0, 0));
        let (lines2, _) = run(FA, gff, |o| o.longest = true);
        assert_eq!(lines, lines2);
    }

    #[test]
    fn phase_and_internal_stops() {
        // phase 1: skip 'A', codons TGG CCT TAG GGT -> TAG is internal (GGT after)
        let gff = b"c\t.\tCDS\t1\t13\t.\t+\t1\tParent=t1\n";
        let (lines, c) = run(FA, gff, |_| {});
        assert!(lines.is_empty());
        assert_eq!(c.stops_skipped, 1);
        let (lines, c) = run(FA, gff, |o| o.keep_stops = true);
        // TGG 000, CCT 004, GGT 004 from genomic base 2 (0-based 1)
        assert_eq!(lines.len(), 9);
        assert_eq!(lines[0], "c\t1\t2\tt1\t0\t+");
        assert_eq!(c.classified, [7, 0, 0, 0, 2]);
    }

    #[test]
    fn trans_spliced_sites_keep_their_segment_strand() {
        // exon 1 (+) 1-6 ATG GCC, exon 2 (-) 13-18 revcomp(TTATCC) = GGA TAA
        let fa = b">c\nATGGCCnnnnnnTTATCC\n";
        let gff = b"c\t.\tCDS\t13\t18\t.\t-\t0\tParent=t;exon_number=2
c\t.\tCDS\t1\t6\t.\t+\t0\tParent=t;exon_number=1
";
        let (lines, c) = run(fa, gff, |_| {});
        // ATG GCC on '+' (0 0 0 0 0 4), GGA on '-' at genomic 18, 17, 16 (0 0 4)
        let got: Vec<(&str, &str, &str)> = lines
            .iter()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[1], f[4], f[5])
            })
            .collect();
        assert_eq!(
            got,
            [
                ("0", "0", "+"),
                ("1", "0", "+"),
                ("2", "0", "+"),
                ("3", "0", "+"),
                ("4", "0", "+"),
                ("5", "4", "+"),
                ("15", "4", "-"),
                ("16", "0", "-"),
                ("17", "0", "-")
            ]
        );
        assert_eq!(c.classified, [7, 0, 0, 0, 2]);
    }

    #[test]
    fn mitochondrial_code_changes_classes() {
        // ATA: Ile (3-fold third position) in the standard code, Met (2-fold) in table 2
        let fa = b">mt\nATAATAATAaaa\n>c\nATAATAATAaaa\n";
        let gff = b"mt\t.\tCDS\t1\t9\t.\t+\t0\tParent=m\nc\t.\tCDS\t1\t9\t.\t+\t0\tParent=n\n";
        let ann = gff::parse(&gff[..]).unwrap();
        let mut o = opts(&ann);
        o.codes = Codes::new(&ann, 1, &[("mt".to_string(), 2)]).unwrap();
        let mut out = Vec::new();
        let (_, c) = sites(&ann, &fa[..], &o, &mut out).unwrap();
        assert_eq!(c.classified, [12, 0, 3, 3, 0]);
        let out = String::from_utf8(out).unwrap();
        assert!(out.contains("mt\t2\t3\tm\t2\t+") && out.contains("c\t2\t3\tn\t3\t+"));
    }
}
