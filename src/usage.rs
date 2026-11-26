//! Codon usage: relative synonymous codon usage (RSCU), effective number of
//! codons (ENC) and GC3s, from a 64-entry codon count table (standard code).
//!
//! - ENC (Wright 1990), as computed by CodonW: per amino acid,
//!   F = (n Σp² − 1)/(n − 1) for amino acids seen at least twice; F averaged within
//!   the 2-, 3-, 4- and 6-fold classes; ENC = 2 + 9/F2 + 1/F3 + 5/F4 + 3/F6, with F3
//!   taken as (F2 + F4)/2 when Ile is absent, capped at 61, and undefined if a
//!   2-, 4- or 6-fold class has no data.
//! - ENC (Sun, Yang & Xia 2013, MBE 30:191): six-fold amino acids are split into
//!   their four- and two-codon families; per family, F = Σ((n_i + 1)/(n + m))²
//!   (pseudocounts); F averaged within each family size weighted by n;
//!   ENC = K1 + K2/F2 + K3/F3 + K4/F4. Always defined and at most 61.
//! - GC3s: GC at third positions of synonymous codons (excluding Met, Trp and stops).
//! - Expected ENC from GC3s alone (Wright 1990): 2 + s + 29/(s² + (1 − s)²).

use crate::dna::CODE;
use crate::gff::Annotation;
use crate::run::{process, select_longest, Summary};
use crate::stats::{push_ratio, push_uint, CdsStats};
use anyhow::Result;
use std::io::{BufRead, Write};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};

struct CodeInfo {
    /// Number of codons for each codon's amino acid (stops: 3).
    degeneracy: [u8; 64],
    /// Sense codons grouped by amino acid, for Wright's ENC.
    amino_acids: Vec<Vec<usize>>,
    /// Sense codons grouped by amino acid and first two bases (Sun et al.'s
    /// codon families: six-fold amino acids split into 4 + 2).
    families: Vec<Vec<usize>>,
}

fn info() -> &'static CodeInfo {
    static INFO: OnceLock<CodeInfo> = OnceLock::new();
    INFO.get_or_init(|| {
        let mut degeneracy = [0u8; 64];
        for (c, d) in degeneracy.iter_mut().enumerate() {
            *d = CODE.iter().filter(|&&a| a == CODE[c]).count() as u8;
        }
        let mut amino_acids: Vec<(u8, Vec<usize>)> = Vec::new();
        let mut families: Vec<((u8, usize), Vec<usize>)> = Vec::new();
        for (c, &aa) in CODE.iter().enumerate() {
            if aa == b'*' {
                continue;
            }
            match amino_acids.iter_mut().find(|(a, _)| *a == aa) {
                Some((_, v)) => v.push(c),
                None => amino_acids.push((aa, vec![c])),
            }
            let key = (aa, c >> 2);
            match families.iter_mut().find(|(k, _)| *k == key) {
                Some((_, v)) => v.push(c),
                None => families.push((key, vec![c])),
            }
        }
        CodeInfo {
            degeneracy,
            amino_acids: amino_acids.into_iter().map(|x| x.1).collect(),
            families: families.into_iter().map(|x| x.1).collect(),
        }
    })
}

/// Effective number of codons, Wright (1990) as in CodonW. `None` when a 2-, 4-
/// or 6-fold class has no amino acid seen at least twice.
pub fn enc_wright(codons: &[u32; 64]) -> Option<f64> {
    let mut sum = [0f64; 7];
    let mut cnt = [0u32; 7];
    for cs in &info().amino_acids {
        let k = cs.len();
        if k < 2 {
            continue;
        }
        let n: f64 = cs.iter().map(|&c| codons[c] as f64).sum();
        if n < 2.0 {
            continue;
        }
        let s2: f64 = cs.iter().map(|&c| (codons[c] as f64 / n).powi(2)).sum();
        sum[k] += (n * s2 - 1.0) / (n - 1.0);
        cnt[k] += 1;
    }
    let mean = |k: usize| (cnt[k] > 0).then(|| sum[k] / cnt[k] as f64);
    let (f2, f4, f6) = (mean(2)?, mean(4)?, mean(6)?);
    let f3 = mean(3).unwrap_or((f2 + f4) / 2.0);
    if [f2, f3, f4, f6].iter().any(|&f| f <= 0.0) {
        return Some(61.0);
    }
    Some((2.0 + 9.0 / f2 + 1.0 / f3 + 5.0 / f4 + 3.0 / f6).min(61.0))
}

/// Effective number of codons, Sun, Yang & Xia (2013). Families of a size with no
/// observed codons count as unbiased.
pub fn enc_sun(codons: &[u32; 64]) -> f64 {
    let mut num = [0f64; 5];
    let mut den = [0f64; 5];
    let mut families = [0u32; 5];
    for fam in &info().families {
        let m = fam.len();
        families[m] += 1;
        if m == 1 {
            continue;
        }
        let n: f64 = fam.iter().map(|&c| codons[c] as f64).sum();
        let f: f64 = fam
            .iter()
            .map(|&c| ((codons[c] as f64 + 1.0) / (n + m as f64)).powi(2))
            .sum();
        num[m] += n * f;
        den[m] += n;
    }
    let mut nc = families[1] as f64;
    for m in 2..5 {
        if families[m] == 0 {
            continue;
        }
        let f = if den[m] > 0.0 {
            num[m] / den[m]
        } else {
            1.0 / m as f64
        };
        nc += families[m] as f64 / f;
    }
    nc.min(61.0)
}

/// GC at third positions of synonymous codons (amino acids with at least two
/// codons; Met, Trp and stops excluded).
pub fn gc3s(codons: &[u32; 64]) -> Option<f64> {
    let d = &info().degeneracy;
    let (mut gc, mut n) = (0u64, 0u64);
    for c in 0..64 {
        if CODE[c] != b'*' && d[c] >= 2 {
            n += codons[c] as u64;
            if matches!(c & 3, 1 | 2) {
                gc += codons[c] as u64;
            }
        }
    }
    (n > 0).then(|| gc as f64 / n as f64)
}

/// Wright's (1990) expected ENC when codon usage is shaped by GC3s alone.
pub fn enc_expected(gc3s: f64) -> f64 {
    let s = gc3s;
    2.0 + s + 29.0 / (s * s + (1.0 - s) * (1.0 - s))
}

/// The three-letter codon for an index.
pub fn codon_name(c: usize) -> [u8; 3] {
    const B: &[u8; 4] = b"ACGT";
    [B[c >> 4], B[(c >> 2) & 3], B[c & 3]]
}

/// Codon indices ordered by amino acid (one-letter code, stops last), then codon.
pub fn codons_by_amino_acid() -> Vec<usize> {
    let mut v: Vec<usize> = (0..64).collect();
    v.sort_by_key(|&c| (CODE[c] == b'*', CODE[c], codon_name(c)));
    v
}

/// One row of a codon usage table.
pub struct UsageRow {
    pub codon: usize,
    pub amino_acid: u8,
    pub count: u64,
    /// Per thousand codons (all 64, stops included).
    pub per_thousand: Option<f64>,
    /// Share of the amino acid's codons.
    pub fraction: Option<f64>,
    /// Relative synonymous codon usage: fraction × number of synonymous codons.
    pub rscu: Option<f64>,
}

/// Codon usage table (RSCU etc.) for pooled counts, ordered by amino acid.
pub fn usage_table(counts: &[u64; 64]) -> Vec<UsageRow> {
    let total: u64 = counts.iter().sum();
    let mut aa_total = [0u64; 256];
    for c in 0..64 {
        aa_total[CODE[c] as usize] += counts[c];
    }
    let d = &info().degeneracy;
    codons_by_amino_acid()
        .into_iter()
        .map(|c| {
            let aa = CODE[c];
            let at = aa_total[aa as usize];
            let fraction = (at > 0).then(|| counts[c] as f64 / at as f64);
            UsageRow {
                codon: c,
                amino_acid: aa,
                count: counts[c],
                per_thousand: (total > 0).then(|| counts[c] as f64 * 1000.0 / total as f64),
                fraction,
                rscu: fraction.map(|f| f * d[c] as f64),
            }
        })
        .collect()
}

/// How [`codon_table`] pools codon counts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GroupBy {
    /// One table for the whole genome.
    Genome,
    /// One table per sequence.
    Seq,
    /// One table per gene.
    Gene,
}

/// Options for [`codon_table`].
#[derive(Clone, Copy, Debug)]
pub struct CodonOptions {
    pub by: GroupBy,
    pub threads: usize,
}

fn usage_rows(buf: &mut Vec<u8>, group: &str, counts: &[u64; 64]) {
    for r in usage_table(counts) {
        buf.extend_from_slice(group.as_bytes());
        buf.push(b'\t');
        buf.push(r.amino_acid);
        buf.push(b'\t');
        buf.extend_from_slice(&codon_name(r.codon));
        buf.push(b'\t');
        push_uint(buf, r.count);
        for v in [r.per_thousand, r.fraction, r.rscu] {
            buf.push(b'\t');
            push_ratio(buf, v);
        }
        buf.push(b'\n');
    }
}

/// Write codon usage tables (count, per thousand, share of the amino acid, RSCU)
/// pooled over the isoform `--longest` keeps for each gene.
pub fn codon_table<R, W>(
    ann: &Annotation,
    fasta: R,
    opts: &CodonOptions,
    out: &mut W,
) -> Result<Summary>
where
    R: BufRead + Send,
    W: Write + Send,
{
    out.write_all(b"group\taa\tcodon\tcount\tper_thousand\tfraction\trscu\n")?;
    let total = Mutex::new([0u64; 64]);
    let genes = AtomicUsize::new(0);
    let out_of_bounds = AtomicUsize::new(0);
    let rows = AtomicUsize::new(0);
    let mut s = process(
        ann,
        fasta,
        opts.threads,
        false,
        out,
        |seqid, contig, tids, buf| {
            let mut cds = Vec::new();
            let (keep, g, _) = select_longest(ann, contig, tids, &mut cds);
            genes.fetch_add(g, Relaxed);
            let oob = tids
                .iter()
                .filter(|&&t| !ann.transcripts[t as usize].fits(contig.len()))
                .count();
            out_of_bounds.fetch_add(oob, Relaxed);
            let mut pooled = [0u64; 64];
            for (k, &ti) in tids.iter().enumerate() {
                if !keep[k] {
                    continue;
                }
                let t = &ann.transcripts[ti as usize];
                t.splice_into(contig, &mut cds);
                let cs = CdsStats::compute(&cds, t.five_prime_phase());
                let mut counts = [0u64; 64];
                for c in 0..64 {
                    counts[c] = cs.codons[c] as u64;
                    pooled[c] += counts[c];
                }
                if opts.by == GroupBy::Gene {
                    usage_rows(buf, &ann.genes[t.gene as usize], &counts);
                    rows.fetch_add(64, Relaxed);
                }
            }
            match opts.by {
                GroupBy::Seq => {
                    usage_rows(buf, seqid, &pooled);
                    rows.fetch_add(64, Relaxed);
                }
                GroupBy::Genome => {
                    let mut t = total.lock().unwrap();
                    for c in 0..64 {
                        t[c] += pooled[c];
                    }
                }
                GroupBy::Gene => {}
            }
        },
    )?;
    if opts.by == GroupBy::Genome {
        let mut buf = Vec::new();
        usage_rows(&mut buf, "all", &total.into_inner().unwrap());
        out.write_all(&buf)?;
        out.flush()?;
        rows.fetch_add(64, Relaxed);
    }
    s.genes = genes.into_inner();
    s.transcripts = s.genes;
    s.out_of_bounds = out_of_bounds.into_inner();
    s.records = rows.into_inner();
    Ok(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::codon_index;

    fn idx(s: &str) -> usize {
        let b = s.as_bytes();
        codon_index(b[0], b[1], b[2]).unwrap()
    }

    #[test]
    fn families_of_the_standard_code() {
        let i = info();
        let mut sizes: Vec<usize> = i.amino_acids.iter().map(Vec::len).collect();
        sizes.sort();
        assert_eq!(
            sizes,
            [1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 4, 4, 4, 4, 4, 6, 6, 6]
        );
        let mut f: Vec<usize> = i.families.iter().map(Vec::len).collect();
        f.sort();
        // 2 single, 12 two-codon, 1 three-codon (Ile), 8 four-codon families
        let count = |m| f.iter().filter(|&&x| x == m).count();
        assert_eq!((count(1), count(2), count(3), count(4)), (2, 12, 1, 8));
    }

    #[test]
    fn enc_extremes() {
        // uniform usage of every sense codon: no bias
        let mut uniform = [0u32; 64];
        for c in 0..64 {
            if CODE[c] != b'*' {
                uniform[c] = 100;
            }
        }
        assert!((enc_wright(&uniform).unwrap() - 61.0).abs() < 1e-9);
        assert!((enc_sun(&uniform) - 61.0).abs() < 0.05);
        // 59 synonymous codons, 29 ending in G/C (Ile's ATH has one in three)
        assert_eq!(gc3s(&uniform), Some(29.0 / 59.0));
        assert!((enc_expected(0.5) - 60.5).abs() < 1e-9);

        // one codon per amino acid: maximal bias
        let mut one = [0u32; 64];
        for cs in &info().amino_acids {
            one[cs[0]] = 1000;
        }
        assert!((enc_wright(&one).unwrap() - 20.0).abs() < 1e-9);
        // Sun: the six-fold amino acids are split into two families each, so the
        // minimum is 2 + 12 + 1 + 8 = 23, and pseudocounts keep it a little above
        let s = enc_sun(&one);
        assert!((s - 23.075974).abs() < 1e-6, "{s}");
    }

    #[test]
    fn enc_wright_needs_each_class_and_imputes_f3() {
        let mut c = [0u32; 64];
        // 2-fold (Phe), 4-fold (Ala), 6-fold (Leu), no Ile
        c[idx("TTT")] = 5;
        c[idx("TTC")] = 5;
        c[idx("GCC")] = 10;
        c[idx("CTG")] = 10;
        // F2 = (10*0.5 - 1)/9 = 4/9, F4 = F6 = 1, F3 = (4/9 + 1)/2 = 13/18
        let expect: f64 = 2.0 + 9.0 / (4.0 / 9.0) + 18.0 / 13.0 + 5.0 + 3.0;
        assert!((enc_wright(&c).unwrap() - expect.min(61.0)).abs() < 1e-9);
        c[idx("CTG")] = 0;
        assert_eq!(enc_wright(&c), None);
    }

    #[test]
    fn rscu_table() {
        let mut c = [0u64; 64];
        c[idx("CTG")] = 6; // Leu: 6 codons
        c[idx("TTA")] = 2;
        c[idx("TAA")] = 1;
        let t = usage_table(&c);
        assert_eq!(t.len(), 64);
        assert_eq!(t[0].amino_acid, b'A');
        assert_eq!(t[63].amino_acid, b'*');
        let row = |s: &str| t.iter().find(|r| r.codon == idx(s)).unwrap();
        assert_eq!(row("CTG").rscu, Some(4.5));
        assert_eq!(row("TTA").rscu, Some(1.5));
        assert_eq!(row("CTT").rscu, Some(0.0));
        assert_eq!(row("GCC").rscu, None); // Ala unused
        assert!((row("CTG").per_thousand.unwrap() - 6000.0 / 9.0).abs() < 1e-9);
        assert_eq!(&codon_name(idx("TGA")), b"TGA");
    }

    #[test]
    fn codon_tables_by_group() {
        use crate::gff;
        let fa = b">a\nATGCTGCTGTAA\n>b\nATGTTATAA\n";
        let gff = b"a\t.\tCDS\t1\t12\t.\t+\t0\tParent=t1\nb\t.\tCDS\t1\t9\t.\t+\t0\tParent=t2\n";
        let ann = gff::parse(&gff[..]).unwrap();
        let run = |by| {
            let mut out = Vec::new();
            codon_table(&ann, &fa[..], &CodonOptions { by, threads: 2 }, &mut out).unwrap();
            String::from_utf8(out).unwrap()
        };
        let all = run(GroupBy::Genome);
        assert_eq!(all.lines().count(), 65);
        let ctg: Vec<&str> = all
            .lines()
            .find(|l| l.contains("\tCTG\t"))
            .unwrap()
            .split('\t')
            .collect();
        // Leu: CTG x2, TTA x1 -> RSCU 6 * 2/3 = 4; 2 of 7 codons
        assert_eq!(
            ctg,
            ["all", "L", "CTG", "2", "285.714286", "0.666667", "4.000000"]
        );
        let by_seq = run(GroupBy::Seq);
        assert_eq!(by_seq.lines().count(), 129);
        assert!(by_seq.lines().any(|l| l.starts_with("b\tL\tTTA\t1\t")));
        let by_gene = run(GroupBy::Gene);
        assert!(by_gene.lines().any(|l| l.starts_with("t1\tL\tCTG\t2\t")));
    }
}
