//! Codon usage: relative synonymous codon usage (RSCU), effective number of
//! codons (ENC) and GC3s, from a 64-entry codon count table and a genetic code.
//!
//! - ENC (Wright 1990), as computed by CodonW: per amino acid,
//!   F = (n Σp² − 1)/(n − 1) for amino acids seen at least twice; F averaged within
//!   classes of amino acids with the same number of codons k; ENC = Σ_k K_k / F_k
//!   (K_k amino acids in class k; for the standard code 2 + 9/F2 + 1/F3 + 5/F4 +
//!   3/F6), with F3 taken as (F2 + F4)/2 when the three-codon class (Ile) is absent,
//!   capped at the number of sense codons, and undefined if another class has no
//!   data.
//! - ENC (Sun, Yang & Xia 2013, MBE 30:191): codons are grouped into families by
//!   amino acid and first two bases (so six-fold amino acids split into four- and
//!   two-codon families); per family, F = Σ((n_i + 1)/(n + m))² (pseudocounts); F
//!   averaged within each family size m weighted by n; ENC = K1 + Σ_m K_m / F_m.
//!   Always defined.
//! - GC3s: GC at third positions of synonymous codons (amino acids with at least
//!   two codons; stops excluded).
//! - Expected ENC from GC3s alone (Wright 1990, derived for the standard code):
//!   2 + s + 29/(s² + (1 − s)²).

use crate::dna::GeneticCode;
use crate::fasta::FastaSource;
use crate::gff::Annotation;
use crate::run::{process, select_longest, Codes, Summary};
use crate::stats::{push_ratio, push_uint, CdsStats};
use anyhow::Result;
use std::collections::BTreeMap;
use std::io::Write;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

/// Effective number of codons, Wright (1990) as in CodonW. `None` when a class of
/// amino acids (other than the three-codon class) has none seen at least twice.
pub fn enc_wright(codons: &[u32; 64], code: &GeneticCode) -> Option<f64> {
    let mut sum = [0f64; 65];
    let mut seen = [0u32; 65];
    let mut size = [0u32; 65];
    for cs in &code.amino_acids {
        let k = cs.len();
        size[k] += 1;
        if k < 2 {
            continue;
        }
        let n: f64 = cs.iter().map(|&c| codons[c] as f64).sum();
        if n < 2.0 {
            continue;
        }
        let s2: f64 = cs.iter().map(|&c| (codons[c] as f64 / n).powi(2)).sum();
        sum[k] += (n * s2 - 1.0) / (n - 1.0);
        seen[k] += 1;
    }
    let mean = |k: usize| (seen[k] > 0).then(|| sum[k] / seen[k] as f64);
    // F for every class first: a class without data makes ENC undefined (except
    // the three-codon class, imputed as CodonW does), before any capping below
    let mut classes = Vec::new();
    for (k, &n_aa) in size.iter().enumerate().skip(2) {
        if n_aa == 0 {
            continue;
        }
        let f = match mean(k) {
            Some(f) => f,
            None if k == 3 => (mean(2)? + mean(4)?) / 2.0,
            None => return None,
        };
        classes.push((n_aa, f));
    }
    let max = code.n_sense as f64;
    if classes.iter().any(|&(_, f)| f <= 0.0) {
        return Some(max);
    }
    let nc = size[1] as f64 + classes.iter().map(|&(n, f)| n as f64 / f).sum::<f64>();
    Some(nc.min(max))
}

/// Effective number of codons, Sun, Yang & Xia (2013). Families of a size with no
/// observed codons count as unbiased.
pub fn enc_sun(codons: &[u32; 64], code: &GeneticCode) -> f64 {
    let mut num = [0f64; 5];
    let mut den = [0f64; 5];
    let mut families = [0u32; 5];
    for fam in &code.families {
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
    nc.min(code.n_sense as f64)
}

/// GC at third positions of synonymous codons (amino acids with at least two
/// codons; stops excluded).
pub fn gc3s(codons: &[u32; 64], code: &GeneticCode) -> Option<f64> {
    let (mut gc, mut n) = (0u64, 0u64);
    for c in 0..64 {
        if !code.is_stop(c) && code.degeneracy[c] >= 2 {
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
pub fn codons_by_amino_acid(code: &GeneticCode) -> Vec<usize> {
    let mut v: Vec<usize> = (0..64).collect();
    v.sort_by_key(|&c| (code.is_stop(c), code.aa[c], codon_name(c)));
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
pub fn usage_table(counts: &[u64; 64], code: &GeneticCode) -> Vec<UsageRow> {
    let total: u64 = counts.iter().sum();
    let mut aa_total = [0u64; 256];
    for c in 0..64 {
        aa_total[code.aa[c] as usize] += counts[c];
    }
    codons_by_amino_acid(code)
        .into_iter()
        .map(|c| {
            let aa = code.aa[c];
            let at = aa_total[aa as usize];
            let fraction = (at > 0).then(|| counts[c] as f64 / at as f64);
            UsageRow {
                codon: c,
                amino_acid: aa,
                count: counts[c],
                per_thousand: (total > 0).then(|| counts[c] as f64 * 1000.0 / total as f64),
                fraction,
                rscu: fraction.map(|f| f * code.degeneracy[c] as f64),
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
#[derive(Clone, Debug)]
pub struct CodonOptions {
    pub by: GroupBy,
    pub codes: Codes,
    pub threads: usize,
}

fn usage_rows(buf: &mut Vec<u8>, group: &str, code: &GeneticCode, counts: &[u64; 64]) {
    for r in usage_table(counts, code) {
        buf.extend_from_slice(group.as_bytes());
        buf.push(b'\t');
        push_uint(buf, code.id as u64);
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

/// Codon counts pooled per genetic code.
type Pooled = BTreeMap<u8, (&'static GeneticCode, [u64; 64])>;

fn add_counts(p: &mut Pooled, code: &'static GeneticCode, counts: &[u64; 64]) {
    let e = p.entry(code.id).or_insert((code, [0; 64]));
    for c in 0..64 {
        e.1[c] += counts[c];
    }
}

/// Write codon usage tables (count, per thousand, share of the amino acid, RSCU)
/// pooled over the isoform `--longest` keeps for each gene. Genes using different
/// genetic codes are pooled separately.
pub fn codon_table<R, W>(
    ann: &Annotation,
    fasta: R,
    opts: &CodonOptions,
    out: &mut W,
) -> Result<Summary>
where
    R: FastaSource,
    W: Write + Send,
{
    out.write_all(b"group\ttransl_table\taa\tcodon\tcount\tper_thousand\tfraction\trscu\n")?;
    let total: Mutex<Pooled> = Mutex::new(BTreeMap::new());
    let genes = AtomicUsize::new(0);
    let out_of_bounds = AtomicUsize::new(0);
    let rows = AtomicUsize::new(0);
    let mut s = process(ann, fasta, opts.threads, false, out, |batch, bufs| {
        for (m, buf) in batch.members.iter().zip(bufs.iter_mut()) {
            let (seqid, tids) = (m.name, m.tids);
            let mut cds = Vec::new();
            let (keep, g, _) = select_longest(ann, batch, tids, &opts.codes, &mut cds);
            genes.fetch_add(g, Relaxed);
            let oob = tids
                .iter()
                .filter(|&&t| !ann.transcripts[t as usize].fits(batch))
                .count();
            out_of_bounds.fetch_add(oob, Relaxed);
            let mut pooled = Pooled::new();
            for (k, &ti) in tids.iter().enumerate() {
                if !keep[k] {
                    continue;
                }
                let t = &ann.transcripts[ti as usize];
                let code = opts.codes.for_transcript(t);
                t.splice_into(batch, &mut cds);
                let cs = CdsStats::compute(&cds, t.five_prime_phase());
                let counts: [u64; 64] = std::array::from_fn(|c| cs.codons[c] as u64);
                if opts.by == GroupBy::Gene {
                    usage_rows(buf, &ann.genes[t.gene as usize], code, &counts);
                    rows.fetch_add(64, Relaxed);
                } else {
                    add_counts(&mut pooled, code, &counts);
                }
            }
            match opts.by {
                GroupBy::Seq => {
                    for (code, counts) in pooled.values() {
                        usage_rows(buf, seqid, code, counts);
                        rows.fetch_add(64, Relaxed);
                    }
                }
                GroupBy::Genome => {
                    let mut t = total.lock().unwrap();
                    for (code, counts) in pooled.values() {
                        add_counts(&mut t, code, counts);
                    }
                }
                GroupBy::Gene => {}
            }
        }
    })?;
    if opts.by == GroupBy::Genome {
        let mut buf = Vec::new();
        for (code, counts) in total.into_inner().unwrap().values() {
            usage_rows(&mut buf, "all", code, counts);
            rows.fetch_add(64, Relaxed);
        }
        out.write_all(&buf)?;
        out.flush()?;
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
    use crate::dna::{codon_index, genetic_code, standard_code};

    fn idx(s: &str) -> usize {
        let b = s.as_bytes();
        codon_index(b[0], b[1], b[2]).unwrap()
    }

    #[test]
    fn families_of_the_standard_code() {
        let code = standard_code();
        let mut sizes: Vec<usize> = code.amino_acids.iter().map(Vec::len).collect();
        sizes.sort();
        assert_eq!(
            sizes,
            [1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 4, 4, 4, 4, 4, 6, 6, 6]
        );
        let f: Vec<usize> = code.families.iter().map(Vec::len).collect();
        // 2 single, 12 two-codon, 1 three-codon (Ile), 8 four-codon families
        let count = |m| f.iter().filter(|&&x| x == m).count();
        assert_eq!((count(1), count(2), count(3), count(4)), (2, 12, 1, 8));
    }

    fn uniform(code: &GeneticCode) -> [u32; 64] {
        std::array::from_fn(|c| if code.is_stop(c) { 0 } else { 100 })
    }

    fn one_codon_each(code: &GeneticCode) -> [u32; 64] {
        let mut one = [0u32; 64];
        for cs in &code.amino_acids {
            one[cs[0]] = 1000;
        }
        one
    }

    #[test]
    fn enc_extremes() {
        let code = standard_code();
        // uniform usage of every sense codon: no bias
        let u = uniform(code);
        assert!((enc_wright(&u, code).unwrap() - 61.0).abs() < 1e-9);
        assert!((enc_sun(&u, code) - 61.0).abs() < 0.05);
        // 59 synonymous codons, 29 ending in G/C (Ile's ATH has one in three)
        assert_eq!(gc3s(&u, code), Some(29.0 / 59.0));
        assert!((enc_expected(0.5) - 60.5).abs() < 1e-9);

        // one codon per amino acid: maximal bias
        let one = one_codon_each(code);
        assert!((enc_wright(&one, code).unwrap() - 20.0).abs() < 1e-9);
        // Sun: the six-fold amino acids are split into two families each, so the
        // minimum is 2 + 12 + 1 + 8 = 23, and pseudocounts keep it a little above
        let s = enc_sun(&one, code);
        assert!((s - 23.075974).abs() < 1e-6, "{s}");
    }

    #[test]
    fn enc_in_other_codes() {
        // vertebrate mitochondrial: 60 sense codons, no three-codon class
        let mt = genetic_code(2).unwrap();
        assert!((enc_wright(&uniform(mt), mt).unwrap() - 60.0).abs() < 1e-9);
        assert!((enc_sun(&uniform(mt), mt) - 60.0).abs() < 0.05);
        assert!((enc_wright(&one_codon_each(mt), mt).unwrap() - 20.0).abs() < 1e-9);
        // yeast mitochondrial: Thr has 8 codons (ACN + CTN), Leu only TTR
        let y = genetic_code(3).unwrap();
        let sizes: Vec<usize> = y.amino_acids.iter().map(Vec::len).collect();
        assert!(sizes.contains(&8));
        assert!((enc_wright(&uniform(y), y).unwrap() - y.n_sense as f64).abs() < 1e-9);
        // TGA counts as sense (Trp) in table 2 but not in table 1
        let mut c = [0u32; 64];
        c[idx("TGA")] = 10;
        c[idx("TGG")] = 10;
        assert_eq!(gc3s(&c, mt), Some(0.5));
        assert_eq!(gc3s(&c, standard_code()), None);
    }

    #[test]
    fn enc_wright_needs_each_class_and_imputes_f3() {
        let code = standard_code();
        let mut c = [0u32; 64];
        // 2-fold (Phe), 4-fold (Ala), 6-fold (Leu), no Ile
        c[idx("TTT")] = 5;
        c[idx("TTC")] = 5;
        c[idx("GCC")] = 10;
        c[idx("CTG")] = 10;
        // F2 = (10*0.5 - 1)/9 = 4/9, F4 = F6 = 1, F3 = (4/9 + 1)/2 = 13/18
        let expect: f64 = 2.0 + 9.0 / (4.0 / 9.0) + 18.0 / 13.0 + 5.0 + 3.0;
        assert!((enc_wright(&c, code).unwrap() - expect.min(61.0)).abs() < 1e-9);
        c[idx("CTG")] = 0;
        assert_eq!(enc_wright(&c, code), None);
        // F2 = 0 (two Phe, one of each codon) but no 6-fold data: undefined, not 61
        let mut c = [0u32; 64];
        c[idx("TTT")] = 1;
        c[idx("TTC")] = 1;
        c[idx("GCC")] = 2;
        assert_eq!(enc_wright(&c, code), None);
        c[idx("CTG")] = 2;
        assert_eq!(enc_wright(&c, code), Some(61.0));
    }

    #[test]
    fn rscu_table() {
        let code = standard_code();
        let mut c = [0u64; 64];
        c[idx("CTG")] = 6; // Leu: 6 codons
        c[idx("TTA")] = 2;
        c[idx("TAA")] = 1;
        let t = usage_table(&c, code);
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
        // in table 2, AGA is a stop and Arg has 4 codons
        let t2 = usage_table(&c, genetic_code(2).unwrap());
        assert_eq!(
            t2.iter()
                .find(|r| r.codon == idx("AGA"))
                .unwrap()
                .amino_acid,
            b'*'
        );
    }

    #[test]
    fn codon_tables_by_group_and_code() {
        use crate::gff;
        let fa = b">a\nATGCTGCTGTAA\n>b\nATGTTATAA\n>MT\nATGTGATAA\n";
        let gff = b"a\t.\tCDS\t1\t12\t.\t+\t0\tParent=t1
b\t.\tCDS\t1\t9\t.\t+\t0\tParent=t2
MT\t.\tCDS\t1\t9\t.\t+\t0\tParent=t3
";
        let ann = gff::parse(&gff[..]).unwrap();
        let codes = Codes::new(&ann, 1, &[("MT".to_string(), 5)]).unwrap();
        let run = |by| {
            let mut out = Vec::new();
            let opts = CodonOptions {
                by,
                codes: codes.clone(),
                threads: 2,
            };
            codon_table(&ann, &fa[..], &opts, &mut out).unwrap();
            String::from_utf8(out).unwrap()
        };
        let all = run(GroupBy::Genome);
        // one table for the nuclear genes (table 1), one for MT (table 5)
        assert_eq!(all.lines().count(), 1 + 128);
        let ctg: Vec<&str> = all
            .lines()
            .find(|l| l.contains("\t1\tL\tCTG\t"))
            .unwrap()
            .split('\t')
            .collect();
        // Leu: CTG x2, TTA x1 -> RSCU 6 * 2/3 = 4; 2 of 7 table-1 codons
        assert_eq!(
            ctg,
            [
                "all",
                "1",
                "L",
                "CTG",
                "2",
                "285.714286",
                "0.666667",
                "4.000000"
            ]
        );
        assert!(all.lines().any(|l| l.starts_with("all\t5\tW\tTGA\t1\t")));
        let by_seq = run(GroupBy::Seq);
        assert_eq!(by_seq.lines().count(), 1 + 3 * 64);
        assert!(by_seq.lines().any(|l| l.starts_with("b\t1\tL\tTTA\t1\t")));
        let by_gene = run(GroupBy::Gene);
        assert!(by_gene.lines().any(|l| l.starts_with("t1\t1\tL\tCTG\t2\t")));
    }
}
