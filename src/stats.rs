//! Composition statistics on coding sequences.
//!
//! One pass over a CDS fills per-codon-position base counts and a 64-entry codon
//! table; every reported statistic (GC, GC1/2/3, GC4, skews, stop codons) is
//! derived from those counts.

use crate::dna::{GeneticCode, BASE};

/// Base counts: A, C, G, T and "other" (N, IUPAC codes...). Case-insensitive.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Composition(pub [u64; 5]);

#[inline]
fn ratio(n: u64, d: u64) -> Option<f64> {
    (d > 0).then(|| n as f64 / d as f64)
}

#[inline]
fn skew(x: u64, y: u64) -> Option<f64> {
    let s = x + y;
    (s > 0).then(|| (x as f64 - y as f64) / s as f64)
}

impl Composition {
    #[inline]
    pub fn add(&mut self, b: u8) {
        self.0[BASE[b as usize] as usize] += 1;
    }

    pub fn of(seq: &[u8]) -> Self {
        let mut c = Self::default();
        if seq.len() < 4096 {
            for &b in seq {
                c.add(b);
            }
            return c;
        }
        // Long sequences (whole windows or chromosomes): case-folded comparisons
        // into byte-wide lane counters, which the compiler vectorises; lanes are
        // flushed every 255 blocks before they can overflow. A table lookup per
        // byte is several times slower, especially on soft-masked genomes whose
        // long runs of one byte serialise the counter updates.
        const W: usize = 32;
        let (blocks, rest) = seq.as_chunks::<W>();
        let mut tot = [0u64; 4];
        for group in blocks.chunks(255) {
            let mut acc = [[0u8; W]; 4];
            for blk in group {
                for k in 0..W {
                    let b = blk[k] | 0x20;
                    acc[0][k] += (b == b'a') as u8;
                    acc[1][k] += (b == b'c') as u8;
                    acc[2][k] += (b == b'g') as u8;
                    acc[3][k] += ((b == b't') | (b == b'u')) as u8;
                }
            }
            for (t, lanes) in tot.iter_mut().zip(&acc) {
                *t += lanes.iter().map(|&x| x as u64).sum::<u64>();
            }
        }
        for &b in rest {
            let i = BASE[b as usize] as usize;
            if i < 4 {
                tot[i] += 1;
            }
        }
        let acgt: u64 = tot.iter().sum();
        c.0 = [tot[0], tot[1], tot[2], tot[3], seq.len() as u64 - acgt];
        c
    }

    pub fn merge(&mut self, o: &Composition) {
        for i in 0..5 {
            self.0[i] += o.0[i];
        }
    }

    pub fn a(&self) -> u64 {
        self.0[0]
    }
    pub fn c(&self) -> u64 {
        self.0[1]
    }
    pub fn g(&self) -> u64 {
        self.0[2]
    }
    pub fn t(&self) -> u64 {
        self.0[3]
    }
    pub fn other(&self) -> u64 {
        self.0[4]
    }
    /// A+C+G+T (the denominator of GC / AT fractions; ambiguous bases excluded).
    pub fn acgt(&self) -> u64 {
        self.0[0] + self.0[1] + self.0[2] + self.0[3]
    }
    /// (G+C)/(A+C+G+T)
    pub fn gc(&self) -> Option<f64> {
        ratio(self.g() + self.c(), self.acgt())
    }
    /// (A+T)/(A+C+G+T)
    pub fn at(&self) -> Option<f64> {
        ratio(self.a() + self.t(), self.acgt())
    }
    /// (G-C)/(G+C)
    pub fn gc_skew(&self) -> Option<f64> {
        skew(self.g(), self.c())
    }
    /// (A-T)/(A+T)
    pub fn at_skew(&self) -> Option<f64> {
        skew(self.a(), self.t())
    }
}

/// Which degenerate codons the "GC4" statistics are computed over.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Default)]
pub enum Degeneracy {
    /// Third positions of four-fold degenerate codons (32 in the standard code).
    #[default]
    Fourfold,
    /// Four-fold codons plus the other codons of amino acids with six or more
    /// codons (in the standard code, the two-fold codons of Leu, Ser and Arg: 38).
    Sixfold,
}

impl Degeneracy {
    /// The degenerate codons of `code` this setting selects.
    pub fn codons(self, code: &GeneticCode) -> &[bool; 64] {
        match self {
            Degeneracy::Fourfold => &code.fourfold,
            Degeneracy::Sixfold => &code.sixfold,
        }
    }
    pub fn label(self) -> &'static str {
        match self {
            Degeneracy::Fourfold => "four_fold",
            Degeneracy::Sixfold => "six_fold",
        }
    }
}

/// Statistics on one coding sequence (5'->3').
#[derive(Clone, Debug)]
pub struct CdsStats {
    /// Total length, including bases outside complete codons.
    pub len: usize,
    /// Base composition at codon positions 1, 2 and 3 (complete codons only).
    pub pos: [Composition; 3],
    /// Bases outside complete codons: skipped by the 5' phase, or in a trailing
    /// partial codon.
    pub flank: Composition,
    /// Counts of each unambiguous codon, indexed by [`crate::dna::codon_index`].
    pub codons: [u32; 64],
    /// Complete codons, including those containing ambiguous bases.
    pub n_codons: usize,
    /// The last complete codon, if unambiguous.
    pub last_codon: Option<usize>,
    /// Bases left over after the last complete codon (0, 1 or 2).
    pub trailing: usize,
}

impl CdsStats {
    /// Count `seq`, reading codons from offset `phase`.
    pub fn compute(seq: &[u8], phase: usize) -> Self {
        let phase = phase.min(seq.len());
        let (lead, body) = seq.split_at(phase);
        let mut pos = [Composition::default(); 3];
        let mut flank = Composition::of(lead);
        let mut codons = [0u32; 64];
        let mut last = 64usize;
        let (chunks, tail) = body.as_chunks::<3>();
        let n_codons = chunks.len();
        for &[a, b, c] in chunks {
            let x = BASE[a as usize];
            let y = BASE[b as usize];
            let z = BASE[c as usize];
            pos[0].0[x as usize] += 1;
            pos[1].0[y as usize] += 1;
            pos[2].0[z as usize] += 1;
            if (x | y | z) & 4 == 0 {
                last = ((x as usize) << 4) | ((y as usize) << 2) | z as usize;
                codons[last] += 1;
            } else {
                last = 64;
            }
        }
        for &b in tail {
            flank.add(b);
        }
        CdsStats {
            len: seq.len(),
            pos,
            flank,
            codons,
            n_codons,
            last_codon: (last < 64).then_some(last),
            trailing: tail.len(),
        }
    }

    /// Stop codons of `code` before the last codon.
    pub fn internal_stops(&self, code: &GeneticCode) -> u32 {
        let stops: u32 = (0..64)
            .filter(|&i| code.is_stop(i))
            .map(|i| self.codons[i])
            .sum();
        stops - self.last_codon.is_some_and(|c| code.is_stop(c)) as u32
    }

    /// No internal stops and a whole number of codons after the 5' phase.
    pub fn is_intact(&self, code: &GeneticCode) -> bool {
        self.trailing == 0 && self.internal_stops(code) == 0
    }

    /// Composition of the whole sequence.
    pub fn whole(&self) -> Composition {
        let mut c = self.flank;
        for p in &self.pos {
            c.merge(p);
        }
        c
    }

    /// Sites in each degeneracy class of `code` (indexed 0, 2, 3, 4; see
    /// [`GeneticCode::fold`]) over the complete sense codons, each classified in
    /// this sequence's own frame.
    pub fn site_classes(&self, code: &GeneticCode) -> [u64; 5] {
        let mut n = [0u64; 5];
        for (c, &k) in self.codons.iter().enumerate() {
            if k == 0 || code.is_stop(c) {
                continue;
            }
            for &f in &code.fold[c] {
                n[f as usize] += k as u64;
            }
        }
        n
    }

    /// Third-position composition of the degenerate codons selected by `deg`.
    /// Its `acgt()` is the number of such codons.
    pub fn degenerate_third(&self, deg: Degeneracy, code: &GeneticCode) -> Composition {
        let set = deg.codons(code);
        let mut c = Composition::default();
        for (i, &n) in self.codons.iter().enumerate() {
            if set[i] {
                c.0[i & 3] += n as u64;
            }
        }
        c
    }
}

/// Append an unsigned integer in decimal.
pub fn push_uint(buf: &mut Vec<u8>, mut v: u64) {
    let mut tmp = [0u8; 20];
    let mut i = tmp.len();
    loop {
        i -= 1;
        tmp[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    buf.extend_from_slice(&tmp[i..]);
}

/// Append a ratio with six decimal places, or `NA` when undefined.
pub fn push_ratio(buf: &mut Vec<u8>, v: Option<f64>) {
    let Some(x) = v.filter(|x| x.is_finite()) else {
        buf.extend_from_slice(b"NA");
        return;
    };
    let scaled = (x * 1e6).round();
    let a = scaled.abs() as u64;
    if scaled < 0.0 && a != 0 {
        buf.push(b'-');
    }
    push_uint(buf, a / 1_000_000);
    let mut frac = a % 1_000_000;
    let mut tmp = [b'0'; 7];
    tmp[0] = b'.';
    for k in (1..7).rev() {
        tmp[k] = b'0' + (frac % 10) as u8;
        frac /= 10;
    }
    buf.extend_from_slice(&tmp);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codon_positions_and_degenerate_sites() {
        let std = crate::dna::standard_code();
        // ATG GCC GGA TTA TAA + 'gc' trailing; lowercase must count
        let s = CdsStats::compute(b"ATGgccGGATTATAAgc", 0);
        assert_eq!(s.n_codons, 5);
        assert_eq!(s.trailing, 2);
        assert_eq!(s.internal_stops(std), 0);
        assert_eq!(s.pos[2], Composition([3, 1, 1, 0, 0])); // G C A A A -> A3 C1 G1
        let whole = s.whole();
        assert_eq!(whole.acgt(), 17);
        assert_eq!(whole.g() + whole.c(), 8);
        // four-fold: GCC, GGA -> third bases C, A
        let f = s.degenerate_third(Degeneracy::Fourfold, std);
        assert_eq!(f, Composition([1, 1, 0, 0, 0]));
        // six-fold adds TTA -> A
        let x = s.degenerate_third(Degeneracy::Sixfold, std);
        assert_eq!(x, Composition([2, 1, 0, 0, 0]));
    }

    #[test]
    fn phase_offset_and_internal_stops() {
        let std = crate::dna::standard_code();
        // phase 2: skip "xx" -> ATG TAG CCC TGA
        let s = CdsStats::compute(b"NNATGTAGCCCTGA", 2);
        assert_eq!(s.n_codons, 4);
        assert_eq!(s.flank.other(), 2);
        assert_eq!(s.internal_stops(std), 1);
        let s = CdsStats::compute(b"ATGTAGNNN", 0);
        assert_eq!(s.internal_stops(std), 1);
        let s = CdsStats::compute(b"AT", 5);
        assert_eq!(s.n_codons, 0);
        assert_eq!(s.whole().acgt(), 2);
        // TGA is Trp in mitochondrial codes
        let s = CdsStats::compute(b"ATGTGATAA", 0);
        assert_eq!(s.internal_stops(std), 1);
        assert_eq!(s.internal_stops(crate::dna::genetic_code(5).unwrap()), 0);
        assert!(s.is_intact(crate::dna::genetic_code(2).unwrap()) && !s.is_intact(std));
    }

    #[test]
    fn long_and_short_counting_agree() {
        let seq: Vec<u8> = (0..100_003u32)
            .map(|i| b"ACGTacgtNnRY-"[(i.wrapping_mul(2654435761) >> 7) as usize % 13])
            .collect();
        let mut slow = Composition::default();
        for &b in &seq {
            slow.add(b);
        }
        assert_eq!(Composition::of(&seq), slow);
        assert_eq!(
            Composition::of(&seq[..17]).acgt() + Composition::of(&seq[..17]).other(),
            17
        );
    }

    #[test]
    fn ratios_and_formatting() {
        let c = Composition([1, 1, 3, 0, 7]);
        assert_eq!(c.gc(), Some(0.8));
        assert_eq!(c.gc_skew(), Some(0.5));
        assert_eq!(c.at_skew(), Some(1.0));
        assert_eq!(Composition::default().gc(), None);
        let mut b = Vec::new();
        for v in [
            Some(0.8),
            Some(-0.5),
            Some(1.0),
            Some(-1e-9),
            None,
            Some(2.0 / 3.0),
        ] {
            push_ratio(&mut b, v);
            b.push(b' ');
        }
        assert_eq!(
            String::from_utf8(b).unwrap(),
            "0.800000 -0.500000 1.000000 0.000000 NA 0.666667 "
        );
        let mut b = Vec::new();
        push_uint(&mut b, 0);
        push_uint(&mut b, 1234567890);
        assert_eq!(b, b"01234567890");
    }
}
