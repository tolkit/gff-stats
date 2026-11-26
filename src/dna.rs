//! Nucleotide lookup tables, reverse complement and translation
//! (standard genetic code, NCBI table 1).

/// Maps a byte to a base index: A=0, C=1, G=2, T/U=3 (either case).
/// Anything else (N, IUPAC ambiguity codes, gaps) maps to 4.
pub static BASE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Case-preserving complement, including IUPAC ambiguity codes.
/// Bytes that are not nucleotide letters become `N`.
pub static COMPLEMENT: [u8; 256] = {
    let mut t = [b'N'; 256];
    let pairs: [(u8, u8); 16] = [
        (b'A', b'T'),
        (b'C', b'G'),
        (b'G', b'C'),
        (b'T', b'A'),
        (b'U', b'A'),
        (b'R', b'Y'),
        (b'Y', b'R'),
        (b'K', b'M'),
        (b'M', b'K'),
        (b'S', b'S'),
        (b'W', b'W'),
        (b'B', b'V'),
        (b'V', b'B'),
        (b'D', b'H'),
        (b'H', b'D'),
        (b'N', b'N'),
    ];
    let mut i = 0;
    while i < pairs.len() {
        let (a, b) = pairs[i];
        t[a as usize] = b;
        t[(a + 32) as usize] = b + 32;
        i += 1;
    }
    t
};

/// Standard genetic code, indexed by `codon_index` (A,C,G,T ordering:
/// AAA, AAC, AAG, AAT, ACA, ...).
pub static CODE: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

/// Codon index (0..64) for three bytes, or `None` if any is not A/C/G/T/U.
#[inline(always)]
pub fn codon_index(a: u8, b: u8, c: u8) -> Option<usize> {
    let (x, y, z) = (BASE[a as usize], BASE[b as usize], BASE[c as usize]);
    // valid indices are 0..=3, so bit 2 is set only for "other"
    if (x | y | z) & 4 != 0 {
        None
    } else {
        Some(((x as usize) << 4) | ((y as usize) << 2) | z as usize)
    }
}

/// Codons whose third position is four-fold degenerate: changing the third base
/// to any of A/C/G/T leaves the amino acid unchanged (Ala, Gly, Pro, Thr, Val and
/// the four-fold boxes of Leu CTN, Ser TCN, Arg CGN). 32 codons.
pub static FOURFOLD: [bool; 64] = {
    let mut t = [false; 64];
    let mut c = 0;
    while c < 64 {
        let aa = CODE[c];
        let base = c & !3;
        t[c] = aa != b'*'
            && CODE[base] == aa
            && CODE[base + 1] == aa
            && CODE[base + 2] == aa
            && CODE[base + 3] == aa;
        c += 1;
    }
    t
};

/// The four-fold codons plus all remaining codons of the six-fold amino acids
/// (Leu TTR, Ser AGY, Arg AGR). 38 codons. Note the extra codons are only
/// two-fold degenerate at the third position.
pub static SIXFOLD: [bool; 64] = {
    let mut t = [false; 64];
    let mut c = 0;
    while c < 64 {
        let aa = CODE[c];
        t[c] = FOURFOLD[c] || aa == b'L' || aa == b'S' || aa == b'R';
        c += 1;
    }
    t
};

/// Is this codon index a stop codon in the standard code?
#[inline]
pub fn is_stop(idx: usize) -> bool {
    CODE[idx] == b'*'
}

/// Append the reverse complement of `src` to `dst`.
#[inline]
pub fn revcomp_into(src: &[u8], dst: &mut Vec<u8>) {
    dst.reserve(src.len());
    dst.extend(src.iter().rev().map(|&b| COMPLEMENT[b as usize]));
}

/// Reverse complement as a new vector.
pub fn revcomp(src: &[u8]) -> Vec<u8> {
    let mut v = Vec::with_capacity(src.len());
    revcomp_into(src, &mut v);
    v
}

/// Translate complete codons of `cds` (any trailing partial codon is ignored)
/// and append amino acids to `out`. Codons containing non-ACGT bases become `X`.
pub fn translate_into(cds: &[u8], out: &mut Vec<u8>) {
    out.reserve(cds.len() / 3);
    for &[a, b, c] in cds.as_chunks::<3>().0 {
        out.push(match codon_index(a, b, c) {
            Some(i) => CODE[i],
            None => b'X',
        });
    }
}

/// Translate as a new vector (see [`translate_into`]).
pub fn translate(cds: &[u8]) -> Vec<u8> {
    let mut v = Vec::new();
    translate_into(cds, &mut v);
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn code_table_matches_known_codons() {
        let aa = |s: &[u8]| CODE[codon_index(s[0], s[1], s[2]).unwrap()];
        assert_eq!(aa(b"ATG"), b'M');
        assert_eq!(aa(b"TGG"), b'W');
        assert_eq!(aa(b"TAA"), b'*');
        assert_eq!(aa(b"TAG"), b'*');
        assert_eq!(aa(b"TGA"), b'*');
        assert_eq!(aa(b"AGA"), b'R');
        assert_eq!(aa(b"agc"), b'S');
        assert_eq!(aa(b"UUU"), b'F');
        assert_eq!(codon_index(b'A', b'N', b'G'), None);
        // 61 sense codons, 3 stops
        assert_eq!(CODE.iter().filter(|&&a| a == b'*').count(), 3);
    }

    #[test]
    fn degeneracy_sets_match_the_old_lists() {
        // the hard-coded lists used by gff-stats <= 0.2
        let four = [
            "CTT", "CTA", "CTG", "CTC", "GTT", "GTC", "GTA", "GTG", "TCT", "TCC", "TCA", "TCG",
            "CCT", "CCC", "CCA", "CCG", "ACT", "ACC", "ACA", "ACG", "GCT", "GCC", "GCA", "GCG",
            "CGT", "CGC", "CGA", "CGG", "GGT", "GGC", "GGA", "GGG",
        ];
        let six_extra = ["TTA", "TTG", "AGT", "AGC", "AGA", "AGG"];
        let idx = |s: &str| {
            let b = s.as_bytes();
            codon_index(b[0], b[1], b[2]).unwrap()
        };
        let mut f: Vec<usize> = four.iter().map(|s| idx(s)).collect();
        f.sort();
        let got: Vec<usize> = (0..64).filter(|&c| FOURFOLD[c]).collect();
        assert_eq!(f, got);
        let mut s: Vec<usize> = four
            .iter()
            .chain(six_extra.iter())
            .map(|s| idx(s))
            .collect();
        s.sort();
        let got: Vec<usize> = (0..64).filter(|&c| SIXFOLD[c]).collect();
        assert_eq!(s, got);
    }

    #[test]
    fn revcomp_preserves_case_and_iupac() {
        assert_eq!(revcomp(b"ACGTacgtNnRYKM"), b"KMRYnNacgtACGT".to_vec());
        assert_eq!(revcomp(b"AC-G"), b"CNGT".to_vec());
    }

    #[test]
    fn translation_ignores_partial_codon_and_marks_ambiguity() {
        assert_eq!(translate(b"ATGTTTNNNTAAG"), b"MFX*".to_vec());
    }
}
