# GFF(3) stats

Given a genome and a matching GFF3 (or GTF) annotation, `gff-stats` extracts the coding
sequence (CDS) of every transcript and computes composition statistics on it: GC content
of the whole CDS, of each codon position (GC1, GC2, GC3) and of four-fold degenerate
sites (GC4), plus GC and AT skews. It can also write the CDS, or their translations, as
FASTA (the same sequences as `gffread -x` / `-y`).

The GFF is read once and the FASTA is streamed once, so a 430 Mb genome with 23,000
transcripts takes about half a second. Both inputs may be gzipped or bgzipped.

## Build

Building [requires Rust](https://www.rust-lang.org/tools/install) 1.88 or newer.

```bash
git clone https://github.com/tolkit/gff-stats
cd gff-stats
cargo install --path .   # or: cargo build --release; ./target/release/gff-stats
```

## Usage

```bash
# one row per transcript (spliced CDS)
gff-stats stat -s -g annotation.gff3.gz -f genome.fa.gz -o stats.tsv
# one row per CDS line
gff-stats stat -g annotation.gff3 -f genome.fa > per_cds.tsv
# one isoform per gene, e.g. for genome-wide summaries or OrthoFinder
gff-stats stat -s --longest -g annotation.gff3 -f genome.fa -o genes.tsv
gff-stats seq -s -p --longest -g annotation.gff3 -f genome.fa -o proteins.fa
# spliced CDS as FASTA
gff-stats seq -s -g annotation.gff3 -f genome.fa -o cds.fa
```

```
Usage: gff-stats stat [OPTIONS] --gff <GFF> --fasta <FASTA>

Options:
  -g, --gff <GFF>                GFF3 or GTF annotation (plain or gzipped; '-' for stdin)
  -f, --fasta <FASTA>            Reference FASTA (plain, gzipped or bgzipped)
  -s, --spliced                  Join the CDS lines of each transcript (spliced CDS) instead of treating each CDS line separately
  -l, --longest                  Keep one isoform per gene: the longest CDS among isoforms with no internal stop codons and a whole number of codons (the longest overall if none qualifies)
  -o, --output <OUTPUT>          Output file [default: stdout]
  -t, --threads <THREADS>        Worker threads. Reading the FASTA is the bottleneck, so more than 2 rarely helps [default: 2]
  -q, --quiet                    Do not print progress and the summary to stderr
  -d, --degeneracy <DEGENERACY>  Codons used for the degenerate-site (GC4) columns [default: fourfold] [possible values: fourfold, sixfold]
```

`gff-stats seq` takes the same `-g -f -s -l -o -t -q` options plus `-p/--protein`.

Output is written in FASTA order and, within a sequence, in GFF order; it is the same for
any number of threads. A summary on stderr reports transcripts that were skipped (a CDS
past the end of its sequence), GFF sequences missing from the FASTA, transcripts whose
length is not a multiple of three, and transcripts with internal stop codons.

## Genes and `--longest`

Each transcript is assigned to a gene by following `Parent` links up from the
transcript (CDS → mRNA → gene) to the first feature whose type is `gene`,
`pseudogene` or `*_gene`, or to the top of the hierarchy; in GTF the `gene_id`
attribute is used. A transcript with no parent is its own gene.

`--longest` keeps one isoform per gene. It prefers *intact* isoforms (no internal
stop codons and a whole number of codons after the 5' phase) and takes the longest
CDS among them; only if no isoform is intact does it take the longest overall. Ties
go to the isoform that comes first in the GFF. This differs from a plain
longest-isoform filter, which can pick a broken isoform as a gene's representative,
and the summary on stderr says how often the rule changed the choice. Without
`--longest`, `stat` still reports every isoform with a `longest` column marking the
one that would be kept, so the table can be filtered later. Selection is done per
sequence: a gene with transcripts on several sequences (reported on stderr) keeps
one isoform on each.

## How CDS are assembled

Only `CDS` features are used. They are grouped into transcripts by `Parent` (GFF3),
`transcript_id` (GTF) or, when neither is present, their own `ID`; a CDS with several
parents (`Parent=t1,t2`) belongs to each. Grouping does not depend on line order, so
Ensembl, NCBI, BRAKER and GTF files all work, sorted or not. Segments are joined in
transcription order (descending coordinates on the minus strand, then reverse
complemented), and codons are read from the offset given by the phase of the 5'-most
segment. In per-CDS mode each segment is oriented and phased on its own. Bases outside
complete codons (the 5' phase offset and any trailing partial codon) count towards the
whole-CDS statistics but not towards codon-position statistics.

Soft-masked (lower-case) bases are counted like upper-case ones. `seq` keeps the case of
the genome and, like `gffread -x`, starts each sequence at its first complete codon (the
5' phase bases are dropped), so nucleotide and protein records correspond codon for codon.
Translations use the standard genetic code, `X` for codons with ambiguous bases, and drop
one terminal stop.

## Output columns (`stat`)

All fractions use A+C+G+T as the denominator (ambiguous bases excluded) and are printed
with six decimals, or `NA` when undefined (for example GC4 of a CDS with no four-fold
codons). Skews are (G−C)/(G+C) and (A−T)/(A+T).

| column | meaning |
|---|---|
| `fasta_id` | sequence ID |
| `attr_id` | transcript ID (the CDS `Parent`) |
| `start`, `end` | 1-based, inclusive; for a spliced transcript the outermost CDS coordinates |
| `four_fold_deg_gc_per`, `_at_per`, `_gc_skew`, `_at_skew` | third positions of four-fold degenerate codons (`six_fold_deg_*` with `-d sixfold`) |
| `gc_per`, `at_per`, `gc_skew`, `at_skew` | the whole CDS |
| `gc3_per`, `at3_per`, `gc3_skew`, `at3_skew` | third codon positions |
| `strand` | `+`, `-` or `.` |
| `n_cds` | CDS segments joined (1 in per-CDS mode) |
| `cds_len` | length in bases |
| `n_codons` | complete codons read |
| `gc1_per`, `gc2_per` | first and second codon positions |
| `n_four_fold` | four-fold codons (the GC4 denominator; `n_six_fold` with `-d sixfold`) |
| `internal_stops` | stop codons before the last codon (standard code) |
| `gene_id` | gene the transcript belongs to (see above) |
| `longest` | 1 for the isoform `--longest` keeps for this gene, else 0 |

The first 16 columns are in the same order as in earlier versions.

## GC3 in windows

`calculate_GC3_per_window.py` averages GC3 (weighted by CDS length) in non-overlapping
windows and per chromosome, from a `stat -s` table and a FASTA index:

```bash
python3 calculate_GC3_per_window.py -i genome.fa.fai -s stats.tsv -w 100000 -o prefix
```

## Changes in 0.3.0

This version is a rewrite. It uses about 250 times less CPU than 0.2 (0.6 instead of
148 CPU-seconds for per-CDS stats on the *Vanessa cardui* Ensembl annotation), and its spliced CDS and
proteins are identical to `gffread -x`/`-y` on that annotation, including when 5' phases
are non-zero. It fixes several bugs
in 0.2:

- Spliced mode grouped consecutive CDS lines by `ID`, so it panicked on files whose
  exons have no `ID` (Ensembl), split each CDS into its own "transcript" when CDS IDs
  are unique per segment (BRAKER), and dropped the last transcript of the file. It
  ignored phase and reported start > end on the minus strand.
- Per-CDS mode trimmed the phase and the partial codon from the wrong end of minus-strand
  CDS, putting GC3 and GC4 out of frame for about half of minus-strand segments.
- Whole-CDS GC ignored soft-masked bases but kept them in the denominator.
- GC3 was reported as 0 instead of NA when it could not be computed.

The command line also changed:

- `-o` is now an output file and output goes to stdout by default. Before, `-o` was a
  prefix inside a fixed `./gff-stats/` directory, and `seq -o` was ignored.
- `seq` headers are now `>transcript_id gene=gene_id seqid:start-end(strand)` (per-CDS
  mode: `>transcript_id_cdsN ...`, numbered 5' to 3'), so the first word is a unique ID.
- `attr_id` is the transcript ID in both modes, and ten columns were appended to the
  table, including `gene_id` and `longest`.
- New `--longest` option (one isoform per gene).
- The column `gc3_sker` was renamed `gc3_skew`.
