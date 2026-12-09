# GFF(3) stats

Given a genome and a matching GFF3 (or GTF) annotation, `gff-stats` extracts the coding
sequence (CDS) of every transcript and computes composition statistics on it: GC content
of the whole CDS, of each codon position (GC1, GC2, GC3) and of four-fold degenerate
sites (GC4), plus GC and AT skews.

- `stat`: one row per transcript (or per CDS line), with its gene and whether it is the
  gene's representative isoform.
- `summary`: the same statistics pooled per chromosome or in windows along each
  chromosome, one isoform per gene, alongside the genomic GC of each window.
- `codons`: codon usage and RSCU tables for the genome, each sequence or each gene; `stat`
  also reports ENC (Wright's and Sun et al.'s) and GC3s per transcript.
- `seq`: CDS or proteins as FASTA, optionally one intact isoform per gene (`--longest`).
- `sites`: the degeneracy class (0-, 2-, 3- or 4-fold) of every coding site as BED, for
  counting polymorphism or divergence at nonsynonymous and synonymous sites.

The GFF is read once and the FASTA is streamed once, so a 430 Mb genome with 23,000
transcripts takes under a second. Both inputs may be plain, gzipped or BGZF; they are read
with [mmft](https://crates.io/crates/mmft), which memory-maps plain files and inflates
compressed ones on several threads (`-t`): a BGZF genome takes 0.8 s with the default two
threads and 0.6 s with four.

## Build

Building [requires Rust](https://www.rust-lang.org/tools/install) 1.88 or newer.

```bash
git clone https://github.com/tolkit/gff-stats
cd gff-stats
cargo install --path .   # or: cargo build --release; ./target/release/gff-stats
```

## Input

Two files: a GFF3 or GTF annotation (`-g`) and the genome FASTA it was made on (`-f`),
each plain, gzipped or BGZF (`-` reads stdin). The FASTA may also be FASTQ; line breaks,
spaces and other non-sequence bytes inside sequence lines are dropped. The first
column of the GFF must match the first word of the FASTA headers. Sequences missing
from the FASTA are reported, and the run fails if none match. Only `CDS` lines are
needed, plus the `Parent` chain up to each gene; exons, UTRs and other features are
ignored. Variants are not an input: for πN/πS, polymorphism or divergence counts at
the classified sites come from elsewhere, e.g. a VCF intersected with the `sites` BED.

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
# per-chromosome and 100 kb window summaries
gff-stats summary -g annotation.gff3 -f genome.fa -o per_chromosome.tsv
gff-stats summary -w 100k -g annotation.gff3 -f genome.fa -o windows.tsv
# 0-fold and 4-fold sites as BED
gff-stats sites --fold 0,4 -g annotation.gff3 -f genome.fa -o sites.bed
```

```
Usage: gff-stats stat [OPTIONS] --gff <GFF> --fasta <FASTA>

Options:
  -g, --gff <GFF>                GFF3 or GTF annotation (plain or gzipped; '-' for stdin)
  -f, --fasta <FASTA>            Reference FASTA (plain, gzipped or bgzipped)
  -o, --output <OUTPUT>          Output file [default: stdout]
  -t, --threads <THREADS>        Threads, for processing sequences and for inflating gzip/BGZF input (where up to about 4 help) [default: 2]
  -q, --quiet                    Do not print progress and the summary to stderr
  -T, --table <TABLE>            Genetic code (NCBI translation table): 1 standard, 2 vertebrate mitochondrial, 4 mould/protozoan mitochondrial and Mycoplasma, 5 invertebrate mitochondrial, 9 echinoderm/flatworm mitochondrial, 11 bacterial/archaeal/plastid, ... [default: 1]
      --seq-table <SEQ=N>        Genetic code for one sequence, e.g. MT=5 (repeatable or comma-separated). Takes precedence over transl_table=N attributes on CDS lines, which in turn take precedence over --table
      --edits                    Apply RNA edits before computing anything: GFF features with edited_from= and edited_to= attributes (e.g. poa's sequence_alteration lines, C to T in the transcript's sense), whose Parent is a CDS ID or transcript ID
      --circular                 Treat every sequence as circular, so a CDS may cross the origin (end up to twice the sequence length). Sequences a GFF feature marks Is_circular=true are circular anyway
  -s, --spliced                  Join the CDS lines of each transcript (spliced CDS) instead of treating each CDS line separately
  -l, --longest                  Keep one isoform per gene: the longest CDS among isoforms with no internal stop codons and a whole number of codons (the longest overall if none qualifies)
  -d, --degeneracy <DEGENERACY>  Codons used for the degenerate-site (GC4) columns: four-fold degenerate codons, or those plus the other codons of amino acids with six or more codons (Leu, Ser, Arg in the standard code) [default: fourfold] [possible values: fourfold, sixfold]
  -h, --help                     Print help
```

`gff-stats seq` takes the same `-g -f -s -l -o -t -q -T --seq-table --edits --circular`
options plus `-p/--protein`; `gff-stats sites` takes `-g -f -l -o -t -q -T --seq-table
--edits --circular` plus
`--fold`, `-m/--merge`, `--drop-conflicts` and `--keep-stops`.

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
transcription order, each reverse complemented if it is on the minus strand, and codons
are read from the offset given by the phase of the 5'-most segment. Transcription order
is the order of `exon_number` attributes (GFF3 `exon_number=N`, GTF `exon_number "N"`)
when every CDS line of the transcript has a distinct one, and otherwise coordinate order
(descending on the minus strand). In per-CDS mode each segment is oriented and phased on its own. Bases outside
complete codons (the 5' phase offset and any trailing partial codon) count towards the
whole-CDS statistics but not towards codon-position statistics.

`exon_number` is what lets trans-spliced genes be assembled: in plant organelles,
mitochondrial *nad1*, *nad2* and *nad5* and plastid *rps12* have exons far apart, out of
genomic order or on both strands. A transcript with CDS on both strands has strand `.`
in `stat` and `seq` (per-CDS rows and `sites` lines keep each segment's strand). Without
`exon_number`, CDS lines of one parent on both strands become one transcript per strand,
and the stderr summary counts them and any transcripts whose exon numbers reorder them.

Exons may also lie on different sequences, as in multipartite plant mitogenomes, whose
*nad* genes can be trans-spliced from different chromosomes. When every CDS line of the
parent has a distinct `exon_number`, the parts are joined into one transcript, reported on
the sequence of its first exon: `stat` gives that sequence and the extent of the exons on
it, `seq` headers list every exon (`>t gene=g a:1-6(+),b:4-9(-)`), and per-CDS rows,
`sites` lines and `summary` windows place each exon on its own sequence. The FASTA is
still read once: records linked by such transcripts are held back until all of them have
arrived and then processed together, and output stays in FASTA order. If one of them is
missing from the FASTA, the transcript is skipped. Without exon numbers, the parts stay
separate transcripts, one per sequence.

On a circular sequence, a CDS that crosses the origin is written with an end past the
sequence length (up to twice it, the GFF3 convention), and gff-stats wraps it: the
sequence, codon positions, `sites` coordinates and `summary` windows continue from the
start of the sequence. A sequence is circular if any GFF feature on it carries
`Is_circular=true` (as `region` lines from NCBI and poa do), or with `--circular` for all
sequences. Elsewhere, a CDS past the end of its sequence is skipped and counted on stderr.

`--edits` applies RNA edits before anything is computed. An edit is a one-base GFF
feature of any type with `edited_from=` and `edited_to=` attributes, given in the
transcript's sense (C-to-U editing is `edited_from=C;edited_to=T` whatever the strand),
whose `Parent` is a CDS `ID` or a transcript ID; poa writes them as
`sequence_alteration` lines. An edit is applied only where the genome base matches
`edited_from`, and the stderr summary counts edits read, attached and applied. With
`--edits`, compositions, codon usage, translations and site classes describe the edited
mRNA; without it, the genome.

On the *Arabidopsis thaliana* mitogenome assembled with oatk and annotated by poa, the
trans-spliced *nad1*, *nad2* and *nad5* have internal stops when joined in coordinate
order and none in `exon_number` order (plastid *rps12*, with exons on both strands,
likewise). All 355 of poa's edits (333 mitochondrial, 22 plastid) are applied, and each
edited codon translates to the amino acid poa records for it (`resulting_aa`). Against
the RefSeq proteins (NC_037304), which include editing, mean identity rises from 0.938
unedited to 0.977 edited, with 23 of 29 genes at 0.99 or more.

Soft-masked (lower-case) bases are counted like upper-case ones. `seq` keeps the case of
the genome and, like `gffread -x`, starts each sequence at its first complete codon (the
5' phase bases are dropped), so nucleotide and protein records correspond codon for codon.
Translations use the genetic code of each transcript (see below), `X` for codons with ambiguous bases, and drop
one terminal stop. Start codons are translated literally (e.g. `TTG` as `L`, not `M`).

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
| `strand` | `+`, `-` or `.` (no strand, or a trans-spliced transcript with CDS on both strands) |
| `n_cds` | CDS segments joined (1 in per-CDS mode) |
| `cds_len` | length in bases |
| `n_codons` | complete codons read |
| `gc1_per`, `gc2_per` | first and second codon positions |
| `n_four_fold` | four-fold codons (the GC4 denominator; `n_six_fold` with `-d sixfold`) |
| `internal_stops` | stop codons before the last codon (in the transcript's genetic code) |
| `gene_id` | gene the transcript belongs to (see above) |
| `longest` | 1 for the isoform `--longest` keeps for this gene, else 0 |
| `gc3s` | GC at third positions of synonymous codons (Met, Trp and stops excluded) |
| `enc_wright` | effective number of codons, Wright (1990), as computed by CodonW |
| `enc_sun` | effective number of codons, Sun, Yang & Xia (2013) |
| `enc_expected` | ENC expected from GC3s alone, 2 + s + 29/(s² + (1−s)²) (Wright 1990) |
| `transl_table` | genetic code used for the transcript (NCBI table number) |
| `sites_0fold`, `sites_2fold`, `sites_3fold`, `sites_4fold` | coding sites in each degeneracy class, in this transcript's own frame and genetic code (see `sites`); `sites_4fold` equals `n_four_fold` with the default `-d fourfold` |

The first 16 columns are in the same order as in earlier versions.

## Per-sequence and window summaries (`summary`)

```bash
gff-stats summary -g annotation.gff3 -f genome.fa -o per_chromosome.tsv
gff-stats summary -w 100k -g annotation.gff3 -f genome.fa -o windows_100kb.tsv
```

`summary` pools CDS composition over each sequence, or over non-overlapping windows
along it (`-w`, with `k`/`M` suffixes). Each gene contributes one isoform, the one
`--longest` keeps, so genes with many isoforms are not counted several times. Counts
are pooled over sites: every CDS base is counted in the window that contains its
genomic coordinate (codon positions by the position of that base), so a gene that
crosses a window boundary contributes to both windows and nothing is dropped. GC3 of
a window is therefore the GC fraction of all third codon positions that lie in it,
which equals the per-gene GC3 averaged with weights equal to each gene's number of
codons. Every FASTA record gets rows, including sequences without genes (a W
chromosome, say), and windows without CDS have `NA` statistics, so the table can be
plotted along chromosomes directly.

| column | meaning |
|---|---|
| `seqid`, `start`, `end` | sequence and window (1-based, inclusive; the whole sequence without `-w`) |
| `seq_len` | length of the sequence |
| `rel_pos` | window midpoint as a fraction of the sequence length |
| `acgt_bp`, `genome_gc` | A/C/G/T bases in the window and their GC fraction (all sequence, not just CDS) |
| `n_genes` | genes with CDS bases in the window (a gene spanning two windows counts in both) |
| `cds_bp` | CDS bases in the window |
| `gc_per`, `gc1_per`, `gc2_per`, `gc3_per` | GC of all CDS bases and of codon positions 1-3 |
| `four_fold_deg_gc_per`, `n_four_fold` | GC4 and the number of four-fold sites (`six_fold_*` with `-d sixfold`) |
| `gc3_skew`, `at3_skew` | (G−C)/(G+C) and (A−T)/(A+T) at third positions |

This replaces `calculate_GC3_per_window.py` (removed; it is in the git history), which
gave different numbers. It averaged per-transcript GC3 weighted by each transcript's
genomic span (introns included, reported as `cds_length`), over all isoforms, and only
counted transcripts lying entirely within one window. On the *Vanessa cardui* Ensembl
annotation its per-chromosome GC3 was on average 0.059 higher (at most 0.098) than the
site-pooled value, mostly because of the span weighting.

## Codon usage (`codons`, and ENC in `stat`)

```bash
gff-stats codons -g annotation.gff3 -f genome.fa -o codon_usage.tsv          # whole genome
gff-stats codons --by gene -g annotation.gff3 -f genome.fa -o per_gene.tsv  # or --by seq
```

`codons` writes a tidy codon usage table, 64 rows per group (the genome, each sequence
or each gene) and genetic code, ordered by amino acid: `group`, `transl_table`, `aa`,
`codon`, `count`, `per_thousand`
(of all codons, stops included), `fraction` (of the amino acid's codons) and `rscu`
(relative synonymous codon usage: the fraction times the number of synonymous
codons, so 1 means no preference). Counts are pooled over the isoform `--longest`
keeps for each gene. Codons with ambiguous bases are left out. The per-gene table pivots
directly to a gene × codon matrix for correspondence analysis.

`stat` reports two versions of the effective number of codons per transcript (ENC,
from 20 when each amino acid uses one codon to 61 when all synonymous codons are used
equally):

- `enc_wright` follows Wright (1990) as CodonW does: per amino acid
  F = (nΣp² − 1)/(n − 1), averaged within the 2-, 3-, 4- and 6-fold classes, and
  ENC = 2 + 9/F2 + 1/F3 + 5/F4 + 3/F6, capped at 61, with F3 = (F2 + F4)/2 when there
  is no Ile and `NA` when a 2-, 4- or 6-fold class has no amino acid seen twice. It is
  the version most published ENC–GC3s plots use, but it is inflated in short genes.
- `enc_sun` follows Sun, Yang & Xia (2013, *Mol. Biol. Evol.* 30:191): six-fold amino
  acids are split into their four- and two-codon families, F = Σ((nᵢ+1)/(n+m))² per
  family (pseudocounts), averaged within family sizes weighted by n. It is always
  defined and much more stable in short genes. Because of the split, its minimum is
  about 23 rather than 20.

`enc_expected` is the ENC expected if codon usage were shaped by GC3s alone; genes
below it show additional codon bias, and (expected − observed)/expected is the usual
ENC ratio. On the *Vanessa cardui* Ensembl annotation (one isoform per gene), the
median ENC is 54.3 (Wright) and 52.9 (Sun). For genes under 100 codons, Wright's
median rises to 60.1 while Sun's stays at 52.2. The two agree closely for genes of
300 codons or more (r = 0.95), and 73% of genes lie below the GC3s expectation.

## Degenerate sites (`sites`)

```bash
gff-stats sites -g annotation.gff3 -f genome.fa -o sites.bed              # every coding site
gff-stats sites --fold 4 -g annotation.gff3 -f genome.fa -o fourfold.bed  # four-fold only
gff-stats sites --fold 0,4 -m -g annotation.gff3 -f genome.fa -o 0_4.bed  # merged intervals
```

`sites` writes the degeneracy class of every coding site as BED, for counting
polymorphism or divergence at 0-fold (nonsynonymous) and 4-fold (synonymous) sites:
πN/πS, the site frequency spectra used to estimate the distribution of fitness effects,
or McDonald–Kreitman tests. Each position of each complete sense codon is classified by
how many of the four bases there encode the same amino acid in the transcript's genetic
code: 0-fold (every change is nonsynonymous; a change to a stop codon counts as
nonsynonymous), 2-fold, 3-fold (the third position of Ile ATH in the standard code) or
4-fold. In the standard code the 183 positions of the 61 sense codons are 116 0-fold,
32 2-fold (including the first positions of Leu TTR/CTR and Arg AGR/CGR), 3 3-fold and
32 4-fold. The four-fold sites are exactly the third positions that GC4 counts.

| column | |
|---|---|
| 1 `seqid` | sequence |
| 2 `start`, 3 `end` | 0-based, half-open (one base per line unless `-m`) |
| 4 `gene` | gene ID; comma-separated if CDS of several genes cover the site |
| 5 `fold` | 0, 2, 3 or 4 |
| 6 `strand` | `+` or `-`; `.` if CDS on both strands cover the site |

A header line starting with `#` names the columns; bedtools and bcftools skip it. Lines
are sorted by position within each sequence, and sequences are in FASTA order.
`--fold 0,4` writes only those classes, and `-m/--merge` joins adjacent sites with the
same class, gene(s) and strand into one interval.

The BED describes genomic sites, not transcripts. A base covered by several CDS
(isoforms of one gene, or genes that overlap on either strand) is written once, with the
lowest class any of them gives it, so a site is four-fold only if it is four-fold in
every reading frame that covers it. `--drop-conflicts` leaves out sites whose classes
disagree instead; the stderr summary counts them, and the sites shared by more than one
gene. All isoforms are used by default, so a base that is coding in any isoform is
included; `--longest` uses one isoform per gene.

Some bases get no class: the 5' phase bases and any trailing partial codon, codons
containing N or other ambiguity codes, and stop codons. Transcripts with internal stop
codons are left out, because their frame or genetic code is probably wrong
(`--keep-stops` uses them). This also keeps a mitogenome read with the wrong code out of
the BED, and the stderr summary then suggests `--seq-table`.

Per-transcript counts of each class are the last four columns of `stat`
(`sites_0fold` … `sites_4fold`; `stat -s -l` for one isoform per gene), the denominators
for per-gene πN/πS. They classify each transcript in its own frame, so for a gene that
shares no coding bases with another gene they equal that gene's lines in `sites -l`.
Where genes overlap, the BED gives the lowest class across them. Weighting each site by
its share of synonymous changes, (k − 1)/3 for a k-fold site, gives synonymous and
nonsynonymous site counts in the style of Nei & Gojobori (1986), with changes to stop
codons counted as nonsynonymous:
S = `sites_4fold` + ⅔ `sites_3fold` + ⅓ `sites_2fold` and
N = `sites_0fold` + ⅔ `sites_2fold` + ⅓ `sites_3fold` (S + N = 3 × sense codons).

On the *Vanessa cardui* Ensembl annotation (23,464 transcripts), `sites` classifies 20.96
million coding sites in 2.8 s: 64.6% 0-fold, 19.1% 2-fold, 1.9% 3-fold and 14.4% 4-fold.
The BED is byte-identical to that of an independent Python implementation. 194,909 sites
lie in CDS of two or more genes, mostly long gene models spanning shorter ones on the
same or the opposite strand (496 gene pairs share coding sites on opposite strands).
126,535 sites differ in class between the CDS covering them, about half of them only
between isoforms of one gene. With one isoform per gene, the `stat` counts equal the
BED's for all 12,262 genes that share no coding sites. The other 1,003 genes (7.6%)
share a median 22% of their coding sites with another gene, and 343 of them more than
half.

## Genetic codes

Translation, stop codons, the four-fold and six-fold site sets, the site classes of
`sites`, GC3s, both ENCs and RSCU all follow each transcript's genetic code. The code is chosen per transcript, in
this order:

1. `--seq-table SEQ=N` for the transcript's sequence (repeatable or comma-separated, e.g.
   `--seq-table MT=5` for the mitogenome of an insect assembly);
2. a `transl_table=N` attribute on its CDS lines, as in NCBI GFF3 files;
3. `-T/--table N` (default 1, the standard code).

Plant mitochondria use the standard code (table 1), and plastids table 11, which assigns
the same amino acids and differs only in alternative start codons; so for plant
organelles the choice changes only the `transl_table` column. Animal mitochondria
(tables 2, 5, 9, 13, 14, 21, …) do need their own table.

`stat` reports the code used in its `transl_table` column, and `codons` pools genes
with different codes into separate tables (its `transl_table` column), so a
mitogenome is not mixed into the nuclear codon usage. If most transcripts on a sequence
have internal stops, the stderr summary names the sequence and suggests `--seq-table`;
this is what an unflagged mitochondrial contig looks like under the standard code.

For a code other than the standard one, Wright's ENC is generalised to Σ Kₖ/Fₖ over the
code's classes of amino acids with k codons (in the vertebrate mitochondrial code, for
example, 12 two-codon, 6 four-codon and 2 six-codon amino acids), and both ENCs are capped
at the code's number of sense codons. `enc_expected` keeps Wright's closed form, which was
derived for the standard code.

The 24 supported tables, with amino acids taken from seqkit 2.10 (`seqkit translate -T N`);
translations agree with seqkit for all of them. Tables 15, 32 and 33 are not included.
Tables 27, 28 and 31 have context-dependent stop codons and are read with the sense meaning.

| table | name |
|---|---|
| 1 | The Standard Code |
| 2 | The Vertebrate Mitochondrial Code |
| 3 | The Yeast Mitochondrial Code |
| 4 | The Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code |
| 5 | The Invertebrate Mitochondrial Code |
| 6 | The Ciliate, Dasycladacean and Hexamita Nuclear Code |
| 9 | The Echinoderm and Flatworm Mitochondrial Code |
| 10 | The Euplotid Nuclear Code |
| 11 | The Bacterial, Archaeal and Plant Plastid Code |
| 12 | The Alternative Yeast Nuclear Code |
| 13 | The Ascidian Mitochondrial Code |
| 14 | The Alternative Flatworm Mitochondrial Code |
| 16 | Chlorophycean Mitochondrial Code |
| 21 | Trematode Mitochondrial Code |
| 22 | Scenedesmus obliquus Mitochondrial Code |
| 23 | Thraustochytrium Mitochondrial Code |
| 24 | Pterobranchia Mitochondrial Code |
| 25 | Candidate Division SR1 and Gracilibacteria Code |
| 26 | Pachysolen tannophilus Nuclear Code |
| 27 | Karyorelict Nuclear |
| 28 | Condylostoma Nuclear |
| 29 | Mesodinium Nuclear |
| 30 | Peritrich Nuclear |
| 31 | Blastocrithidia Nuclear |

On the *Vanessa cardui* mitogenome annotated by MitoFinder, the standard code gives
internal stops in all 12 protein-coding genes; with `--seq-table <mito contig>=5`, 9 have
none and the proteins are identical to MitoFinder's own translations, including the
three genes whose stops come from the annotation itself.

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
- `attr_id` is the transcript ID in both modes, and 19 columns were appended to the
  table, including `gene_id`, `longest`, the ENC columns, `transl_table` and the
  site-class counts.
- New `--longest` option (one isoform per gene), `summary` command (per-sequence and
  window summaries, replacing `calculate_GC3_per_window.py`), `codons` command (codon
  usage and RSCU tables), ENC/GC3s columns in `stat`, genetic code tables
  (`-T`, `--seq-table`, `transl_table` attributes), `sites` command (0-, 2-, 3- and
  4-fold sites as BED), trans-spliced genes joined in `exon_number` order (also across
  sequences), circular sequences (`Is_circular=true`, `--circular`), and RNA edits
  (`--edits`).
- The column `gc3_sker` was renamed `gc3_skew`.
