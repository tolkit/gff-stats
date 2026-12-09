# Changelog

## 0.3.1 (Neohouzeaua) - 2026-12-02

- FASTA and GFF are read with mmft (0.7) instead of gff-stats' own reader and flate2:
  plain files are memory-mapped and gzip/BGZF are inflated with libdeflate on several
  threads (`-t`). On the *Vanessa cardui* genome, `stat` on a BGZF FASTA takes 0.77 s
  instead of 1.95 s with two threads (0.62 s with four), gzip 1.16 s instead of 1.81 s,
  plain 0.66 s instead of 0.73 s. Output is byte-identical for every command on plain,
  gzip and BGZF input.
- Spaces, tabs and non-ASCII bytes inside FASTA sequence lines are dropped (as samtools
  does); they used to be kept as sequence characters, shifting coordinates. FASTQ is
  read too. Building now needs a C compiler (libdeflate).
- Cargo.lock: update `crossbeam-epoch` (0.9.3 to 0.9.21) and `crossbeam-utils`
  (0.8.3 to 0.8.23), whose old versions are yanked on crates.io.
- 0.3.0 is on GitHub only; this is the first version on crates.io.

## 0.3.0 (Astripomoea) - 2026-11-30

A rewrite. The GFF is read once and the FASTA streamed once; per-CDS stats on a 430 Mb
genome take about 0.6 CPU-seconds instead of 148. Spliced CDS and proteins are identical
to `gffread -x`/`-y` on the *Vanessa cardui* Ensembl annotation. The README lists every
output column.

Fixed:
- Spliced mode panicked on files whose exons have no `ID` (Ensembl), split transcripts
  whose CDS IDs are unique per segment (BRAKER), dropped the last transcript, ignored
  phase and reported start > end on the minus strand.
- Per-CDS mode read minus-strand CDS from the wrong end, putting GC3 and GC4 out of frame
  for about half of minus-strand segments.
- Soft-masked bases were left out of GC but kept in the denominator.
- GC3 was 0 instead of NA when it could not be computed.

Changed:
- `-o` is an output file (stdout by default), not a prefix in `./gff-stats/`.
- `seq` headers are `>transcript_id gene=gene_id seqid:start-end(strand)`.
- `stat` has 19 more columns (35 in all): `gene_id`, `longest`, `internal_stops`, GC3s,
  ENC (Wright; Sun et al.), expected ENC, `transl_table` and counts of 0-, 2-, 3- and
  4-fold sites. `gc3_sker` is renamed `gc3_skew`.

Added:
- `--longest`: one isoform per gene, preferring one with no internal stops.
- `summary`: per-sequence or per-window composition of CDS and genome (replaces
  `calculate_GC3_per_window.py`).
- `codons`: codon usage and RSCU tables for the genome, each sequence or each gene.
- `sites`: the degeneracy class (0-, 2-, 3- or 4-fold) of every coding site as BED.
- Genetic codes: 24 NCBI tables, chosen per sequence (`--seq-table`), per transcript
  (`transl_table=` attributes) or overall (`-T`).
- Trans-spliced genes are joined in `exon_number` order, across strands and sequences.
- Circular sequences (`Is_circular=true`, `--circular`): CDS crossing the origin.
- `--edits`: apply RNA edits (`edited_from`/`edited_to` features, as written by poa).
- gzip/bgzip input, and multi-threaded processing with output in FASTA order.
