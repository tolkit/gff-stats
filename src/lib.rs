//! Extract coding sequences from a GFF3/GTF + FASTA pair and compute
//! codon-position composition statistics on them.
//!
//! The GFF is read once ([`gff::parse`]), the FASTA is streamed once, and each
//! sequence's transcripts are processed on a worker thread ([`run`]).

/// Nucleotide lookup tables, reverse complement, translation.
pub mod dna;
/// Streaming FASTA reader.
pub mod fasta;
/// GFF3/GTF parsing into CDS-bearing transcripts.
pub mod gff;
/// Opening (optionally gzipped) inputs and outputs.
pub mod io;
/// The `stat` and `seq` pipelines.
pub mod run;
/// Per-site degeneracy (0-, 2-, 3-, 4-fold) as BED.
pub mod sites;
/// Composition statistics.
pub mod stats;
/// Per-sequence and per-window summaries.
pub mod summary;
/// Codon usage: RSCU, ENC, GC3s.
pub mod usage;

pub use stats::Degeneracy;
