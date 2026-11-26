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
/// Composition statistics.
pub mod stats;
/// Per-sequence and per-window summaries.
pub mod summary;

pub use stats::Degeneracy;
