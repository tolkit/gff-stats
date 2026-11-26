use anyhow::{bail, Context, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use gff_stats::run::{self, SeqOptions, StatOptions, Summary};
use gff_stats::{gff, io, Degeneracy};

/// Extract CDS regions defined in a GFF3/GTF file from a reference FASTA and
/// compute composition statistics on them.
#[derive(Parser)]
#[command(name = "gff-stats", version, author, arg_required_else_help = true)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Compute GC, GC1/2/3, GC4 and skew statistics on CDS regions (TSV).
    Stat {
        #[command(flatten)]
        common: Common,
        /// Codons used for the degenerate-site (GC4) columns: the 32 four-fold
        /// codons, or those plus the two-fold codons of six-fold amino acids
        /// (Leu, Ser, Arg).
        #[arg(short, long, value_enum, default_value_t = Deg::Fourfold)]
        degeneracy: Deg,
    },
    /// Extract CDS regions as FASTA (nucleotide or protein).
    Seq {
        #[command(flatten)]
        common: Common,
        /// Translate (standard code, in the annotated frame; a terminal stop is removed).
        #[arg(short, long)]
        protein: bool,
    },
}

#[derive(Args)]
struct Common {
    /// GFF3 or GTF annotation (plain or gzipped; '-' for stdin).
    #[arg(short, long)]
    gff: PathBuf,
    /// Reference FASTA (plain, gzipped or bgzipped).
    #[arg(short, long)]
    fasta: PathBuf,
    /// Join the CDS lines of each transcript (spliced CDS) instead of treating each CDS line separately.
    #[arg(short, long)]
    spliced: bool,
    /// Keep one isoform per gene: the longest CDS among isoforms with no internal
    /// stop codons and a whole number of codons (the longest overall if none qualifies).
    #[arg(short, long)]
    longest: bool,
    /// Output file [default: stdout].
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Worker threads. Reading the FASTA is the bottleneck, so more than 2 rarely helps.
    #[arg(short = 't', long, default_value_t = 2)]
    threads: usize,
    /// Do not print progress and the summary to stderr.
    #[arg(short, long)]
    quiet: bool,
}

#[derive(Copy, Clone, ValueEnum)]
enum Deg {
    Fourfold,
    Sixfold,
}

impl From<Deg> for Degeneracy {
    fn from(d: Deg) -> Self {
        match d {
            Deg::Fourfold => Degeneracy::Fourfold,
            Deg::Sixfold => Degeneracy::Sixfold,
        }
    }
}

fn load(c: &Common) -> Result<gff::Annotation> {
    let t = Instant::now();
    let ann =
        gff::parse(io::open(&c.gff)?).with_context(|| format!("parsing {}", c.gff.display()))?;
    if !c.quiet {
        let r = &ann.report;
        eprintln!(
            "[+]\tGFF: {} CDS lines -> {} transcripts on {} sequences ({:.2}s)",
            r.cds_lines,
            ann.transcripts.len(),
            ann.seqids.len(),
            t.elapsed().as_secs_f64()
        );
        if r.unnamed > 0 {
            eprintln!("[-]\t{} CDS lines had no Parent/transcript_id/ID; each is its own transcript, named seqid:start-end", r.unnamed);
        }
        if r.unknown_strand > 0 {
            eprintln!(
                "[-]\t{} CDS lines have no strand; treated as '+'",
                r.unknown_strand
            );
        }
        if r.multi_parent > 0 {
            eprintln!(
                "[-]\t{} CDS lines have several parents; counted once per parent",
                r.multi_parent
            );
        }
        if r.split_ids > 0 {
            eprintln!("[-]\t{} parent IDs occur on more than one sequence/strand; kept as separate transcripts", r.split_ids);
        }
        if r.split_genes > 0 {
            eprintln!("[-]\t{} genes have transcripts on more than one sequence; --longest keeps one per gene per sequence", r.split_genes);
        }
    }
    if ann.transcripts.is_empty() {
        eprintln!("[-]\tNo CDS features found in {}", c.gff.display());
    } else if !c.quiet {
        eprintln!("[+]\t{} genes", ann.genes.len());
    }
    Ok(ann)
}

fn report(s: &Summary, c: &Common, what: &str, t: Instant) {
    let spliced = c.spliced;
    eprintln!(
        "[+]\tWrote {} {} for {} transcripts ({:.2}s)",
        s.records,
        what,
        s.transcripts,
        t.elapsed().as_secs_f64()
    );
    if c.longest && s.longest_overrides > 0 {
        eprintln!(
            "[+]\t--longest: in {} of {} genes the longest isoform has internal stops or a partial codon; a shorter intact one was kept",
            s.longest_overrides, s.genes
        );
    }
    if s.out_of_bounds > 0 {
        eprintln!(
            "[-]\t{} transcripts skipped: a CDS extends past the end of its sequence",
            s.out_of_bounds
        );
    }
    if spliced && s.not_mod3 > 0 {
        eprintln!(
            "[-]\t{} transcripts have a CDS length (after the 5' phase) that is not a multiple of 3; codon statistics use complete codons only",
            s.not_mod3
        );
    }
    if s.internal_stops > 0 {
        eprintln!(
            "[-]\t{} transcripts contain internal stop codons (standard code)",
            s.internal_stops
        );
    }
    if !s.missing.is_empty() {
        let n: usize = s.missing.iter().map(|m| m.1).sum();
        let names: Vec<&str> = s.missing.iter().take(5).map(|m| m.0.as_str()).collect();
        eprintln!(
            "[-]\t{} GFF sequences ({} transcripts) not found in the FASTA, e.g. {}",
            s.missing.len(),
            n,
            names.join(", ")
        );
    }
    if s.duplicate_records > 0 {
        eprintln!(
            "[-]\t{} duplicate FASTA records ignored (first one used)",
            s.duplicate_records
        );
    }
}

fn main() -> ExitCode {
    match real_main() {
        Ok(()) => ExitCode::SUCCESS,
        // e.g. `gff-stats seq ... | head`
        Err(e)
            if e.chain().any(|c| {
                c.downcast_ref::<std::io::Error>()
                    .is_some_and(|io| io.kind() == std::io::ErrorKind::BrokenPipe)
            }) =>
        {
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("[-]\tError: {e:#}");
            ExitCode::FAILURE
        }
    }
}

/// Fail when the GFF had transcripts but none could be matched to the FASTA.
fn check_matched(ann: &gff::Annotation, s: &Summary) -> Result<()> {
    if !ann.transcripts.is_empty() && s.transcripts == 0 && s.out_of_bounds == 0 {
        bail!(
            "none of the {} GFF sequence names (e.g. '{}') matched a FASTA record ID",
            ann.seqids.len(),
            ann.seqids[0]
        );
    }
    Ok(())
}

fn real_main() -> Result<()> {
    let cli = Cli::parse();
    let t = Instant::now();
    match cli.cmd {
        Cmd::Stat { common, degeneracy } => {
            let ann = load(&common)?;
            let fasta = io::open(&common.fasta)?;
            let mut out = io::create(common.output.as_deref())?;
            let opts = StatOptions {
                spliced: common.spliced,
                degeneracy: degeneracy.into(),
                longest: common.longest,
                threads: common.threads,
            };
            let s = run::stat(&ann, fasta, &opts, &mut out)?;
            if !common.quiet {
                report(&s, &common, "rows", t);
            }
            check_matched(&ann, &s)?;
        }
        Cmd::Seq { common, protein } => {
            let ann = load(&common)?;
            let fasta = io::open(&common.fasta)?;
            let mut out = io::create(common.output.as_deref())?;
            let opts = SeqOptions {
                spliced: common.spliced,
                protein,
                longest: common.longest,
                threads: common.threads,
            };
            let s = run::seq(&ann, fasta, &opts, &mut out)?;
            if !common.quiet {
                report(&s, &common, "records", t);
            }
            check_matched(&ann, &s)?;
        }
    }
    Ok(())
}
