use anyhow::{bail, Context, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use gff_stats::run::{self, Codes, SeqOptions, StatOptions, Summary};
use gff_stats::sites::{self, SiteOptions};
use gff_stats::summary::{self, SummaryOptions};
use gff_stats::usage::{self, CodonOptions, GroupBy};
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
        #[command(flatten)]
        select: Select,
        #[command(flatten)]
        deg: DegArg,
    },
    /// Extract CDS regions as FASTA (nucleotide or protein).
    Seq {
        #[command(flatten)]
        common: Common,
        #[command(flatten)]
        select: Select,
        /// Translate (standard code, in the annotated frame; a terminal stop is removed).
        #[arg(short, long)]
        protein: bool,
    },
    /// Summarise CDS composition per sequence, or in windows along each sequence (TSV).
    ///
    /// Each gene contributes the isoform --longest would keep. Every CDS base is
    /// counted in the window containing it, and sequences without genes get rows too.
    Summary {
        #[command(flatten)]
        common: Common,
        /// Window size in bases (suffixes k, M allowed, e.g. 100k); one row per
        /// sequence if not given.
        #[arg(short, long, value_parser = parse_size)]
        window: Option<usize>,
        #[command(flatten)]
        deg: DegArg,
    },
    /// Codon usage tables: counts, per thousand, share of the amino acid and RSCU (TSV).
    ///
    /// Pooled over the isoform --longest would keep for each gene; per gene or per
    /// sequence with --by. Per-transcript ENC and GC3s are columns of `stat`.
    Codons {
        #[command(flatten)]
        common: Common,
        /// Pool codon counts over the whole genome, per sequence, or per gene.
        #[arg(short, long, value_enum, default_value_t = By::Genome)]
        by: By,
    },
    /// Degeneracy class (0-, 2-, 3- or 4-fold) of every coding site, as BED.
    ///
    /// Each position of each complete sense codon is classified by how many of the
    /// four bases there keep the amino acid, in the transcript's genetic code. A
    /// base covered by several CDS (isoforms, overlapping genes on either strand) is
    /// written once with the lowest class, so it is four-fold only if four-fold in
    /// every frame covering it. Columns: seqid, start (0-based), end, gene(s),
    /// class, strand ('.' if CDS on both strands cover it). Transcripts with
    /// internal stop codons are left out.
    Sites {
        #[command(flatten)]
        common: Common,
        /// Classes to write, e.g. --fold 0,4 [default: 0,2,3,4].
        #[arg(long, value_delimiter = ',', value_parser = ["0", "2", "3", "4"])]
        fold: Vec<String>,
        /// Only use the isoform --longest keeps for each gene (see `stat`).
        #[arg(short, long)]
        longest: bool,
        /// Merge adjacent sites with the same class, gene(s) and strand into one interval.
        #[arg(short, long)]
        merge: bool,
        /// Leave out sites whose class differs between the CDS covering them,
        /// instead of writing the lowest class.
        #[arg(long)]
        drop_conflicts: bool,
        /// Also use transcripts with internal stop codons.
        #[arg(long)]
        keep_stops: bool,
    },
}

#[derive(Copy, Clone, ValueEnum)]
enum By {
    Genome,
    Seq,
    Gene,
}

#[derive(Args)]
struct Common {
    /// GFF3 or GTF annotation (plain or gzipped; '-' for stdin).
    #[arg(short, long)]
    gff: PathBuf,
    /// Reference FASTA (plain, gzipped or bgzipped).
    #[arg(short, long)]
    fasta: PathBuf,
    /// Output file [default: stdout].
    #[arg(short, long)]
    output: Option<PathBuf>,
    /// Threads, for processing sequences and for inflating gzip/BGZF input (where up to
    /// about 4 help).
    #[arg(short = 't', long, default_value_t = 2)]
    threads: usize,
    /// Do not print progress and the summary to stderr.
    #[arg(short, long)]
    quiet: bool,
    /// Genetic code (NCBI translation table): 1 standard, 2 vertebrate mitochondrial,
    /// 4 mould/protozoan mitochondrial and Mycoplasma, 5 invertebrate mitochondrial,
    /// 9 echinoderm/flatworm mitochondrial, 11 bacterial/archaeal/plastid, ...
    #[arg(short = 'T', long, default_value_t = 1)]
    table: u8,
    /// Genetic code for one sequence, e.g. MT=5 (repeatable or comma-separated).
    /// Takes precedence over transl_table=N attributes on CDS lines, which in turn
    /// take precedence over --table.
    #[arg(long, value_name = "SEQ=N", value_parser = parse_seq_table, value_delimiter = ',')]
    seq_table: Vec<(String, u8)>,
    /// Apply RNA edits before computing anything: GFF features with edited_from= and
    /// edited_to= attributes (e.g. poa's sequence_alteration lines, C to T in the
    /// transcript's sense), whose Parent is a CDS ID or transcript ID.
    #[arg(long)]
    edits: bool,
    /// Treat every sequence as circular, so a CDS may cross the origin (end up to
    /// twice the sequence length). Sequences a GFF feature marks Is_circular=true
    /// are circular anyway.
    #[arg(long)]
    circular: bool,
}

fn parse_seq_table(s: &str) -> std::result::Result<(String, u8), String> {
    let (name, n) = s
        .rsplit_once('=')
        .ok_or_else(|| format!("'{s}' is not SEQ=N, e.g. MT=5"))?;
    let n: u8 = n
        .parse()
        .map_err(|_| format!("'{n}' in '{s}' is not a table number"))?;
    if name.is_empty() {
        return Err(format!("'{s}' has no sequence name"));
    }
    Ok((name.to_string(), n))
}

fn codes(ann: &gff::Annotation, c: &Common) -> Result<Codes> {
    let codes = Codes::new(ann, c.table, &c.seq_table)?;
    if !codes.unknown_seqs.is_empty() && !c.quiet {
        eprintln!(
            "[-]\t--seq-table names not among the GFF's CDS-bearing sequences: {}",
            codes.unknown_seqs.join(", ")
        );
    }
    Ok(codes)
}

#[derive(Args)]
struct Select {
    /// Join the CDS lines of each transcript (spliced CDS) instead of treating each CDS line separately.
    #[arg(short, long)]
    spliced: bool,
    /// Keep one isoform per gene: the longest CDS among isoforms with no internal
    /// stop codons and a whole number of codons (the longest overall if none qualifies).
    #[arg(short, long)]
    longest: bool,
}

#[derive(Args)]
struct DegArg {
    /// Codons used for the degenerate-site (GC4) columns: four-fold degenerate
    /// codons, or those plus the other codons of amino acids with six or more codons
    /// (Leu, Ser, Arg in the standard code).
    #[arg(short, long, value_enum, default_value_t = Deg::Fourfold)]
    degeneracy: Deg,
}

/// Parse a size such as `5000`, `100k` or `1.5M`.
fn parse_size(s: &str) -> std::result::Result<usize, String> {
    let t = s.trim();
    let (num, mult) = match t.char_indices().last() {
        Some((i, 'k' | 'K')) => (&t[..i], 1e3),
        Some((i, 'm' | 'M')) => (&t[..i], 1e6),
        Some((i, 'g' | 'G')) => (&t[..i], 1e9),
        _ => (t, 1.0),
    };
    let v: f64 = num
        .parse()
        .map_err(|_| format!("'{s}' is not a size like 100000, 100k or 1M"))?;
    let bp = (v * mult).round();
    if bp.is_nan() || bp < 1.0 {
        return Err(format!("'{s}': size must be at least 1"));
    }
    Ok(bp as usize)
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
    let ann = gff::parse_with(
        io::open(&c.gff, c.threads)?,
        gff::ParseOptions {
            edits: c.edits,
            circular: c.circular,
        },
    )
    .with_context(|| format!("parsing {}", c.gff.display()))?;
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
            eprintln!("[-]\t{} parent IDs occur on more than one sequence or on both strands without a distinct exon_number on every CDS line; kept as separate transcripts", r.split_ids);
        }
        if c.edits {
            eprintln!(
                "[+]\tRNA edits: {} read, {} in a transcript's CDS{}",
                r.edits,
                r.edits_attached,
                if r.edits_bad > 0 {
                    format!("; {} unreadable lines skipped", r.edits_bad)
                } else {
                    String::new()
                }
            );
        }
        if r.cross_sequence > 0 {
            eprintln!(
                "[+]\t{} transcripts with exons on more than one sequence joined in exon_number order",
                r.cross_sequence
            );
        }
        if r.circular_seqs > 0 && !c.circular {
            eprintln!("[+]\t{} sequences marked Is_circular=true", r.circular_seqs);
        }
        if r.mixed_strand > 0 {
            eprintln!(
                "[+]\t{} trans-spliced transcripts with CDS on both strands joined in exon_number order",
                r.mixed_strand
            );
        }
        if r.reordered > 0 {
            eprintln!(
                "[+]\t{} transcripts joined in exon_number order, which differs from coordinate order",
                r.reordered
            );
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

fn report(s: &Summary, spliced: bool, longest: bool, what: &str, t: Instant) {
    eprintln!(
        "[+]\tWrote {} {} for {} transcripts ({:.2}s)",
        s.records,
        what,
        s.transcripts,
        t.elapsed().as_secs_f64()
    );
    if longest && s.longest_overrides > 0 {
        eprintln!(
            "[+]\t--longest: in {} of {} genes the longest isoform has internal stops or a partial codon; a shorter intact one was kept",
            s.longest_overrides, s.genes
        );
    }
    if s.wrapped > 0 {
        eprintln!(
            "[+]\t{} transcripts cross the origin of a circular sequence",
            s.wrapped
        );
    }
    if s.out_of_bounds > 0 {
        eprintln!(
            "[-]\t{} transcripts skipped: a CDS extends past the end of its sequence (on a sequence not marked circular, or by more than its length), or lies on a sequence missing from the FASTA",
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
            "[-]\t{} transcripts contain internal stop codons",
            s.internal_stops
        );
    }
    for (seqid, stops, n, code) in &s.stop_heavy {
        eprintln!(
            "[-]\t{seqid}: {stops} of {n} transcripts have internal stops under genetic code {code}; if it is a mitochondrial or plastid sequence, try --seq-table {seqid}=N (e.g. 2 vertebrate, 5 invertebrate mitochondria, 11 plastids)"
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
    if s.edits_applied + s.edit_mismatches > 0 {
        eprintln!(
            "[+]\t{} RNA edits applied to CDS{}",
            s.edits_applied,
            if s.edit_mismatches > 0 {
                format!(
                    "; {} not applied because the genome base is not edited_from",
                    s.edit_mismatches
                )
            } else {
                String::new()
            }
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
        Cmd::Stat {
            common,
            select,
            deg,
        } => {
            let ann = load(&common)?;
            let fasta = io::open_fasta(&common.fasta, common.threads)?;
            let mut out = io::create(common.output.as_deref())?;
            let opts = StatOptions {
                spliced: select.spliced,
                degeneracy: deg.degeneracy.into(),
                longest: select.longest,
                codes: codes(&ann, &common)?,
                threads: common.threads,
            };
            let s = run::stat(&ann, fasta, &opts, &mut out)?;
            if !common.quiet {
                report(&s, select.spliced, select.longest, "rows", t);
            }
            check_matched(&ann, &s)?;
        }
        Cmd::Seq {
            common,
            select,
            protein,
        } => {
            let ann = load(&common)?;
            let fasta = io::open_fasta(&common.fasta, common.threads)?;
            let mut out = io::create(common.output.as_deref())?;
            let opts = SeqOptions {
                spliced: select.spliced,
                protein,
                longest: select.longest,
                codes: codes(&ann, &common)?,
                threads: common.threads,
            };
            let s = run::seq(&ann, fasta, &opts, &mut out)?;
            if !common.quiet {
                report(&s, select.spliced, select.longest, "records", t);
            }
            check_matched(&ann, &s)?;
        }
        Cmd::Summary {
            common,
            window,
            deg,
        } => {
            let ann = load(&common)?;
            let fasta = io::open_fasta(&common.fasta, common.threads)?;
            let mut out = io::create(common.output.as_deref())?;
            let opts = SummaryOptions {
                window,
                degeneracy: deg.degeneracy.into(),
                codes: codes(&ann, &common)?,
                threads: common.threads,
            };
            let s = summary::summary(&ann, fasta, &opts, &mut out)?;
            if !common.quiet {
                report(&s, false, true, "rows", t);
            }
            check_matched(&ann, &s)?;
        }
        Cmd::Codons { common, by } => {
            let ann = load(&common)?;
            let fasta = io::open_fasta(&common.fasta, common.threads)?;
            let mut out = io::create(common.output.as_deref())?;
            let opts = CodonOptions {
                by: match by {
                    By::Genome => GroupBy::Genome,
                    By::Seq => GroupBy::Seq,
                    By::Gene => GroupBy::Gene,
                },
                codes: codes(&ann, &common)?,
                threads: common.threads,
            };
            let s = usage::codon_table(&ann, fasta, &opts, &mut out)?;
            if !common.quiet {
                report(&s, false, true, "rows", t);
            }
            check_matched(&ann, &s)?;
        }
        Cmd::Sites {
            common,
            fold,
            longest,
            merge,
            drop_conflicts,
            keep_stops,
        } => {
            let ann = load(&common)?;
            let fasta = io::open_fasta(&common.fasta, common.threads)?;
            let mut out = io::create(common.output.as_deref())?;
            let mut folds = [fold.is_empty(); 5];
            for f in &fold {
                folds[f.parse::<usize>()?] = true;
            }
            folds[1] = false;
            let opts = SiteOptions {
                folds,
                longest,
                keep_stops,
                drop_conflicts,
                merge,
                codes: codes(&ann, &common)?,
                threads: common.threads,
            };
            let (mut s, c) = sites::sites(&ann, fasta, &opts, &mut out)?;
            let stops = std::mem::take(&mut s.internal_stops);
            if !common.quiet {
                report(&s, false, longest, "BED lines", t);
                let n = &c.classified;
                eprintln!(
                    "[+]\tCoding sites: {} 0-fold, {} 2-fold, {} 3-fold, {} 4-fold; {} written",
                    n[0],
                    n[2],
                    n[3],
                    n[4],
                    c.written.iter().sum::<u64>()
                );
                if c.shared > 0 {
                    eprintln!("[+]\t{} sites are in CDS of more than one gene", c.shared);
                }
                if c.conflicts > 0 {
                    eprintln!(
                        "[-]\t{} sites have different classes in different CDS covering them; {}",
                        c.conflicts,
                        if drop_conflicts {
                            "left out (--drop-conflicts)"
                        } else {
                            "the lowest was written (--drop-conflicts leaves them out)"
                        }
                    );
                }
                if c.stops_skipped > 0 {
                    eprintln!(
                        "[-]\t{} transcripts with internal stop codons were left out (--keep-stops uses them)",
                        c.stops_skipped
                    );
                } else if stops > 0 {
                    eprintln!("[-]\t{stops} transcripts with internal stop codons were used (--keep-stops)");
                }
            }
            // transcripts left out for internal stops did match the FASTA
            if c.stops_skipped == 0 {
                check_matched(&ann, &s)?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::parse_size;

    #[test]
    fn seq_tables() {
        use super::parse_seq_table;
        assert_eq!(parse_seq_table("MT=5"), Ok(("MT".to_string(), 5)));
        assert_eq!(parse_seq_table("a=b=2"), Ok(("a=b".to_string(), 2)));
        assert!(parse_seq_table("MT").is_err());
        assert!(parse_seq_table("=5").is_err());
        assert!(parse_seq_table("MT=x").is_err());
    }

    #[test]
    fn sizes() {
        assert_eq!(parse_size("5000"), Ok(5000));
        assert_eq!(parse_size("100k"), Ok(100_000));
        assert_eq!(parse_size("1.5M"), Ok(1_500_000));
        assert!(parse_size("0").is_err());
        assert!(parse_size("abc").is_err());
        assert!(parse_size("-1k").is_err());
    }
}
