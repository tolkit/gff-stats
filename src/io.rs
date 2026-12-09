//! Opening inputs (plain, gzip or BGZF, detected from the bytes, through mmft)
//! and outputs.

use anyhow::{Context, Result};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;

const BUF_SIZE: usize = 1 << 20;

/// Open a file for buffered reading; `-` reads standard input. Gzip and BGZF are
/// decompressed transparently, on up to `threads` threads (see
/// [`mmft::io::input::open`]).
pub fn open(path: &Path, threads: usize) -> Result<Box<dyn BufRead + Send>> {
    let (r, _) = mmft::io::input::open(path, threads.max(1))
        .with_context(|| format!("cannot read {}", path.display()))?;
    Ok(Box::new(BufReader::with_capacity(BUF_SIZE, r)))
}

/// Open a FASTA file (plain, gzip or BGZF; `-` for stdin) for reading records,
/// inflating BGZF on up to `threads` threads.
pub fn open_fasta(path: &Path, threads: usize) -> Result<mmft::Reader> {
    mmft::open_with_threads(path, threads.max(1))
        .with_context(|| format!("cannot read {}", path.display()))
}

/// Create a buffered writer: a file, or standard output for `None` / `-`.
pub fn create(path: Option<&Path>) -> Result<Box<dyn Write + Send>> {
    match path {
        Some(p) if p != Path::new("-") => {
            let f = File::create(p).with_context(|| format!("cannot create {}", p.display()))?;
            Ok(Box::new(BufWriter::with_capacity(BUF_SIZE, f)))
        }
        _ => Ok(Box::new(BufWriter::with_capacity(BUF_SIZE, io::stdout()))),
    }
}
