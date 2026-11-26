//! Opening inputs (plain or gzip/bgzip, detected from the magic bytes) and outputs.

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

const BUF_SIZE: usize = 1 << 20;

/// Open a file for buffered reading; `-` reads standard input. Gzip and bgzip
/// (multi-member gzip) are decompressed transparently.
pub fn open(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    let raw: Box<dyn Read + Send> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path).with_context(|| format!("cannot open {}", path.display()))?)
    };
    let mut r = BufReader::with_capacity(BUF_SIZE, raw);
    let head = r
        .fill_buf()
        .with_context(|| format!("cannot read {}", path.display()))?;
    if head.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(BufReader::with_capacity(
            BUF_SIZE,
            MultiGzDecoder::new(r),
        )))
    } else {
        Ok(Box::new(r))
    }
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
