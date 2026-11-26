//! A minimal streaming FASTA reader. Each record's sequence is returned with
//! line breaks removed and case preserved.

use anyhow::{bail, Result};
use std::io::BufRead;

/// One FASTA record.
pub struct Record {
    /// The first whitespace-delimited word of the header line.
    pub id: String,
    /// The sequence, without line breaks.
    pub seq: Vec<u8>,
}

/// Iterator over the records of a FASTA stream.
pub struct Reader<R> {
    r: R,
    next_header: Option<Vec<u8>>,
    capacity_hint: usize,
    failed: bool,
}

impl<R: BufRead> Reader<R> {
    pub fn new(r: R) -> Self {
        Self {
            r,
            next_header: None,
            capacity_hint: 1 << 16,
            failed: false,
        }
    }

    fn read_record(&mut self) -> Result<Option<Record>> {
        let header = match self.next_header.take() {
            Some(h) => h,
            None => {
                // skip to the first header
                let mut line = Vec::new();
                loop {
                    line.clear();
                    if self.r.read_until(b'\n', &mut line)? == 0 {
                        return Ok(None);
                    }
                    if line.first() == Some(&b'>') {
                        break line;
                    }
                    if !line.iter().all(|b| b.is_ascii_whitespace()) {
                        bail!("FASTA input does not start with a '>' header line");
                    }
                }
            }
        };

        let mut seq = Vec::with_capacity(self.capacity_hint);
        loop {
            let start = seq.len();
            if self.r.read_until(b'\n', &mut seq)? == 0 {
                break;
            }
            if seq[start] == b'>' {
                self.next_header = Some(seq.split_off(start));
                break;
            }
            while matches!(seq.last(), Some(b'\n' | b'\r' | b' ' | b'\t')) {
                seq.pop();
            }
        }
        self.capacity_hint = seq.len().clamp(1 << 16, 1 << 26);

        let id = header[1..]
            .split(|b| b.is_ascii_whitespace())
            .next()
            .unwrap_or(&[]);
        Ok(Some(Record {
            id: String::from_utf8_lossy(id).into_owned(),
            seq,
        }))
    }
}

impl<R: BufRead> Iterator for Reader<R> {
    type Item = Result<Record>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        let r = self.read_record();
        self.failed = r.is_err();
        r.transpose()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_multiline_records_and_crlf() {
        let data = b"\n>chr1 description here\r\nACGT\r\nac\r\n\n>chr2\nNNNN\n>empty\n>chr3\nA";
        let recs: Vec<Record> = Reader::new(&data[..]).map(|r| r.unwrap()).collect();
        let ids: Vec<&str> = recs.iter().map(|r| r.id.as_str()).collect();
        assert_eq!(ids, ["chr1", "chr2", "empty", "chr3"]);
        assert_eq!(recs[0].seq, b"ACGTac");
        assert_eq!(recs[1].seq, b"NNNN");
        assert_eq!(recs[2].seq, b"");
        assert_eq!(recs[3].seq, b"A");
    }

    #[test]
    fn rejects_non_fasta() {
        let mut r = Reader::new(&b"ACGT\n>x\nA\n"[..]);
        assert!(r.next().unwrap().is_err());
    }
}
