//! FASTA input, read with [mmft](https://docs.rs/mmft): plain files are
//! memory-mapped, gzip and BGZF are inflated on several threads, and each
//! record's sequence comes with line breaks (and any spaces or tabs) removed and
//! case preserved.

use anyhow::Result;

/// One FASTA record, owned so it can be handed to a worker thread.
pub struct Record {
    /// The header up to the first space or tab.
    pub id: String,
    /// The sequence, without line breaks.
    pub seq: Vec<u8>,
}

/// Where FASTA records come from: an mmft reader (a file or stdin, any
/// compression; see [`mmft::open`]), or bytes in memory.
pub trait FastaSource {
    fn into_reader(self) -> mmft::Reader;
}

impl FastaSource for mmft::Reader {
    fn into_reader(self) -> mmft::Reader {
        self
    }
}

impl FastaSource for &[u8] {
    fn into_reader(self) -> mmft::Reader {
        mmft::Reader::new(std::io::Cursor::new(self.to_vec()))
    }
}

impl<const N: usize> FastaSource for &[u8; N] {
    fn into_reader(self) -> mmft::Reader {
        (&self[..]).into_reader()
    }
}

/// Iterator over the records of a FASTA source; it stops after the first error.
pub struct Records {
    r: mmft::Reader,
    failed: bool,
}

impl Records {
    pub fn new(src: impl FastaSource) -> Self {
        Self {
            r: src.into_reader(),
            failed: false,
        }
    }
}

impl Iterator for Records {
    type Item = Result<Record>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        match self.r.next() {
            Ok(Some(rec)) => Some(Ok(Record {
                id: String::from_utf8_lossy(rec.id()).into_owned(),
                seq: rec.bases().into_owned(),
            })),
            Ok(None) => None,
            Err(e) => {
                self.failed = true;
                Some(Err(e))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_multiline_records_and_crlf() {
        let data = b"\n>chr1 description here\r\nACGT\r\nac\r\n\n>chr2\nNNNN\n>empty\n>chr3\nA";
        let recs: Vec<Record> = Records::new(&data[..]).map(|r| r.unwrap()).collect();
        let ids: Vec<&str> = recs.iter().map(|r| r.id.as_str()).collect();
        assert_eq!(ids, ["chr1", "chr2", "empty", "chr3"]);
        assert_eq!(recs[0].seq, b"ACGTac");
        assert_eq!(recs[1].seq, b"NNNN");
        assert_eq!(recs[2].seq, b"");
        assert_eq!(recs[3].seq, b"A");
    }

    #[test]
    fn rejects_non_fasta() {
        let mut r = Records::new(&b"ACGT\n>x\nA\n"[..]);
        assert!(r.next().unwrap().is_err());
        assert!(r.next().is_none());
    }
}
