//! FASTA/FASTQ records from a browser `File`, gzipped or not, read as the assembler (sparrowhawk-asm)
//! and sketchlib.rust read them: gzip by its magic bytes, FASTA from FASTQ by the first character,
//! never by file name. A copy of sketchlib.rust's `src/wasm/fastx.rs` that also keeps each record's
//! header, which the filtered output needs; keep the two in step.

use flate2::read::MultiGzDecoder;
use seq_io::fasta::{Reader as FastaReader, Record as _};
use seq_io::fastq::{Reader as FastqReader, Record as _};
use std::io::{BufRead, BufReader, Read};

// What a .gz file starts with
const GZ_MAGIC: [u8; 2] = [0x1F, 0x8B];

/// The file's bytes, decompressed when they start with the gzip magic.
type Decoded = Box<dyn Read>;

/// One record: its header (without the leading `@` or `>`), its bases, and its qualities when it
/// comes from FASTQ.
pub(crate) struct OwnedRecord {
    pub(crate) header: Vec<u8>,
    pub(crate) seq: Vec<u8>,
    pub(crate) qual: Option<Vec<u8>>,
}

/// Every record of one file, owned.
pub(crate) enum FastxRecords {
    /// A FASTQ file.
    Fastq(FastqReader<Decoded>),
    /// A FASTA file: no qualities.
    Fasta(FastaReader<Decoded>),
}

impl FastxRecords {
    /// Open `file`, telling gzip by its magic bytes and FASTA from FASTQ by the first character. An
    /// empty file reads as a FASTQ file with no records.
    pub(crate) fn open<R: Read + 'static>(file: R) -> std::io::Result<Self> {
        let mut raw = BufReader::new(file);
        let gzipped = raw.fill_buf()?.starts_with(&GZ_MAGIC);
        let decoded: Decoded = if gzipped {
            Box::new(MultiGzDecoder::new(raw))
        } else {
            Box::new(raw)
        };
        let mut decoded = BufReader::new(decoded);
        let first = decoded.fill_buf()?.first().copied();
        let decoded: Decoded = Box::new(decoded);
        match first {
            Some(b'>') => Ok(Self::Fasta(FastaReader::new(decoded))),
            _ => Ok(Self::Fastq(FastqReader::new(decoded))),
        }
    }

    /// Whether the file holds FASTQ rather than FASTA.
    pub(crate) fn is_fastq(&self) -> bool {
        matches!(self, Self::Fastq(_))
    }
}

impl Iterator for FastxRecords {
    type Item = std::io::Result<OwnedRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Fastq(reader) => reader.next().map(|record| {
                record
                    .map(|record| OwnedRecord {
                        header: record.head().to_vec(),
                        seq: record.seq().to_vec(),
                        qual: Some(record.qual().to_vec()),
                    })
                    .map_err(invalid_data)
            }),
            Self::Fasta(reader) => reader.next().map(|record| {
                record
                    .map(|record| OwnedRecord {
                        header: record.head().to_vec(),
                        seq: record.full_seq().into_owned(),
                        qual: None,
                    })
                    .map_err(invalid_data)
            }),
        }
    }
}

fn invalid_data(error: impl std::fmt::Display) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, error.to_string())
}
