//! Common parsing functions for reading fasta or fastq files, taken from DATACIN
//! https://github.com/bacpop/DATACIN

use flate2::read::MultiGzDecoder;
use seq_io::fasta::Reader as FastaReader;
use seq_io::fastq::Reader as FastqReader;
use std::io::{self, Chain, Cursor, Read};

const GZ_MAGIC: [u8; 2] = [0x1F, 0x8B];

// TODO -- would be nice to improve this so the fasta/fastq is transparent
// like gzipped/not. See https://github.com/onecodex/needletail/blob/master/src/parser/mod.rs

/// Enum that allows for alternating between uncompressed and compressed fasta and fastq.
pub enum ReaderEnum<'a, F: Read + 'a> {
    /// Uncompressed fasta/fastq
    Plain(Chain<Cursor<[u8; 2]>, &'a mut F>),

    /// g-zipped compressed fasta/fastq
    Gzipped(MultiGzDecoder<Chain<Cursor<[u8; 2]>, &'a mut F>>),
}

impl<'a, F: Read + 'a> Read for ReaderEnum<'a, F> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            ReaderEnum::Plain(reader) => reader.read(buf),
            ReaderEnum::Gzipped(reader) => reader.read(buf),
        }
    }
}

/// Returns a reader from a fasta file
pub fn open_fasta<'a, F>(file_in: &'a mut F) -> FastaReader<ReaderEnum<'a, F>>
where
    F: Read + 'a,
{
    let mut first_two_bytes = [0; 2];
    file_in
        .read_exact(&mut first_two_bytes)
        .expect("Empty input file");
    let first_two_cursor = Cursor::new(first_two_bytes);
    let new_reader = first_two_cursor.chain(file_in);
    match first_two_bytes {
        GZ_MAGIC => {
            let gz_reader = MultiGzDecoder::new(new_reader);
            FastaReader::new(ReaderEnum::Gzipped(gz_reader))
        }
        _ => FastaReader::new(ReaderEnum::Plain(new_reader)),
    }
}

/// Returns a reader from a fastq file
pub fn open_fastq<'a, F>(file_in: &'a mut F) -> FastqReader<ReaderEnum<'a, F>>
where
    F: Read + 'a,
{
    let mut first_two_bytes = [0; 2];
    file_in
        .read_exact(&mut first_two_bytes)
        .expect("Empty input file");
    let first_two_cursor = Cursor::new(first_two_bytes);
    let new_reader = first_two_cursor.chain(file_in);
    match first_two_bytes {
        GZ_MAGIC => {
            let gz_reader = MultiGzDecoder::new(new_reader);
            FastqReader::new(ReaderEnum::Gzipped(gz_reader))
        }
        _ => FastqReader::new(ReaderEnum::Plain(new_reader)),
    }
}

#[cfg(test)]
mod tests {
    use super::open_fasta;
    use seq_io::fasta::Record;
    use std::io::{Cursor, Write};

    fn records(bytes: &[u8]) -> Vec<(String, Vec<u8>)> {
        let mut cursor = Cursor::new(bytes.to_vec());
        let mut reader = open_fasta(&mut cursor);
        let mut out = Vec::new();
        while let Some(record) = reader.next() {
            let record = record.unwrap();
            out.push((
                record.id().unwrap().to_string(),
                record.full_seq().into_owned(),
            ));
        }
        out
    }

    /// Users drop plain, gzipped, or bgzipped FASTA; the first two bytes pick the reader, and
    /// they must not be lost from the stream.
    #[test]
    fn plain_gzip_and_bgzf_fasta_read_the_same() {
        let plain = b">a desc\nACGT\nAC\n>b\nGGG\n";
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(plain).unwrap();
        let expected = vec![
            ("a".to_string(), b"ACGTAC".to_vec()),
            ("b".to_string(), b"GGG".to_vec()),
        ];
        assert_eq!(records(plain), expected);
        assert_eq!(records(&gz.finish().unwrap()), expected);
        assert_eq!(records(&crate::htslib::bgzf_compress(plain)), expected);
    }
}
