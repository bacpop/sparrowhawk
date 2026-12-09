pub mod bgzf;
pub mod faidx;
pub mod tabix;

use std::io::Cursor;

pub struct FaidxResult {
    pub fai: Vec<u8>,
    pub gzi: Vec<u8>,
}

/// Compress `data` into a BGZF stream and return the bytes.
pub fn bgzf_compress(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    bgzf::bgzf_compress(Cursor::new(data), &mut out).expect("bgzf compress failed");
    out
}

/// Index a BGZF-compressed FASTA; returns FAI and GZI bytes.
pub fn faidx_index_fasta(bgzf_data: &[u8]) -> FaidxResult {
    let mut fai = Vec::new();
    let mut gzi = Vec::new();
    faidx::faidx_index_fasta(Cursor::new(bgzf_data), &mut fai, &mut gzi)
        .expect("faidx index failed");
    FaidxResult { fai, gzi }
}

/// Build a CSI index for a BGZF-compressed GFF3; returns the BGZF-compressed CSI bytes.
pub fn csi_index_gff(bgzf_data: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    tabix::csi_index_gff(Cursor::new(bgzf_data), &mut out).expect("csi index failed");
    out
}

#[cfg(test)]
pub(crate) mod test_util {
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    /// An independent decoder: a BGZF file is a series of ordinary gzip members.
    pub fn gunzip(bytes: &[u8]) -> Vec<u8> {
        let mut out = Vec::new();
        MultiGzDecoder::new(bytes)
            .read_to_end(&mut out)
            .expect("valid gzip");
        out
    }

    /// Compressed offset of every BGZF block, from each header's BSIZE field.
    pub fn block_offsets(bgzf: &[u8]) -> Vec<usize> {
        let (mut offsets, mut at) = (Vec::new(), 0);
        while at < bgzf.len() {
            offsets.push(at);
            at += u16::from_le_bytes([bgzf[at + 16], bgzf[at + 17]]) as usize + 1;
        }
        assert_eq!(at, bgzf.len(), "the blocks must tile the file exactly");
        offsets
    }

    /// Deterministic pseudo-random bases (xorshift), so that blocks don't compress to nothing.
    pub fn dna(n: usize, seed: u64) -> Vec<u8> {
        let mut state = seed.max(1);
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state & 3) as usize]
            })
            .collect()
    }

    /// A FASTA file, `width` bases per line.
    pub fn fasta(records: &[(&str, &[u8])], width: usize) -> Vec<u8> {
        let mut out = Vec::new();
        for (header, seq) in records {
            out.extend_from_slice(format!(">{header}\n").as_bytes());
            for line in seq.chunks(width) {
                out.extend_from_slice(line);
                out.push(b'\n');
            }
        }
        out
    }
}
