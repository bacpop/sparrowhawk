use super::bgzf::BgzfReader;
use std::io::{self, Read, Write};

// ---------------------------------------------------------------
// Public API
// ---------------------------------------------------------------

/// Build faidx (`.fai`) and GZI (`.gzi`) indexes for a BGZF-compressed FASTA.
///
/// - `bgzf_input`: BGZF-compressed FASTA byte stream.
/// - `fai_output`: receives the text `.fai` index.
/// - `gzi_output`: receives the binary `.gzi` block index.
pub fn faidx_index_fasta<R: Read, F: Write, G: Write>(
    bgzf_input: R,
    mut fai_output: F,
    mut gzi_output: G,
) -> io::Result<()> {
    let mut reader = BgzfReader::new(bgzf_input);

    // State for current sequence
    let mut cur_name: Option<String> = None;
    let mut cur_seq_offset: u64 = 0; // uncompressed byte position of first base
    let mut cur_seq_len: u64 = 0;
    let mut cur_line_blen: usize = 0; // raw bytes per line (including newline)
    let mut cur_line_len: usize = 0; // bases per line (excluding newline)
    let mut first_data_line: bool = false;

    let write_record = |fai: &mut F,
                        name: &str,
                        seq_len: u64,
                        seq_offset: u64,
                        line_blen: usize,
                        line_len: usize|
     -> io::Result<()> {
        let line = format!(
            "{}\t{}\t{}\t{}\t{}\n",
            name, seq_len, seq_offset, line_len, line_blen
        );
        fai.write_all(line.as_bytes())
    };

    let mut line_buf = Vec::with_capacity(4096);

    loop {
        line_buf.clear();
        let (n, _voff_start) = reader.read_line(&mut line_buf)?;
        if n == 0 {
            // EOF – flush last sequence
            if let Some(ref name) = cur_name {
                write_record(
                    &mut fai_output,
                    name,
                    cur_seq_len,
                    cur_seq_offset,
                    cur_line_blen,
                    cur_line_len,
                )?;
            }
            break;
        }

        if line_buf.is_empty() || line_buf[0] == b'\n' || line_buf[0] == b'\r' {
            continue;
        }

        if line_buf[0] == b'>' {
            // Flush previous sequence
            if let Some(ref name) = cur_name {
                write_record(
                    &mut fai_output,
                    name,
                    cur_seq_len,
                    cur_seq_offset,
                    cur_line_blen,
                    cur_line_len,
                )?;
            }

            // Parse new header – name ends at first whitespace
            let header = strip_newline(&line_buf[1..]); // skip '>'
            let name_end = header
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(header.len());
            let name = std::str::from_utf8(&header[..name_end])
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 sequence name"))?
                .to_owned();

            cur_name = Some(name);
            cur_seq_len = 0;
            cur_line_blen = 0;
            cur_line_len = 0;
            // seq_offset is the uncompressed byte position of the first base
            cur_seq_offset = reader.uncompressed_offset();
            first_data_line = true;
        } else {
            // Data line
            let raw_len = line_buf.len(); // includes newline chars
            let base_count = line_buf.iter().filter(|&&b| b.is_ascii_graphic()).count();

            if first_data_line {
                cur_line_blen = raw_len;
                cur_line_len = base_count;
                first_data_line = false;
            }

            cur_seq_len += base_count as u64;
        }
    }

    // ---------------------------------------------------------------
    // Write GZI
    // ---------------------------------------------------------------
    // Format:
    //    n_blocks: u64
    //    For each block: caddr: u64, uaddr: u64
    // The implicit (0,0) block is NOT written.
    let entries = reader.gzi_entries();
    gzi_output.write_all(&(entries.len() as u64).to_le_bytes())?;
    for &(caddr, uaddr) in entries {
        gzi_output.write_all(&caddr.to_le_bytes())?;
        gzi_output.write_all(&uaddr.to_le_bytes())?;
    }

    Ok(())
}

// ---------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------

fn strip_newline(buf: &[u8]) -> &[u8] {
    let mut end = buf.len();
    while end > 0 && (buf[end - 1] == b'\n' || buf[end - 1] == b'\r') {
        end -= 1;
    }
    &buf[..end]
}

#[cfg(test)]
mod tests {
    use crate::htslib::faidx_index_fasta as index;
    use crate::htslib::test_util::{dna, fasta, gunzip};

    /// The .fai `samtools faidx` (1.19.2) writes for this file: name (up to the first space or
    /// tab), length, offset of the first base, bases per line, bytes per line.
    #[test]
    fn fai_matches_samtools() {
        let (a, b, c) = (dna(150, 3), dna(61, 4), dna(25, 5));
        let mut file = fasta(&[("seq1 first record", &a), ("seq2", &b)], 60);
        file.extend(fasta(&[("seq3\tdesc", &c)], 70));
        let result = index(&crate::htslib::bgzf_compress(&file));
        assert_eq!(
            String::from_utf8(result.fai).unwrap(),
            "seq1\t150\t19\t60\t61\nseq2\t61\t178\t60\t61\nseq3\t25\t252\t25\t26\n"
        );
    }

    /// Over several blocks: each .fai offset must point at the record's first bases in the
    /// uncompressed file, and each GZI entry (compressed offset, uncompressed offset) must be a
    /// block start from which decompression yields exactly the rest of the file.
    #[test]
    fn offsets_and_gzi_point_into_the_right_places() {
        let (big, small) = (dna(250_000, 6), dna(100, 7));
        let file = fasta(&[("big", &big), ("small desc", &small)], 80);
        let bgzf = crate::htslib::bgzf_compress(&file);
        let result = index(&bgzf);

        let fai = String::from_utf8(result.fai).unwrap();
        for (line, seq) in fai.lines().zip([&big, &small]) {
            let cols: Vec<usize> = line
                .split('\t')
                .skip(1)
                .map(|c| c.parse().unwrap())
                .collect();
            let (length, offset, bases) = (cols[0], cols[1], cols[2]);
            assert_eq!(length, seq.len());
            assert_eq!(&file[offset..offset + bases], &seq[..bases]);
        }

        let gzi = result.gzi;
        let n = u64::from_le_bytes(gzi[..8].try_into().unwrap()) as usize;
        assert_eq!(
            n,
            file.len() / 65_280,
            "one entry per block after the first"
        );
        for entry in gzi[8..].chunks(16) {
            let caddr = u64::from_le_bytes(entry[..8].try_into().unwrap()) as usize;
            let uaddr = u64::from_le_bytes(entry[8..].try_into().unwrap()) as usize;
            assert_eq!(gunzip(&bgzf[caddr..]), file[uaddr..]);
        }
    }
}
