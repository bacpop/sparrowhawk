use super::bgzf::{BgzfReader, BgzfWriter};
use std::collections::HashMap;
use std::io::{self, Read, Write};

// -----------------------------------------------------------------
// CSI format constants (tabix -C -p gff, htslib default)
// -----------------------------------------------------------------
const MIN_SHIFT: u32 = 14;
/// Number of index levels used by `tabix -C` for GFF (= 8),
/// Covers coordinates up to 2^(14+3*8) = 2^38 ≈ 274 GB.
const N_LVLS: u32 = 8;
/// Pseudo-bin for per-sequence metadata (N_BINS + 1).
const META_BIN: u32 = 19_173_962;

/// Minimum compressed-byte span for a bin to be kept at its level rather than
/// merged into its parent (= HTS_MIN_MARKER_DIST = 0x10000 = one BGZF block).
const HTS_MIN_MARKER_DIST: u64 = 0x10000;

// -----------------------------------------------------------------
// Binning helpers
// -----------------------------------------------------------------

/// First bin number at level l.
fn hts_bin_first(l: u32) -> u32 {
    ((1u32 << (3 * l)) - 1) / 7
}

/// Parent bin of b (htslib: (b-1) >> 3).
fn hts_bin_parent(b: u32) -> u32 {
    (b - 1) >> 3
}

/// Level of bin b: count parent steps from b until reaching 0.
fn hts_bin_level(b: u32) -> u32 {
    let mut b = b;
    let mut level = 0;
    while b > 0 {
        b = (b - 1) >> 3;
        level += 1;
    }
    level
}

/// Bottom linear-index slot covered by bin b (with N_LVLS levels).
fn hts_bin_bot(b: u32) -> u64 {
    let level = hts_bin_level(b);
    let offset = b - hts_bin_first(level);
    (offset as u64) << ((N_LVLS - level) * 3)
}

/// Compute loff for a bin: lidx[hts_bin_bot(bin)], or 0 (no lower bound) when the
/// bin starts beyond the linear index (htslib update_loff).
fn compute_loff(bin: u32, lidx: &[u64]) -> u64 {
    lidx.get(hts_bin_bot(bin) as usize).copied().unwrap_or(0)
}

// -----------------------------------------------------------------
// Binning scheme: htslib reg2bin – finest-level first
// -----------------------------------------------------------------

/// Compute the bin number for a 0-based half-open interval [beg, end).
fn reg2bin(beg: u64, end: u64) -> u32 {
    let e = end.saturating_sub(1);
    let mut s: u32 = MIN_SHIFT; // 14
    let mut t: u64 = ((1u64 << (3 * N_LVLS + 3)) - 1) / 7;
    for l in (1..=N_LVLS).rev() {
        t -= 1u64 << (3 * l);
        if (beg >> s) == (e >> s) {
            return (t + (beg >> s)) as u32;
        }
        s += 3;
    }
    0
}

// -----------------------------------------------------------------
// Index data structures
// -----------------------------------------------------------------

#[derive(Clone)]
struct Chunk {
    start: u64,
    end: u64,
}

struct SeqIdx {
    name: String,
    bins: HashMap<u32, Vec<Chunk>>,
    lidx: Vec<u64>,
    min_voff: u64,
    max_voff: u64,
    n_mapped: u64,
}

impl SeqIdx {
    fn new(name: String) -> Self {
        SeqIdx {
            name,
            bins: HashMap::new(),
            lidx: Vec::new(),
            min_voff: u64::MAX,
            max_voff: 0,
            n_mapped: 0,
        }
    }

    fn add_chunk(&mut self, bin: u32, chunk: Chunk) {
        if chunk.start < self.min_voff {
            self.min_voff = chunk.start;
        }
        if chunk.end > self.max_voff {
            self.max_voff = chunk.end;
        }
        self.n_mapped += 1;
        self.bins.entry(bin).or_default().push(chunk);
    }

    fn update_lidx(&mut self, beg: u64, end: u64, voff: u64) {
        if end == 0 {
            return;
        }
        let win_beg = (beg >> MIN_SHIFT) as usize;
        let win_end = ((end - 1) >> MIN_SHIFT) as usize;
        if win_end >= self.lidx.len() {
            self.lidx.resize(win_end + 1, 0);
        }
        for slot in &mut self.lidx[win_beg..=win_end] {
            if *slot == 0 {
                *slot = voff;
            }
        }
    }
}

// -----------------------------------------------------------------
// compress_binning
// -----------------------------------------------------------------

fn merge_chunks_block_adjacent(chunks: &mut Vec<Chunk>) {
    if chunks.len() <= 1 {
        return;
    }
    chunks.sort_unstable_by_key(|c| c.start);
    let mut out: Vec<Chunk> = Vec::new();
    for c in chunks.drain(..) {
        match out.last_mut() {
            Some(last) if c.start <= last.end.saturating_add(HTS_MIN_MARKER_DIST) => {
                if c.end > last.end {
                    last.end = c.end;
                }
            }
            _ => out.push(c),
        }
    }
    *chunks = out;
}

fn compress_binning(bins: &mut HashMap<u32, Vec<Chunk>>) {
    for chunks in bins.values_mut() {
        chunks.sort_unstable_by_key(|c| c.start);
    }

    for l in (1..=N_LVLS).rev() {
        let level_first = hts_bin_first(l);
        let level_last = hts_bin_first(l + 1);

        let candidates: Vec<u32> = bins
            .keys()
            .filter(|&&b| b >= level_first && b < level_last)
            .cloned()
            .collect();

        for b in candidates {
            let parent = hts_bin_parent(b);
            if !bins.contains_key(&parent) {
                continue;
            }
            let chunks = bins.get(&b).unwrap();
            if chunks.is_empty() {
                continue;
            }
            let first_start = chunks.iter().map(|c| c.start).min().unwrap();
            let last_end = chunks.iter().map(|c| c.end).max().unwrap();
            let span = (last_end >> 16).saturating_sub(first_start >> 16);
            if span < HTS_MIN_MARKER_DIST {
                let child_chunks = bins.remove(&b).unwrap();
                let parent_chunks = bins.get_mut(&parent).unwrap();
                parent_chunks.extend(child_chunks);
                parent_chunks.sort_unstable_by_key(|c| c.start);
            }
        }
    }

    for chunks in bins.values_mut() {
        merge_chunks_block_adjacent(chunks);
    }
}

// -----------------------------------------------------------------
// Public API
// -----------------------------------------------------------------

/// Build a CSI index for a BGZF-compressed GFF3 file.
///
/// Reads from `bgzf_input` (a BGZF-compressed byte stream) and writes the
/// binary `.csi` index to `csi_output`.
pub fn csi_index_gff<R: Read, W: Write>(bgzf_input: R, csi_output: W) -> io::Result<()> {
    let mut reader = BgzfReader::new(bgzf_input);

    let mut seqs: Vec<SeqIdx> = Vec::new();
    let mut seq_map: HashMap<String, usize> = HashMap::new();

    let mut line_buf = Vec::with_capacity(4096);

    loop {
        line_buf.clear();
        let (n, voff_start) = reader.read_line(&mut line_buf)?;
        if n == 0 {
            break;
        }

        let line = strip_newline(&line_buf);

        if line.is_empty() || line[0] == b'#' {
            continue;
        }

        let fields: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').collect();
        if fields.len() < 5 {
            continue;
        }

        let seqname = std::str::from_utf8(fields[0])
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 sequence name"))?
            .to_owned();

        let start_1: u64 = parse_u64(fields[3])?;
        let end_1: u64 = parse_u64(fields[4])?;

        // GFF3 columns are 1-based, inclusive ⟹ convert to 0-based half-open
        let beg = start_1.saturating_sub(1);
        let end = end_1;

        let voff_end = reader.virtual_offset();
        let bin = reg2bin(beg, end);

        let tid = match seq_map.get(&seqname) {
            Some(&id) => id,
            None => {
                let id = seqs.len();
                seqs.push(SeqIdx::new(seqname.clone()));
                seq_map.insert(seqname, id);
                id
            }
        };

        let chunk = Chunk {
            start: voff_start,
            end: voff_end,
        };
        seqs[tid].add_chunk(bin, chunk);
        seqs[tid].update_lidx(beg, end, voff_start);
    }

    // Windows with no feature take the next window's offset, the first feature after
    // them (htslib update_loff). A window's offset must never lie past a feature that
    // overlaps it: readers skip every chunk that ends before a bin's loff.
    for seq in &mut seqs {
        for l in (0..seq.lidx.len().saturating_sub(1)).rev() {
            if seq.lidx[l] == 0 {
                seq.lidx[l] = seq.lidx[l + 1];
            }
        }
    }

    // Apply compress_binning and inject pseudo-bin META_BIN per sequence.
    for seq in &mut seqs {
        compress_binning(&mut seq.bins);

        let min_voff = if seq.min_voff == u64::MAX {
            0
        } else {
            seq.min_voff
        };
        seq.bins.insert(
            META_BIN,
            vec![
                Chunk {
                    start: min_voff,
                    end: seq.max_voff,
                },
                Chunk {
                    start: seq.n_mapped,
                    end: 0,
                },
            ],
        );
    }

    // -----------------------------------------------------------------
    // Write the .csi binary format (all little-endian), BGZF-compressed
    // -----------------------------------------------------------------
    let mut w = BgzfWriter::new(csi_output);

    // Magic
    w.write_all(b"CSI\x01")?;

    // min_shift, n_lvls
    w.write_all(&(MIN_SHIFT as i32).to_le_bytes())?;
    w.write_all(&(N_LVLS as i32).to_le_bytes())?;

    // Build names buffer for meta section
    let mut names_buf: Vec<u8> = Vec::new();
    for seq in &seqs {
        names_buf.extend_from_slice(seq.name.as_bytes());
        names_buf.push(0);
    }
    let l_nm = names_buf.len() as u32;

    // l_meta = 7 u32 fields (28 bytes) + names blob
    let l_meta: u32 = 28 + l_nm;
    w.write_all(&l_meta.to_le_bytes())?;

    // Meta blob: preset, col_seq, col_beg, col_end, meta_char, line_skip, l_nm, names.
    w.write_all(&0u32.to_le_bytes())?; // preset = TBX_GENERIC
    w.write_all(&1u32.to_le_bytes())?; // col_seq = 1 (1-based)
    w.write_all(&4u32.to_le_bytes())?; // col_beg = 4 (1-based)
    w.write_all(&5u32.to_le_bytes())?; // col_end = 5 (1-based)
    w.write_all(&35u32.to_le_bytes())?; // meta_char = '#'
    w.write_all(&0u32.to_le_bytes())?; // line_skip = 0
    w.write_all(&l_nm.to_le_bytes())?; // l_nm
    w.write_all(&names_buf)?; // seq names (null-terminated, concatenated)

    // n_ref
    w.write_all(&(seqs.len() as i32).to_le_bytes())?;

    // Per-sequence index data
    for seq in &seqs {
        let mut bin_ids: Vec<u32> = seq.bins.keys().cloned().collect();
        bin_ids.sort_unstable();

        w.write_all(&(bin_ids.len() as i32).to_le_bytes())?;
        for bin in &bin_ids {
            let chunks = &seq.bins[bin];
            // The pseudo-bin holds statistics, not a range: htslib writes 0
            let loff = if *bin == META_BIN {
                0
            } else {
                compute_loff(*bin, &seq.lidx)
            };
            w.write_all(&bin.to_le_bytes())?;
            w.write_all(&loff.to_le_bytes())?;
            w.write_all(&(chunks.len() as i32).to_le_bytes())?;
            for chunk in chunks {
                w.write_all(&chunk.start.to_le_bytes())?;
                w.write_all(&chunk.end.to_le_bytes())?;
            }
        }
    }

    // n_no_coor = 0
    w.write_all(&0u64.to_le_bytes())?;
    w.finish()?;

    Ok(())
}

// -----------------------------------------------------------------
// Helpers
// -----------------------------------------------------------------

fn strip_newline(buf: &[u8]) -> &[u8] {
    let mut end = buf.len();
    while end > 0 && (buf[end - 1] == b'\n' || buf[end - 1] == b'\r') {
        end -= 1;
    }
    &buf[..end]
}

fn parse_u64(bytes: &[u8]) -> io::Result<u64> {
    let s = std::str::from_utf8(bytes)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF8 field"))?
        .trim();
    s.parse::<u64>().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("cannot parse integer: {}", s),
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::htslib::test_util::{block_offsets, gunzip};

    struct Bin {
        loff: u64,
        chunks: Vec<(u64, u64)>,
    }

    /// Parse a CSI as specified (all little-endian, inside BGZF).
    fn parse_csi(bgzf: &[u8]) -> (Vec<String>, Vec<HashMap<u32, Bin>>) {
        let data = gunzip(bgzf);
        let mut at = 0;
        let mut take = |n: usize| {
            at += n;
            &data[at - n..at]
        };
        let u32_ = |b: &[u8]| u32::from_le_bytes(b.try_into().unwrap());
        let u64_ = |b: &[u8]| u64::from_le_bytes(b.try_into().unwrap());
        assert_eq!(take(4), b"CSI\x01");
        assert_eq!((u32_(take(4)), u32_(take(4))), (14, 8)); // min_shift, depth
        let l_aux = u32_(take(4)) as usize;
        let aux = take(l_aux).to_vec();
        // tabix's GFF preset: generic format, columns 1 (sequence), 4 (start), 5 (end), '#'
        let fields: Vec<u32> = aux[..24].chunks(4).map(u32_).collect();
        assert_eq!(fields, [0, 1, 4, 5, b'#' as u32, 0]);
        let names = aux[28..]
            .split(|&b| b == 0)
            .filter(|n| !n.is_empty())
            .map(|n| String::from_utf8(n.to_vec()).unwrap())
            .collect();
        let n_ref = u32_(take(4));
        let refs = (0..n_ref)
            .map(|_| {
                let n_bin = u32_(take(4));
                (0..n_bin)
                    .map(|_| {
                        let bin = u32_(take(4));
                        let loff = u64_(take(8));
                        let n_chunk = u32_(take(4));
                        let chunks = (0..n_chunk)
                            .map(|_| (u64_(take(8)), u64_(take(8))))
                            .collect();
                        (bin, Bin { loff, chunks })
                    })
                    .collect()
            })
            .collect();
        (names, refs)
    }

    /// The CSI specification's reg2bins: every bin that can hold a feature overlapping [beg, end).
    fn spec_reg2bins(beg: u64, end: u64) -> Vec<u32> {
        let (mut bins, mut t, mut s) = (Vec::new(), 0u64, 14 + 8 * 3);
        for l in 0..=8u32 {
            bins.extend((t + (beg >> s)..=t + ((end - 1) >> s)).map(|b| b as u32));
            t += 1 << (3 * l);
            s -= 3;
        }
        bins
    }

    /// htslib's minimum offset for a query starting at `beg`: the loff of the bin covering `beg`,
    /// or of the nearest earlier sibling or ancestor present (hts_itr_query). Chunks ending at or
    /// before it are skipped. Bin arithmetic from the specification, not from the code under
    /// test: the leaves (level 8) start at (8^8 - 1) / 7, and a bin's parent is (bin - 1) / 8.
    fn min_offset(bins: &HashMap<u32, Bin>, beg: u64) -> u64 {
        let parent = |bin: u32| (bin - 1) >> 3;
        let mut bin = ((1u32 << 24) - 1) / 7 + (beg >> 14) as u32;
        while bin > 0 && !bins.contains_key(&bin) {
            let first_sibling = (parent(bin) << 3) + 1;
            bin = if bin > first_sibling {
                bin - 1
            } else {
                parent(bin)
            };
        }
        bins.get(&bin).map_or(0, |b| b.loff)
    }

    /// What the genome viewer does with the index: for every feature, a region query over its
    /// coordinates must return a chunk containing the feature's line.
    #[test]
    fn a_region_query_finds_every_feature() {
        // Dense genes, a 100 kb gene-free stretch, long genes that land in parent bins, and a
        // second contig whose first 50 kb have no genes. Over 200 kB, so several BGZF blocks.
        let mut features: Vec<(&str, u64, u64)> = Vec::new();
        for start in (1..300_000)
            .step_by(200)
            .chain((400_001..600_000).step_by(200))
        {
            features.push(("contigA", start, start + 149));
        }
        features.push(("contigA", 600_001, 640_000));
        for start in (50_001..200_000).step_by(200) {
            features.push(("contigB", start, start + 149));
        }
        let mut gff = b"##gff-version 3\n".to_vec();
        let mut line_offsets = Vec::new();
        for (i, (contig, start, end)) in features.iter().enumerate() {
            line_offsets.push(gff.len());
            gff.extend(
                format!("{contig}\tOrphos\tCDS\t{start}\t{end}\t1.0\t+\t0\tID={i};\n").as_bytes(),
            );
        }
        let bgzf = crate::htslib::bgzf_compress(&gff);
        let blocks = block_offsets(&bgzf);
        let (names, refs) = parse_csi(&crate::htslib::csi_index_gff(&bgzf));
        assert_eq!(names, ["contigA", "contigB"]);

        for ((contig, start, end), &offset) in features.iter().zip(&line_offsets) {
            let bins = &refs[names.iter().position(|n| n == contig).unwrap()];
            let voffset = ((blocks[offset / 65_280] as u64) << 16) | (offset % 65_280) as u64;
            let (beg, end) = (start - 1, *end);
            let min_off = min_offset(bins, beg);
            // htslib drops chunks ending before this bound, and JBrowse's reader
            // (@gmod/tabix) also starts reading the first chunk at it
            assert!(
                min_off <= voffset,
                "{contig}:{start}-{end}: loff lies past the feature's line"
            );
            let found = spec_reg2bins(beg, end)
                .iter()
                .filter_map(|bin| bins.get(bin))
                .flat_map(|bin| &bin.chunks)
                .any(|&(cbeg, cend)| cend > min_off && cbeg <= voffset && voffset < cend);
            assert!(
                found,
                "{contig}:{start}-{end} is not found by a region query"
            );
        }
    }
}
