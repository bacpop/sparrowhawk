use std::io::{Cursor, Write};
use std::sync::Arc;

use flate2::write::GzEncoder;
use flate2::Compression;
use js_sys::{Object, Reflect};
use wasm_bindgen::prelude::*;
use wasm_bindgen_file_reader::WebSysFile;

use deacon::minimizers::{Buffers, KmerHasher};
use deacon::{MinimizerSet, MinimizerVec, RapidHashSet};

mod fastx;
use fastx::{FastxRecords, OwnedRecord};

// Kept records are compressed in batches of about this many bytes, so uncompressed output never piles up.
const COMPRESS_BATCH_BYTES: usize = 8 * 1024 * 1024;

struct WasmIndexInner {
    minimizers: MinimizerSet,
    header: deacon::IndexHeader,
}

#[wasm_bindgen]
pub struct WasmIndex {
    inner: Arc<WasmIndexInner>,
}

#[wasm_bindgen]
impl WasmIndex {
    #[wasm_bindgen(constructor)]
    pub fn new(data: &[u8]) -> Result<WasmIndex, JsValue> {
        console_error_panic_hook::set_once();
        let mut cursor = Cursor::new(data);
        let (minimizers, header) = deacon::load_minimizers(&mut cursor)
            .map_err(|e| JsValue::from_str(&format!("Failed to load index: {}", e)))?;
        Ok(WasmIndex {
            inner: Arc::new(WasmIndexInner { minimizers, header }),
        })
    }

    pub fn info(&self) -> String {
        format!(
            "k={}, w={} ({} minimizers)",
            self.inner.header.kmer_length(),
            self.inner.header.window_size(),
            fmt_commas(self.inner.minimizers.len())
        )
    }
}

/// Decides which reads, or read pairs, a session keeps.
struct Classifier {
    index: Arc<WasmIndexInner>,
    deplete: bool,
    abs_threshold: usize,
    rel_threshold: f64,
    hasher: KmerHasher,
    buffers: Buffers,
    seen: MinimizerSet,
}

impl Classifier {
    fn new(index: &WasmIndex, deplete: bool, abs_threshold: usize, rel_threshold: f64) -> Self {
        let k = index.inner.header.kmer_length();
        let (buffers, seen) = if k <= 32 {
            (
                Buffers::new_u64(),
                MinimizerSet::U64(RapidHashSet::default()),
            )
        } else {
            (
                Buffers::new_u128(),
                MinimizerSet::U128(RapidHashSet::default()),
            )
        };
        Classifier {
            index: Arc::clone(&index.inner),
            deplete,
            abs_threshold,
            rel_threshold,
            hasher: KmerHasher::new(k as usize),
            buffers,
            seen,
        }
    }

    /// Whether to keep a read, or a pair given as its two mates. The distinct index minimizers the
    /// mates share with the index, counted over both together, must reach the larger of the absolute
    /// threshold and the relative one times their minimizers (at least one) to classify them as host.
    /// Mates shorter than k have no minimizers; with no mate long enough, the read or pair cannot be
    /// classified, and is kept only when depleting.
    fn keep(&mut self, mates: &[&[u8]]) -> bool {
        let k = self.index.header.kmer_length();
        let w = self.index.header.window_size();
        clear_minimizer_set(&mut self.seen);
        let mut num_minimizers = 0;
        let mut classifiable = false;
        for &seq in mates {
            if seq.len() < k as usize {
                continue;
            }
            classifiable = true;
            deacon::minimizers::fill_minimizers(seq, &self.hasher, k, w, 0.0, &mut self.buffers);
            num_minimizers += self.buffers.minimizers.len();
            insert_hits(
                &self.buffers.minimizers,
                &self.index.minimizers,
                &mut self.seen,
            );
        }
        if !classifiable {
            return self.deplete;
        }
        let hit_count = self.seen.len();
        let rel_required = if num_minimizers == 0 {
            0
        } else {
            ((self.rel_threshold * num_minimizers as f64).round() as usize).max(1)
        };
        let required = self.abs_threshold.max(rel_required);
        if self.deplete {
            hit_count < required
        } else {
            hit_count >= required
        }
    }
}

/// One input file being read, and the gzipped output of its kept records.
struct Mate {
    name: String,
    records: FastxRecords,
    raw: Vec<u8>,
    encoder: GzEncoder<Vec<u8>>,
}

impl Mate {
    fn open(file: web_sys::File) -> Result<Self, JsValue> {
        let name = file.name();
        let records =
            FastxRecords::open(WebSysFile::new(file)).map_err(|error| file_error(&name, error))?;
        Ok(Mate {
            name,
            records,
            raw: Vec::new(),
            encoder: GzEncoder::new(Vec::new(), Compression::new(2)),
        })
    }

    fn next_record(&mut self) -> Result<Option<OwnedRecord>, JsValue> {
        self.records
            .next()
            .transpose()
            .map_err(|error| file_error(&self.name, error))
    }

    /// Writes a kept record, compressing the pending output once it is large enough.
    fn write(&mut self, record: &OwnedRecord) -> Result<(), JsValue> {
        write_record(
            &mut self.raw,
            &record.header,
            &record.seq,
            record.qual.as_deref(),
        )
        .map_err(|error| file_error(&self.name, error))?;
        if self.raw.len() >= COMPRESS_BATCH_BYTES {
            self.encoder
                .write_all(&self.raw)
                .map_err(|error| file_error(&self.name, error))?;
            self.raw.clear();
        }
        Ok(())
    }

    /// The whole gzipped output.
    fn finish(mut self) -> Result<Vec<u8>, JsValue> {
        self.encoder
            .write_all(&self.raw)
            .map_err(|error| file_error(&self.name, error))?;
        self.encoder
            .finish()
            .map_err(|error| file_error(&self.name, error))
    }
}

/// Filters one sample: a file, or an R1/R2 pair.
#[wasm_bindgen]
pub struct WasmFilterSession {
    classifier: Classifier,
    stats: FilterStats,
    outputs: [Vec<u8>; 2],
    fastq: bool,
}

#[wasm_bindgen]
impl WasmFilterSession {
    #[wasm_bindgen(constructor)]
    pub fn new(
        index: &WasmIndex,
        deplete: bool,
        abs_threshold: usize,
        rel_threshold: f64,
    ) -> WasmFilterSession {
        WasmFilterSession {
            classifier: Classifier::new(index, deplete, abs_threshold, rel_threshold),
            stats: FilterStats::default(),
            outputs: [Vec::new(), Vec::new()],
            fastq: true,
        }
    }

    /// Filters one file, or an R1/R2 pair pair by pair, so both outputs keep the same pairs. The files
    /// are read as the assembler and sketchlib read them (see `fastx`). Fails if the two files differ
    /// in format or in their number of records.
    pub fn filter(
        &mut self,
        file1: web_sys::File,
        file2: Option<web_sys::File>,
    ) -> Result<(), JsValue> {
        let mut mates = std::iter::once(file1)
            .chain(file2)
            .map(Mate::open)
            .collect::<Result<Vec<_>, _>>()?;
        self.fastq = mates[0].records.is_fastq();
        if mates
            .iter()
            .any(|mate| mate.records.is_fastq() != self.fastq)
        {
            return Err(JsValue::from_str(
                "The two files of the pair must both be FASTQ, or both FASTA",
            ));
        }
        loop {
            let next = mates
                .iter_mut()
                .map(Mate::next_record)
                .collect::<Result<Vec<_>, _>>()?;
            let records: Vec<OwnedRecord> = match next.iter().filter(|r| r.is_some()).count() {
                0 => break,
                n if n == next.len() => next.into_iter().flatten().collect(),
                _ => {
                    return Err(JsValue::from_str(
                        "The two files of the pair hold different numbers of reads",
                    ))
                }
            };
            records
                .iter()
                .for_each(|record| self.stats.read_in(&record.seq));
            let seqs: Vec<&[u8]> = records.iter().map(|record| record.seq.as_slice()).collect();
            if self.classifier.keep(&seqs) {
                for (mate, record) in mates.iter_mut().zip(&records) {
                    self.stats.read_out(&record.seq);
                    mate.write(record)?;
                }
            }
        }
        for (output, mate) in self.outputs.iter_mut().zip(mates) {
            *output = mate.finish()?;
        }
        Ok(())
    }

    /// The gzipped output of the first file (R1), handed over once.
    pub fn take_output1(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.outputs[0])
    }

    /// The gzipped output of the second file (R2), handed over once; empty for a single file.
    pub fn take_output2(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.outputs[1])
    }

    /// Whether the input, and so the output, is FASTQ rather than FASTA.
    pub fn is_fastq(&self) -> bool {
        self.fastq
    }

    /// Reads (not pairs) in and out, over both files.
    pub fn stats(&self) -> Result<JsValue, JsValue> {
        self.stats.to_js()
    }
}

#[derive(Default)]
struct FilterStats {
    reads_in: u64,
    reads_out: u64,
    bases_in: u64,
    bases_out: u64,
}

impl FilterStats {
    fn read_in(&mut self, seq: &[u8]) {
        self.reads_in += 1;
        self.bases_in += seq.len() as u64;
    }

    fn read_out(&mut self, seq: &[u8]) {
        self.reads_out += 1;
        self.bases_out += seq.len() as u64;
    }

    fn to_js(&self) -> Result<JsValue, JsValue> {
        let stats_obj = Object::new();
        set_field(&stats_obj, "readsIn", self.reads_in)?;
        set_field(&stats_obj, "readsOut", self.reads_out)?;
        set_field(&stats_obj, "basesIn", self.bases_in)?;
        set_field(&stats_obj, "basesOut", self.bases_out)?;
        Ok(stats_obj.into())
    }
}

fn file_error(name: &str, error: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&format!("{name}: {error}"))
}

fn fmt_commas(n: usize) -> String {
    let s = n.to_string();
    let mut result = String::with_capacity(s.len() + s.len() / 3);
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            result.push(',');
        }
        result.push(c);
    }
    result
}

fn set_field(obj: &Object, key: &str, value: u64) -> Result<(), JsValue> {
    Reflect::set(obj, &key.into(), &JsValue::from_f64(value as f64))?;
    Ok(())
}

fn clear_minimizer_set(set: &mut MinimizerSet) {
    match set {
        MinimizerSet::U64(set) => set.clear(),
        MinimizerSet::U128(set) => set.clear(),
    }
}

/// Adds to `seen` the `minimizers` that are in the index `set`.
fn insert_hits(minimizers: &MinimizerVec, set: &MinimizerSet, seen: &mut MinimizerSet) {
    match (minimizers, set, seen) {
        (MinimizerVec::U64(vec), MinimizerSet::U64(s), MinimizerSet::U64(seen)) => {
            seen.extend(vec.iter().filter(|m| s.contains(m)));
        }
        (MinimizerVec::U128(vec), MinimizerSet::U128(s), MinimizerSet::U128(seen)) => {
            seen.extend(vec.iter().filter(|m| s.contains(m)));
        }
        _ => {}
    }
}

fn write_record(
    output: &mut impl Write,
    header: &[u8],
    seq: &[u8],
    qual: Option<&[u8]>,
) -> std::io::Result<()> {
    if let Some(qual) = qual {
        output.write_all(b"@")?;
        output.write_all(header)?;
        output.write_all(b"\n")?;
        output.write_all(seq)?;
        output.write_all(b"\n+\n")?;
        output.write_all(qual)?;
        output.write_all(b"\n")?;
    } else {
        output.write_all(b">")?;
        output.write_all(header)?;
        output.write_all(b"\n")?;
        output.write_all(seq)?;
        output.write_all(b"\n")?;
    }
    Ok(())
}
