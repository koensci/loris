//! Decoupled `keep_qual`-only streaming FASTQ reader (plain, `.fastq.gz`, multi-member bgzip,
//! stdin (`-`), Unix FIFOs, and interleaved paired-end streams) using SIMD `memchr` in-slice
//! 4-line scanning and shared `offsets` between `seqs` and `quals`.
//!
//! By skipping `@header` bytes completely and sizing chunks to `DEFAULT_CHUNK_SIZE = 4,096`
//! with bounded pool capacity (`n_threads + 6`), 2×150 bp paired-end streaming holds `< 50 MB`
//! of in-flight FASTQ buffers (vs ~360 MB when coupling read IDs and 72 × 16,384-read waves).

use crate::error::{LorisError, Result};
use flate2::bufread::MultiGzDecoder;
use memchr::memchr;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Condvar, Mutex};

struct QueueInner<T> {
    items: VecDeque<T>,
    closed: bool,
}

/// Bounded MPMC work queue backed by `Mutex<VecDeque<T>> + Condvar`.
///
/// Unlike `Mutex<mpsc::Receiver<T>>`, sleeping consumers atomically release the mutex inside
/// `Condvar::wait`, eliminating lock convoys when many workers wait on a producer.
pub(crate) struct BoundedWorkQueue<T> {
    inner: Mutex<QueueInner<T>>,
    not_empty: Condvar,
    not_full: Condvar,
    cap: usize,
}

impl<T> BoundedWorkQueue<T> {
    pub(crate) fn new(cap: usize) -> Self {
        let cap = cap.max(1);
        Self {
            inner: Mutex::new(QueueInner {
                items: VecDeque::with_capacity(cap),
                closed: false,
            }),
            not_empty: Condvar::new(),
            not_full: Condvar::new(),
            cap,
        }
    }

    /// Block until space is available and push `item`. Returns `false` if closed.
    pub(crate) fn push(&self, item: T) -> bool {
        let mut g = self.inner.lock().unwrap();
        while !g.closed && g.items.len() >= self.cap {
            g = self.not_full.wait(g).unwrap();
        }
        if g.closed {
            return false;
        }
        g.items.push_back(item);
        self.not_empty.notify_one();
        true
    }

    /// Non-blocking push for recycling free buffers. Returns `false` if full or closed.
    pub(crate) fn try_push(&self, item: T) -> bool {
        let mut g = self.inner.lock().unwrap();
        if g.closed || g.items.len() >= self.cap {
            return false;
        }
        g.items.push_back(item);
        self.not_empty.notify_one();
        true
    }

    /// Block until an item is available, returning `None` once closed and drained.
    pub(crate) fn pop(&self) -> Option<T> {
        let mut g = self.inner.lock().unwrap();
        while g.items.is_empty() && !g.closed {
            g = self.not_empty.wait(g).unwrap();
        }
        let item = g.items.pop_front();
        if item.is_some() {
            self.not_full.notify_one();
        }
        item
    }

    /// Close the queue and wake all waiting producers and consumers.
    pub(crate) fn close(&self) {
        let mut g = self.inner.lock().unwrap();
        g.closed = true;
        self.not_empty.notify_all();
        self.not_full.notify_all();
    }
}

/// Default records per chunk (4,096 pairs × ~300 B × 2 mates ≈ 2.45 MB/chunk pair).
pub const DEFAULT_CHUNK_SIZE: usize = 4_096;

/// Single-layer 2 MB streaming buffer size.
const STREAM_BUF_BYTES: usize = 2 * 1024 * 1024;

/// Recommended bounded chunk pool capacity (`n_threads + 6`) to keep FASTQ RSS under ~50–70 MB.
#[inline]
pub fn recommended_pool_capacity(n_threads: usize) -> usize {
    n_threads.max(1) + 6
}

/// Flat-buffer FASTQ chunk storing ONLY sequences and Phred qualities (zero read-ID allocations),
/// sharing a single `offsets` vector because `seq.len() == qual.len()` for every record.
#[derive(Clone, Debug)]
pub struct QualFastqChunk {
    pub seqs: Vec<u8>,
    pub quals: Vec<u8>,
    pub offsets: Vec<u32>,
}

impl QualFastqChunk {
    pub fn with_capacity(max_records: usize) -> Self {
        let mut offsets = Vec::with_capacity(max_records + 1);
        offsets.push(0);
        Self {
            seqs: Vec::with_capacity(max_records * 152),
            quals: Vec::with_capacity(max_records * 152),
            offsets,
        }
    }

    /// Clear logical lengths while preserving heap capacity for zero-page-fault recycling.
    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.seqs.clear();
        self.quals.clear();
        self.offsets.clear();
        self.offsets.push(0);
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.seqs[s..e]
    }

    #[inline]
    pub fn qual(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.quals[s..e]
    }
}

#[inline]
fn strip_cr(slice: &[u8]) -> &[u8] {
    if slice.last() == Some(&b'\r') {
        &slice[..slice.len() - 1]
    } else {
        slice
    }
}

fn open_raw_stream(path: &Path, force_gz: bool) -> Result<BufReader<Box<dyn Read + Send>>> {
    let mut reader: Box<dyn Read + Send> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        let mut f = File::open(path).map_err(|source| LorisError::IoPath {
            path: path.to_path_buf(),
            source,
        })?;
        let mut magic = [0u8; 2];
        let mut n = 0usize;
        while n < magic.len() {
            match f.read(&mut magic[n..]) {
                Ok(0) => break,
                Ok(r) => n += r,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => {
                    return Err(LorisError::IoPath {
                        path: path.to_path_buf(),
                        source: e,
                    });
                }
            }
        }
        let seekable = f.seek(SeekFrom::Start(0)).is_ok();
        let is_gz = force_gz || (n == 2 && magic == [0x1F, 0x8B]);

        return if is_gz {
            if seekable {
                let dec = MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, f));
                Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(dec)))
            } else {
                let chained = io::Cursor::new(magic[..n].to_vec()).chain(f);
                let dec = MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, chained));
                Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(dec)))
            }
        } else if seekable {
            Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(f)))
        } else {
            let chained = io::Cursor::new(magic[..n].to_vec()).chain(f);
            Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(chained)))
        };
    };

    // Non-seekable stdin (`-`): peek 2 magic bytes for gzip auto-detection and chain them back.
    let mut magic = [0u8; 2];
    let mut n = 0usize;
    while n < magic.len() {
        match reader.read(&mut magic[n..]) {
            Ok(0) => break,
            Ok(r) => n += r,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => {
                return Err(LorisError::IoPath {
                    path: path.to_path_buf(),
                    source: e,
                });
            }
        }
    }
    let is_gz = force_gz || (n == 2 && magic == [0x1F, 0x8B]);
    let chained = io::Cursor::new(magic[..n].to_vec()).chain(reader);
    if is_gz {
        let dec = MultiGzDecoder::new(BufReader::with_capacity(512 * 1024, chained));
        Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(dec)))
    } else {
        Ok(BufReader::with_capacity(STREAM_BUF_BYTES, Box::new(chained)))
    }
}

/// Parse a single path or comma-separated multi-lane FASTQ path list
/// (e.g., `L1_R1.fq.gz,L2_R1.fq.gz`). If `path` literally exists on disk (even if its filename
/// contains a comma), it is kept as a single path.
pub fn parse_fastq_path_list(path: &Path) -> Result<Vec<PathBuf>> {
    if path == Path::new("-") || path.exists() {
        return Ok(vec![path.to_path_buf()]);
    }
    let Some(raw) = path.to_str() else {
        return Ok(vec![path.to_path_buf()]);
    };
    if !raw.contains(',') {
        return Ok(vec![path.to_path_buf()]);
    }
    let mut out = Vec::new();
    for seg in raw.split(',') {
        let trimmed = seg.trim();
        if trimmed.is_empty() {
            return Err(LorisError::InvalidParam(format!(
                "empty path segment in comma-separated FASTQ list: '{raw}'"
            )));
        }
        if trimmed == "-" {
            return Err(LorisError::InvalidParam(format!(
                "cannot mix stdin ('-') with multiple comma-separated FASTQ paths: '{raw}'"
            )));
        }
        out.push(PathBuf::from(trimmed));
    }
    Ok(out)
}

/// Zero-ID, quality-preserving streaming FASTQ reader (supports single paths, comma-separated
/// multi-lane lists, stdin `-`, plain text, and multi-member `.fastq.gz`).
pub struct QualFastqReader {
    buf: BufReader<Box<dyn Read + Send>>,
    remaining: VecDeque<PathBuf>,
    force_gz: bool,
}

impl QualFastqReader {
    fn open_single(path: &Path, force_gz: bool) -> Result<Self> {
        Ok(Self {
            buf: open_raw_stream(path, force_gz)?,
            remaining: VecDeque::new(),
            force_gz,
        })
    }

    pub fn open(path: &Path, force_gz: bool) -> Result<Self> {
        let mut paths = VecDeque::from(parse_fastq_path_list(path)?);
        let first = paths.pop_front().ok_or_else(|| {
            LorisError::InvalidParam("empty FASTQ path list".into())
        })?;
        Ok(Self {
            buf: open_raw_stream(&first, force_gz)?,
            remaining: paths,
            force_gz,
        })
    }

    fn advance_next_stream(&mut self) -> Result<bool> {
        if let Some(next_path) = self.remaining.pop_front() {
            self.buf = open_raw_stream(&next_path, self.force_gz)?;
            Ok(true)
        } else {
            Ok(false)
        }
    }

    #[inline]
    fn skip_line(&mut self) -> Result<Option<(usize, u8)>> {
        let mut total = 0usize;
        let mut first = 0u8;
        let mut saw_any = false;
        let mut last_was_cr = false;
        loop {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                if !saw_any {
                    return Ok(None);
                }
                if last_was_cr {
                    total = total.saturating_sub(1);
                }
                return Ok(Some((total, first)));
            }
            if !saw_any {
                first = avail[0];
                saw_any = true;
            }
            if let Some(pos) = memchr(b'\n', avail) {
                let mut line_len = pos;
                if line_len > 0 && avail[line_len - 1] == b'\r' {
                    line_len -= 1;
                } else if line_len == 0 && last_was_cr {
                    total = total.saturating_sub(1);
                }
                total += line_len;
                self.buf.consume(pos + 1);
                return Ok(Some((total, first)));
            }
            let len = avail.len();
            last_was_cr = avail[len - 1] == b'\r';
            total += len;
            self.buf.consume(len);
        }
    }

    #[inline]
    fn append_line(&mut self, dst: &mut Vec<u8>) -> Result<Option<usize>> {
        let start = dst.len();
        let mut saw_any = false;
        loop {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                if !saw_any {
                    return Ok(None);
                }
                if dst.len() > start && dst[dst.len() - 1] == b'\r' {
                    dst.pop();
                }
                return Ok(Some(dst.len() - start));
            }
            saw_any = true;
            if let Some(pos) = memchr(b'\n', avail) {
                dst.extend_from_slice(&avail[..pos]);
                if dst.len() > start && dst[dst.len() - 1] == b'\r' {
                    dst.pop();
                }
                self.buf.consume(pos + 1);
                return Ok(Some(dst.len() - start));
            }
            dst.extend_from_slice(avail);
            let len = avail.len();
            self.buf.consume(len);
        }
    }

    /// Fallback for a single FASTQ record straddling the 2 MB `BufReader` boundary or EOF.
    fn read_one_slow(&mut self, chunk: &mut QualFastqChunk) -> Result<bool> {
        let (hdr_len, first) = loop {
            let Some((l, b0)) = self.skip_line()? else {
                return Ok(false);
            };
            if l > 0 {
                break (l, b0);
            }
        };
        if hdr_len == 0 || first != b'@' {
            return Err(LorisError::Parse(
                "FASTQ parse error: expected '@' header line".into(),
            ));
        }

        let Some(seq_len) = self.append_line(&mut chunk.seqs)? else {
            return Err(LorisError::Parse(
                "FASTQ parse error: truncated record before sequence line".into(),
            ));
        };

        let Some((plus_len, plus_first)) = self.skip_line()? else {
            return Err(LorisError::Parse(
                "FASTQ parse error: truncated record before '+' line".into(),
            ));
        };
        if plus_len == 0 || plus_first != b'+' {
            return Err(LorisError::Parse(
                "FASTQ parse error: expected '+' separator line".into(),
            ));
        }

        let Some(qual_len) = self.append_line(&mut chunk.quals)? else {
            return Err(LorisError::Parse(
                "FASTQ parse error: truncated record before quality line".into(),
            ));
        };
        if qual_len != seq_len {
            return Err(LorisError::Parse(format!(
                "FASTQ parse error: sequence length ({seq_len}) != quality length ({qual_len})"
            )));
        }
        chunk.offsets.push(chunk.seqs.len() as u32);
        Ok(true)
    }

    /// Fill `chunk` with up to `max_records` FASTQ records (reusing existing capacity).
    pub fn fill_chunk(&mut self, chunk: &mut QualFastqChunk, max_records: usize) -> Result<()> {
        chunk.clear_for_reuse();
        while chunk.len() < max_records {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                if self.advance_next_stream()? {
                    continue;
                }
                break;
            }
            let mut pos = 0usize;
            let len = avail.len();

            while chunk.len() < max_records && pos < len {
                // Skip leading blank lines
                while pos < len && (avail[pos] == b'\n' || avail[pos] == b'\r') {
                    pos += 1;
                }
                if pos >= len {
                    break;
                }
                let rec_start = pos;

                // Line 1: @header (skip completely without copying!)
                let Some(nl1_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                if avail[pos] != b'@' {
                    return Err(LorisError::Parse(
                        "FASTQ parse error: expected '@' header line".into(),
                    ));
                }
                pos += nl1_rel + 1;

                // Line 2: sequence
                let Some(nl2_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                let seq = strip_cr(&avail[pos..pos + nl2_rel]);
                pos += nl2_rel + 1;

                // Line 3: '+' separator
                let Some(nl3_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                if nl3_rel == 0 || avail[pos] != b'+' {
                    return Err(LorisError::Parse(
                        "FASTQ parse error: expected '+' separator line".into(),
                    ));
                }
                pos += nl3_rel + 1;

                // Line 4: quality
                let Some(nl4_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                let qual = strip_cr(&avail[pos..pos + nl4_rel]);
                pos += nl4_rel + 1;

                if qual.len() != seq.len() {
                    return Err(LorisError::Parse(format!(
                        "FASTQ parse error: sequence length ({}) != quality length ({})",
                        seq.len(),
                        qual.len()
                    )));
                }

                chunk.seqs.extend_from_slice(seq);
                chunk.quals.extend_from_slice(qual);
                chunk.offsets.push(chunk.seqs.len() as u32);
            }

            if pos > 0 {
                self.buf.consume(pos);
            }
            if chunk.len() < max_records && pos < len && !self.read_one_slow(chunk)? {
                break;
            }
        }
        Ok(())
    }

    /// Fill `(c1, c2)` with up to `max_pairs` interleaved paired-end FASTQ records
    /// (`R1, R2, R1, R2, ...`), reusing existing chunk capacities.
    pub fn fill_interleaved_chunks(
        &mut self,
        c1: &mut QualFastqChunk,
        c2: &mut QualFastqChunk,
        max_pairs: usize,
    ) -> Result<()> {
        c1.clear_for_reuse();
        c2.clear_for_reuse();
        let mut next_is_r2 = false;

        while c2.len() < max_pairs {
            let avail = self.buf.fill_buf()?;
            if avail.is_empty() {
                if next_is_r2 {
                    return Err(LorisError::Parse(format!(
                        "interleaved FASTQ ended with unpaired trailing record (R1={}, R2={})",
                        c1.len(),
                        c2.len()
                    )));
                }
                if self.advance_next_stream()? {
                    continue;
                }
                break;
            }
            let mut pos = 0usize;
            let len = avail.len();

            while c2.len() < max_pairs && pos < len {
                // Skip leading blank lines
                while pos < len && (avail[pos] == b'\n' || avail[pos] == b'\r') {
                    pos += 1;
                }
                if pos >= len {
                    break;
                }
                let rec_start = pos;

                // Line 1: @header (skip completely without copying!)
                let Some(nl1_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                if avail[pos] != b'@' {
                    return Err(LorisError::Parse(
                        "FASTQ parse error: expected '@' header line".into(),
                    ));
                }
                pos += nl1_rel + 1;

                // Line 2: sequence
                let Some(nl2_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                let seq = strip_cr(&avail[pos..pos + nl2_rel]);
                pos += nl2_rel + 1;

                // Line 3: '+' separator
                let Some(nl3_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                if nl3_rel == 0 || avail[pos] != b'+' {
                    return Err(LorisError::Parse(
                        "FASTQ parse error: expected '+' separator line".into(),
                    ));
                }
                pos += nl3_rel + 1;

                // Line 4: quality
                let Some(nl4_rel) = memchr(b'\n', &avail[pos..]) else {
                    pos = rec_start;
                    break;
                };
                let qual = strip_cr(&avail[pos..pos + nl4_rel]);
                pos += nl4_rel + 1;

                if qual.len() != seq.len() {
                    return Err(LorisError::Parse(format!(
                        "FASTQ parse error: sequence length ({}) != quality length ({})",
                        seq.len(),
                        qual.len()
                    )));
                }

                let dst = if next_is_r2 { &mut *c2 } else { &mut *c1 };
                dst.seqs.extend_from_slice(seq);
                dst.quals.extend_from_slice(qual);
                dst.offsets.push(dst.seqs.len() as u32);
                next_is_r2 = !next_is_r2;
            }

            if pos > 0 {
                self.buf.consume(pos);
            }
            if c2.len() < max_pairs && pos < len {
                let dst = if next_is_r2 { &mut *c2 } else { &mut *c1 };
                if !self.read_one_slow(dst)? {
                    break;
                }
                next_is_r2 = !next_is_r2;
            }
        }

        if c1.len() != c2.len() {
            return Err(LorisError::Parse(format!(
                "interleaved FASTQ ended with unpaired trailing record (R1={}, R2={})",
                c1.len(),
                c2.len()
            )));
        }
        Ok(())
    }
}

enum PairedSource {
    Separate {
        r1: QualFastqReader,
        r2: QualFastqReader,
        remaining_pairs: VecDeque<(PathBuf, PathBuf)>,
        force_gz: bool,
    },
    Interleaved {
        reader: QualFastqReader,
    },
}

/// Synchronized paired-end `keep_qual`-only streaming FASTQ reader supporting either separate
/// R1/R2 files (including comma-separated multi-lane pairs) or a single interleaved paired-end
/// FASTQ stream (including stdin `-` and comma-separated multi-lane interleaved files).
pub struct PairedQualFastqReader {
    source: PairedSource,
}

impl PairedQualFastqReader {
    pub fn open(r1_path: &Path, r2_path: &Path, force_gz: bool) -> Result<Self> {
        let r1_list = parse_fastq_path_list(r1_path)?;
        let r2_list = parse_fastq_path_list(r2_path)?;
        if r1_list.len() != r2_list.len() {
            return Err(LorisError::InvalidParam(format!(
                "mismatched number of comma-separated FASTQ inputs (R1={}, R2={})",
                r1_list.len(),
                r2_list.len()
            )));
        }
        let mut pairs: VecDeque<(PathBuf, PathBuf)> =
            r1_list.into_iter().zip(r2_list).collect();
        let (first_r1, first_r2) = pairs.pop_front().ok_or_else(|| {
            LorisError::InvalidParam("empty paired FASTQ path list".into())
        })?;
        Ok(Self {
            source: PairedSource::Separate {
                r1: QualFastqReader::open_single(&first_r1, force_gz)?,
                r2: QualFastqReader::open_single(&first_r2, force_gz)?,
                remaining_pairs: pairs,
                force_gz,
            },
        })
    }

    pub fn open_interleaved(path: &Path, force_gz: bool) -> Result<Self> {
        Ok(Self {
            source: PairedSource::Interleaved {
                reader: QualFastqReader::open(path, force_gz)?,
            },
        })
    }

    pub fn fill_chunks(
        &mut self,
        c1: &mut QualFastqChunk,
        c2: &mut QualFastqChunk,
        max_pairs: usize,
    ) -> Result<()> {
        match &mut self.source {
            PairedSource::Separate {
                r1,
                r2,
                remaining_pairs,
                force_gz,
            } => loop {
                r1.fill_chunk(c1, max_pairs)?;
                r2.fill_chunk(c2, max_pairs)?;
                if c1.len() != c2.len() {
                    return Err(LorisError::Parse(format!(
                        "paired FASTQ files have different read counts in chunk (R1={}, R2={})",
                        c1.len(),
                        c2.len()
                    )));
                }
                if !c1.is_empty() {
                    return Ok(());
                }
                if let Some((next_r1, next_r2)) = remaining_pairs.pop_front() {
                    *r1 = QualFastqReader::open_single(&next_r1, *force_gz)?;
                    *r2 = QualFastqReader::open_single(&next_r2, *force_gz)?;
                    continue;
                }
                return Ok(());
            },
            PairedSource::Interleaved { reader } => {
                reader.fill_interleaved_chunks(c1, c2, max_pairs)
            }
        }
    }

    /// Stream paired-end chunks from `free_q` into `filled_q` with sequential `0..N` chunk indices.
    ///
    /// For `PairedSource::Separate`, decompresses and parses `R1` and `R2` concurrently on two
    /// threads while preserving strict lockstep per-lane boundaries and read-count checks (100%
    /// bit-identical to serial `fill_chunks`). Always closes `filled_q` before returning.
    pub(crate) fn stream_into_queue(
        self,
        max_pairs: usize,
        free_q: &BoundedWorkQueue<(QualFastqChunk, QualFastqChunk)>,
        filled_q: &BoundedWorkQueue<Result<(usize, (QualFastqChunk, QualFastqChunk))>>,
    ) {
        match self.source {
            PairedSource::Separate {
                mut r1,
                mut r2,
                mut remaining_pairs,
                force_gz,
            } => {
                enum R2Cmd {
                    Fill(QualFastqChunk),
                    OpenNext(PathBuf),
                }
                enum R2Resp {
                    Filled(QualFastqChunk, Result<()>),
                    Opened(Result<()>),
                }

                let (cmd_tx, cmd_rx) = mpsc::sync_channel::<R2Cmd>(1);
                let (resp_tx, resp_rx) = mpsc::sync_channel::<R2Resp>(1);

                std::thread::scope(|scope| {
                    let r2_worker = scope.spawn(move || {
                        while let Ok(cmd) = cmd_rx.recv() {
                            match cmd {
                                R2Cmd::Fill(mut c2) => {
                                    let res = r2.fill_chunk(&mut c2, max_pairs);
                                    if resp_tx.send(R2Resp::Filled(c2, res)).is_err() {
                                        break;
                                    }
                                }
                                R2Cmd::OpenNext(path) => {
                                    let res = QualFastqReader::open_single(&path, force_gz)
                                        .map(|next| r2 = next);
                                    if resp_tx.send(R2Resp::Opened(res)).is_err() {
                                        break;
                                    }
                                }
                            }
                        }
                    });

                    let mut next_idx: usize = 0;
                    'outer: while let Some((mut c1, mut c2)) = free_q.pop() {
                        loop {
                            if cmd_tx.send(R2Cmd::Fill(c2)).is_err() {
                                break 'outer;
                            }
                            let res1 = r1.fill_chunk(&mut c1, max_pairs);
                            let (c2_back, res2) = match resp_rx.recv() {
                                Ok(R2Resp::Filled(chunk, res)) => (chunk, res),
                                _ => break 'outer,
                            };
                            c2 = c2_back;

                            if let Err(e) = res1 {
                                let _ = filled_q.push(Err(e));
                                break 'outer;
                            }
                            if let Err(e) = res2 {
                                let _ = filled_q.push(Err(e));
                                break 'outer;
                            }
                            if c1.len() != c2.len() {
                                let _ = filled_q.push(Err(LorisError::Parse(format!(
                                    "paired FASTQ files have different read counts in chunk (R1={}, R2={})",
                                    c1.len(),
                                    c2.len()
                                ))));
                                break 'outer;
                            }
                            if !c1.is_empty() {
                                let idx_c = next_idx;
                                next_idx += 1;
                                if !filled_q.push(Ok((idx_c, (c1, c2)))) {
                                    break 'outer;
                                }
                                break;
                            }
                            if let Some((next_r1, next_r2)) = remaining_pairs.pop_front() {
                                if cmd_tx.send(R2Cmd::OpenNext(next_r2)).is_err() {
                                    break 'outer;
                                }
                                let open1 = QualFastqReader::open_single(&next_r1, force_gz);
                                let open2 = match resp_rx.recv() {
                                    Ok(R2Resp::Opened(res)) => res,
                                    _ => break 'outer,
                                };
                                match open1 {
                                    Ok(next) => r1 = next,
                                    Err(e) => {
                                        let _ = filled_q.push(Err(e));
                                        break 'outer;
                                    }
                                }
                                if let Err(e) = open2 {
                                    let _ = filled_q.push(Err(e));
                                    break 'outer;
                                }
                                continue;
                            }
                            break 'outer;
                        }
                    }

                    drop(cmd_tx);
                    drop(resp_rx);
                    if let Err(payload) = r2_worker.join() {
                        std::panic::resume_unwind(payload);
                    }
                });
            }
            PairedSource::Interleaved { mut reader } => {
                let mut next_idx: usize = 0;
                while let Some((mut c1, mut c2)) = free_q.pop() {
                    match reader.fill_interleaved_chunks(&mut c1, &mut c2, max_pairs) {
                        Ok(()) => {
                            if c1.is_empty() {
                                break;
                            }
                            let idx_c = next_idx;
                            next_idx += 1;
                            if !filled_q.push(Ok((idx_c, (c1, c2)))) {
                                break;
                            }
                        }
                        Err(e) => {
                            let _ = filled_q.push(Err(e));
                            break;
                        }
                    }
                }
            }
        }
        filled_q.close();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;
    use tempfile::tempdir;

    #[test]
    fn interleaved_plain_and_gz_match_separate_across_chunks() {
        let dir = tempdir().unwrap();
        let r1_path = dir.path().join("r1.fastq");
        let r2_path = dir.path().join("r2.fastq");
        let inter_path = dir.path().join("inter.fastq");
        let inter_gz_path = dir.path().join("inter.fastq.gz");

        let mut r1_bytes = Vec::new();
        let mut r2_bytes = Vec::new();
        let mut inter_bytes = Vec::new();
        for i in 0..15usize {
            let s1 = format!("ACGTACGTACGT{:04}", i).replace(|c: char| !matches!(c, 'A' | 'C' | 'G' | 'T'), "A");
            let q1 = "I".repeat(s1.len());
            let s2 = format!("TGCATGCATGCA{:04}", i).replace(|c: char| !matches!(c, 'A' | 'C' | 'G' | 'T'), "C");
            let q2 = "H".repeat(s2.len());
            let rec1 = format!("@read{i}/1\n{s1}\n+\n{q1}\n");
            let rec2 = format!("@read{i}/2\n{s2}\n+\n{q2}\n");
            r1_bytes.extend_from_slice(rec1.as_bytes());
            r2_bytes.extend_from_slice(rec2.as_bytes());
            inter_bytes.extend_from_slice(rec1.as_bytes());
            inter_bytes.extend_from_slice(rec2.as_bytes());
        }
        std::fs::write(&r1_path, &r1_bytes).unwrap();
        std::fs::write(&r2_path, &r2_bytes).unwrap();
        std::fs::write(&inter_path, &inter_bytes).unwrap();
        {
            let f = File::create(&inter_gz_path).unwrap();
            let mut enc = GzEncoder::new(f, Compression::fast());
            enc.write_all(&inter_bytes).unwrap();
            enc.finish().unwrap();
        }

        let read_all = |mut rdr: PairedQualFastqReader, chunk_pairs: usize| {
            let mut out = Vec::new();
            let mut c1 = QualFastqChunk::with_capacity(chunk_pairs);
            let mut c2 = QualFastqChunk::with_capacity(chunk_pairs);
            loop {
                rdr.fill_chunks(&mut c1, &mut c2, chunk_pairs).unwrap();
                if c1.is_empty() {
                    break;
                }
                assert_eq!(c1.len(), c2.len());
                for i in 0..c1.len() {
                    out.push((
                        c1.seq(i).to_vec(),
                        c1.qual(i).to_vec(),
                        c2.seq(i).to_vec(),
                        c2.qual(i).to_vec(),
                    ));
                }
            }
            out
        };

        let sep = read_all(PairedQualFastqReader::open(&r1_path, &r2_path, false).unwrap(), 4);
        let inter_plain = read_all(PairedQualFastqReader::open_interleaved(&inter_path, false).unwrap(), 4);
        let inter_gz = read_all(PairedQualFastqReader::open_interleaved(&inter_gz_path, false).unwrap(), 4);
        assert_eq!(sep.len(), 15);
        assert_eq!(sep, inter_plain);
        assert_eq!(sep, inter_gz);
    }

    #[test]
    fn interleaved_rejects_unpaired_trailing_record() {
        let dir = tempdir().unwrap();
        let bad_path = dir.path().join("odd.fastq");
        std::fs::write(
            &bad_path,
            b"@r1/1\nACGT\n+\nIIII\n@r1/2\nTGCA\n+\nHHHH\n@r2/1\nAAAA\n+\nIIII\n",
        )
        .unwrap();
        let mut rdr = PairedQualFastqReader::open_interleaved(&bad_path, false).unwrap();
        let mut c1 = QualFastqChunk::with_capacity(8);
        let mut c2 = QualFastqChunk::with_capacity(8);
        let err = rdr.fill_chunks(&mut c1, &mut c2, 8).unwrap_err();
        assert!(err.to_string().contains("unpaired"), "unexpected err: {err}");
    }

    #[test]
    fn multi_lane_comma_separated_mixed_plain_and_gz_matches_concatenated() {
        let dir = tempdir().unwrap();
        let l1_r1 = dir.path().join("L1_R1.fq");
        let l1_r2 = dir.path().join("L1_R2.fq");
        let l2_r1 = dir.path().join("L2_R1.fq.gz");
        let l2_r2 = dir.path().join("L2_R2.fq.gz");
        let all_r1 = dir.path().join("ALL_R1.fq");
        let all_r2 = dir.path().join("ALL_R2.fq");

        let mut b1_a = Vec::new();
        let mut b2_a = Vec::new();
        let mut b1_b = Vec::new();
        let mut b2_b = Vec::new();
        for i in 0..10usize {
            let rec1 = format!("@r{i}/1\nACGTACGT\n+\nIIIIIIII\n");
            let rec2 = format!("@r{i}/2\nTGCATGCA\n+\nHHHHHHHH\n");
            if i < 4 {
                b1_a.extend_from_slice(rec1.as_bytes());
                b2_a.extend_from_slice(rec2.as_bytes());
            } else {
                b1_b.extend_from_slice(rec1.as_bytes());
                b2_b.extend_from_slice(rec2.as_bytes());
            }
        }
        std::fs::write(&l1_r1, &b1_a).unwrap();
        std::fs::write(&l1_r2, &b2_a).unwrap();
        for (p, data) in [(&l2_r1, &b1_b), (&l2_r2, &b2_b)] {
            let mut enc = GzEncoder::new(File::create(p).unwrap(), Compression::fast());
            enc.write_all(data).unwrap();
            enc.finish().unwrap();
        }
        let mut cat1 = b1_a.clone();
        cat1.extend_from_slice(&b1_b);
        let mut cat2 = b2_a.clone();
        cat2.extend_from_slice(&b2_b);
        std::fs::write(&all_r1, &cat1).unwrap();
        std::fs::write(&all_r2, &cat2).unwrap();

        let multi_r1 = PathBuf::from(format!("{},{}", l1_r1.display(), l2_r1.display()));
        let multi_r2 = PathBuf::from(format!("{},{}", l1_r2.display(), l2_r2.display()));

        let read_all = |mut rdr: PairedQualFastqReader| {
            let mut out = Vec::new();
            let mut c1 = QualFastqChunk::with_capacity(3);
            let mut c2 = QualFastqChunk::with_capacity(3);
            loop {
                rdr.fill_chunks(&mut c1, &mut c2, 3).unwrap();
                if c1.is_empty() {
                    break;
                }
                for i in 0..c1.len() {
                    out.push((c1.seq(i).to_vec(), c2.seq(i).to_vec()));
                }
            }
            out
        };

        let expected = read_all(PairedQualFastqReader::open(&all_r1, &all_r2, false).unwrap());
        let got = read_all(PairedQualFastqReader::open(&multi_r1, &multi_r2, false).unwrap());
        assert_eq!(got.len(), 10);
        assert_eq!(got, expected);

        // Mismatched lane count is rejected cleanly
        let err = PairedQualFastqReader::open(&multi_r1, &l1_r2, false)
            .err()
            .expect("expected mismatched lane count error");
        assert!(err.to_string().contains("mismatched"), "unexpected err: {err}");
    }
}
