//! Decoupled `keep_qual`-only streaming FASTQ reader (plain, `.fastq.gz`, multi-member bgzip,
//! and Unix FIFOs) using SIMD `memchr` in-slice 4-line scanning and shared `offsets` between
//! `seqs` and `quals`.
//!
//! By skipping `@header` bytes completely and sizing chunks to `DEFAULT_CHUNK_SIZE = 4,096`
//! with bounded pool capacity (`n_threads + 6`), 2×150 bp paired-end streaming holds `< 50 MB`
//! of in-flight FASTQ buffers (vs ~360 MB when coupling read IDs and 72 × 16,384-read waves).

use crate::error::{LorisError, Result};
use flate2::bufread::MultiGzDecoder;
use memchr::memchr;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::Path;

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

    if is_gz {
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
    }
}

/// Zero-ID, quality-preserving streaming FASTQ reader.
pub struct QualFastqReader {
    buf: BufReader<Box<dyn Read + Send>>,
}

impl QualFastqReader {
    pub fn open(path: &Path, force_gz: bool) -> Result<Self> {
        Ok(Self {
            buf: open_raw_stream(path, force_gz)?,
        })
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
}

/// Synchronized paired-end `keep_qual`-only streaming FASTQ reader.
pub struct PairedQualFastqReader {
    r1: QualFastqReader,
    r2: QualFastqReader,
}

impl PairedQualFastqReader {
    pub fn open(r1_path: &Path, r2_path: &Path, force_gz: bool) -> Result<Self> {
        Ok(Self {
            r1: QualFastqReader::open(r1_path, force_gz)?,
            r2: QualFastqReader::open(r2_path, force_gz)?,
        })
    }

    pub fn fill_chunks(
        &mut self,
        c1: &mut QualFastqChunk,
        c2: &mut QualFastqChunk,
        max_pairs: usize,
    ) -> Result<()> {
        self.r1.fill_chunk(c1, max_pairs)?;
        self.r2.fill_chunk(c2, max_pairs)?;
        if c1.len() != c2.len() {
            return Err(LorisError::Parse(format!(
                "paired FASTQ files have different read counts in chunk (R1={}, R2={})",
                c1.len(),
                c2.len()
            )));
        }
        Ok(())
    }
}
