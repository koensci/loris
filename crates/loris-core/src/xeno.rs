//! Compact full-transcriptome cross-species / PDX read exclusion index (`.xeno v1`).
//!
//! Stores exact human-subtracted canonical 25-mers (`50 bits`, hash-subsampled at
//! `stride = 1 << stride_shift`, default `8` = 12.5% density) losslessly in **4 bytes per k-mer**
//! using an `18-bit` prefix offset table (`262,145 x u32 = 1.05 MiB`) plus a sorted `32-bit`
//! suffix array, fronted by an L3-resident 5-probe blocked Bloom filter built at open time.
//!
//! For the full Ensembl `Mus musculus` GRCm39 transcriptome (~140k transcripts), this produces a
//! `~20–25 MB` `.xeno` file with zero Bloom false positives, ~15 ns lookup latency, 100% safe
//! Rust (`#![deny(unsafe_code)]`), and `< 150 MB` peak RAM during `loris build-xeno` (streaming
//! GRCh38 FASTA + `.lidx` spliced exon-exon junctions against the compact non-human candidate
//! table rather than indexing the human genome in RAM).

use crate::error::{LorisError, Result};
use crate::microbial::{for_each_sampled_canonical_kmer, is_informative_kmer, mix64};
use flate2::read::MultiGzDecoder;
use langur_core::index::MmapIndex;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

const XENO_MAGIC: &[u8; 8] = b"LORXENO1";
const XENO_VERSION: u32 = 1;
const XENO_K: usize = 25;
const XENO_HEADER_LEN: usize = 64;
const PREFIX_BITS: usize = 18;
const NUM_PREFIXES: usize = 1 << PREFIX_BITS; // 262,144
const PREFIX_TABLE_LEN: usize = NUM_PREFIXES + 1;
const PREFIX_TABLE_BYTES: usize = PREFIX_TABLE_LEN * 4; // 1,048,580 bytes

/// 256-byte ASCII -> 2-bit DNA LUT (`A/a=0, C/c=1, G/g=2, T/t=3`, invalid=`4`).
const BASE_2BIT_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

#[inline]
const fn bloom_probe_mask(x: u64) -> u64 {
    (1u64 << ((x >> 20) & 63))
        | (1u64 << ((x >> 26) & 63))
        | (1u64 << ((x >> 32) & 63))
        | (1u64 << ((x >> 38) & 63))
        | (1u64 << ((x >> 44) & 63))
}

/// Summary returned by [`build_xeno_file`].
#[derive(Clone, Debug)]
pub struct XenoBuildSummary {
    pub label: String,
    pub stride_shift: u8,
    pub raw_candidate_kmers: u64,
    pub human_subtracted: u64,
    pub retained_kmers: u64,
    pub file_bytes: u64,
}

/// Parsed `.xeno v1` header metadata.
#[derive(Clone, Debug)]
pub struct XenoHeader {
    pub label: String,
    pub stride_shift: u8,
    pub num_kmers: u64,
    pub human_subtracted: u64,
    pub crc32: u32,
}

/// Exact compact `.xeno v1` cross-species read filter (`18-bit` prefix table + sorted `32-bit`
/// suffixes + L3-resident 5-probe blocked Bloom filter).
pub struct XenoFilterIndex {
    header: XenoHeader,
    stride_mask: u64,
    bloom: Vec<u64>,
    bloom_mask: usize,
    prefix_offsets: Vec<u32>,
    suffixes: Vec<u32>,
}

impl std::fmt::Debug for XenoFilterIndex {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("XenoFilterIndex")
            .field("header", &self.header)
            .finish()
    }
}

fn open_fasta_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut head = [0u8; 2];
    let n = {
        let mut f = File::open(path)?;
        f.read(&mut head)?
    };
    let f = File::open(path)?;
    if n >= 2 && head == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            MultiGzDecoder::new(f),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, f)))
    }
}

fn stream_fasta_records(path: &Path, mut on_seq: impl FnMut(&[u8])) -> Result<()> {
    let mut reader = open_fasta_reader(path)?;
    let mut line = Vec::with_capacity(4096);
    let mut seq = Vec::with_capacity(65_536);
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        if line[0] == b'>' {
            if !seq.is_empty() {
                on_seq(&seq);
                seq.clear();
            }
        } else {
            let mut end = line.len();
            while end > 0 && (line[end - 1] == b'\n' || line[end - 1] == b'\r') {
                end -= 1;
            }
            seq.extend_from_slice(&line[..end]);
        }
    }
    if !seq.is_empty() {
        on_seq(&seq);
    }
    Ok(())
}

/// Build a compact human-subtracted `.xeno v1` cross-species filter from one or more non-human
/// FASTA files (plain or `.fa.gz`), subtracting all exact canonical 25-mer matches against
/// optional human reference FASTA (`human_fasta`) and `.lidx` spliced exon-exon junctions
/// (`human_lidx`).
pub fn build_xeno_file(
    nonhuman_fastas: &[PathBuf],
    human_fasta: Option<&Path>,
    human_lidx: Option<&Path>,
    label: &str,
    stride_shift: u8,
    out_path: &Path,
) -> Result<XenoBuildSummary> {
    if nonhuman_fastas.is_empty() {
        return Err(LorisError::InvalidParam(
            "build-xeno requires at least one --fasta input".to_owned(),
        ));
    }
    if stride_shift > 10 {
        return Err(LorisError::InvalidParam(format!(
            "invalid --stride-shift {stride_shift} (expected 0..=10)"
        )));
    }
    let stride_mask = (1u64 << stride_shift) - 1;

    // 1. Collect all sampled informative canonical 25-mers from non-human FASTA(s)
    let mut cands: Vec<u64> = Vec::with_capacity(1_000_000);
    for fp in nonhuman_fastas {
        stream_fasta_records(fp, |seq| {
            for_each_sampled_canonical_kmer(seq, XENO_K, stride_mask, |canon| {
                if is_informative_kmer(canon, XENO_K) {
                    cands.push(canon);
                }
            });
        })?;
    }
    cands.sort_unstable();
    cands.dedup();
    let raw_candidate_kmers = cands.len() as u64;

    if cands.len() > u32::MAX as usize {
        return Err(LorisError::InvalidParam(format!(
            "candidate k-mer count {} exceeds u32 index limit; increase --stride-shift",
            cands.len()
        )));
    }

    // 2. Build compact in-memory 18-bit prefix table + blocked Bloom filter over candidates
    //    so we can stream GRCh38 FASTA + `.lidx` without ever indexing human k-mers in RAM.
    let mut raw_prefix = vec![0u32; PREFIX_TABLE_LEN];
    let mut raw_suffix = Vec::with_capacity(cands.len());
    for &kmer in &cands {
        let pre = (kmer >> 32) as usize;
        raw_prefix[pre + 1] += 1;
        raw_suffix.push(kmer as u32);
    }
    for i in 1..PREFIX_TABLE_LEN {
        raw_prefix[i] += raw_prefix[i - 1];
    }

    let bloom_words = (cands.len().next_power_of_two() / 4).clamp(1 << 14, 1 << 21); // up to 16 MiB
    let bloom_mask = bloom_words - 1;
    let mut bloom = vec![0u64; bloom_words];
    for &kmer in &cands {
        let x = mix64(kmer) >> stride_shift;
        let wi = (x as usize) & bloom_mask;
        bloom[wi] |= bloom_probe_mask(x);
    }
    drop(cands);

    let mut removed = vec![false; raw_suffix.len()];
    let mut human_subtracted = 0u64;

    let mut subtract_seq = |seq: &[u8]| {
        if raw_suffix.is_empty() || seq.len() < XENO_K {
            return;
        }
        const K_MASK: u64 = (1u64 << 50) - 1;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        for &b in seq {
            let code = BASE_2BIT_LUT[b as usize];
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let c = code as u64;
            fwd = ((fwd << 2) | c) & K_MASK;
            rc = (rc >> 2) | ((c ^ 3) << 48);
            valid += 1;
            if valid >= XENO_K {
                let canon = fwd.min(rc);
                let h = mix64(canon);
                if (h & stride_mask) == 0 {
                    let x = h >> stride_shift;
                    let mask = bloom_probe_mask(x);
                    if (bloom[(x as usize) & bloom_mask] & mask) == mask {
                        let pre = (canon >> 32) as usize;
                        let lo = raw_prefix[pre] as usize;
                        let hi = raw_prefix[pre + 1] as usize;
                        let suf = canon as u32;
                        if let Ok(rel) = raw_suffix[lo..hi].binary_search(&suf) {
                            let idx = lo + rel;
                            if !removed[idx] {
                                removed[idx] = true;
                                human_subtracted += 1;
                            }
                        }
                    }
                }
            }
        }
    };

    // Subtract `.lidx` CSG exons and annotated spliced exon-exon junctions
    if let Some(lp) = human_lidx {
        let idx = MmapIndex::open_no_decoys(lp)?;
        let n_genes = idx.genes().len();
        let mut jnc_buf: Vec<u8> = Vec::with_capacity(2 * XENO_K);
        let flank = XENO_K - 1;
        for gid in 0..n_genes {
            let gseq = idx.gene_seq(gid as u32);
            subtract_seq(gseq);
            let nodes = idx.gene_nodes(gid as u32);
            for jnc in idx.gene_anno_junctions(gid as u32) {
                let (Some(src_nd), Some(dst_nd)) = (
                    nodes.get(jnc.src_node as usize),
                    nodes.get(jnc.dst_node as usize),
                ) else {
                    continue;
                };
                let s0 = src_nd.gene_seq_offset as usize;
                let s1 = s0 + (src_nd.len as usize);
                let d0 = dst_nd.gene_seq_offset as usize;
                let d1 = d0 + (dst_nd.len as usize);
                if s1 <= gseq.len() && d1 <= gseq.len() {
                    let s_take = flank.min(s1 - s0);
                    let d_take = flank.min(d1 - d0);
                    jnc_buf.clear();
                    jnc_buf.extend_from_slice(&gseq[s1 - s_take..s1]);
                    jnc_buf.extend_from_slice(&gseq[d0..d0 + d_take]);
                    subtract_seq(&jnc_buf);
                }
            }
        }
    }

    // Subtract full human reference genome FASTA (chr1..chrM + decoys)
    if let Some(hf) = human_fasta {
        stream_fasta_records(hf, |seq| subtract_seq(seq))?;
    }

    // 3. Compact retained k-mers into final 18-bit prefix + 32-bit suffix arrays
    let retained_cnt = raw_suffix.len().saturating_sub(human_subtracted as usize);
    let mut out_prefix = vec![0u32; PREFIX_TABLE_LEN];
    let mut out_suffix = Vec::with_capacity(retained_cnt);
    for pre in 0..NUM_PREFIXES {
        let lo = raw_prefix[pre] as usize;
        let hi = raw_prefix[pre + 1] as usize;
        for idx in lo..hi {
            if !removed[idx] {
                out_suffix.push(raw_suffix[idx]);
            }
        }
        out_prefix[pre + 1] = out_suffix.len() as u32;
    }

    // Compute CRC32 over little-endian prefix + suffix payload
    let mut hasher = crc32fast::Hasher::new();
    for &v in &out_prefix {
        hasher.update(&v.to_le_bytes());
    }
    for &v in &out_suffix {
        hasher.update(&v.to_le_bytes());
    }
    let crc32 = hasher.finalize();

    // Write 64-byte header + prefix table + suffix table
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut w = BufWriter::with_capacity(1 << 20, File::create(out_path)?);
    let mut hdr = [0u8; XENO_HEADER_LEN];
    hdr[0..8].copy_from_slice(XENO_MAGIC);
    hdr[8..12].copy_from_slice(&XENO_VERSION.to_le_bytes());
    hdr[12] = XENO_K as u8;
    hdr[13] = stride_shift;
    hdr[14..16].copy_from_slice(&0u16.to_le_bytes());
    hdr[16..24].copy_from_slice(&(out_suffix.len() as u64).to_le_bytes());
    hdr[24..32].copy_from_slice(&human_subtracted.to_le_bytes());
    hdr[32..36].copy_from_slice(&crc32.to_le_bytes());
    let lbl_bytes = label.as_bytes();
    let lbl_n = lbl_bytes.len().min(28);
    hdr[36..36 + lbl_n].copy_from_slice(&lbl_bytes[..lbl_n]);
    w.write_all(&hdr)?;
    for &v in &out_prefix {
        w.write_all(&v.to_le_bytes())?;
    }
    for &v in &out_suffix {
        w.write_all(&v.to_le_bytes())?;
    }
    w.flush()?;

    let file_bytes = (XENO_HEADER_LEN + PREFIX_TABLE_BYTES + out_suffix.len() * 4) as u64;
    Ok(XenoBuildSummary {
        label: label.to_owned(),
        stride_shift,
        raw_candidate_kmers,
        human_subtracted,
        retained_kmers: out_suffix.len() as u64,
        file_bytes,
    })
}

impl XenoFilterIndex {
    /// Load and CRC32-verify a `.xeno v1` file, building an L3-resident 5-probe blocked Bloom filter.
    pub fn open(path: &Path) -> Result<Self> {
        let bytes = std::fs::read(path)?;
        if bytes.len() < XENO_HEADER_LEN + PREFIX_TABLE_BYTES {
            return Err(LorisError::Parse(format!(
                "truncated .xeno file {} ({} bytes)",
                path.display(),
                bytes.len()
            )));
        }
        if &bytes[0..8] != XENO_MAGIC {
            return Err(LorisError::Parse(format!(
                "invalid .xeno magic in {}",
                path.display()
            )));
        }
        let version = u32::from_le_bytes(bytes[8..12].try_into().unwrap());
        if version != XENO_VERSION {
            return Err(LorisError::Parse(format!(
                "unsupported .xeno version {version} in {} (expected {XENO_VERSION})",
                path.display()
            )));
        }
        let k = bytes[12] as usize;
        if k != XENO_K {
            return Err(LorisError::Parse(format!(
                "unsupported .xeno k={k} in {} (expected {XENO_K})",
                path.display()
            )));
        }
        let stride_shift = bytes[13];
        if stride_shift > 10 {
            return Err(LorisError::Parse(format!(
                "invalid .xeno stride_shift {stride_shift} in {}",
                path.display()
            )));
        }
        let num_kmers = u64::from_le_bytes(bytes[16..24].try_into().unwrap());
        let human_subtracted = u64::from_le_bytes(bytes[24..32].try_into().unwrap());
        let expected_crc = u32::from_le_bytes(bytes[32..36].try_into().unwrap());
        let lbl_slice = &bytes[36..64];
        let lbl_end = lbl_slice.iter().position(|&b| b == 0).unwrap_or(28);
        let label = String::from_utf8_lossy(&lbl_slice[..lbl_end]).into_owned();

        let expected_len = XENO_HEADER_LEN
            .checked_add(PREFIX_TABLE_BYTES)
            .and_then(|v| v.checked_add((num_kmers as usize).checked_mul(4)?))
            .ok_or_else(|| LorisError::Parse("overflow computing .xeno file size".to_owned()))?;
        if bytes.len() != expected_len {
            return Err(LorisError::Parse(format!(
                ".xeno size mismatch in {}: expected {expected_len} bytes, got {}",
                path.display(),
                bytes.len()
            )));
        }

        let payload = &bytes[XENO_HEADER_LEN..];
        let actual_crc = crc32fast::hash(payload);
        if actual_crc != expected_crc {
            return Err(LorisError::Parse(format!(
                ".xeno CRC32 mismatch in {} (expected {expected_crc:#010x}, got {actual_crc:#010x})",
                path.display()
            )));
        }

        let mut prefix_offsets = Vec::with_capacity(PREFIX_TABLE_LEN);
        for chunk in payload[..PREFIX_TABLE_BYTES].chunks_exact(4) {
            prefix_offsets.push(u32::from_le_bytes(chunk.try_into().unwrap()));
        }
        if prefix_offsets[0] != 0 || prefix_offsets[NUM_PREFIXES] as u64 != num_kmers {
            return Err(LorisError::Parse(format!(
                "corrupt .xeno prefix table in {}",
                path.display()
            )));
        }
        let mut suffixes = Vec::with_capacity(num_kmers as usize);
        for chunk in payload[PREFIX_TABLE_BYTES..].chunks_exact(4) {
            suffixes.push(u32::from_le_bytes(chunk.try_into().unwrap()));
        }

        // Build L3-resident 5-probe blocked Bloom filter (~8 MiB for ~5M mouse k-mers)
        let bloom_words = ((num_kmers as usize).next_power_of_two() / 4).clamp(1 << 13, 1 << 20);
        let bloom_mask = bloom_words - 1;
        let mut bloom = vec![0u64; bloom_words];
        for pre in 0..NUM_PREFIXES {
            let lo = prefix_offsets[pre] as usize;
            let hi = prefix_offsets[pre + 1] as usize;
            let pre_hi = (pre as u64) << 32;
            for &suf in &suffixes[lo..hi] {
                let canon = pre_hi | (suf as u64);
                let x = mix64(canon) >> stride_shift;
                let wi = (x as usize) & bloom_mask;
                bloom[wi] |= bloom_probe_mask(x);
            }
        }

        Ok(Self {
            header: XenoHeader {
                label,
                stride_shift,
                num_kmers,
                human_subtracted,
                crc32: expected_crc,
            },
            stride_mask: (1u64 << stride_shift) - 1,
            bloom,
            bloom_mask,
            prefix_offsets,
            suffixes,
        })
    }

    pub fn header(&self) -> &XenoHeader {
        &self.header
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.suffixes.is_empty()
    }

    #[inline]
    fn contains_exact(&self, canon: u64) -> bool {
        let pre = (canon >> 32) as usize;
        let lo = self.prefix_offsets[pre] as usize;
        let hi = self.prefix_offsets[pre + 1] as usize;
        if lo >= hi {
            return false;
        }
        let suf = canon as u32;
        self.suffixes[lo..hi].binary_search(&suf).is_ok()
    }

    #[inline]
    fn probe_buf_non_overlapping(
        &self,
        buf: &[(u64, u64, u32)],
        mate_tag: u8,
        first_hit: &mut Option<(u8, usize)>,
    ) -> bool {
        let shift = self.header.stride_shift;
        let bloom_mask = self.bloom_mask;
        let bloom = &self.bloom;
        for &(canon, h, pos_u32) in buf {
            let x = h >> shift;
            let mask = bloom_probe_mask(x);
            if (bloom[(x as usize) & bloom_mask] & mask) == mask && self.contains_exact(canon) {
                let pos = pos_u32 as usize;
                match *first_hit {
                    None => *first_hit = Some((mate_tag, pos)),
                    Some((prev_mate, prev_pos)) => {
                        if prev_mate != mate_tag || pos.saturating_sub(prev_pos) >= XENO_K {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// Probe a pre-extracted, hash-subsampled canonical 25-mer buffer whose entries are
    /// `(canon, mix64(canon), (mate_tag << 31) | pos)` in strictly ascending `(mate_tag, pos)`
    /// order, returning `true` iff `>= 2` non-overlapping exact `.xeno` 25-mers match.
    ///
    /// Used when both `--filter-xspecies` (`.lann`) and `--xeno-filter` (`.xeno`) share the
    /// same `k = 25` and `stride_shift` so the read is scanned only once.
    #[inline]
    pub(crate) fn matches_sampled_k25_buf(&self, buf: &[(u64, u64, u32)]) -> bool {
        if self.suffixes.is_empty() || buf.len() < 2 {
            return false;
        }
        let shift = self.header.stride_shift;
        let bloom_mask = self.bloom_mask;
        let bloom = &self.bloom;
        let mut first_hit: Option<(u8, usize)> = None;
        for &(canon, h, packed) in buf {
            let x = h >> shift;
            let mask = bloom_probe_mask(x);
            if (bloom[(x as usize) & bloom_mask] & mask) == mask && self.contains_exact(canon) {
                let mate_tag = (packed >> 31) as u8;
                let pos = (packed & 0x7FFF_FFFF) as usize;
                match first_hit {
                    None => first_hit = Some((mate_tag, pos)),
                    Some((prev_mate, prev_pos)) => {
                        if prev_mate != mate_tag || pos.saturating_sub(prev_pos) >= XENO_K {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    /// Scan `seq` for exact `.xeno` 25-mer hits. Requires `>= 2` hits that are either on separate
    /// mates (`mate_tag` differs) or separated by `>= XENO_K` bases on the same mate so a single
    /// isolated human SNP can never produce two overlapping mouse-ortholog 25-mers.
    #[inline]
    fn scan_non_overlapping_hits(
        &self,
        seq: &[u8],
        mate_tag: u8,
        first_hit: &mut Option<(u8, usize)>,
    ) -> bool {
        let len = seq.len();
        if len < XENO_K || self.suffixes.is_empty() {
            return false;
        }
        const K_MASK: u64 = (1u64 << 50) - 1;
        let stride_mask = self.stride_mask;
        let mut buf = [(0u64, 0u64, 0u32); 64];
        let mut n = 0usize;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;

        while i < len {
            if valid == 0 && i + 24 <= len {
                let mut f = 0u64;
                let mut r = 0u64;
                let mut bad = 0u8;
                let mut j = i;
                let end = i + 24;
                while j < end {
                    let c0 = BASE_2BIT_LUT[seq[j] as usize];
                    let c1 = BASE_2BIT_LUT[seq[j + 1] as usize];
                    let c2 = BASE_2BIT_LUT[seq[j + 2] as usize];
                    let c3 = BASE_2BIT_LUT[seq[j + 3] as usize];
                    bad |= c0 | c1 | c2 | c3;
                    let u0 = (c0 & 3) as u64;
                    let u1 = (c1 & 3) as u64;
                    let u2 = (c2 & 3) as u64;
                    let u3 = (c3 & 3) as u64;
                    f = (f << 8) | (u0 << 6) | (u1 << 4) | (u2 << 2) | u3;
                    r = (r >> 8)
                        | ((u0 ^ 3) << 42)
                        | ((u1 ^ 3) << 44)
                        | ((u2 ^ 3) << 46)
                        | ((u3 ^ 3) << 48);
                    j += 4;
                }
                if bad < 4 {
                    fwd = f;
                    rc = r;
                    valid = 24;
                    i = end;
                }
            }
            while valid < 24 && i < len {
                let code = BASE_2BIT_LUT[seq[i] as usize];
                i += 1;
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                } else {
                    let c = code as u64;
                    fwd = ((fwd << 2) | c) & K_MASK;
                    rc = (rc >> 2) | ((c ^ 3) << 48);
                    valid += 1;
                }
            }
            if valid < 24 {
                break;
            }
            while i + 8 <= len {
                let c0 = BASE_2BIT_LUT[seq[i] as usize];
                let c1 = BASE_2BIT_LUT[seq[i + 1] as usize];
                let c2 = BASE_2BIT_LUT[seq[i + 2] as usize];
                let c3 = BASE_2BIT_LUT[seq[i + 3] as usize];
                let c4 = BASE_2BIT_LUT[seq[i + 4] as usize];
                let c5 = BASE_2BIT_LUT[seq[i + 5] as usize];
                let c6 = BASE_2BIT_LUT[seq[i + 6] as usize];
                let c7 = BASE_2BIT_LUT[seq[i + 7] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) >= 4 {
                    break;
                }
                let base_pos = i;
                i += 8;
                let cs = [c0, c1, c2, c3, c4, c5, c6, c7];
                let mut ks = [0u64; 8];
                let mut hs = [0u64; 8];
                for (lane, &c) in cs.iter().enumerate() {
                    let u = c as u64;
                    fwd = ((fwd << 2) | u) & K_MASK;
                    rc = (rc >> 2) | ((u ^ 3) << 48);
                    let canon = fwd.min(rc);
                    ks[lane] = canon;
                    hs[lane] = mix64(canon);
                }
                if n >= 56 {
                    if self.probe_buf_non_overlapping(&buf[..n], mate_tag, first_hit) {
                        return true;
                    }
                    n = 0;
                }
                for lane in 0..8 {
                    let h = hs[lane];
                    buf[n & 63] = (ks[lane], h, (base_pos + lane) as u32);
                    n += ((h & stride_mask) == 0) as usize;
                }
            }
            while i < len {
                let pos = i;
                let code = BASE_2BIT_LUT[seq[i] as usize];
                i += 1;
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    break;
                }
                let c = code as u64;
                fwd = ((fwd << 2) | c) & K_MASK;
                rc = (rc >> 2) | ((c ^ 3) << 48);
                let canon = fwd.min(rc);
                let h = mix64(canon);
                if n >= 63 {
                    if self.probe_buf_non_overlapping(&buf[..n], mate_tag, first_hit) {
                        return true;
                    }
                    n = 0;
                }
                buf[n & 63] = (canon, h, pos as u32);
                n += ((h & stride_mask) == 0) as usize;
            }
        }
        n > 0 && self.probe_buf_non_overlapping(&buf[..n], mate_tag, first_hit)
    }

    /// Returns `true` iff the paired-end fragment `(s1, s2)` contains `>= 2` non-overlapping exact
    /// human-subtracted non-human canonical 25-mers.
    #[inline]
    pub fn matches_pair(&self, s1: &[u8], s2: &[u8]) -> bool {
        let mut first_hit = None;
        if self.scan_non_overlapping_hits(s1, 0, &mut first_hit) {
            return true;
        }
        self.scan_non_overlapping_hits(s2, 1, &mut first_hit)
    }

    /// Returns `true` iff the single-end read `s` contains `>= 2` non-overlapping exact
    /// human-subtracted non-human canonical 25-mers.
    #[inline]
    pub fn matches_single(&self, s: &[u8]) -> bool {
        let mut first_hit = None;
        self.scan_non_overlapping_hits(s, 0, &mut first_hit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::microbial::collect_sampled_k25_with_pos;

    fn build_mem_xeno(seqs: &[&[u8]], stride_shift: u8) -> XenoFilterIndex {
        let stride_mask = (1u64 << stride_shift) - 1;
        let mut cands: Vec<u64> = Vec::new();
        for &s in seqs {
            for_each_sampled_canonical_kmer(s, XENO_K, stride_mask, |canon| {
                cands.push(canon);
            });
        }
        cands.sort_unstable();
        cands.dedup();
        let mut prefix_offsets = vec![0u32; PREFIX_TABLE_LEN];
        let mut suffixes = Vec::with_capacity(cands.len());
        for &kmer in &cands {
            let pre = (kmer >> 32) as usize;
            prefix_offsets[pre + 1] += 1;
            suffixes.push(kmer as u32);
        }
        for i in 1..PREFIX_TABLE_LEN {
            prefix_offsets[i] += prefix_offsets[i - 1];
        }
        let bloom_words = 1024usize;
        let bloom_mask = bloom_words - 1;
        let mut bloom = vec![0u64; bloom_words];
        for &kmer in &cands {
            let x = mix64(kmer) >> stride_shift;
            bloom[(x as usize) & bloom_mask] |= bloom_probe_mask(x);
        }
        XenoFilterIndex {
            header: XenoHeader {
                label: "test".to_owned(),
                stride_shift,
                num_kmers: suffixes.len() as u64,
                human_subtracted: 0,
                crc32: 0,
            },
            stride_mask,
            bloom,
            bloom_mask,
            prefix_offsets,
            suffixes,
        }
    }

    fn scalar_matches_pair(xf: &XenoFilterIndex, s1: &[u8], s2: &[u8]) -> bool {
        const K_MASK: u64 = (1u64 << 50) - 1;
        let mut first_hit: Option<(u8, usize)> = None;
        for (mate_tag, seq) in [(0u8, s1), (1u8, s2)] {
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut valid = 0usize;
            for (pos, &b) in seq.iter().enumerate() {
                let code = BASE_2BIT_LUT[b as usize];
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    continue;
                }
                let c = code as u64;
                fwd = ((fwd << 2) | c) & K_MASK;
                rc = (rc >> 2) | ((c ^ 3) << 48);
                valid += 1;
                if valid >= XENO_K {
                    let canon = fwd.min(rc);
                    let h = mix64(canon);
                    if (h & xf.stride_mask) == 0 && xf.contains_exact(canon) {
                        match first_hit {
                            None => first_hit = Some((mate_tag, pos)),
                            Some((pm, pp)) => {
                                if pm != mate_tag || pos.saturating_sub(pp) >= XENO_K {
                                    return true;
                                }
                            }
                        }
                    }
                }
            }
        }
        false
    }

    #[test]
    fn unrolled_and_fused_buf_match_scalar_reference() {
        let m1 = b"GCTAGCTGATCGATCGATCGATCGT"; // 25 bp
        let m2 = b"TTAGCCTAGGCTAGCTAGGCTAGCA"; // 25 bp
        let filler = b"AAACCCGGGTTTAAACCCGGGTTTAAACCCGGGTTT";

        for stride_shift in [0u8, 2u8] {
            let xf = build_mem_xeno(&[m1, m2], stride_shift);
            let stride_mask = (1u64 << stride_shift) - 1;

            // Overlapping on same mate (only 1 non-overlapping hit -> false)
            let overlap_only = [b"AAAA".as_slice(), m1.as_slice(), b"TTTT".as_slice()].concat();
            // Two non-overlapping hits separated by >= 25 bp on same mate (true when stride_shift == 0)
            let two_non_ov = [m1.as_slice(), filler.as_slice(), m2.as_slice()].concat();
            // With N and lowercase bases
            let with_n = [
                b"NNN".as_slice(),
                &m1.to_ascii_lowercase()[..],
                b"N",
                m2.as_slice(),
                b"acgt",
            ]
            .concat();
            // Long > 200 bp sequence to exercise buffer flushes when stride_shift == 0
            let long_clean = [filler.as_slice(), filler, filler, m1, filler, m2, filler].concat();

            let pairs: Vec<(&[u8], &[u8])> = vec![
                (&overlap_only, b"CCCCCCCCCCCCCCCCCCCCCCCCCCCC"),
                (&overlap_only, &overlap_only), // separate mates -> true when sampled
                (&two_non_ov, b"GGGGGGGGGGGGGGGGGGGGGGGGGGGG"),
                (&with_n, b"NNNNNNNNNNNNNNNNNNNNNNNNNNNN"),
                (&long_clean, &with_n),
                (b"ACGT", m1),
            ];

            for (s1, s2) in pairs {
                let expected = scalar_matches_pair(&xf, s1, s2);
                assert_eq!(xf.matches_pair(s1, s2), expected);

                let mut buf = Vec::new();
                collect_sampled_k25_with_pos(s1, stride_mask, 0, &mut buf);
                collect_sampled_k25_with_pos(s2, stride_mask, 1, &mut buf);
                assert_eq!(xf.matches_sampled_k25_buf(&buf), expected);

                let expected_s1 = scalar_matches_pair(&xf, s1, &[]);
                assert_eq!(xf.matches_single(s1), expected_s1);
            }
        }
    }
}
