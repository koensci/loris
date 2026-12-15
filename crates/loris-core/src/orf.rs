//! Standalone ORF, protein HGVS, 50-nt EJC NMD, and Lindeboom `NMD_Escape` variant annotator.
//!
//! Uses GTF2.2 CDS/exon structure paired directly with `.lidx v2`'s `CsgSeq` (zero genome FASTA
//! needed at runtime!) to annotate every SNV and indel with exact coding consequence, amino-acid
//! change (`p.L858R`, `p.E746_A750del`, `p.Q331*`, `p.R196fs*12`), 50-nt EJC NMD sensitivity,
//! and Lindeboom `NMD_Escape` (`Start_Proximal`, `Long_Exon`, `Last_Exon`).

use crate::error::{LorisError, Result};
use crate::fusion::StagedFusionCandidates;
use crate::lann::format::{canonical_chrom, complement_base};
use crate::variants::StagedVariantCandidates;
use flate2::read::MultiGzDecoder;
use langur_core::index::MmapIndex;
use memchr::memmem;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};
use std::collections::hash_map::Entry;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Mutex};

const GTF_READ_BUF_LEN: usize = 256 * 1024;
const GTF_GZ_READ_BUF_LEN: usize = 1024 * 1024;
const GTF_GZ_PIPELINE_MIN_BYTES: u64 = 32 * 1024;
const GTF_GZ_SLAB_MIN_BYTES: usize = 256 * 1024;
const GTF_GZ_SLAB_MAX_BYTES: usize = 4 * 1024 * 1024;
const GTF_GZ_MAX_WORKERS: usize = 4;
const VARIANT_LOCUS_PAD: u32 = 20;

/// Canonical coding consequence classification for a single SNV or indel.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CodingConsequence {
    Synonymous,
    Missense,
    NonsensePtc,
    FrameshiftPtc,
    FrameshiftNoStop,
    InframeDel,
    InframeIns,
    StartLost,
    StopLost,
    Utr5,
    Utr3,
    SpliceRegion,
    NonCoding,
    Intergenic,
}

impl CodingConsequence {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Synonymous => "Synonymous",
            Self::Missense => "Missense",
            Self::NonsensePtc => "Nonsense_PTC",
            Self::FrameshiftPtc => "Frameshift_PTC",
            Self::FrameshiftNoStop => "Frameshift_NoStop",
            Self::InframeDel => "Inframe_Del",
            Self::InframeIns => "Inframe_Ins",
            Self::StartLost => "Start_Lost",
            Self::StopLost => "Stop_Lost",
            Self::Utr5 => "5UTR",
            Self::Utr3 => "3UTR",
            Self::SpliceRegion => "Splice_Region",
            Self::NonCoding => "NonCoding",
            Self::Intergenic => "Intergenic",
        }
    }

    #[inline]
    pub const fn is_ptc(self) -> bool {
        matches!(self, Self::NonsensePtc | Self::FrameshiftPtc)
    }
}

/// Lindeboom NMD-escape classification (matching Langur Milestone 5 guards).
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum NmdEscape {
    None,
    StartProximal,
    LongExon,
    StartProximalAndLongExon,
    LastExonOr50nt,
    Na,
}

impl NmdEscape {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::None => "None",
            Self::StartProximal => "Start_Proximal",
            Self::LongExon => "Long_Exon",
            Self::StartProximalAndLongExon => "Start_Proximal;Long_Exon",
            Self::LastExonOr50nt => "Last_Exon_50nt",
            Self::Na => "NA",
        }
    }
}

/// Full per-variant biological consequence annotation.
#[derive(Clone, Debug)]
pub struct VariantOrfAnnotation {
    pub gene_name: String,
    pub transcript_id: String,
    pub consequence: CodingConsequence,
    pub protein_change: String,
    /// `true` iff PTC sits > 50 nt upstream of the last exon-exon junction.
    pub is_nmd_sensitive: bool,
    pub nmd_escape: NmdEscape,
}

impl Default for VariantOrfAnnotation {
    fn default() -> Self {
        Self {
            gene_name: ".".to_owned(),
            transcript_id: ".".to_owned(),
            consequence: CodingConsequence::Intergenic,
            protein_change: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        }
    }
}

impl VariantOrfAnnotation {
    /// True iff this variant is a truncating PTC predicted to undergo strong NMD (no escape).
    #[inline]
    pub fn is_nmd_rescue_candidate(&self) -> bool {
        self.consequence.is_ptc()
            && self.is_nmd_sensitive
            && self.nmd_escape == NmdEscape::None
    }
}

/// Lightweight exon+CDS coordinates for a non-canonical coding isoform (no sequence buffer),
/// used exclusively for alternative-exon fusion reading-frame annotation (e.g. `EML4` exon 6b).
#[derive(Clone, Debug)]
struct AltCodingTx {
    is_pos: bool,
    exons_tx_order: Vec<(u32, u32)>,
    exon_tx_offsets: Vec<usize>,
    cds_start_tx: usize,
    cds_end_tx: usize,
    cds_start_phase: u8,
}

/// Canonical transcript model extracted from GTF + `.lidx` `CsgSeq`.
#[derive(Clone, Debug)]
struct CanonicalTx {
    gene_name: String,
    tx_id: String,
    is_pos: bool,
    tx_start: u32,
    tx_end: u32,
    /// Exons in 5'->3' transcript order as 1-based inclusive genomic intervals `(start, end)`.
    exons_tx_order: Vec<(u32, u32)>,
    /// Cumulative 0-based nucleotide start offset of each exon in `tx_seq` (len == exons.len() + 1).
    exon_tx_offsets: Vec<usize>,
    /// Spliced 5'->3' transcript sequence reconstructed from `.lidx`'s `CsgSeq`.
    tx_seq: Vec<u8>,
    /// 0-based nucleotide offset of CDS start in `tx_seq` (`None` for non-coding transcripts).
    cds_start_tx: Option<usize>,
    /// 0-based exclusive nucleotide end of annotated CDS (including stop codon) in `tx_seq`.
    cds_end_tx: Option<usize>,
    /// Phase (`0/1/2`) of the 5'-most CDS feature.
    cds_start_phase: u8,
    /// Secondary coding isoforms for alternative-exon fusion reading-frame resolution.
    alt_coding_txs: Vec<AltCodingTx>,
}

/// Fast per-chromosome interval index of canonical transcripts for variant ORF/NMD annotation.
pub struct OrfAnnotator {
    /// Per `.lidx` `chrom_id`: canonical transcripts sorted by `(tx_start, tx_end)`.
    by_lidx_chrom: Vec<Vec<CanonicalTx>>,
    /// Per `.lidx` `chrom_id`: prefix max `tx_end` for O(log N) overlap queries.
    prefix_max_end: Vec<Vec<u32>>,
    pub num_coding_txs: usize,
    pub num_total_txs: usize,
}

struct RawTxAccum {
    lidx_cid: u32,
    gene_id: String,
    gene_name: String,
    tx_id: String,
    is_pos: bool,
    biotype_rank: u8,
    tag_rank: u8,
    exons: Vec<(u32, u32)>,
    cds: Vec<(u32, u32, u8)>,
    stops: Vec<(u32, u32)>,
}

#[derive(Copy, Clone, Eq, PartialEq)]
enum GtfFeat {
    Exon,
    Cds,
    StopCodon,
}

struct GtfFinders {
    tx_id: memmem::Finder<'static>,
    gene_id: memmem::Finder<'static>,
    gene_name: memmem::Finder<'static>,
    tx_type: memmem::Finder<'static>,
    tx_biotype: memmem::Finder<'static>,
    tag: memmem::Finder<'static>,
    mane: memmem::Finder<'static>,
}

impl GtfFinders {
    fn new() -> Self {
        Self {
            tx_id: memmem::Finder::new(b"transcript_id \""),
            gene_id: memmem::Finder::new(b"gene_id \""),
            gene_name: memmem::Finder::new(b"gene_name \""),
            tx_type: memmem::Finder::new(b"transcript_type \""),
            tx_biotype: memmem::Finder::new(b"transcript_biotype \""),
            tag: memmem::Finder::new(b"tag "),
            mane: memmem::Finder::new(b"MANE_Select"),
        }
    }
}

fn hash_cid_bytes(lidx_cid: u32, bytes: &[u8]) -> u64 {
    let mut h = FxHasher::default();
    lidx_cid.hash(&mut h);
    bytes.hash(&mut h);
    h.finish()
}

struct TxIndex {
    by_hash: FxHashMap<u64, usize>,
    collisions: Vec<(u64, usize)>,
}

impl TxIndex {
    fn new() -> Self {
        Self {
            by_hash: FxHashMap::default(),
            collisions: Vec::new(),
        }
    }

    fn with_capacity(cap: usize) -> Self {
        Self {
            by_hash: FxHashMap::with_capacity_and_hasher(cap, Default::default()),
            collisions: Vec::new(),
        }
    }

    fn get(&self, txs: &[RawTxAccum], h: u64, lidx_cid: u32, tx_id: &[u8]) -> Option<usize> {
        let &first_idx = self.by_hash.get(&h)?;
        let first = &txs[first_idx];
        if first.lidx_cid == lidx_cid && first.tx_id.as_bytes() == tx_id {
            return Some(first_idx);
        }
        for &(ch, idx) in &self.collisions {
            if ch == h {
                let tx = &txs[idx];
                if tx.lidx_cid == lidx_cid && tx.tx_id.as_bytes() == tx_id {
                    return Some(idx);
                }
            }
        }
        None
    }

    fn insert(&mut self, h: u64, idx: usize) {
        if let Entry::Vacant(v) = self.by_hash.entry(h) {
            v.insert(idx);
        } else {
            self.collisions.push((h, idx));
        }
    }
}

fn read_magic_bytes(f: &mut File) -> std::io::Result<([u8; 2], usize)> {
    let mut magic = [0u8; 2];
    let mut total = 0usize;
    while total < magic.len() {
        match f.read(&mut magic[total..]) {
            Ok(0) => break,
            Ok(n) => total += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok((magic, total))
}

fn compute_gtf_byte_ranges(
    f: &mut File,
    file_len: u64,
    n_chunks: usize,
) -> Result<Vec<(u64, u64)>> {
    let mut boundaries = Vec::with_capacity(n_chunks + 1);
    boundaries.push(0u64);
    let mut probe_buf = [0u8; 8192];

    for i in 1..n_chunks {
        let target = (file_len as u128 * i as u128 / n_chunks as u128) as u64;
        let prev = *boundaries.last().unwrap();
        if target <= prev || target >= file_len {
            continue;
        }
        f.seek(SeekFrom::Start(target))?;
        let mut pos = target;
        let mut found = None;
        while pos < file_len {
            let n = match f.read(&mut probe_buf) {
                Ok(0) => break,
                Ok(n) => n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e.into()),
            };
            let lim = (n as u64).min(file_len - pos) as usize;
            if let Some(nl) = memchr::memchr(b'\n', &probe_buf[..lim]) {
                found = Some(pos + nl as u64 + 1);
                break;
            }
            pos += lim as u64;
        }
        let next_bound = found.unwrap_or(file_len).min(file_len);
        if next_bound >= file_len {
            break;
        }
        if next_bound > prev {
            boundaries.push(next_bound);
        }
    }

    boundaries.push(file_len);
    let mut ranges = Vec::with_capacity(boundaries.len().saturating_sub(1));
    for w in boundaries.windows(2) {
        if w[0] < w[1] {
            ranges.push((w[0], w[1]));
        }
    }
    Ok(ranges)
}

fn parse_gtf_stream<R: Read>(
    mut rdr: R,
    strip_bom: bool,
    canon_to_lidx: &FxHashMap<String, u32>,
    finders: &GtfFinders,
) -> Result<Vec<RawTxAccum>> {
    // Key by `(lidx_cid, tx_id)` to prevent PAR_Y / alt-contig transcript_id collisions!
    let mut tx_index = TxIndex::new();
    let mut txs: Vec<RawTxAccum> = Vec::new();

    let mut last_chrom_raw: Vec<u8> = Vec::new();
    let mut last_chrom_cid: Option<u32> = None;
    let mut has_last_chrom = false;

    let mut last_tx_cid: Option<u32> = None;
    let mut last_tx_id: Vec<u8> = Vec::new();
    let mut last_tx_idx: usize = 0;

    let mut buf = vec![0u8; GTF_READ_BUF_LEN];
    let mut valid = 0usize;
    let mut first = strip_bom;

    let mut process_line = |mut line: &[u8]| -> Result<()> {
        if first {
            first = false;
            line = line.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(line);
        }
        while let Some(&b'\r') = line.last() {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() || line[0] == b'#' {
            return Ok(());
        }
        let Some((col0, rest)) = next_tab(line) else {
            return Ok(());
        };
        let Some((_col1, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col2, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let feat = match col2 {
            b"exon" => GtfFeat::Exon,
            b"CDS" => GtfFeat::Cds,
            b"stop_codon" => GtfFeat::StopCodon,
            _ => return Ok(()),
        };
        let Some((col3, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col4, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((_col5, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col6, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col7, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let attrs = match memchr::memchr(b'\t', rest) {
            Some(t) => &rest[..t],
            None => rest,
        };

        let lidx_cid = if has_last_chrom && col0 == last_chrom_raw.as_slice() {
            match last_chrom_cid {
                Some(cid) => cid,
                None => return Ok(()),
            }
        } else {
            last_chrom_raw.clear();
            last_chrom_raw.extend_from_slice(col0);
            has_last_chrom = true;
            let col0_str = std::str::from_utf8(col0)
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
            let cid = canon_to_lidx.get(&canonical_chrom(col0_str)).copied();
            last_chrom_cid = cid;
            match cid {
                Some(cid) => cid,
                None => return Ok(()),
            }
        };

        let (Some(start), Some(end)) = (parse_u32_bytes(col3), parse_u32_bytes(col4)) else {
            return Ok(());
        };
        if start == 0 || start > end {
            return Ok(());
        }
        let is_pos = col6 != b"-";
        let Some(tx_id_bytes) = extract_gtf_attr_bytes(attrs, &finders.tx_id) else {
            return Ok(());
        };

        let (tx_idx, is_new) =
            if last_tx_cid == Some(lidx_cid) && tx_id_bytes == last_tx_id.as_slice() {
                (last_tx_idx, false)
            } else {
                let h = hash_cid_bytes(lidx_cid, tx_id_bytes);
                if let Some(existing_idx) = tx_index.get(&txs, h, lidx_cid, tx_id_bytes) {
                    last_tx_cid = Some(lidx_cid);
                    last_tx_id.clear();
                    last_tx_id.extend_from_slice(tx_id_bytes);
                    last_tx_idx = existing_idx;
                    (existing_idx, false)
                } else {
                    let tx_id_str = std::str::from_utf8(tx_id_bytes)
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                    let gene_id_bytes =
                        extract_gtf_attr_bytes(attrs, &finders.gene_id).unwrap_or(tx_id_bytes);
                    let gene_name_bytes =
                        extract_gtf_attr_bytes(attrs, &finders.gene_name).unwrap_or(gene_id_bytes);
                    let gene_id_str = std::str::from_utf8(gene_id_bytes)
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                    let gene_name_str = std::str::from_utf8(gene_name_bytes)
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                    let bt_bytes = extract_gtf_attr_bytes(attrs, &finders.tx_type)
                        .or_else(|| extract_gtf_attr_bytes(attrs, &finders.tx_biotype))
                        .unwrap_or(b"");
                    let biotype_rank = match bt_bytes {
                        b"protein_coding" => 0,
                        b"nonsense_mediated_decay" | b"non_stop_decay" => 2,
                        _ => 1,
                    };
                    let tag_rank = tag_priority_bytes(attrs, &finders.tag);
                    let new_idx = txs.len();
                    txs.push(RawTxAccum {
                        lidx_cid,
                        gene_id: gene_id_str.to_owned(),
                        gene_name: gene_name_str.to_owned(),
                        tx_id: tx_id_str.to_owned(),
                        is_pos,
                        biotype_rank,
                        tag_rank,
                        exons: Vec::new(),
                        cds: Vec::new(),
                        stops: Vec::new(),
                    });
                    tx_index.insert(h, new_idx);
                    last_tx_cid = Some(lidx_cid);
                    last_tx_id.clear();
                    last_tx_id.extend_from_slice(tx_id_bytes);
                    last_tx_idx = new_idx;
                    (new_idx, true)
                }
            };

        let entry = &mut txs[tx_idx];
        if !is_new && entry.tag_rank > 0 {
            entry.tag_rank =
                update_tag_rank(attrs, entry.tag_rank, &finders.tag, &finders.mane);
        }

        match feat {
            GtfFeat::Exon => entry.exons.push((start, end)),
            GtfFeat::Cds => {
                let phase = parse_phase_bytes(col7);
                entry.cds.push((start, end, phase));
            }
            GtfFeat::StopCodon => entry.stops.push((start, end)),
        }
        Ok(())
    };

    loop {
        if valid == buf.len() {
            buf.resize(buf.len() * 2, 0);
        }
        let n = match rdr.read(&mut buf[valid..]) {
            Ok(n) => n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        };
        if n == 0 {
            if valid > 0 {
                process_line(&buf[..valid])?;
            }
            break;
        }
        valid += n;
        if let Some(last_nl) = memchr::memrchr(b'\n', &buf[..valid]) {
            let mut start = 0usize;
            for nl in memchr::memchr_iter(b'\n', &buf[..=last_nl]) {
                process_line(&buf[start..nl])?;
                start = nl + 1;
            }
            let rem = valid - (last_nl + 1);
            if rem > 0 {
                buf.copy_within(last_nl + 1..valid, 0);
            }
            valid = rem;
        }
    }

    Ok(txs)
}

fn merge_gtf_chunks(chunk_txs: Vec<Vec<RawTxAccum>>) -> Vec<RawTxAccum> {
    let total_est: usize = chunk_txs.iter().map(Vec::len).sum();
    let mut merged: Vec<RawTxAccum> = Vec::with_capacity(total_est);
    let mut tx_index = TxIndex::with_capacity(total_est);

    for chunk in chunk_txs {
        for tx in chunk {
            let h = hash_cid_bytes(tx.lidx_cid, tx.tx_id.as_bytes());
            if let Some(existing_idx) = tx_index.get(&merged, h, tx.lidx_cid, tx.tx_id.as_bytes()) {
                let dst = &mut merged[existing_idx];
                dst.tag_rank = dst.tag_rank.min(tx.tag_rank);
                dst.exons.extend(tx.exons);
                dst.cds.extend(tx.cds);
                dst.stops.extend(tx.stops);
            } else {
                let new_idx = merged.len();
                tx_index.insert(h, new_idx);
                merged.push(tx);
            }
        }
    }

    merged
}

#[inline]
fn next_tab(s: &[u8]) -> Option<(&[u8], &[u8])> {
    let pos = memchr::memchr(b'\t', s)?;
    Some((&s[..pos], &s[pos + 1..]))
}

#[inline]
fn parse_u32_bytes(mut bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    if bytes[0] == b'+' {
        bytes = &bytes[1..];
        if bytes.is_empty() {
            return None;
        }
    }
    if bytes.len() <= 9 {
        let mut val = 0u32;
        for &b in bytes {
            let d = b.wrapping_sub(b'0');
            if d > 9 {
                return None;
            }
            val = val * 10 + d as u32;
        }
        Some(val)
    } else {
        let mut val = 0u32;
        for &b in bytes {
            let d = b.wrapping_sub(b'0');
            if d > 9 {
                return None;
            }
            val = val.checked_mul(10)?.checked_add(d as u32)?;
        }
        Some(val)
    }
}

#[inline]
fn parse_phase_bytes(bytes: &[u8]) -> u8 {
    match bytes {
        b"0" => 0,
        b"1" => 1,
        b"2" => 2,
        _ => std::str::from_utf8(bytes)
            .ok()
            .and_then(|s| s.parse::<u8>().ok())
            .unwrap_or(0)
            .min(2),
    }
}

#[inline]
fn extract_gtf_attr_bytes<'a>(attrs: &'a [u8], finder: &memmem::Finder<'_>) -> Option<&'a [u8]> {
    let mut offset = 0usize;
    while let Some(rel) = finder.find(&attrs[offset..]) {
        let pos = offset + rel;
        if pos == 0 || matches!(attrs[pos - 1], b' ' | b';' | b'\t') {
            let rest = &attrs[pos + finder.needle().len()..];
            let end = memchr::memchr(b'"', rest)?;
            return Some(&rest[..end]);
        }
        offset = pos + 1;
    }
    None
}

#[inline]
fn is_ascii_ws(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\r' | 0x0B | 0x0C)
}

#[inline]
fn trim_ascii_ws(mut s: &[u8]) -> &[u8] {
    while let Some(&b) = s.first() {
        if is_ascii_ws(b) {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&b) = s.last() {
        if is_ascii_ws(b) {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

#[inline]
fn trim_quotes(mut s: &[u8]) -> &[u8] {
    while let Some(&b'"') = s.first() {
        s = &s[1..];
    }
    while let Some(&b'"') = s.last() {
        s = &s[..s.len() - 1];
    }
    s
}

fn tag_priority_str(attrs: &str) -> u8 {
    let mut rank = 3u8;
    for part in attrs.split(';') {
        let p = part.trim();
        if let Some(rest) = p.strip_prefix("tag ") {
            let val = rest.trim().trim_matches('"');
            for tok in val.split(',') {
                match tok.trim() {
                    "MANE_Select" => return 0,
                    "Ensembl_canonical" => rank = rank.min(1),
                    "appris_principal_1" => rank = rank.min(2),
                    _ => {}
                }
            }
        }
    }
    rank
}

#[inline]
fn tag_priority_bytes(attrs: &[u8], tag_finder: &memmem::Finder<'_>) -> u8 {
    let mut rank = 3u8;
    let mut pos = 0usize;
    while pos < attrs.len() {
        let Some(rel) = tag_finder.find(&attrs[pos..]) else {
            break;
        };
        let idx = pos + rel;
        let mut j = idx;
        let mut non_ascii = false;
        while j > pos {
            let b = attrs[j - 1];
            if b == b';' {
                break;
            }
            if is_ascii_ws(b) {
                j -= 1;
            } else {
                if b >= 0x80 {
                    non_ascii = true;
                }
                break;
            }
        }
        if non_ascii {
            return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
        }
        let semi = match memchr::memchr(b';', &attrs[idx + 4..]) {
            Some(k) => idx + 4 + k,
            None => attrs.len(),
        };
        if j == pos || attrs[j - 1] == b';' {
            let rest = &attrs[idx + 4..semi];
            let trimmed = trim_ascii_ws(rest);
            if trimmed.first().is_some_and(|&b| b >= 0x80)
                || trimmed.last().is_some_and(|&b| b >= 0x80)
            {
                return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
            }
            let val = trim_ascii_ws(trim_quotes(trimmed));
            match val {
                b"MANE_Select" => return 0,
                b"Ensembl_canonical" => rank = rank.min(1),
                b"appris_principal_1" => rank = rank.min(2),
                _ => {
                    if val.first().is_some_and(|&b| b >= 0x80)
                        || val.last().is_some_and(|&b| b >= 0x80)
                    {
                        return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
                    }
                    if val.len() >= 12 && memchr::memchr(b',', val).is_some() {
                        for tok in val.split(|&b| b == b',') {
                            let t = trim_ascii_ws(tok);
                            if t.first().is_some_and(|&b| b >= 0x80)
                                || t.last().is_some_and(|&b| b >= 0x80)
                            {
                                return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
                            }
                            match t {
                                b"MANE_Select" => return 0,
                                b"Ensembl_canonical" => rank = rank.min(1),
                                b"appris_principal_1" => rank = rank.min(2),
                                _ => {}
                            }
                        }
                    }
                }
            }
        }
        pos = semi.saturating_add(1);
    }
    rank
}

#[inline]
fn update_tag_rank(
    attrs: &[u8],
    cur_rank: u8,
    tag_finder: &memmem::Finder<'_>,
    mane_finder: &memmem::Finder<'_>,
) -> u8 {
    match cur_rank {
        0 => 0,
        1 => {
            if mane_finder.find(attrs).is_none() {
                1
            } else {
                1.min(tag_priority_bytes(attrs, tag_finder))
            }
        }
        _ => cur_rank.min(tag_priority_bytes(attrs, tag_finder)),
    }
}

/// Reconstruct one exon's 5'->3' transcript sequence from `.lidx`'s `CsgSeq` using the covering gene.
fn extract_exon_seq_from_lidx(
    idx: &MmapIndex,
    lidx_cid: u32,
    start: u32,
    end: u32,
    is_pos: bool,
    genomic_buf: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> bool {
    let chrom = &idx.chroms()[lidx_cid as usize];
    let g_start = chrom.first_gene as usize;
    let g_end = g_start + chrom.num_genes as usize;
    let genes = idx.genes();
    let pmax = idx.gene_prefix_max_end();

    let mut lo = g_start;
    let mut hi = g_end;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if pmax[mid] < start {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }

    if start == 0 || start > end {
        return false;
    }
    let len = (end as u64 - start as u64 + 1) as usize;
    genomic_buf.clear();
    genomic_buf.resize(len, 0);
    let mut filled = 0usize;

    for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
        if g.genomic_start > end {
            break;
        }
        if g.genomic_end < start {
            continue;
        }
        let g_pos = g.is_pos_strand();
        let g_seq = idx.gene_seq(gid as u32);
        for nd in idx.gene_nodes(gid as u32) {
            if nd.len == 0 {
                continue;
            }
            let ns = nd.genomic_coord;
            let ne = ns + nd.len - 1;
            let ov_s = start.max(ns);
            let ov_e = end.min(ne);
            if ov_s > ov_e {
                continue;
            }
            for gp in ov_s..=ov_e {
                let dst_i = (gp - start) as usize;
                if genomic_buf[dst_i] != 0 {
                    continue;
                }
                let off = if g_pos { gp - ns } else { ne - gp };
                let raw_b = g_seq[(nd.gene_seq_offset + off) as usize];
                genomic_buf[dst_i] = if g_pos { raw_b } else { complement_base(raw_b) };
                filled += 1;
            }
        }
        if filled == len {
            break;
        }
    }

    if filled < len {
        return false;
    }
    if is_pos {
        out.extend_from_slice(genomic_buf);
    } else {
        for &b in genomic_buf.iter().rev() {
            out.push(complement_base(b));
        }
    }
    true
}

/// Verify that every base of `[start, end]` is covered by at least one `.lidx` gene node on `lidx_cid`,
/// without allocating or reconstructing transcript sequence (used for non-coding canonical transcripts).
fn exon_covered_in_lidx(
    idx: &MmapIndex,
    lidx_cid: u32,
    start: u32,
    end: u32,
    genomic_buf: &mut Vec<u8>,
) -> bool {
    let chrom = &idx.chroms()[lidx_cid as usize];
    let g_start = chrom.first_gene as usize;
    let g_end = g_start + chrom.num_genes as usize;
    let genes = idx.genes();
    let pmax = idx.gene_prefix_max_end();

    let mut lo = g_start;
    let mut hi = g_end;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if pmax[mid] < start {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }

    if start == 0 || start > end {
        return false;
    }
    let len = (end as u64 - start as u64 + 1) as usize;
    genomic_buf.clear();
    genomic_buf.resize(len, 0);
    let mut filled = 0usize;

    for (gid, g) in genes.iter().enumerate().take(g_end).skip(lo) {
        if g.genomic_start > end {
            break;
        }
        if g.genomic_end < start {
            continue;
        }
        for nd in idx.gene_nodes(gid as u32) {
            if nd.len == 0 {
                continue;
            }
            let ns = nd.genomic_coord;
            let ne = ns + nd.len - 1;
            let ov_s = start.max(ns);
            let ov_e = end.min(ne);
            if ov_s > ov_e {
                continue;
            }
            let lo_i = (ov_s - start) as usize;
            let hi_i = (ov_e - start) as usize;
            for slot in &mut genomic_buf[lo_i..=hi_i] {
                if *slot == 0 {
                    *slot = 1;
                    filled += 1;
                }
            }
        }
        if filled == len {
            break;
        }
    }

    filled == len
}

fn build_alt_coding_tx(mut raw: RawTxAccum) -> Option<AltCodingTx> {
    if raw.exons.is_empty() || raw.cds.is_empty() {
        return None;
    }
    raw.exons.sort_unstable();
    raw.exons.dedup();
    if !raw.is_pos {
        raw.exons.reverse();
    }
    let mut exon_tx_offsets = Vec::with_capacity(raw.exons.len() + 1);
    let mut acc_len = 0usize;
    exon_tx_offsets.push(0);
    for &(es, ee) in &raw.exons {
        acc_len += (ee - es + 1) as usize;
        exon_tx_offsets.push(acc_len);
    }
    raw.cds.sort_unstable_by_key(|&(s, e, _)| (s, e));
    let (cds_5p_genomic, cds_start_phase) = if raw.is_pos {
        (raw.cds.first().unwrap().0, raw.cds.first().unwrap().2)
    } else {
        (raw.cds.last().unwrap().1, raw.cds.last().unwrap().2)
    };
    let mut cds_3p_genomic = if raw.is_pos {
        raw.cds.last().unwrap().1
    } else {
        raw.cds.first().unwrap().0
    };
    for &(ss, se) in &raw.stops {
        if raw.is_pos {
            cds_3p_genomic = cds_3p_genomic.max(se);
        } else {
            cds_3p_genomic = cds_3p_genomic.min(ss);
        }
    }
    let cds_start_tx = genomic_to_tx_offset(&raw.exons, &exon_tx_offsets, raw.is_pos, cds_5p_genomic)?;
    let cds_end_tx = genomic_to_tx_offset(&raw.exons, &exon_tx_offsets, raw.is_pos, cds_3p_genomic)? + 1;
    Some(AltCodingTx {
        is_pos: raw.is_pos,
        exons_tx_order: raw.exons,
        exon_tx_offsets,
        cds_start_tx,
        cds_end_tx,
        cds_start_phase,
    })
}

fn build_canonical_tx(
    idx: &MmapIndex,
    mut raw: RawTxAccum,
    exon_len: u64,
    alt_coding_txs: Vec<AltCodingTx>,
    genomic_buf: &mut Vec<u8>,
) -> Option<(u32, CanonicalTx, bool)> {
    let lidx_cid = raw.lidx_cid;
    let tx_start = raw.exons.first().unwrap().0;
    let tx_end = raw.exons.iter().map(|&(_, e)| e).max().unwrap_or(tx_start);
    if !raw.is_pos {
        raw.exons.reverse();
    }

    let mut exon_tx_offsets = Vec::with_capacity(raw.exons.len() + 1);
    exon_tx_offsets.push(0usize);
    let mut acc_len = 0usize;
    for &(es, ee) in &raw.exons {
        if es == 0 || es > ee {
            return None;
        }
        acc_len += (ee as u64 - es as u64 + 1) as usize;
        exon_tx_offsets.push(acc_len);
    }
    if acc_len == 0 {
        return None;
    }

    // Locate CDS 5' start & 3' end (including stop codon) in 0-based transcript coordinates
    let (cds_start_tx, cds_end_tx, cds_start_phase, is_coding) = if !raw.cds.is_empty() {
        raw.cds.sort_unstable();
        let (cds_5p_genomic, phase) = if raw.is_pos {
            (raw.cds.first().unwrap().0, raw.cds.first().unwrap().2)
        } else {
            (raw.cds.last().unwrap().1, raw.cds.last().unwrap().2)
        };
        let mut cds_3p_genomic = if raw.is_pos {
            raw.cds.last().unwrap().1
        } else {
            raw.cds.first().unwrap().0
        };
        for &(ss, se) in &raw.stops {
            if raw.is_pos {
                cds_3p_genomic = cds_3p_genomic.max(se);
            } else {
                cds_3p_genomic = cds_3p_genomic.min(ss);
            }
        }
        let s_tx = genomic_to_tx_offset(&raw.exons, &exon_tx_offsets, raw.is_pos, cds_5p_genomic);
        let e_tx = genomic_to_tx_offset(&raw.exons, &exon_tx_offsets, raw.is_pos, cds_3p_genomic)
            .map(|p| p + 1);
        let is_coding = s_tx.is_some() && e_tx.is_some();
        (s_tx, e_tx, phase, is_coding)
    } else {
        (None, None, 0, false)
    };

    let tx_seq = if is_coding {
        let mut seq = Vec::with_capacity((exon_len as usize).max(acc_len));
        for &(es, ee) in &raw.exons {
            if !extract_exon_seq_from_lidx(idx, lidx_cid, es, ee, raw.is_pos, genomic_buf, &mut seq)
            {
                return None;
            }
        }
        seq
    } else {
        for &(es, ee) in &raw.exons {
            if !exon_covered_in_lidx(idx, lidx_cid, es, ee, genomic_buf) {
                return None;
            }
        }
        Vec::new()
    };

    Some((
        lidx_cid,
        CanonicalTx {
            gene_name: raw.gene_name,
            tx_id: raw.tx_id,
            is_pos: raw.is_pos,
            tx_start,
            tx_end,
            exons_tx_order: raw.exons,
            exon_tx_offsets,
            tx_seq,
            cds_start_tx,
            cds_end_tx,
            cds_start_phase,
            alt_coding_txs,
        },
        is_coding,
    ))
}

fn select_best_tx_for_gene(
    txs: &mut Vec<RawTxAccum>,
) -> Option<(RawTxAccum, u64, Vec<AltCodingTx>)> {
    let mut candidates: Vec<(RawTxAccum, u64, u64)> = Vec::with_capacity(txs.len());
    for mut tx in txs.drain(..) {
        if tx.exons.is_empty() {
            continue;
        }
        tx.exons.sort_unstable();
        tx.exons.dedup();
        let cds_len: u64 = tx.cds.iter().map(|&(s, e, _)| e as u64 - s as u64 + 1).sum();
        let exon_len: u64 = tx.exons.iter().map(|&(s, e)| e as u64 - s as u64 + 1).sum();
        candidates.push((tx, cds_len, exon_len));
    }
    if candidates.is_empty() {
        return None;
    }
    candidates.sort_by(|(a, a_cds, a_ex), (b, b_cds, b_ex)| {
        let ka = (*a_cds == 0, a.biotype_rank, a.tag_rank, std::cmp::Reverse(*a_cds), std::cmp::Reverse(*a_ex), &a.tx_id);
        let kb = (*b_cds == 0, b.biotype_rank, b.tag_rank, std::cmp::Reverse(*b_cds), std::cmp::Reverse(*b_ex), &b.tx_id);
        ka.cmp(&kb)
    });
    let mut it = candidates.into_iter();
    let (winner, _, exon_len) = it.next()?;
    let mut alt_coding = Vec::new();
    for (other, other_cds, _) in it {
        if other_cds > 0 {
            if let Some(alt) = build_alt_coding_tx(other) {
                alt_coding.push(alt);
            }
        }
    }
    Some((winner, exon_len, alt_coding))
}

/// Pre-sorted per-chromosome candidate query loci for filtered [`OrfAnnotator`] construction.
struct OrfLocusFilter {
    /// Per `.lidx` `chrom_id`: merged, disjoint, sorted 1-based inclusive genomic intervals.
    intervals_by_chrom: Vec<Vec<(u32, u32)>>,
    /// Per `.lidx` `chrom_id`: fusion partner `gene_name`s retained regardless of coordinates.
    fusion_genes_by_chrom: Vec<FxHashSet<String>>,
    /// Per `.lidx` `chrom_id`: `true` iff this chromosome has any variant interval or fusion partner.
    chrom_active: Vec<bool>,
    /// `true` iff no chromosome is active (0 variant loci and 0 split-read fusion partners).
    is_empty: bool,
}

impl OrfLocusFilter {
    fn from_staged(
        n_chroms: usize,
        staged_variants: &StagedVariantCandidates,
        staged_fusions: &StagedFusionCandidates,
    ) -> Self {
        let mut intervals_by_chrom: Vec<Vec<(u32, u32)>> = vec![Vec::new(); n_chroms];
        let mut fusion_genes_by_chrom: Vec<FxHashSet<String>> = vec![FxHashSet::default(); n_chroms];

        staged_variants.for_each_orf_locus(|cid, pos, ref_len| {
            if let Some(ivs) = intervals_by_chrom.get_mut(cid as usize) {
                let s = pos.saturating_sub(VARIANT_LOCUS_PAD).max(1);
                let e = pos
                    .saturating_add(ref_len)
                    .saturating_add(VARIANT_LOCUS_PAD);
                ivs.push((s, e));
            }
        });

        staged_fusions.for_each_orf_partner(|cid, gene_name, _bp| {
            if let Some(set) = fusion_genes_by_chrom.get_mut(cid as usize) {
                set.insert(gene_name.to_owned());
            }
        });

        let mut chrom_active = vec![false; n_chroms];
        let mut any_active = false;
        for cid in 0..n_chroms {
            let ivs = &mut intervals_by_chrom[cid];
            if !ivs.is_empty() {
                ivs.sort_unstable();
                let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
                for (s, e) in ivs.drain(..) {
                    if let Some(last) = merged.last_mut() {
                        if s <= last.1.saturating_add(1) {
                            last.1 = last.1.max(e);
                            continue;
                        }
                    }
                    merged.push((s, e));
                }
                *ivs = merged;
            }
            let active = !ivs.is_empty() || !fusion_genes_by_chrom[cid].is_empty();
            chrom_active[cid] = active;
            any_active |= active;
        }

        Self {
            intervals_by_chrom,
            fusion_genes_by_chrom,
            chrom_active,
            is_empty: !any_active,
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.is_empty
    }

    #[inline]
    fn is_chrom_active(&self, cid: usize) -> bool {
        self.chrom_active.get(cid).copied().unwrap_or(false)
    }

    #[inline]
    fn matches_fusion_gene(&self, lidx_cid: u32, gene_name: &str) -> bool {
        let Some(fset) = self.fusion_genes_by_chrom.get(lidx_cid as usize) else {
            return false;
        };
        !fset.is_empty() && fset.contains(gene_name)
    }

    #[inline]
    fn overlaps_variant(&self, lidx_cid: u32, gene_start: u32, gene_end: u32) -> bool {
        let Some(ivs) = self.intervals_by_chrom.get(lidx_cid as usize) else {
            return false;
        };
        if ivs.is_empty() {
            return false;
        }
        let i = ivs.partition_point(|&(_, e)| e < gene_start);
        i < ivs.len() && ivs[i].0 <= gene_end
    }

    fn gene_matches(&self, lidx_cid: u32, gtxs: &[RawTxAccum]) -> bool {
        if !self.is_chrom_active(lidx_cid as usize) {
            return false;
        }
        let fset = &self.fusion_genes_by_chrom[lidx_cid as usize];
        if !fset.is_empty() && gtxs.iter().any(|tx| fset.contains(&tx.gene_name)) {
            return true;
        }
        let mut min_s = u32::MAX;
        let mut max_e = 0u32;
        for tx in gtxs {
            for &(s, e) in &tx.exons {
                min_s = min_s.min(s);
                max_e = max_e.max(e);
            }
        }
        min_s <= max_e && self.overlaps_variant(lidx_cid, min_s, max_e)
    }
}

struct StreamingChunkOut {
    built: Vec<(u32, CanonicalTx, bool)>,
    boundary_txs: Vec<RawTxAccum>,
    interior_gene_hashes: Vec<u64>,
}

enum ChunkParseOutcome {
    Streaming(StreamingChunkOut),
    NonContiguous,
}

struct StreamingGeneParser<'a> {
    canon_to_lidx: &'a FxHashMap<String, u32>,
    finders: &'a GtfFinders,
    idx: &'a MmapIndex,
    filter: Option<&'a OrfLocusFilter>,

    built: Vec<(u32, CanonicalTx, bool)>,
    boundary_txs: Vec<RawTxAccum>,
    seen_interior_genes: FxHashSet<u64>,

    first_line: bool,
    has_leading_boundary: bool,
    has_trailing_boundary: bool,
    is_first_gene: bool,
    first_gene_hash: Option<u64>,

    cur_gene_cid: Option<u32>,
    cur_gene_id: Vec<u8>,
    cur_gene_txs: Vec<RawTxAccum>,
    cur_gene_tx_index: Option<TxIndex>,
    cur_gene_min_start: u32,
    cur_gene_max_end: u32,
    cur_gene_fusion_hit: bool,

    last_chrom_raw: Vec<u8>,
    last_chrom_cid: Option<u32>,
    has_last_chrom: bool,
    last_tx_cid: Option<u32>,
    last_tx_id: Vec<u8>,
    last_tx_idx: usize,
    genomic_buf: Vec<u8>,
}

impl<'a> StreamingGeneParser<'a> {
    fn new(
        canon_to_lidx: &'a FxHashMap<String, u32>,
        finders: &'a GtfFinders,
        idx: &'a MmapIndex,
        filter: Option<&'a OrfLocusFilter>,
    ) -> Self {
        Self {
            canon_to_lidx,
            finders,
            idx,
            filter,
            built: Vec::new(),
            boundary_txs: Vec::new(),
            seen_interior_genes: FxHashSet::default(),
            first_line: false,
            has_leading_boundary: false,
            has_trailing_boundary: false,
            is_first_gene: true,
            first_gene_hash: None,
            cur_gene_cid: None,
            cur_gene_id: Vec::new(),
            cur_gene_txs: Vec::new(),
            cur_gene_tx_index: None,
            cur_gene_min_start: u32::MAX,
            cur_gene_max_end: 0,
            cur_gene_fusion_hit: false,
            last_chrom_raw: Vec::new(),
            last_chrom_cid: None,
            has_last_chrom: false,
            last_tx_cid: None,
            last_tx_id: Vec::new(),
            last_tx_idx: 0,
            genomic_buf: Vec::new(),
        }
    }

    fn begin_slab(
        &mut self,
        strip_bom: bool,
        has_leading_boundary: bool,
        has_trailing_boundary: bool,
    ) {
        self.first_line = strip_bom;
        self.has_leading_boundary = has_leading_boundary;
        self.has_trailing_boundary = has_trailing_boundary;
        self.is_first_gene = true;
        self.first_gene_hash = None;
        self.cur_gene_cid = None;
        self.cur_gene_id.clear();
        self.cur_gene_txs.clear();
        self.cur_gene_tx_index = None;
        self.cur_gene_min_start = u32::MAX;
        self.cur_gene_max_end = 0;
        self.cur_gene_fusion_hit = false;
        self.last_tx_cid = None;
    }

    fn flush_cur_gene(&mut self, is_eof: bool) -> Result<bool> {
        let Some(cid) = self.cur_gene_cid else {
            return Ok(true);
        };
        let gh = hash_cid_bytes(cid, self.cur_gene_id.as_slice());
        let is_boundary = (self.is_first_gene && self.has_leading_boundary)
            || (is_eof && self.has_trailing_boundary);
        if is_boundary {
            if self.seen_interior_genes.contains(&gh) {
                return Ok(false);
            }
            if self.is_first_gene && self.has_leading_boundary {
                self.first_gene_hash = Some(gh);
            }
            let gid_str = std::str::from_utf8(self.cur_gene_id.as_slice())
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
            for mut tx in self.cur_gene_txs.drain(..) {
                tx.gene_id = gid_str.to_owned();
                self.boundary_txs.push(tx);
            }
        } else {
            if self.first_gene_hash == Some(gh) || !self.seen_interior_genes.insert(gh) {
                return Ok(false);
            }
            let keep = match self.filter {
                None => true,
                Some(flt) => {
                    self.cur_gene_fusion_hit
                        || (self.cur_gene_min_start <= self.cur_gene_max_end
                            && flt.overlaps_variant(
                                cid,
                                self.cur_gene_min_start,
                                self.cur_gene_max_end,
                            ))
                }
            };
            if keep {
                if let Some((winner, exon_len, alt_coding)) =
                    select_best_tx_for_gene(&mut self.cur_gene_txs)
                {
                    if let Some(canon) = build_canonical_tx(
                        self.idx,
                        winner,
                        exon_len,
                        alt_coding,
                        &mut self.genomic_buf,
                    ) {
                        self.built.push(canon);
                    }
                }
            } else {
                self.cur_gene_txs.clear();
            }
        }
        self.is_first_gene = false;
        self.cur_gene_cid = None;
        self.cur_gene_id.clear();
        self.cur_gene_txs.clear();
        self.cur_gene_tx_index = None;
        self.cur_gene_min_start = u32::MAX;
        self.cur_gene_max_end = 0;
        self.cur_gene_fusion_hit = false;
        self.last_tx_cid = None;
        Ok(true)
    }

    fn process_line(&mut self, mut line: &[u8]) -> Result<bool> {
        if self.first_line {
            self.first_line = false;
            line = line.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(line);
        }
        while let Some(&b'\r') = line.last() {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() || line[0] == b'#' {
            return Ok(true);
        }
        let Some((col0, rest)) = next_tab(line) else {
            return Ok(true);
        };
        let Some((_col1, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col2, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let feat = match col2 {
            b"exon" => GtfFeat::Exon,
            b"CDS" => GtfFeat::Cds,
            b"stop_codon" => GtfFeat::StopCodon,
            _ => return Ok(true),
        };
        let Some((col3, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col4, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((_col5, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col6, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col7, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let attrs = match memchr::memchr(b'\t', rest) {
            Some(t) => &rest[..t],
            None => rest,
        };

        let lidx_cid = if self.has_last_chrom && col0 == self.last_chrom_raw.as_slice() {
            match self.last_chrom_cid {
                Some(cid) => cid,
                None => return Ok(true),
            }
        } else {
            self.last_chrom_raw.clear();
            self.last_chrom_raw.extend_from_slice(col0);
            self.has_last_chrom = true;
            let col0_str = std::str::from_utf8(col0)
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
            let cid = self.canon_to_lidx.get(&canonical_chrom(col0_str)).copied();
            self.last_chrom_cid = cid;
            match cid {
                Some(cid) => cid,
                None => return Ok(true),
            }
        };

        let (Some(start), Some(end)) = (parse_u32_bytes(col3), parse_u32_bytes(col4)) else {
            return Ok(true);
        };
        if start == 0 || start > end {
            return Ok(true);
        }
        let is_pos = col6 != b"-";
        let Some(tx_id_bytes) = extract_gtf_attr_bytes(attrs, &self.finders.tx_id) else {
            return Ok(true);
        };

        let (tx_idx, is_new) =
            if self.last_tx_cid == Some(lidx_cid) && tx_id_bytes == self.last_tx_id.as_slice() {
                (self.last_tx_idx, false)
            } else {
                let gene_id_bytes =
                    extract_gtf_attr_bytes(attrs, &self.finders.gene_id).unwrap_or(tx_id_bytes);
                let same_gene =
                    self.cur_gene_cid == Some(lidx_cid) && gene_id_bytes == self.cur_gene_id.as_slice();
                if !same_gene {
                    if self.cur_gene_cid.is_some() && !self.flush_cur_gene(false)? {
                        return Ok(false);
                    }
                    self.cur_gene_cid = Some(lidx_cid);
                    self.cur_gene_id.clear();
                    self.cur_gene_id.extend_from_slice(gene_id_bytes);
                }

                let existing_idx = if let Some(ref idx_map) = self.cur_gene_tx_index {
                    let h = hash_cid_bytes(lidx_cid, tx_id_bytes);
                    idx_map.get(&self.cur_gene_txs, h, lidx_cid, tx_id_bytes)
                } else {
                    self.cur_gene_txs
                        .iter()
                        .position(|t| t.lidx_cid == lidx_cid && t.tx_id.as_bytes() == tx_id_bytes)
                };

                if let Some(ei) = existing_idx {
                    self.last_tx_cid = Some(lidx_cid);
                    self.last_tx_id.clear();
                    self.last_tx_id.extend_from_slice(tx_id_bytes);
                    self.last_tx_idx = ei;
                    (ei, false)
                } else {
                    let tx_id_str = std::str::from_utf8(tx_id_bytes)
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                    let gene_name_bytes = extract_gtf_attr_bytes(attrs, &self.finders.gene_name)
                        .unwrap_or(gene_id_bytes);
                    let gene_name_str = std::str::from_utf8(gene_name_bytes)
                        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?;
                    if let Some(flt) = self.filter {
                        if !self.cur_gene_fusion_hit
                            && flt.matches_fusion_gene(lidx_cid, gene_name_str)
                        {
                            self.cur_gene_fusion_hit = true;
                        }
                    }
                    let bt_bytes = extract_gtf_attr_bytes(attrs, &self.finders.tx_type)
                        .or_else(|| extract_gtf_attr_bytes(attrs, &self.finders.tx_biotype))
                        .unwrap_or(b"");
                    let biotype_rank = match bt_bytes {
                        b"protein_coding" => 0,
                        b"nonsense_mediated_decay" | b"non_stop_decay" => 2,
                        _ => 1,
                    };
                    let tag_rank = tag_priority_bytes(attrs, &self.finders.tag);
                    let new_idx = self.cur_gene_txs.len();
                    self.cur_gene_txs.push(RawTxAccum {
                        lidx_cid,
                        gene_id: String::new(),
                        gene_name: gene_name_str.to_owned(),
                        tx_id: tx_id_str.to_owned(),
                        is_pos,
                        biotype_rank,
                        tag_rank,
                        exons: Vec::new(),
                        cds: Vec::new(),
                        stops: Vec::new(),
                    });
                    if let Some(ref mut idx_map) = self.cur_gene_tx_index {
                        idx_map.insert(hash_cid_bytes(lidx_cid, tx_id_bytes), new_idx);
                    } else if self.cur_gene_txs.len() > 16 {
                        let mut idx_map = TxIndex::with_capacity(self.cur_gene_txs.len() * 2);
                        for (i, t) in self.cur_gene_txs.iter().enumerate() {
                            idx_map.insert(hash_cid_bytes(t.lidx_cid, t.tx_id.as_bytes()), i);
                        }
                        self.cur_gene_tx_index = Some(idx_map);
                    }
                    self.last_tx_cid = Some(lidx_cid);
                    self.last_tx_id.clear();
                    self.last_tx_id.extend_from_slice(tx_id_bytes);
                    self.last_tx_idx = new_idx;
                    (new_idx, true)
                }
            };

        let entry = &mut self.cur_gene_txs[tx_idx];
        if !is_new && entry.tag_rank > 0 {
            entry.tag_rank = update_tag_rank(
                attrs,
                entry.tag_rank,
                &self.finders.tag,
                &self.finders.mane,
            );
        }

        match feat {
            GtfFeat::Exon => {
                self.cur_gene_min_start = self.cur_gene_min_start.min(start);
                self.cur_gene_max_end = self.cur_gene_max_end.max(end);
                entry.exons.push((start, end));
            }
            GtfFeat::Cds => {
                let phase = parse_phase_bytes(col7);
                entry.cds.push((start, end, phase));
            }
            GtfFeat::StopCodon => entry.stops.push((start, end)),
        }
        Ok(true)
    }

    fn process_slab(&mut self, data: &[u8]) -> Result<bool> {
        let mut start = 0usize;
        for nl in memchr::memchr_iter(b'\n', data) {
            if !self.process_line(&data[start..nl])? {
                return Ok(false);
            }
            start = nl + 1;
        }
        if start < data.len() && !self.process_line(&data[start..])? {
            return Ok(false);
        }
        if self.cur_gene_cid.is_some() && !self.flush_cur_gene(true)? {
            return Ok(false);
        }
        Ok(true)
    }

    fn into_output(self) -> StreamingChunkOut {
        let interior_gene_hashes: Vec<u64> = self.seen_interior_genes.into_iter().collect();
        StreamingChunkOut {
            built: self.built,
            boundary_txs: self.boundary_txs,
            interior_gene_hashes,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn parse_gtf_stream_streaming<R: Read>(
    mut rdr: R,
    strip_bom: bool,
    has_leading_boundary: bool,
    has_trailing_boundary: bool,
    canon_to_lidx: &FxHashMap<String, u32>,
    finders: &GtfFinders,
    idx: &MmapIndex,
    filter: Option<&OrfLocusFilter>,
) -> Result<ChunkParseOutcome> {
    let mut parser = StreamingGeneParser::new(canon_to_lidx, finders, idx, filter);
    parser.begin_slab(strip_bom, has_leading_boundary, has_trailing_boundary);

    let mut buf = vec![0u8; GTF_READ_BUF_LEN];
    let mut valid = 0usize;

    loop {
        if valid == buf.len() {
            buf.resize(buf.len() * 2, 0);
        }
        let n = match rdr.read(&mut buf[valid..]) {
            Ok(n) => n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        };
        if n == 0 {
            if valid > 0 && !parser.process_line(&buf[..valid])? {
                return Ok(ChunkParseOutcome::NonContiguous);
            }
            break;
        }
        valid += n;
        if let Some(last_nl) = memchr::memrchr(b'\n', &buf[..valid]) {
            let mut start = 0usize;
            for nl in memchr::memchr_iter(b'\n', &buf[..=last_nl]) {
                if !parser.process_line(&buf[start..nl])? {
                    return Ok(ChunkParseOutcome::NonContiguous);
                }
                start = nl + 1;
            }
            let rem = valid - (last_nl + 1);
            if rem > 0 {
                buf.copy_within(last_nl + 1..valid, 0);
            }
            valid = rem;
        }
    }

    if parser.cur_gene_cid.is_some() && !parser.flush_cur_gene(true)? {
        return Ok(ChunkParseOutcome::NonContiguous);
    }

    Ok(ChunkParseOutcome::Streaming(parser.into_output()))
}

fn parse_gtf_gz_pipelined_streaming<R: Read + Send>(
    mut gz: R,
    file_len: u64,
    canon_to_lidx: &FxHashMap<String, u32>,
    finders: &GtfFinders,
    idx: &MmapIndex,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Result<Vec<ChunkParseOutcome>> {
    let n_workers = (n_threads - 1).clamp(1, GTF_GZ_MAX_WORKERS);
    let est_uncompressed = file_len.saturating_mul(32);
    let target_slabs = (n_workers as u64).saturating_mul(8).max(1);
    let slab_bytes = ((est_uncompressed / target_slabs) as usize)
        .clamp(GTF_GZ_SLAB_MIN_BYTES, GTF_GZ_SLAB_MAX_BYTES);
    let pool_slabs = n_workers + 2;

    let (work_tx, work_rx) = mpsc::sync_channel::<(usize, usize, bool, Vec<u8>)>(pool_slabs);
    let (free_tx, free_rx) = mpsc::sync_channel::<Vec<u8>>(pool_slabs);
    for _ in 0..pool_slabs {
        let _ = free_tx.send(vec![0u8; slab_bytes]);
    }

    let work_rx = Mutex::new(work_rx);
    let cancel = AtomicBool::new(false);
    let worker_results: Vec<Mutex<Option<Result<ChunkParseOutcome>>>> =
        (0..n_workers).map(|_| Mutex::new(None)).collect();
    let mut producer_err: Option<LorisError> = None;

    let work_rx_ref = &work_rx;
    let cancel_ref = &cancel;
    let worker_results_ref = &worker_results;
    let producer_err_slot = Mutex::new(None::<LorisError>);
    let producer_err_ref = &producer_err_slot;

    rayon::scope(move |s| {
        for res_slot in worker_results_ref {
            let free_tx = free_tx.clone();
            s.spawn(move |_| {
                let mut parser = StreamingGeneParser::new(canon_to_lidx, finders, idx, filter);
                let mut worker_err: Option<LorisError> = None;
                let mut non_contig = false;

                loop {
                    let item = {
                        let rx = work_rx_ref.lock().unwrap();
                        rx.recv()
                    };
                    let Ok((slab_idx, valid_len, is_last, slab)) = item else {
                        break;
                    };
                    if cancel_ref.load(Ordering::Relaxed) || worker_err.is_some() || non_contig {
                        let _ = free_tx.send(slab);
                        continue;
                    }
                    parser.begin_slab(slab_idx == 0, slab_idx > 0, !is_last);
                    match parser.process_slab(&slab[..valid_len]) {
                        Ok(true) => {}
                        Ok(false) => {
                            non_contig = true;
                            cancel_ref.store(true, Ordering::Relaxed);
                        }
                        Err(e) => {
                            worker_err = Some(e);
                            cancel_ref.store(true, Ordering::Relaxed);
                        }
                    }
                    let _ = free_tx.send(slab);
                }

                let outcome = if let Some(e) = worker_err {
                    Err(e)
                } else if non_contig {
                    Ok(ChunkParseOutcome::NonContiguous)
                } else {
                    Ok(ChunkParseOutcome::Streaming(parser.into_output()))
                };
                *res_slot.lock().unwrap() = Some(outcome);
            });
        }
        drop(free_tx);

        let mut carry: Vec<u8> = Vec::with_capacity(8192);
        let mut slab_idx = 0usize;
        let mut read_err: Option<LorisError> = None;

        'produce: loop {
            if cancel_ref.load(Ordering::Relaxed) {
                break;
            }
            let Ok(mut slab) = free_rx.recv() else {
                break;
            };
            let min_len = carry.len().max(slab_bytes);
            if slab.len() < min_len {
                slab.resize(min_len, 0);
            }
            let mut valid = carry.len();
            if valid > 0 {
                slab[..valid].copy_from_slice(&carry);
                carry.clear();
            }
            let target = slab_bytes.max(valid);
            let mut eof = false;
            while valid < target {
                match gz.read(&mut slab[valid..target]) {
                    Ok(0) => {
                        eof = true;
                        break;
                    }
                    Ok(n) => valid += n,
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                    Err(e) => {
                        read_err = Some(e.into());
                        cancel_ref.store(true, Ordering::Relaxed);
                        break 'produce;
                    }
                }
            }
            if valid == 0 {
                break;
            }
            if eof {
                let _ = work_tx.send((slab_idx, valid, true, slab));
                break;
            }
            if let Some(last_nl) = memchr::memrchr(b'\n', &slab[..valid]) {
                let rem_start = last_nl + 1;
                if rem_start < valid {
                    carry.extend_from_slice(&slab[rem_start..valid]);
                }
                if work_tx.send((slab_idx, rem_start, false, slab)).is_err() {
                    break;
                }
                slab_idx += 1;
            } else {
                // Single line longer than `slab_bytes`: grow until newline or EOF.
                loop {
                    let old_len = slab.len();
                    slab.resize(old_len * 2, 0);
                    let n = match gz.read(&mut slab[valid..]) {
                        Ok(0) => {
                            let _ = work_tx.send((slab_idx, valid, true, slab));
                            eof = true;
                            break;
                        }
                        Ok(n) => n,
                        Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                        Err(e) => {
                            read_err = Some(e.into());
                            cancel_ref.store(true, Ordering::Relaxed);
                            break 'produce;
                        }
                    };
                    valid += n;
                    if let Some(last_nl) = memchr::memrchr(b'\n', &slab[..valid]) {
                        let rem_start = last_nl + 1;
                        if rem_start < valid {
                            carry.extend_from_slice(&slab[rem_start..valid]);
                        }
                        if work_tx.send((slab_idx, rem_start, false, slab)).is_err() {
                            eof = true;
                        }
                        slab_idx += 1;
                        break;
                    }
                }
                if eof {
                    break;
                }
            }
        }
        drop(work_tx);
        *producer_err_ref.lock().unwrap() = read_err;
    });

    if let Some(e) = producer_err_slot.into_inner().unwrap() {
        producer_err = Some(e);
    }
    if let Some(e) = producer_err {
        return Err(e);
    }

    let mut outcomes = Vec::with_capacity(n_workers);
    for slot in worker_results {
        if let Some(res) = slot.into_inner().unwrap() {
            outcomes.push(res?);
        }
    }
    Ok(outcomes)
}

fn reduce_streaming_outcomes(
    outcomes: Vec<ChunkParseOutcome>,
    by_lidx_chrom: &mut [Vec<CanonicalTx>],
    num_coding: &mut usize,
    num_total: &mut usize,
    idx: &MmapIndex,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Option<Vec<(u32, CanonicalTx, bool)>> {
    if outcomes
        .iter()
        .any(|o| matches!(o, ChunkParseOutcome::NonContiguous))
    {
        return None;
    }

    let mut chunks: Vec<StreamingChunkOut> = outcomes
        .into_iter()
        .map(|o| match o {
            ChunkParseOutcome::Streaming(c) => c,
            ChunkParseOutcome::NonContiguous => unreachable!(),
        })
        .collect();

    let total_interior: usize = chunks.iter().map(|c| c.interior_gene_hashes.len()).sum();
    let mut all_interior: FxHashSet<u64> =
        FxHashSet::with_capacity_and_hasher(total_interior, Default::default());
    let mut contig_ok = true;
    'check_cross: for c in &mut chunks {
        for gh in c.interior_gene_hashes.drain(..) {
            if !all_interior.insert(gh) {
                contig_ok = false;
                break 'check_cross;
            }
        }
    }
    if contig_ok {
        'check_bounds: for c in &chunks {
            for tx in &c.boundary_txs {
                let gh = hash_cid_bytes(tx.lidx_cid, tx.gene_id.as_bytes());
                if all_interior.contains(&gh) {
                    contig_ok = false;
                    break 'check_bounds;
                }
            }
        }
    }
    drop(all_interior);

    if !contig_ok {
        return None;
    }

    let mut boundary_chunks: Vec<Vec<RawTxAccum>> = Vec::with_capacity(chunks.len());
    for c in &mut chunks {
        for (lidx_cid, tx, is_coding) in c.built.drain(..) {
            if is_coding {
                *num_coding += 1;
            }
            by_lidx_chrom[lidx_cid as usize].push(tx);
            *num_total += 1;
        }
        if !c.boundary_txs.is_empty() {
            boundary_chunks.push(std::mem::take(&mut c.boundary_txs));
        }
    }
    drop(chunks);
    let merged_boundary = merge_gtf_chunks(boundary_chunks);
    Some(select_canonical_from_unreduced(
        merged_boundary,
        idx,
        n_threads,
        filter,
    ))
}

fn select_canonical_from_unreduced(
    mut txs: Vec<RawTxAccum>,
    idx: &MmapIndex,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Vec<(u32, CanonicalTx, bool)> {
    if n_threads > 1 && txs.len() >= n_threads * 4 {
        txs.par_iter_mut().for_each(|tx| {
            if !tx.exons.is_empty() {
                tx.exons.sort_unstable();
                tx.exons.dedup();
            }
        });
    } else {
        for tx in &mut txs {
            if !tx.exons.is_empty() {
                tx.exons.sort_unstable();
                tx.exons.dedup();
            }
        }
    }

    // Group all transcripts per `(lidx_cid, gene_id)`, select canonical winner + compact secondary coding isoforms
    let mut by_gene: FxHashMap<(u32, String), Vec<RawTxAccum>> = FxHashMap::default();
    for mut tx in txs {
        if tx.exons.is_empty() {
            continue;
        }
        let gkey = (tx.lidx_cid, std::mem::take(&mut tx.gene_id));
        by_gene.entry(gkey).or_default().push(tx);
    }

    let mut raw_canon: Vec<(RawTxAccum, u64, Vec<AltCodingTx>)> = Vec::with_capacity(by_gene.len());
    for ((lidx_cid, _), mut gtxs) in by_gene {
        if let Some(flt) = filter {
            if !flt.gene_matches(lidx_cid, &gtxs) {
                continue;
            }
        }
        if let Some(selected) = select_best_tx_for_gene(&mut gtxs) {
            raw_canon.push(selected);
        }
    }

    if n_threads > 1 && raw_canon.len() >= n_threads * 4 {
        raw_canon
            .into_par_iter()
            .map_init(Vec::new, |genomic_buf, (raw, exon_len, alt_coding)| {
                build_canonical_tx(idx, raw, exon_len, alt_coding, genomic_buf)
            })
            .filter_map(|x| x)
            .collect()
    } else {
        let mut genomic_buf = Vec::new();
        let mut out = Vec::with_capacity(raw_canon.len());
        for (raw, exon_len, alt_coding) in raw_canon {
            if let Some(built) = build_canonical_tx(idx, raw, exon_len, alt_coding, &mut genomic_buf) {
                out.push(built);
            }
        }
        out
    }
}

fn parse_gtf_unreduced_from_path(
    gtf_path: &Path,
    idx: &MmapIndex,
    canon_to_lidx: &FxHashMap<String, u32>,
    finders: &GtfFinders,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Result<Vec<(u32, CanonicalTx, bool)>> {
    let mut f = File::open(gtf_path).map_err(|source| LorisError::IoPath {
        path: gtf_path.to_path_buf(),
        source,
    })?;
    let (magic, magic_n) = read_magic_bytes(&mut f)?;
    let is_gz = magic_n == 2 && magic == [0x1F, 0x8B];

    let parallel_ranges = if !is_gz && n_threads > 1 {
        let file_len_opt = f.metadata().ok().filter(|m| m.is_file()).map(|m| m.len());
        if let Some(file_len) = file_len_opt {
            if file_len >= (GTF_READ_BUF_LEN as u64) * 2 && f.seek(SeekFrom::Start(0)).is_ok() {
                let n_chunks =
                    (n_threads * 2).min((file_len / GTF_READ_BUF_LEN as u64) as usize);
                let ranges = compute_gtf_byte_ranges(&mut f, file_len, n_chunks)?;
                if ranges.len() > 1 {
                    Some(ranges)
                } else {
                    f.seek(SeekFrom::Start(magic_n as u64))?;
                    None
                }
            } else {
                None
            }
        } else {
            None
        }
    } else {
        None
    };

    let txs = if let Some(ranges) = parallel_ranges {
        drop(f);
        let chunk_txs: Vec<Vec<RawTxAccum>> = ranges
            .into_par_iter()
            .map(|(range_start, range_end)| -> Result<Vec<RawTxAccum>> {
                let mut worker_file = File::open(gtf_path).map_err(|source| LorisError::IoPath {
                    path: gtf_path.to_path_buf(),
                    source,
                })?;
                if range_start > 0 {
                    worker_file.seek(SeekFrom::Start(range_start))?;
                }
                let rdr = worker_file.take(range_end - range_start);
                parse_gtf_stream(rdr, range_start == 0, canon_to_lidx, finders)
            })
            .collect::<Result<Vec<_>>>()?;
        merge_gtf_chunks(chunk_txs)
    } else {
        let chained = Cursor::new(magic).take(magic_n as u64).chain(f);
        if is_gz {
            let gz = MultiGzDecoder::new(BufReader::with_capacity(GTF_GZ_READ_BUF_LEN, chained));
            parse_gtf_stream(gz, true, canon_to_lidx, finders)?
        } else {
            parse_gtf_stream(chained, true, canon_to_lidx, finders)?
        }
    };

    Ok(select_canonical_from_unreduced(txs, idx, n_threads, filter))
}

impl OrfAnnotator {
    /// Build an `OrfAnnotator` from a GTF2.2 file and an already-opened `.lidx v2` index
    /// (zero genome FASTA required!).
    pub fn from_gtf(gtf_path: &Path, idx: &MmapIndex) -> Result<Self> {
        Self::from_gtf_impl(gtf_path, idx, None)
    }

    /// Build a candidate-filtered `OrfAnnotator` retaining only genes overlapping staged
    /// variant loci (±20 bp) or matching split-read fusion partner genes.
    #[doc(hidden)]
    pub fn from_gtf_for_loci(
        gtf_path: &Path,
        idx: &MmapIndex,
        staged_variants: &StagedVariantCandidates,
        staged_fusions: &StagedFusionCandidates,
    ) -> Result<Self> {
        let filter = OrfLocusFilter::from_staged(idx.chroms().len(), staged_variants, staged_fusions);
        Self::from_gtf_impl(gtf_path, idx, Some(&filter))
    }

    fn from_gtf_impl(
        gtf_path: &Path,
        idx: &MmapIndex,
        filter: Option<&OrfLocusFilter>,
    ) -> Result<Self> {
        let n_chroms = idx.chroms().len();
        let mut f = File::open(gtf_path).map_err(|source| LorisError::IoPath {
            path: gtf_path.to_path_buf(),
            source,
        })?;

        if filter.is_some_and(OrfLocusFilter::is_empty) {
            return Ok(Self {
                by_lidx_chrom: vec![Vec::new(); n_chroms],
                prefix_max_end: vec![Vec::new(); n_chroms],
                num_coding_txs: 0,
                num_total_txs: 0,
            });
        }

        let mut canon_to_lidx: FxHashMap<String, u32> = FxHashMap::default();
        for (cid, c) in idx.chroms().iter().enumerate() {
            if filter.is_some_and(|flt| !flt.is_chrom_active(cid)) {
                continue;
            }
            let canon = canonical_chrom(idx.get_str(c.name));
            canon_to_lidx.insert(canon, cid as u32);
        }

        let finders = GtfFinders::new();
        let n_threads = rayon::current_num_threads();

        let (magic, magic_n) = read_magic_bytes(&mut f)?;
        let is_gz = magic_n == 2 && magic == [0x1F, 0x8B];
        let file_len_opt = f.metadata().ok().filter(|m| m.is_file()).map(|m| m.len());

        let mut by_lidx_chrom: Vec<Vec<CanonicalTx>> = vec![Vec::new(); n_chroms];
        let mut num_coding = 0usize;
        let mut num_total = 0usize;

        let streaming_built: Option<Vec<(u32, CanonicalTx, bool)>> = if let Some(file_len) =
            file_len_opt
        {
            if is_gz
                && n_threads > 1
                && file_len >= GTF_GZ_PIPELINE_MIN_BYTES
                && rayon::current_thread_index().is_none()
            {
                let chained = Cursor::new(magic).take(magic_n as u64).chain(f);
                let gz =
                    MultiGzDecoder::new(BufReader::with_capacity(GTF_GZ_READ_BUF_LEN, chained));
                let outcomes = parse_gtf_gz_pipelined_streaming(
                    gz,
                    file_len,
                    &canon_to_lidx,
                    &finders,
                    idx,
                    n_threads,
                    filter,
                )?;
                reduce_streaming_outcomes(
                    outcomes,
                    &mut by_lidx_chrom,
                    &mut num_coding,
                    &mut num_total,
                    idx,
                    n_threads,
                    filter,
                )
            } else {
                let parallel_ranges = if !is_gz && n_threads > 1 {
                    if file_len >= (GTF_READ_BUF_LEN as u64) * 2
                        && f.seek(SeekFrom::Start(0)).is_ok()
                    {
                        let n_chunks =
                            (n_threads * 2).min((file_len / GTF_READ_BUF_LEN as u64) as usize);
                        let ranges = compute_gtf_byte_ranges(&mut f, file_len, n_chunks)?;
                        if ranges.len() > 1 {
                            Some(ranges)
                        } else {
                            f.seek(SeekFrom::Start(magic_n as u64))?;
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                };

                if let Some(ranges) = parallel_ranges {
                    drop(f);
                    let outcomes: Vec<ChunkParseOutcome> = ranges
                        .into_par_iter()
                        .map(|(range_start, range_end)| -> Result<ChunkParseOutcome> {
                            let mut worker_file =
                                File::open(gtf_path).map_err(|source| LorisError::IoPath {
                                    path: gtf_path.to_path_buf(),
                                    source,
                                })?;
                            if range_start > 0 {
                                worker_file.seek(SeekFrom::Start(range_start))?;
                            }
                            let rdr = worker_file.take(range_end - range_start);
                            parse_gtf_stream_streaming(
                                rdr,
                                range_start == 0,
                                range_start > 0,
                                range_end < file_len,
                                &canon_to_lidx,
                                &finders,
                                idx,
                                filter,
                            )
                        })
                        .collect::<Result<Vec<_>>>()?;

                    reduce_streaming_outcomes(
                        outcomes,
                        &mut by_lidx_chrom,
                        &mut num_coding,
                        &mut num_total,
                        idx,
                        n_threads,
                        filter,
                    )
                } else {
                    let chained = Cursor::new(magic).take(magic_n as u64).chain(f);
                    let outcome = if is_gz {
                        let gz = MultiGzDecoder::new(BufReader::with_capacity(
                            GTF_GZ_READ_BUF_LEN,
                            chained,
                        ));
                        parse_gtf_stream_streaming(
                            gz,
                            true,
                            false,
                            false,
                            &canon_to_lidx,
                            &finders,
                            idx,
                            filter,
                        )?
                    } else {
                        parse_gtf_stream_streaming(
                            chained,
                            true,
                            false,
                            false,
                            &canon_to_lidx,
                            &finders,
                            idx,
                            filter,
                        )?
                    };
                    match outcome {
                        ChunkParseOutcome::Streaming(c) => Some(c.built),
                        ChunkParseOutcome::NonContiguous => None,
                    }
                }
            }
        } else {
            // Non-regular file (e.g., FIFO/pipe): parse directly in a single pass without reopening.
            let chained = Cursor::new(magic).take(magic_n as u64).chain(f);
            let txs = if is_gz {
                let gz =
                    MultiGzDecoder::new(BufReader::with_capacity(GTF_GZ_READ_BUF_LEN, chained));
                parse_gtf_stream(gz, true, &canon_to_lidx, &finders)?
            } else {
                parse_gtf_stream(chained, true, &canon_to_lidx, &finders)?
            };
            Some(select_canonical_from_unreduced(txs, idx, n_threads, filter))
        };

        let extra_built = match streaming_built {
            Some(b) => b,
            None => {
                // Reset any partial state (only possible on fallback) and run exact unreduced parse.
                for v in &mut by_lidx_chrom {
                    v.clear();
                }
                num_coding = 0;
                num_total = 0;
                parse_gtf_unreduced_from_path(
                    gtf_path,
                    idx,
                    &canon_to_lidx,
                    &finders,
                    n_threads,
                    filter,
                )?
            }
        };

        for (lidx_cid, tx, is_coding) in extra_built {
            if is_coding {
                num_coding += 1;
            }
            by_lidx_chrom[lidx_cid as usize].push(tx);
            num_total += 1;
        }
        drop(canon_to_lidx);

        let prefix_max_end: Vec<Vec<u32>> = if n_threads > 1 && by_lidx_chrom.len() > 1 {
            by_lidx_chrom
                .par_iter_mut()
                .map(|txs| {
                    txs.sort_by(|a, b| {
                        (a.tx_start, a.tx_end, a.tx_id.as_str())
                            .cmp(&(b.tx_start, b.tx_end, b.tx_id.as_str()))
                    });
                    let mut pmax = Vec::with_capacity(txs.len());
                    let mut mx = 0u32;
                    for t in txs.iter() {
                        mx = mx.max(t.tx_end);
                        pmax.push(mx);
                    }
                    pmax
                })
                .collect()
        } else {
            let mut prefix_max_end = Vec::with_capacity(n_chroms);
            for txs in &mut by_lidx_chrom {
                txs.sort_by(|a, b| {
                    (a.tx_start, a.tx_end, a.tx_id.as_str())
                        .cmp(&(b.tx_start, b.tx_end, b.tx_id.as_str()))
                });
                let mut pmax = Vec::with_capacity(txs.len());
                let mut mx = 0u32;
                for t in txs.iter() {
                    mx = mx.max(t.tx_end);
                    pmax.push(mx);
                }
                prefix_max_end.push(pmax);
            }
            prefix_max_end
        };

        Ok(Self {
            by_lidx_chrom,
            prefix_max_end,
            num_coding_txs: num_coding,
            num_total_txs: num_total,
        })
    }

    /// Annotate a canonical `+`-strand variant `(lidx_chrom_id, pos_1based, ref_seq, alt_seq)`.
    pub fn annotate_variant(
        &self,
        lidx_chrom_id: u32,
        pos: u32,
        ref_seq: &[u8],
        alt_seq: &[u8],
    ) -> VariantOrfAnnotation {
        let cid = lidx_chrom_id as usize;
        if cid >= self.by_lidx_chrom.len() || ref_seq.is_empty() || alt_seq.is_empty() {
            return VariantOrfAnnotation::default();
        }
        let txs = &self.by_lidx_chrom[cid];
        let pmax = &self.prefix_max_end[cid];
        if txs.is_empty() {
            return VariantOrfAnnotation::default();
        }

        let mut lo = 0usize;
        let mut hi = txs.len();
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            if pmax[mid] < pos {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        let mut best: Option<VariantOrfAnnotation> = None;
        for tx in &txs[lo..] {
            if tx.tx_start > pos + (ref_seq.len() as u32) {
                break;
            }
            if tx.tx_end < pos {
                continue;
            }
            let cand = evaluate_variant_on_tx(tx, pos, ref_seq, alt_seq);
            let replace = match &best {
                None => true,
                Some(cur) => consequence_severity(cand.consequence) > consequence_severity(cur.consequence),
            };
            if replace {
                best = Some(cand);
            }
        }

        best.unwrap_or_default()
    }

    /// Annotate the coding reading frame across a 5'->3' gene fusion breakpoint `(chrom_a, gene_a, bp_a) -> (chrom_b, gene_b, bp_b)`.
    /// Returns `"In_Frame"`, `"Out_of_Frame"`, `"5UTR_to_CDS"`, `"UTR"`, `"NonCoding"`, or `"Unknown"`.
    pub fn annotate_fusion_frame(
        &self,
        chrom_a: u32,
        gene_a: &str,
        bp_a: u32,
        chrom_b: u32,
        gene_b: &str,
        bp_b: u32,
    ) -> &'static str {
        let find_tx = |cid: u32, gname: &str, pos: u32| -> Option<&CanonicalTx> {
            let txs = self.by_lidx_chrom.get(cid as usize)?;
            txs.iter()
                .find(|tx| tx.gene_name == gname && pos >= tx.tx_start && pos <= tx.tx_end)
                .or_else(|| txs.iter().find(|tx| tx.gene_name == gname))
        };
        let (Some(tx_a), Some(tx_b)) = (find_tx(chrom_a, gene_a, bp_a), find_tx(chrom_b, gene_b, bp_b)) else {
            return "Unknown";
        };
        let resolve_partner = |tx: &CanonicalTx, bp: u32, is_5p_partner: bool| -> Option<(usize, usize, usize, u8)> {
            // 1. Canonical transcript exact hit
            if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                if let Some(off) = genomic_to_tx_offset_tol(
                    &tx.exons_tx_order,
                    &tx.exon_tx_offsets,
                    tx.is_pos,
                    bp,
                    0,
                    is_5p_partner,
                ) {
                    return Some((off, cs, ce, tx.cds_start_phase));
                }
            }
            // 2. Secondary coding isoforms exact hit (resolves alternative fusion exons e.g. EML4 ex6b)
            for alt in &tx.alt_coding_txs {
                if let Some(off) = genomic_to_tx_offset_tol(
                    &alt.exons_tx_order,
                    &alt.exon_tx_offsets,
                    alt.is_pos,
                    bp,
                    0,
                    is_5p_partner,
                ) {
                    return Some((off, alt.cds_start_tx, alt.cds_end_tx, alt.cds_start_phase));
                }
            }
            // 3. Canonical transcript within ±4 bp exon-boundary snap tolerance
            if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                if let Some(off) = genomic_to_tx_offset_tol(
                    &tx.exons_tx_order,
                    &tx.exon_tx_offsets,
                    tx.is_pos,
                    bp,
                    4,
                    is_5p_partner,
                ) {
                    return Some((off, cs, ce, tx.cds_start_phase));
                }
            }
            // 4. Secondary coding isoforms within ±4 bp exon-boundary snap tolerance
            for alt in &tx.alt_coding_txs {
                if let Some(off) = genomic_to_tx_offset_tol(
                    &alt.exons_tx_order,
                    &alt.exon_tx_offsets,
                    alt.is_pos,
                    bp,
                    4,
                    is_5p_partner,
                ) {
                    return Some((off, alt.cds_start_tx, alt.cds_end_tx, alt.cds_start_phase));
                }
            }
            None
        };

        let has_coding_a = tx_a.cds_start_tx.is_some() || !tx_a.alt_coding_txs.is_empty();
        let has_coding_b = tx_b.cds_start_tx.is_some() || !tx_b.alt_coding_txs.is_empty();
        if !has_coding_a || !has_coding_b {
            return "NonCoding";
        }
        let Some((off_a, cs_a, ce_a, phase_start_a)) = resolve_partner(tx_a, bp_a, true) else {
            return "Unknown";
        };
        let Some((off_b, cs_b, ce_b, phase_start_b)) = resolve_partner(tx_b, bp_b, false) else {
            return "Unknown";
        };

        let eff_cs_a = cs_a + (phase_start_a as usize);
        let eff_cs_b = cs_b + (phase_start_b as usize);

        // `ce_a` / `ce_b` are exclusive 0-based CDS ends.
        if off_a >= ce_a || off_b >= ce_b {
            return "UTR";
        }
        if off_a < eff_cs_a && off_b < eff_cs_b {
            return "UTR";
        }
        if off_a < eff_cs_a {
            return "5UTR_to_CDS";
        }
        if off_b < eff_cs_b {
            return "CDS_to_5UTR";
        }
        // `bp_a` is the last 3' base retained from Gene A (inclusive), `bp_b` is the first 5' base of Gene B.
        let kept_a = (off_a + 1).saturating_sub(eff_cs_a);
        let phase_b = off_b.saturating_sub(eff_cs_b) % 3;
        if kept_a % 3 == phase_b {
            "In_Frame"
        } else {
            "Out_of_Frame"
        }
    }
}

fn consequence_severity(c: CodingConsequence) -> u8 {
    match c {
        CodingConsequence::NonsensePtc => 12,
        CodingConsequence::FrameshiftPtc => 11,
        CodingConsequence::StartLost => 10,
        CodingConsequence::StopLost => 9,
        CodingConsequence::FrameshiftNoStop => 8,
        CodingConsequence::InframeDel | CodingConsequence::InframeIns => 7,
        CodingConsequence::Missense => 6,
        CodingConsequence::SpliceRegion => 5,
        CodingConsequence::Synonymous => 4,
        CodingConsequence::Utr5 | CodingConsequence::Utr3 => 3,
        CodingConsequence::NonCoding => 2,
        CodingConsequence::Intergenic => 1,
    }
}

fn genomic_to_tx_offset(
    exons_tx_order: &[(u32, u32)],
    exon_tx_offsets: &[usize],
    is_pos: bool,
    gpos: u32,
) -> Option<usize> {
    for (ei, &(s, e)) in exons_tx_order.iter().enumerate() {
        if gpos >= s && gpos <= e {
            let rel = if is_pos {
                (gpos - s) as usize
            } else {
                (e - gpos) as usize
            };
            return Some(exon_tx_offsets[ei] + rel);
        }
    }
    None
}

fn genomic_to_tx_offset_tol(
    exons_tx_order: &[(u32, u32)],
    exon_tx_offsets: &[usize],
    is_pos: bool,
    gpos: u32,
    max_tol: u32,
    is_5p_partner: bool,
) -> Option<usize> {
    if let Some(off) = genomic_to_tx_offset(exons_tx_order, exon_tx_offsets, is_pos, gpos) {
        return Some(off);
    }
    if max_tol == 0 {
        return None;
    }
    let mut best: Option<(u32, bool, usize)> = None;
    for (ei, &(s, e)) in exons_tx_order.iter().enumerate() {
        // Exon 5'-end and 3'-end in transcript orientation
        let (tx_5p_g, tx_3p_g) = if is_pos { (s, e) } else { (e, s) };
        let (pref_g, alt_g) = if is_5p_partner {
            (tx_3p_g, tx_5p_g)
        } else {
            (tx_5p_g, tx_3p_g)
        };
        for (cand_g, is_pref) in [(pref_g, true), (alt_g, false)] {
            let dist = gpos.abs_diff(cand_g);
            if dist <= max_tol {
                let rel = if is_pos {
                    (cand_g - s) as usize
                } else {
                    (e - cand_g) as usize
                };
                let off = exon_tx_offsets[ei] + rel;
                let replace = match best {
                    None => true,
                    Some((bd, bp, _)) => (dist, !is_pref) < (bd, !bp),
                };
                if replace {
                    best = Some((dist, is_pref, off));
                }
            }
        }
    }
    best.map(|(_, _, off)| off)
}

fn evaluate_variant_on_tx(
    tx: &CanonicalTx,
    pos: u32,
    ref_seq: &[u8],
    alt_seq: &[u8],
) -> VariantOrfAnnotation {
    let ref_end = pos + (ref_seq.len() as u32) - 1;
    let (Some(tx_s), Some(tx_e_inc)) = (
        genomic_to_tx_offset(&tx.exons_tx_order, &tx.exon_tx_offsets, tx.is_pos, pos),
        genomic_to_tx_offset(&tx.exons_tx_order, &tx.exon_tx_offsets, tx.is_pos, ref_end),
    ) else {
        // Only classify as `SpliceRegion` if this is a coding transcript AND the variant lies
        // within `<= 8 bp` of an actual exon-intron boundary; otherwise it falls in a non-canonical
        // exon or retained intron -> `NonCoding`.
        let near_splice = tx.cds_start_tx.is_some()
            && tx.exons_tx_order.iter().any(|&(s, e)| {
                pos.abs_diff(s) <= 8
                    || pos.abs_diff(e) <= 8
                    || ref_end.abs_diff(s) <= 8
                    || ref_end.abs_diff(e) <= 8
            });
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: if near_splice {
                CodingConsequence::SpliceRegion
            } else {
                CodingConsequence::NonCoding
            },
            protein_change: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    };

    let (tx_lo, tx_hi_excl) = if tx.is_pos {
        (tx_s, tx_e_inc + 1)
    } else {
        (tx_e_inc, tx_s + 1)
    };
    if tx_hi_excl.checked_sub(tx_lo) != Some(ref_seq.len()) {
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: if tx.cds_start_tx.is_some() {
                CodingConsequence::SpliceRegion
            } else {
                CodingConsequence::NonCoding
            },
            protein_change: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    }

    let (Some(cds_start), Some(cds_end)) = (tx.cds_start_tx, tx.cds_end_tx) else {
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: CodingConsequence::NonCoding,
            protein_change: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    };

    let orf_start = cds_start + (tx.cds_start_phase as usize);
    if tx_hi_excl <= orf_start {
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: CodingConsequence::Utr5,
            protein_change: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    }
    if tx_lo >= cds_end {
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: CodingConsequence::Utr3,
            protein_change: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    }

    // Build mutated transcript sequence & shifted exon boundaries
    let mut_allele_tx: Vec<u8> = if tx.is_pos {
        alt_seq.to_vec()
    } else {
        alt_seq.iter().rev().map(|&b| complement_base(b)).collect()
    };

    let delta_len = (mut_allele_tx.len() as isize) - (ref_seq.len() as isize);
    let mut mut_seq = Vec::with_capacity((tx.tx_seq.len() as isize + delta_len).max(0) as usize);
    mut_seq.extend_from_slice(&tx.tx_seq[..tx_lo]);
    mut_seq.extend_from_slice(&mut_allele_tx);
    mut_seq.extend_from_slice(&tx.tx_seq[tx_hi_excl..]);

    // Shift exon boundaries downstream of `tx_lo`
    let mut mut_exon_offsets = tx.exon_tx_offsets.clone();
    for off in mut_exon_offsets.iter_mut().skip(1) {
        if *off > tx_lo {
            *off = ((*off as isize) + delta_len).max(tx_lo as isize) as usize;
        }
    }

    let wt_aa = translate_orf(&tx.tx_seq, orf_start);
    let mut_aa = translate_orf(&mut_seq, orf_start);

    // Check start codon disruption
    if tx_lo < orf_start + 3 && wt_aa.first() != mut_aa.first() {
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: CodingConsequence::StartLost,
            protein_change: format!(
                "p.{}1?",
                wt_aa.first().copied().unwrap_or(b'M') as char
            ),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    }

    // Find first differing amino acid
    let min_len = wt_aa.len().min(mut_aa.len());
    let mut diff_i = 0usize;
    while diff_i < min_len && wt_aa[diff_i] == mut_aa[diff_i] {
        diff_i += 1;
    }

    if diff_i == wt_aa.len() && diff_i == mut_aa.len() {
        return VariantOrfAnnotation {
            gene_name: tx.gene_name.clone(),
            transcript_id: tx.tx_id.clone(),
            consequence: CodingConsequence::Synonymous,
            protein_change: "p.=".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        };
    }

    let is_frameshift = !delta_len.unsigned_abs().is_multiple_of(3);
    let mut_has_stop = mut_aa.last() == Some(&b'*');
    let mut_stop_codon_tx = if mut_has_stop {
        Some(orf_start + (mut_aa.len() - 1) * 3)
    } else {
        None
    };

    let (consequence, protein_change) = if is_frameshift {
        let wt_c = wt_aa.get(diff_i).copied().unwrap_or(b'X') as char;
        let aa_pos = diff_i + 1;
        if mut_has_stop {
            let stop_dist = mut_aa.len().saturating_sub(diff_i);
            (
                CodingConsequence::FrameshiftPtc,
                format!("p.{wt_c}{aa_pos}fs*{stop_dist}"),
            )
        } else {
            (
                CodingConsequence::FrameshiftNoStop,
                format!("p.{wt_c}{aa_pos}fs*?"),
            )
        }
    } else if delta_len == 0 {
        let wt_c = wt_aa.get(diff_i).copied().unwrap_or(b'X') as char;
        let mt_c = mut_aa.get(diff_i).copied().unwrap_or(b'X') as char;
        let aa_pos = diff_i + 1;
        if wt_c == '*' && mt_c != '*' {
            (CodingConsequence::StopLost, format!("p.*{aa_pos}{mt_c}ext*?"))
        } else if mt_c == '*' {
            (CodingConsequence::NonsensePtc, format!("p.{wt_c}{aa_pos}*"))
        } else {
            (CodingConsequence::Missense, format!("p.{wt_c}{aa_pos}{mt_c}"))
        }
    } else if delta_len < 0 {
        let n_del_aa = (-delta_len as usize) / 3;
        let first_aa = wt_aa.get(diff_i).copied().unwrap_or(b'X') as char;
        let last_idx = (diff_i + n_del_aa).saturating_sub(1);
        let last_aa = wt_aa.get(last_idx).copied().unwrap_or(b'X') as char;
        let hgvs = if n_del_aa == 1 {
            format!("p.{first_aa}{}del", diff_i + 1)
        } else {
            format!("p.{first_aa}{}_{last_aa}{}del", diff_i + 1, last_idx + 1)
        };
        if mut_aa.get(diff_i) == Some(&b'*') {
            (CodingConsequence::NonsensePtc, hgvs)
        } else {
            (CodingConsequence::InframeDel, hgvs)
        }
    } else {
        let n_ins_aa = (delta_len as usize) / 3;
        let prev_i = diff_i.saturating_sub(1);
        let a1 = wt_aa.get(prev_i).copied().unwrap_or(b'X') as char;
        let a2 = wt_aa.get(diff_i).copied().unwrap_or(b'X') as char;
        let ins_str: String = mut_aa[diff_i..(diff_i + n_ins_aa).min(mut_aa.len())]
            .iter()
            .map(|&c| c as char)
            .collect();
        let hgvs = format!("p.{a1}{}_{a2}{}ins{ins_str}", prev_i + 1, diff_i + 1);
        if ins_str.contains('*') {
            (CodingConsequence::NonsensePtc, hgvs)
        } else {
            (CodingConsequence::InframeIns, hgvs)
        }
    };

    // 50-nt EJC NMD & Lindeboom NMD_Escape evaluation strictly for PTCs!
    let (is_nmd_sensitive, nmd_escape) = if consequence.is_ptc() {
        if let Some(stop_tx) = mut_stop_codon_tx {
            let n_exons = tx.exons_tx_order.len();
            let last_eej = if n_exons >= 2 {
                Some(mut_exon_offsets[n_exons - 1])
            } else {
                None
            };
            let dist_to_last_eej = last_eej.map(|e| e.saturating_sub(stop_tx)).unwrap_or(0);
            let sensitive = dist_to_last_eej > 50;
            if !sensitive {
                (false, NmdEscape::LastExonOr50nt)
            } else {
                // Lindeboom Start_Proximal: phase 0 + ATG + cds_nt_to_stop <= 150
                let start_is_atg = tx.cds_start_phase == 0
                    && mut_seq.get(orf_start..orf_start + 3) == Some(b"ATG".as_slice());
                let cds_nt_to_stop = stop_tx.saturating_sub(orf_start);
                let start_prox = start_is_atg && cds_nt_to_stop <= 150;

                // Lindeboom Long_Exon: stop-containing exon length > 407 nt
                let mut stop_exon_len = 0usize;
                for ei in 0..n_exons {
                    let s = mut_exon_offsets[ei];
                    let e = mut_exon_offsets[ei + 1];
                    if stop_tx >= s && stop_tx < e {
                        stop_exon_len = e - s;
                        break;
                    }
                }
                let long_exon = stop_exon_len > 407;

                let esc = match (start_prox, long_exon) {
                    (false, false) => NmdEscape::None,
                    (true, false) => NmdEscape::StartProximal,
                    (false, true) => NmdEscape::LongExon,
                    (true, true) => NmdEscape::StartProximalAndLongExon,
                };
                (true, esc)
            }
        } else {
            (false, NmdEscape::Na)
        }
    } else {
        (false, NmdEscape::Na)
    };

    VariantOrfAnnotation {
        gene_name: tx.gene_name.clone(),
        transcript_id: tx.tx_id.clone(),
        consequence,
        protein_change,
        is_nmd_sensitive,
        nmd_escape,
    }
}

/// Translate a spliced DNA sequence from `start` until the first stop codon (`*`, inclusive) or end.
fn translate_orf(seq: &[u8], start: usize) -> Vec<u8> {
    let mut aa = Vec::new();
    let mut i = start;
    while i + 3 <= seq.len() {
        let c = translate_codon([seq[i], seq[i + 1], seq[i + 2]]);
        aa.push(c);
        if c == b'*' {
            break;
        }
        i += 3;
    }
    aa
}

#[inline]
fn translate_codon(c: [u8; 3]) -> u8 {
    match &c {
        b"TTT" | b"TTC" => b'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => b'L',
        b"ATT" | b"ATC" | b"ATA" => b'I',
        b"ATG" => b'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => b'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => b'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => b'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => b'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => b'A',
        b"TAT" | b"TAC" => b'Y',
        b"TAA" | b"TAG" | b"TGA" => b'*',
        b"CAT" | b"CAC" => b'H',
        b"CAA" | b"CAG" => b'Q',
        b"AAT" | b"AAC" => b'N',
        b"AAA" | b"AAG" => b'K',
        b"GAT" | b"GAC" => b'D',
        b"GAA" | b"GAG" => b'E',
        b"TGT" | b"TGC" => b'C',
        b"TGG" => b'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => b'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => b'G',
        _ => b'X',
    }
}
