//! Pure-Rust wider spliced banded Gotoh indel realigner (`band ±40`, `x_drop = 100`),
//! spliced exon-window builder (handling multi-node exons and splice-proximal `±7 bp` indels),
//! Tan et al. (2015) canonical genomic left-normalization, and homopolymer context scoring.

use crate::lann::format::complement_base;
use crate::pileup::UniqueStartTracker;
use langur_core::align::{AlignConfig, ReadAlignment};
use langur_core::index::{MmapIndex, NodeRecord};
use smallvec::SmallVec;
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::ops::Deref;

/// Half-band width (`±48 bp`, band width `97`), cleanly capturing clinical indels up to ~36 bp
/// (e.g., 15–24 bp *EGFR* ex19del `E746_A750del` / `S752_I759del`, 19 bp *TP53* deletions, and
/// 3–24 bp ex20ins) from both left-anchored and right-anchored reads.
pub const INDEL_HALF_BAND: usize = 48;
const INDEL_BW: usize = 2 * INDEL_HALF_BAND + 1; // 97
const AD_HALF: usize = INDEL_HALF_BAND / 2; // 24
const AD_EVEN_LANES: usize = INDEL_HALF_BAND + 1; // 49
const AD_ODD_LANES: usize = INDEL_HALF_BAND; // 48
const AD_STRIDE: usize = AD_EVEN_LANES; // 49
const Q_PAD_L: usize = AD_HALF + 2;
const Q_PAD_R: usize = INDEL_HALF_BAND + 2;
const R_PAD_L: usize = INDEL_HALF_BAND + 2;
const R_PAD_R: usize = INDEL_HALF_BAND + 2;
const ROW_PAD_L: usize = AD_HALF + 2;
const ROW_PAD_R: usize = INDEL_HALF_BAND + 2;
const INDEL_NEG_INF: i32 = -1_000_000_000;
const INDEL_NEG_INF_I16: i16 = -24_000;
/// Half-sentinel for `i8` Suzuki-Kasahara difference-encoded band edges (`-32 + -32 = -64`),
/// strictly below every reachable valid `a`/`b`/`sub` (`>= -20`) and leaving >30 headroom above `-128`.
const INDEL_SENTINEL_HALF_I8: i8 = -32;
/// Wide X-drop threshold (`100`) so a 24 bp deletion (affine cost `-29`) or 36 bp indel (`-41`)
/// never terminates early.
pub const INDEL_X_DROP: i32 = 100;

/// Minimum aligned bases on EACH side of a short (`1–5 bp`) indel anchor inside the read
/// (relaxed to `6 bp` when flanking base quality is high and mismatch-free).
pub const MIN_INDEL_FLANK_BP: usize = 6;
/// Minimum aligned bases on EACH side of a `>5 bp` indel anchor inside the read to prevent
/// read-edge Gotoh alignment-slippage artifacts.
const MIN_LONG_INDEL_FLANK_BP: usize = 10;

/// Minimum soft-clip length on a mapped read to trigger local indel realignment.
pub const MIN_SOFTCLIP_FOR_INDEL_RESCUE: u32 = 5;

const INLINE_ALLELE_CAP: usize = 14;

#[derive(Clone)]
enum AlleleStrRepr {
    Inline { len: u8, buf: [u8; INLINE_ALLELE_CAP] },
    Heap(Box<Box<str>>),
}

/// Compact 16-byte inline-first allele string (zero heap allocation for `len <= 14`).
#[derive(Clone)]
pub struct CompactAlleleStr {
    repr: AlleleStrRepr,
}

impl CompactAlleleStr {
    #[inline]
    pub fn from_utf8_lossy_bytes(bytes: &[u8]) -> Self {
        if bytes.len() <= INLINE_ALLELE_CAP && (bytes.is_ascii() || std::str::from_utf8(bytes).is_ok()) {
            let mut buf = [0u8; INLINE_ALLELE_CAP];
            buf[..bytes.len()].copy_from_slice(bytes);
            Self {
                repr: AlleleStrRepr::Inline {
                    len: bytes.len() as u8,
                    buf,
                },
            }
        } else {
            Self::from(String::from_utf8_lossy(bytes).into_owned())
        }
    }

    #[inline]
    pub fn as_bytes(&self) -> &[u8] {
        match &self.repr {
            AlleleStrRepr::Inline { len, buf } => &buf[..(*len as usize)],
            AlleleStrRepr::Heap(s) => s.as_bytes(),
        }
    }

    #[inline]
    pub fn as_str(&self) -> &str {
        match &self.repr {
            AlleleStrRepr::Inline { len, buf } => {
                std::str::from_utf8(&buf[..(*len as usize)]).expect("CompactAlleleStr valid UTF-8")
            }
            AlleleStrRepr::Heap(s) => s.as_ref(),
        }
    }
}

impl Default for CompactAlleleStr {
    #[inline]
    fn default() -> Self {
        Self {
            repr: AlleleStrRepr::Inline {
                len: 0,
                buf: [0u8; INLINE_ALLELE_CAP],
            },
        }
    }
}

impl Deref for CompactAlleleStr {
    type Target = str;

    #[inline]
    fn deref(&self) -> &str {
        self.as_str()
    }
}

impl AsRef<str> for CompactAlleleStr {
    #[inline]
    fn as_ref(&self) -> &str {
        self.as_str()
    }
}

impl AsRef<[u8]> for CompactAlleleStr {
    #[inline]
    fn as_ref(&self) -> &[u8] {
        self.as_bytes()
    }
}

impl From<&str> for CompactAlleleStr {
    #[inline]
    fn from(s: &str) -> Self {
        let bytes = s.as_bytes();
        if bytes.len() <= INLINE_ALLELE_CAP {
            let mut buf = [0u8; INLINE_ALLELE_CAP];
            buf[..bytes.len()].copy_from_slice(bytes);
            Self {
                repr: AlleleStrRepr::Inline {
                    len: bytes.len() as u8,
                    buf,
                },
            }
        } else {
            Self {
                repr: AlleleStrRepr::Heap(Box::new(s.to_owned().into_boxed_str())),
            }
        }
    }
}

impl From<String> for CompactAlleleStr {
    #[inline]
    fn from(s: String) -> Self {
        let bytes = s.as_bytes();
        if bytes.len() <= INLINE_ALLELE_CAP {
            let mut buf = [0u8; INLINE_ALLELE_CAP];
            buf[..bytes.len()].copy_from_slice(bytes);
            Self {
                repr: AlleleStrRepr::Inline {
                    len: bytes.len() as u8,
                    buf,
                },
            }
        } else {
            Self {
                repr: AlleleStrRepr::Heap(Box::new(s.into_boxed_str())),
            }
        }
    }
}

impl PartialEq for CompactAlleleStr {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.as_bytes() == other.as_bytes()
    }
}

impl Eq for CompactAlleleStr {}

impl PartialEq<str> for CompactAlleleStr {
    #[inline]
    fn eq(&self, other: &str) -> bool {
        self.as_bytes() == other.as_bytes()
    }
}

impl PartialEq<&str> for CompactAlleleStr {
    #[inline]
    fn eq(&self, other: &&str) -> bool {
        self.as_bytes() == other.as_bytes()
    }
}

impl PartialEq<String> for CompactAlleleStr {
    #[inline]
    fn eq(&self, other: &String) -> bool {
        self.as_bytes() == other.as_bytes()
    }
}

impl PartialOrd for CompactAlleleStr {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for CompactAlleleStr {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.as_bytes().cmp(other.as_bytes())
    }
}

impl Hash for CompactAlleleStr {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.as_bytes().hash(state);
    }
}

impl fmt::Debug for CompactAlleleStr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self.as_str(), f)
    }
}

impl fmt::Display for CompactAlleleStr {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self.as_str(), f)
    }
}

/// Canonical genomic indel key (1-based left-normalized VCF coordinates on the `+` genomic strand).
#[derive(Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct IndelKey {
    pub chrom_id: u32,
    /// 1-based genomic position of the anchor base immediately preceding the indel (VCF POS).
    pub pos: u32,
    /// Uppercase `+`-strand REF allele (e.g., `"GGAATTAAGAGAAGCAA"` for a 16 bp del).
    pub ref_seq: CompactAlleleStr,
    /// Uppercase `+`-strand ALT allele (e.g., `"G"`).
    pub alt_seq: CompactAlleleStr,
}

/// Accumulated read evidence for one canonical genomic indel.
#[derive(Clone, Debug, Default)]
pub struct IndelObs {
    pub alt_cnt: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub alt_bq_sum: u32,
    pub alt_end_dist_sum: u32,
    pub alt_starts: UniqueStartTracker,
    /// Length of the longest single-base homopolymer run directly abutting the indel locus.
    pub homopolymer_len: u8,
    pub overlapping_gene_obs: u32,
}

impl IndelObs {
    pub fn merge_from(&mut self, other: &Self) {
        self.alt_cnt = self.alt_cnt.saturating_add(other.alt_cnt);
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.alt_bq_sum = self.alt_bq_sum.saturating_add(other.alt_bq_sum);
        self.alt_end_dist_sum = self.alt_end_dist_sum.saturating_add(other.alt_end_dist_sum);
        self.alt_starts.merge_from(&other.alt_starts);
        self.homopolymer_len = self.homopolymer_len.max(other.homopolymer_len);
        self.overlapping_gene_obs = self
            .overlapping_gene_obs
            .saturating_add(other.overlapping_gene_obs);
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        self.alt_cnt = self.alt_cnt.saturating_add(other.alt_cnt);
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
        self.alt_bq_sum = self.alt_bq_sum.saturating_add(other.alt_bq_sum);
        self.alt_end_dist_sum = self.alt_end_dist_sum.saturating_add(other.alt_end_dist_sum);
        self.alt_starts.merge_owned(other.alt_starts);
        self.homopolymer_len = self.homopolymer_len.max(other.homopolymer_len);
        self.overlapping_gene_obs = self
            .overlapping_gene_obs
            .saturating_add(other.overlapping_gene_obs);
    }
}

const _: () = assert!(std::mem::size_of::<CompactAlleleStr>() == 16);
const _: () = assert!(std::mem::size_of::<IndelKey>() == 40);
const _: () = assert!(std::mem::size_of::<IndelObs>() == 48);

/// One indel extracted from local spliced Gotoh realignment of a read.
#[derive(Clone, Debug)]
pub struct ExtractedIndel {
    pub key: IndelKey,
    pub score: i32,
    pub mean_bq: u8,
    pub end_dist: u32,
    pub homopolymer_len: u8,
}

/// Reusable local realignment workspace (zero per-read heap churn).
#[derive(Default)]
pub struct IndelScratch {
    ref_seq: Vec<u8>,
    /// Deferred `(node_id, start_off, end_off)` slices that built `ref_seq`, avoiding per-base
    /// `ref_gpos` materialization on the ~95% of realignments that emit no passing indel.
    window_slices: SmallVec<[(u16, u32, u32); 18]>,
    /// Per-base 1-based genomic coordinate of every base in `ref_seq[win_start..win_end]`.
    ref_gpos: Vec<u32>,
    /// Flat DP traceback matrix `(qlen + 1) * INDEL_BW`.
    dp_trace: Vec<u8>,
}

/// Spliced local transcript context around `(anchor_node, anchor_off)` extending `pad_left` bases
/// upstream (5') and `pad_right` bases downstream (3') across contiguous nodes and annotated
/// highest-support splice junctions.
fn build_spliced_ref_window(
    idx: &MmapIndex,
    gene_id: u32,
    anchor_node: u16,
    anchor_off: u32,
    pad_left: usize,
    pad_right: usize,
    scratch: &mut IndelScratch,
) -> (usize, bool) {
    let g = &idx.genes()[gene_id as usize];
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let gene_seq = idx.gene_seq(gene_id);
    let anno_jncs = idx.gene_anno_junctions(gene_id);
    let anno_by_dst = idx.gene_anno_junctions_by_dst(gene_id);

    // Walk backward (5') up to `pad_left` bases
    let mut left_nodes: SmallVec<[(u16, u32, u32); 6]> = SmallVec::new(); // (nid, start_off, end_off)
    let mut rem_l = pad_left;
    let take_anchor_l = (anchor_off as usize).min(rem_l);
    let anchor_start = anchor_off - (take_anchor_l as u32);
    rem_l -= take_anchor_l;

    let mut cur_nid = anchor_node;
    while rem_l > 0 {
        let Some(prev_nid) = best_prev_node(nodes, anno_by_dst, cur_nid, is_pos) else {
            break;
        };
        let pnd = &nodes[prev_nid as usize];
        if pnd.len == 0 {
            break;
        }
        let take = (pnd.len as usize).min(rem_l);
        left_nodes.push((prev_nid, pnd.len - (take as u32), pnd.len));
        rem_l -= take;
        cur_nid = prev_nid;
        if left_nodes.len() >= 8 {
            break;
        }
    }
    left_nodes.reverse();

    // Walk forward (3') up to `pad_right` bases
    let mut right_nodes: SmallVec<[(u16, u32, u32); 6]> = SmallVec::new();
    let and = &nodes[anchor_node as usize];
    let avail_r = (and.len.saturating_sub(anchor_off)) as usize;
    let take_anchor_r = avail_r.min(pad_right);
    let anchor_end = anchor_off + (take_anchor_r as u32);
    let mut rem_r = pad_right - take_anchor_r;

    let mut cur_r = anchor_node;
    while rem_r > 0 {
        let Some(next_nid) = best_next_node(nodes, anno_jncs, cur_r, is_pos) else {
            break;
        };
        let nnd = &nodes[next_nid as usize];
        if nnd.len == 0 {
            break;
        }
        let take = (nnd.len as usize).min(rem_r);
        right_nodes.push((next_nid, 0, take as u32));
        rem_r -= take;
        cur_r = next_nid;
        if right_nodes.len() >= 8 {
            break;
        }
    }

    scratch.ref_seq.clear();
    scratch.window_slices.clear();

    let push_slice = |nid: u16,
                      s: u32,
                      e: u32,
                      out_seq: &mut Vec<u8>,
                      out_slices: &mut SmallVec<[(u16, u32, u32); 18]>| {
        if s >= e {
            return;
        }
        let nd = &nodes[nid as usize];
        let base_off = nd.gene_seq_offset as usize;
        out_seq.extend_from_slice(&gene_seq[base_off + (s as usize)..base_off + (e as usize)]);
        out_slices.push((nid, s, e));
    };

    for &(nid, s, e) in &left_nodes {
        push_slice(nid, s, e, &mut scratch.ref_seq, &mut scratch.window_slices);
    }
    let anchor_pos_in_ref = scratch.ref_seq.len() + (anchor_off - anchor_start) as usize;
    push_slice(
        anchor_node,
        anchor_start,
        anchor_end,
        &mut scratch.ref_seq,
        &mut scratch.window_slices,
    );
    for &(nid, s, e) in &right_nodes {
        push_slice(nid, s, e, &mut scratch.ref_seq, &mut scratch.window_slices);
    }

    (anchor_pos_in_ref, is_pos)
}

/// Materialize per-base 1-based genomic coordinates ONLY for `ref_seq[win_start..win_end]`.
fn materialize_ref_gpos_window(
    nodes: &[NodeRecord],
    is_pos: bool,
    window_slices: &[(u16, u32, u32)],
    win_start: usize,
    win_end: usize,
    out_gpos: &mut Vec<u32>,
) {
    out_gpos.clear();
    out_gpos.reserve(win_end.saturating_sub(win_start));
    let mut cursor = 0usize;
    for &(nid, s, e) in window_slices {
        let slen = (e - s) as usize;
        let seg_end = cursor + slen;
        if seg_end <= win_start {
            cursor = seg_end;
            continue;
        }
        if cursor >= win_end {
            break;
        }
        let lo_rel = win_start.saturating_sub(cursor) as u32;
        let hi_rel = (win_end.min(seg_end) - cursor) as u32;
        let nd = &nodes[nid as usize];
        if is_pos {
            let base = nd.genomic_coord + s;
            for off in lo_rel..hi_rel {
                out_gpos.push(base + off);
            }
        } else {
            let top = nd.genomic_coord + nd.len - 1 - s;
            for off in lo_rel..hi_rel {
                out_gpos.push(top - off);
            }
        }
        cursor = seg_end;
    }
}

#[inline]
fn nodes_contiguous(prev: &NodeRecord, next: &NodeRecord, is_pos: bool) -> bool {
    if is_pos {
        prev.genomic_coord + prev.len == next.genomic_coord
    } else {
        next.genomic_coord + next.len == prev.genomic_coord
    }
}

fn best_next_node(
    nodes: &[NodeRecord],
    anno_jncs: &[langur_core::index::AnnoJunctionRecord],
    cur: u16,
    is_pos: bool,
) -> Option<u16> {
    let cur_i = cur as usize;
    // Prefer contiguous adjacent exonic node first (multi-node exons!)
    if cur_i + 1 < nodes.len() && nodes_contiguous(&nodes[cur_i], &nodes[cur_i + 1], is_pos) {
        return Some(cur + 1);
    }
    // Otherwise pick the highest tx_support annotated forward splice junction leaving `cur`
    let start = anno_jncs.partition_point(|j| j.src_node < cur);
    let mut best: Option<(u16, u16)> = None;
    for j in &anno_jncs[start..] {
        if j.src_node != cur {
            break;
        }
        if j.dst_node > cur && best.is_none_or(|b| j.tx_support > b.1) {
            best = Some((j.dst_node, j.tx_support));
        }
    }
    best.map(|b| b.0)
}

fn best_prev_node(
    nodes: &[NodeRecord],
    anno_by_dst: &[langur_core::index::AnnoJunctionRecord],
    cur: u16,
    is_pos: bool,
) -> Option<u16> {
    let cur_i = cur as usize;
    if cur_i > 0 && nodes_contiguous(&nodes[cur_i - 1], &nodes[cur_i], is_pos) {
        return Some(cur - 1);
    }
    let start = anno_by_dst.partition_point(|j| j.dst_node < cur);
    let mut best: Option<(u16, u16)> = None;
    for j in &anno_by_dst[start..] {
        if j.dst_node != cur {
            break;
        }
        if j.src_node < cur && best.is_none_or(|b| j.tx_support > b.1) {
            best = Some((j.src_node, j.tx_support));
        }
    }
    best.map(|b| b.0)
}

/// Raw CIGAR operation produced by local Gotoh traceback.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CigarOp {
    /// Aligned bases (match or mismatch): consumes `len` from both query and ref.
    M(u32),
    /// Insertion in query relative to reference: consumes `len` from query only.
    I(u32),
    /// Deletion from reference: consumes `len` from reference only.
    D(u32),
}

#[inline]
fn push_op(ops: &mut Vec<CigarOp>, op: CigarOp) {
    if let Some(last) = ops.last_mut() {
        match (last, op) {
            (CigarOp::M(a), CigarOp::M(b)) => {
                *a += b;
                return;
            }
            (CigarOp::I(a), CigarOp::I(b)) => {
                *a += b;
                return;
            }
            (CigarOp::D(a), CigarOp::D(b)) => {
                *a += b;
                return;
            }
            _ => {}
        }
    }
    ops.push(op);
}

/// Returns `true` iff every DP score and affine prefix-max intermediate is provably bounded
/// within `[-10_000, +10_000]` (leaving >13,000 headroom above `INDEL_NEG_INF_I16`) and
/// `gap_extend >= gap_open` so the horizontal `E` recurrence decouples exactly from `H`.
#[inline]
fn indel_fits_i16(qlen: usize, rlen: usize, cfg: &AlignConfig) -> bool {
    if cfg.match_score < 0
        || cfg.mismatch_penalty > 0
        || cfg.ambig_score > 0
        || cfg.gap_open > 0
        || cfg.gap_extend > 0
        || cfg.gap_extend < cfg.gap_open
        || -cfg.gap_extend > 150
    {
        return false;
    }
    let max_mag = cfg
        .match_score
        .max(-cfg.mismatch_penalty)
        .max(-cfg.ambig_score)
        .max(-cfg.gap_open)
        .max(-cfg.gap_extend);
    max_mag <= 250 && ((qlen + rlen + 100) as i64) * (max_mag as i64) <= 10_000
}

/// Returns `true` iff every Suzuki-Kasahara difference variable (`u, v in [-O, M+O]`,
/// `x, y in [-O, -E]`, `a, b in [-2O, M+O-E]`, `z in [-P, M+O-E]`, and sentinel intermediates
/// `[-64 - (M+O), -64 + P - E]`) fits strictly inside `i8` with sentinel `-64` (`-32 + -32`),
/// assuming `indel_fits_i16(qlen, rlen, cfg)` already holds.
#[inline]
fn indel_fits_i8(cfg: &AlignConfig) -> bool {
    let max_mag = cfg
        .match_score
        .max(-cfg.mismatch_penalty)
        .max(-cfg.ambig_score)
        .max(-cfg.gap_open)
        .max(-cfg.gap_extend);
    max_mag <= 10
}

/// Exact scalar `i32` fallback for `banded_gotoh_align` (used only when scores or lengths
/// exceed the provable `i16` safety envelope).
fn banded_gotoh_align_i32(
    query: &[u8],
    reference: &[u8],
    cfg: &AlignConfig,
    min_score: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<(i32, usize, Vec<CigarOp>)> {
    let qlen = query.len();
    let rlen = reference.len();
    if qlen == 0 || rlen == 0 {
        return None;
    }

    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;
    let ambig_sc = cfg.ambig_score;
    let gap_open = cfg.gap_open;
    let gap_ext = cfg.gap_extend;

    let needed = (qlen + 1) * INDEL_BW;
    if dp_trace.len() < needed {
        dp_trace.resize(needed, 0);
    }

    let mut h = [INDEL_NEG_INF; INDEL_BW + 1];
    let mut f = [INDEL_NEG_INF; INDEL_BW + 1];

    // Row 0: free leading reference offset across `j in 0..=min(rlen, INDEL_HALF_BAND)`!
    let j0_hi = rlen.min(INDEL_HALF_BAND);
    for j in 0..=j0_hi {
        let off = INDEL_HALF_BAND + j;
        h[off] = 0;
        dp_trace[off] = 0; // start sentinel
    }

    let mut best_end_score = INDEL_NEG_INF;
    let mut best_end_j = 0usize;
    let mut global_peak = 0i32;

    let mut tb_row = [0u8; INDEL_BW];

    for i in 1..=qlen {
        let qb = query[i - 1];
        let j_lo = i.saturating_sub(INDEL_HALF_BAND);
        let j_hi = (i + INDEL_HALF_BAND).min(rlen);
        if j_lo > j_hi {
            return None;
        }
        let off_lo = (j_lo + INDEL_HALF_BAND) - i;
        let off_hi = (j_hi + INDEL_HALF_BAND) - i;
        let row_off = i * INDEL_BW;

        let mut row_max = INDEL_NEG_INF;
        let (start_off, start_j, mut prev_h, mut prev_e, has_left) = if j_lo == 0 {
            let f0 = gap_open + ((i - 1) as i32) * gap_ext;
            h[off_lo] = f0;
            f[off_lo] = f0;
            row_max = f0;
            dp_trace[row_off + off_lo] = 2 | if i > 1 { 8 } else { 0 };
            (off_lo + 1, 1usize, f0, INDEL_NEG_INF, true)
        } else {
            (off_lo, j_lo, INDEL_NEG_INF, INDEL_NEG_INF, false)
        };

        if start_off <= off_hi {
            for off in start_off..=off_hi {
                let j = start_j + (off - start_off);
                let rb = reference[j - 1];
                let sub = if qb == b'N' || rb == b'N' {
                    ambig_sc
                } else if qb == rb {
                    match_sc
                } else {
                    mm_pen
                };
                let diag = h[off] + sub;
                let open_f = h[off + 1] + gap_open;
                let ext_f = f[off + 1] + gap_ext;
                let f_is_ext = ext_f >= open_f;
                let f_sc = ext_f.max(open_f);
                f[off] = f_sc;
                let df_is_f = f_sc > diag;
                h[off] = diag.max(f_sc);
                tb_row[off] = (if df_is_f { 2u8 } else { 0u8 }) | (if f_is_ext { 8u8 } else { 0u8 });
            }
            if off_hi == INDEL_BW - 1 {
                f[INDEL_BW - 1] = INDEL_NEG_INF;
                tb_row[INDEL_BW - 1] &= !8u8;
            }

            let e_start = if !has_left {
                let df0 = h[start_off];
                prev_h = df0;
                prev_e = INDEL_NEG_INF;
                row_max = row_max.max(df0);
                dp_trace[row_off + start_off] = tb_row[start_off];
                start_off + 1
            } else {
                start_off
            };

            let trace_row = &mut dp_trace[row_off..row_off + INDEL_BW];
            for off in e_start..=off_hi {
                let open_e = prev_h + gap_open;
                let ext_e = prev_e + gap_ext;
                let e_is_ext = ext_e >= open_e;
                let e_sc = ext_e.max(open_e);
                let df_sc = h[off];
                let tb0 = tb_row[off];
                let e_wins = (e_sc > df_sc) || (e_sc == df_sc && (tb0 & 2) != 0);
                let h_sc = df_sc.max(e_sc);
                h[off] = h_sc;
                trace_row[off] = (if e_wins { 1u8 } else { tb0 & 2 })
                    | (if e_is_ext { 4u8 } else { 0u8 })
                    | (tb0 & 8);
                prev_h = h_sc;
                prev_e = e_sc;
                row_max = row_max.max(h_sc);
            }
        }

        if row_max > global_peak {
            global_peak = row_max;
        }
        if row_max < global_peak - INDEL_X_DROP {
            return None;
        }
        let rem_max = ((qlen - i) as i32) * match_sc;
        if row_max + rem_max < min_score {
            return None;
        }

        if i == qlen {
            for (off, &hv) in h.iter().enumerate().take(off_hi + 1).skip(off_lo) {
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = off + qlen - INDEL_HALF_BAND;
                }
            }
        }
    }

    if best_end_score < min_score || best_end_j == 0 {
        return None;
    }
    Some(banded_gotoh_traceback(dp_trace, qlen, best_end_score, best_end_j))
}

#[inline]
fn banded_gotoh_traceback(
    dp_trace: &[u8],
    qlen: usize,
    best_end_score: i32,
    best_end_j: usize,
) -> (i32, usize, Vec<CigarOp>) {
    let mut ops_rev: Vec<CigarOp> = Vec::with_capacity(16);
    let mut ci = qlen;
    let mut cj = best_end_j;
    let mut state = 0u8; // 0 = H, 1 = E (del from ref, j--), 2 = F (ins in query, i--)

    while ci > 0 {
        let off = (cj + INDEL_HALF_BAND) - ci;
        let tb = dp_trace[ci * INDEL_BW + off];
        if state == 0 {
            let h_src = tb & 3;
            if h_src == 0 {
                push_op(&mut ops_rev, CigarOp::M(1));
                ci -= 1;
                cj -= 1;
            } else if h_src == 1 {
                state = 1;
            } else {
                state = 2;
            }
        } else if state == 1 {
            push_op(&mut ops_rev, CigarOp::D(1));
            cj -= 1;
            if (tb & 4) == 0 {
                state = 0;
            }
        } else {
            push_op(&mut ops_rev, CigarOp::I(1));
            ci -= 1;
            if (tb & 8) == 0 {
                state = 0;
            }
        }
    }
    ops_rev.reverse();
    (best_end_score, cj, ops_rev)
}

/// Anti-diagonal traceback for `banded_gotoh_align_i16`.
///
/// Each byte encodes 4 independent flags per cell:
/// - bit 0 (`1`): `max(E, F) > diag` (`0` = diag, `1` = gap)
/// - bit 1 (`2`): `F > E` (when bit 0 is set: `0` = E deletion, `1` = F insertion)
/// - bit 2 (`4`): `ext_e >= open_e`
/// - bit 3 (`8`): `ext_f >= open_f`
#[inline]
fn banded_gotoh_traceback_ad(
    dp_trace: &[u8],
    qlen: usize,
    best_end_score: i32,
    best_end_j: usize,
) -> (i32, usize, Vec<CigarOp>) {
    let mut ops_rev: Vec<CigarOp> = Vec::with_capacity(16);
    let mut ci = qlen;
    let mut cj = best_end_j;
    let mut state = 0u8; // 0 = H, 1 = E (del from ref, j--), 2 = F (ins in query, i--)

    while ci > 0 {
        let d = ci + cj;
        let t = ci + AD_HALF - ((d + 1) >> 1);
        let tb = dp_trace[d * AD_STRIDE + t];
        if state == 0 {
            if (tb & 1) == 0 {
                push_op(&mut ops_rev, CigarOp::M(1));
                ci -= 1;
                cj -= 1;
            } else if (tb & 2) == 0 {
                state = 1;
            } else {
                state = 2;
            }
        } else if state == 1 {
            push_op(&mut ops_rev, CigarOp::D(1));
            cj -= 1;
            if (tb & 4) == 0 {
                state = 0;
            }
        } else {
            push_op(&mut ops_rev, CigarOp::I(1));
            ci -= 1;
            if (tb & 8) == 0 {
                state = 0;
            }
        }
    }
    ops_rev.reverse();
    (best_end_score, cj, ops_rev)
}

/// Fixed-width `N`-lane (`N` in `{16, 32, 48}`) anti-diagonal Gotoh DP kernel.
///
/// Every lane on anti-diagonal `d = i + j` depends only on `d - 2` (`h_diag`) and `d - 1`
/// (`h_prev`, `f_up`, `e_left`), so all `N` lanes execute with zero loop-carried dependencies.
/// When `PAIR_RMAX` is true (odd step of an even+odd pair), merges both `h_prev[k + 1]`
/// (the preceding even diagonal's cells for rows `m - 23..=m + 24`) and the new odd `h_sc`
/// into `rmax_out`, halving `row_max` memory traffic in the hot interior.
#[allow(clippy::too_many_arguments)]
fn ad_step_n<const N: usize, const HAS_N: bool, const PAIR_RMAX: bool>(
    q_slice: &[u8],
    r_slice: &[u8],
    h_diag: &mut [i16],
    h_prev: &[i16],
    f_up: &[i16],
    e_left: &[i16],
    f_out: &mut [i16],
    e_out: &mut [i16],
    trace_out: &mut [u8],
    rmax_out: &mut [i16],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_open: i16,
    gap_ext: i16,
) {
    let q_sl: &[u8; N] = q_slice[..N].try_into().unwrap();
    let r_sl: &[u8; N] = r_slice[..N].try_into().unwrap();
    let hd: &mut [i16; N] = (&mut h_diag[..N]).try_into().unwrap();
    let hp_up: &[i16; N] = h_prev[..N].try_into().unwrap();
    let hp_lt: &[i16; N] = h_prev[1..N + 1].try_into().unwrap();
    let fu: &[i16; N] = f_up[..N].try_into().unwrap();
    let el: &[i16; N] = e_left[..N].try_into().unwrap();
    let fo: &mut [i16; N] = (&mut f_out[..N]).try_into().unwrap();
    let eo: &mut [i16; N] = (&mut e_out[..N]).try_into().unwrap();
    let tr: &mut [u8; N] = (&mut trace_out[..N]).try_into().unwrap();
    if PAIR_RMAX {
        let rm: &mut [i16; N] = (&mut rmax_out[..N]).try_into().unwrap();
        for k in 0..N {
            let qb = q_sl[k];
            let rb = r_sl[k];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let diag = hd[k].saturating_add(sub);
            let open_f = hp_up[k].saturating_add(gap_open);
            let ext_f = fu[k].saturating_add(gap_ext);
            let f_sc = ext_f.max(open_f);
            let h_left_v = hp_lt[k];
            let open_e = h_left_v.saturating_add(gap_open);
            let ext_e = el[k].saturating_add(gap_ext);
            let e_sc = ext_e.max(open_e);
            let ef_sc = e_sc.max(f_sc);
            let h_sc = diag.max(ef_sc);
            hd[k] = h_sc;
            fo[k] = f_sc;
            eo[k] = e_sc;
            rm[k] = rm[k].max(h_sc.max(h_left_v));
            tr[k] = ((ef_sc > diag) as u8)
                | (((f_sc > e_sc) as u8) << 1)
                | (((ext_e >= open_e) as u8) << 2)
                | (((ext_f >= open_f) as u8) << 3);
        }
    } else {
        for k in 0..N {
            let qb = q_sl[k];
            let rb = r_sl[k];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let diag = hd[k].saturating_add(sub);
            let open_f = hp_up[k].saturating_add(gap_open);
            let ext_f = fu[k].saturating_add(gap_ext);
            let f_sc = ext_f.max(open_f);
            let open_e = hp_lt[k].saturating_add(gap_open);
            let ext_e = el[k].saturating_add(gap_ext);
            let e_sc = ext_e.max(open_e);
            let ef_sc = e_sc.max(f_sc);
            let h_sc = diag.max(ef_sc);
            hd[k] = h_sc;
            fo[k] = f_sc;
            eo[k] = e_sc;
            tr[k] = ((ef_sc > diag) as u8)
                | (((f_sc > e_sc) as u8) << 1)
                | (((ext_e >= open_e) as u8) << 2)
                | (((ext_f >= open_f) as u8) << 3);
        }
    }
}

/// Anti-diagonal (`d = i + j`) `i16` banded Gotoh affine-gap DP (`±INDEL_HALF_BAND`,
/// `const HAS_N: bool`), bitwise identical to `banded_gotoh_align_i32`.
///
/// Reverses `reference[..r_used]` once into a stack-padded buffer so `query`, `ref_rev`,
/// `row_max`, and anti-diagonal traceback writes are all contiguous unit-stride slices.
/// Each anti-diagonal updates at most 48 SIMD lanes in a single pass with zero horizontal
/// loop-carried dependencies, shrinking width (`16 -> 32 -> 48 -> 32 -> 16`) across the
/// triangular ramp-up and ramp-down corners and checking exact per-row X-drop/`min_score`
/// as each row completes.
fn banded_gotoh_align_i16<const HAS_N: bool>(
    query: &[u8],
    reference: &[u8],
    cfg: &AlignConfig,
    min_score: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<(i32, usize, Vec<CigarOp>)> {
    let qlen = query.len();
    let rlen = reference.len();
    if qlen > rlen + INDEL_HALF_BAND {
        return None;
    }
    let r_used = rlen.min(qlen + INDEL_HALF_BAND);
    let d_max = qlen + r_used;

    let needed = (d_max + 1) * AD_STRIDE;
    if dp_trace.len() < needed {
        dp_trace.resize(needed, 0);
    }

    let q_need = qlen + Q_PAD_L + Q_PAD_R;
    let r_need = r_used + R_PAD_L + R_PAD_R;
    let row_need = qlen + ROW_PAD_L + ROW_PAD_R + 1;

    // Pad with distinct non-DNA sentinels (`1u8` vs `2u8`) so out-of-bounds lanes never match.
    let mut q_stack = [1u8; 256];
    let mut r_stack = [2u8; 320];
    let mut row_stack = [INDEL_NEG_INF_I16; 256];
    let mut q_vec: Vec<u8>;
    let mut r_vec: Vec<u8>;
    let mut row_vec: Vec<i16>;

    let q_pad: &mut [u8] = if q_need <= q_stack.len() {
        &mut q_stack[..q_need]
    } else {
        q_vec = vec![1u8; q_need];
        &mut q_vec
    };
    let r_rev_pad: &mut [u8] = if r_need <= r_stack.len() {
        &mut r_stack[..r_need]
    } else {
        r_vec = vec![2u8; r_need];
        &mut r_vec
    };
    let row_max: &mut [i16] = if row_need <= row_stack.len() {
        &mut row_stack[..row_need]
    } else {
        row_vec = vec![INDEL_NEG_INF_I16; row_need];
        &mut row_vec
    };

    q_pad[Q_PAD_L..Q_PAD_L + qlen].copy_from_slice(query);
    for (dst, &src) in r_rev_pad[R_PAD_L..R_PAD_L + r_used]
        .iter_mut()
        .zip(reference[..r_used].iter().rev())
    {
        *dst = src;
    }

    let match_sc = cfg.match_score as i16;
    let mm_pen = cfg.mismatch_penalty as i16;
    let ambig_sc = cfg.ambig_score as i16;
    let gap_open = cfg.gap_open as i16;
    let gap_ext = cfg.gap_extend as i16;

    // Even anti-diagonals `d = 2m`: active lanes `t in 0..=48` (`j - i = 48 - 2t`).
    // Odd anti-diagonals `d = 2m + 1`: active lanes at `1..=48` (`j - i = 49 - 2t`),
    // with permanent `INDEL_NEG_INF_I16` sentinels at indices `0` (+49) and `49` (-49).
    let mut h_even = [INDEL_NEG_INF_I16; AD_EVEN_LANES];
    let mut e_even = [INDEL_NEG_INF_I16; AD_EVEN_LANES];
    let mut f_even = [INDEL_NEG_INF_I16; AD_EVEN_LANES];
    let mut h_odd = [INDEL_NEG_INF_I16; AD_ODD_LANES + 2];
    let mut e_odd = [INDEL_NEG_INF_I16; AD_ODD_LANES + 2];
    let mut f_odd = [INDEL_NEG_INF_I16; AD_ODD_LANES + 2];

    h_even[AD_HALF] = 0; // (0, 0) on d = 0

    let j0_hi = r_used.min(INDEL_HALF_BAND);
    let i0_hi = qlen.min(INDEL_HALF_BAND);
    let d_q_lo = qlen + qlen.saturating_sub(INDEL_HALF_BAND);
    let d_q_hi = qlen + (qlen + INDEL_HALF_BAND).min(r_used);

    let mut best_end_score = INDEL_NEG_INF;
    let mut best_end_j = 0usize;
    let mut global_peak = 0i32;
    let mut next_check_row = 1usize;

    // Paired interior extends as long as every lane has `0 <= j <= r_used`.
    let full_interior_end = if 2 * r_used > INDEL_HALF_BAND + 1 {
        (2 * r_used - INDEL_HALF_BAND - 1).min(d_max)
    } else {
        0
    };
    let pre_q_end = full_interior_end.min(d_q_lo.saturating_sub(1));

    let mut d = 1usize;
    let mut dummy_rmax = [INDEL_NEG_INF_I16; AD_ODD_LANES];

    // Phase 1: Ramp-up (`d = 1..=min(INDEL_HALF_BAND, d_max)`), growing width `16 -> 32 -> 48`.
    let phase1_end = INDEL_HALF_BAND.min(d_max);
    while d <= phase1_end {
        let m = d >> 1;
        let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
        if (d & 1) == 1 {
            let q_start = Q_PAD_L + m - AD_HALF;
            let r_start = R_PAD_L + r_used - (m + AD_HALF);
            if d <= 15 {
                ad_step_n::<16, HAS_N, false>(
                    &q_pad[q_start + 16..],
                    &r_rev_pad[r_start + 16..],
                    &mut h_odd[17..],
                    &h_even[16..],
                    &f_even[16..],
                    &e_even[17..],
                    &mut f_odd[17..],
                    &mut e_odd[17..],
                    &mut trace_diag[16..],
                    &mut dummy_rmax,
                    match_sc,
                    mm_pen,
                    ambig_sc,
                    gap_open,
                    gap_ext,
                );
            } else if d <= 31 {
                ad_step_n::<32, HAS_N, false>(
                    &q_pad[q_start + 8..],
                    &r_rev_pad[r_start + 8..],
                    &mut h_odd[9..],
                    &h_even[8..],
                    &f_even[8..],
                    &e_even[9..],
                    &mut f_odd[9..],
                    &mut e_odd[9..],
                    &mut trace_diag[8..],
                    &mut dummy_rmax,
                    match_sc,
                    mm_pen,
                    ambig_sc,
                    gap_open,
                    gap_ext,
                );
            } else {
                ad_step_n::<48, HAS_N, false>(
                    &q_pad[q_start..],
                    &r_rev_pad[r_start..],
                    &mut h_odd[1..],
                    &h_even,
                    &f_even[0..],
                    &e_even[1..],
                    &mut f_odd[1..],
                    &mut e_odd[1..],
                    &mut trace_diag[0..],
                    &mut dummy_rmax,
                    match_sc,
                    mm_pen,
                    ambig_sc,
                    gap_open,
                    gap_ext,
                );
            }
            if d <= j0_hi {
                let t0 = AD_HALF - m;
                h_odd[t0] = 0;
                e_odd[t0] = INDEL_NEG_INF_I16;
                f_odd[t0] = INDEL_NEG_INF_I16;
            }
            if d <= i0_hi {
                let tc = m + 1 + AD_HALF;
                let f0 = gap_open + ((d - 1) as i16) * gap_ext;
                h_odd[tc] = f0;
                f_odd[tc] = f0;
                e_odd[tc] = INDEL_NEG_INF_I16;
                trace_diag[tc - 1] = 1 | 2 | if d > 1 { 8 } else { 0 };
            }
            let j_top = m + 1 + AD_HALF;
            let t_lo = j_top.saturating_sub(r_used).max(AD_HALF.saturating_sub(m).max(1));
            let t_hi = j_top.min(AD_ODD_LANES);
            if t_lo <= t_hi {
                let r_off = ROW_PAD_L + m - AD_HALF;
                for t in t_lo..=t_hi {
                    row_max[r_off + t] = row_max[r_off + t].max(h_odd[t]);
                }
            }
            if d >= d_q_lo && d <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = h_odd[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        } else {
            let q_start = Q_PAD_L + m - AD_HALF - 1;
            let r_start = R_PAD_L + r_used - (m + AD_HALF);
            if d <= 14 {
                ad_step_n::<16, HAS_N, false>(
                    &q_pad[q_start + 16..],
                    &r_rev_pad[r_start + 16..],
                    &mut h_even[16..],
                    &h_odd[16..],
                    &f_odd[16..],
                    &e_odd[17..],
                    &mut f_even[16..],
                    &mut e_even[16..],
                    &mut trace_diag[16..],
                    &mut dummy_rmax,
                    match_sc,
                    mm_pen,
                    ambig_sc,
                    gap_open,
                    gap_ext,
                );
            } else if d <= 30 {
                ad_step_n::<32, HAS_N, false>(
                    &q_pad[q_start + 8..],
                    &r_rev_pad[r_start + 8..],
                    &mut h_even[8..],
                    &h_odd[8..],
                    &f_odd[8..],
                    &e_odd[9..],
                    &mut f_even[8..],
                    &mut e_even[8..],
                    &mut trace_diag[8..],
                    &mut dummy_rmax,
                    match_sc,
                    mm_pen,
                    ambig_sc,
                    gap_open,
                    gap_ext,
                );
            } else {
                ad_step_n::<48, HAS_N, false>(
                    &q_pad[q_start..],
                    &r_rev_pad[r_start..],
                    &mut h_even[0..],
                    &h_odd[0..],
                    &f_odd[0..],
                    &e_odd[1..],
                    &mut f_even[0..],
                    &mut e_even[0..],
                    &mut trace_diag[0..],
                    &mut dummy_rmax,
                    match_sc,
                    mm_pen,
                    ambig_sc,
                    gap_open,
                    gap_ext,
                );
                f_even[0] = INDEL_NEG_INF_I16;
                trace_diag[0] &= !8u8;
                let qb = q_pad[q_start + AD_ODD_LANES];
                let rb = r_rev_pad[r_start + AD_ODD_LANES];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let diag = h_even[AD_ODD_LANES].saturating_add(sub);
                let open_f = h_odd[AD_ODD_LANES].saturating_add(gap_open);
                let ext_f = f_odd[AD_ODD_LANES].saturating_add(gap_ext);
                let f_sc = ext_f.max(open_f);
                h_even[AD_ODD_LANES] = diag.max(f_sc);
                f_even[AD_ODD_LANES] = f_sc;
                e_even[AD_ODD_LANES] = INDEL_NEG_INF_I16;
                trace_diag[AD_ODD_LANES] = (if f_sc > diag { 1u8 | 2u8 } else { 0u8 })
                    | if ext_f >= open_f { 8u8 } else { 0u8 };
            }
            if d <= j0_hi {
                let t0 = AD_HALF - m;
                h_even[t0] = 0;
                e_even[t0] = INDEL_NEG_INF_I16;
                f_even[t0] = INDEL_NEG_INF_I16;
            }
            if d <= i0_hi {
                let tc = m + AD_HALF;
                let f0 = gap_open + ((d - 1) as i16) * gap_ext;
                h_even[tc] = f0;
                f_even[tc] = f0;
                e_even[tc] = INDEL_NEG_INF_I16;
                trace_diag[tc] = 1 | 2 | 8;
            }
            let j_top = m + AD_HALF;
            let t_lo = j_top.saturating_sub(r_used).max(AD_HALF - m);
            let t_hi = j_top.min(AD_ODD_LANES);
            if t_lo <= t_hi {
                let r_off = ROW_PAD_L + m - AD_HALF;
                for t in t_lo..=t_hi {
                    row_max[r_off + t] = row_max[r_off + t].max(h_even[t]);
                }
            }
            if d >= d_q_lo && d <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = h_even[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        }
        let done_d = next_check_row + (next_check_row + INDEL_HALF_BAND).min(r_used);
        if d == done_d {
            let rm = row_max[ROW_PAD_L + next_check_row] as i32;
            if rm > global_peak {
                global_peak = rm;
            }
            if rm < global_peak - INDEL_X_DROP {
                return None;
            }
            let rem_max = ((qlen - next_check_row) as i32) * (match_sc as i32);
            if rm + rem_max < min_score {
                return None;
            }
            next_check_row += 1;
        }
        d += 1;
    }

    // Phase 2 entry: odd `d = INDEL_HALF_BAND + 1` (aligns loop to even/odd pairs).
    if d <= full_interior_end && (d & 1) == 1 {
        let m = d >> 1;
        let q_start = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);
        let r_off = ROW_PAD_L + m - AD_HALF + 1;
        let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
        ad_step_n::<48, HAS_N, true>(
            &q_pad[q_start..],
            &r_rev_pad[r_start..],
            &mut h_odd[1..],
            &h_even,
            &f_even[0..],
            &e_even[1..],
            &mut f_odd[1..],
            &mut e_odd[1..],
            &mut trace_diag[0..],
            &mut row_max[r_off..],
            match_sc,
            mm_pen,
            ambig_sc,
            gap_open,
            gap_ext,
        );
        if d >= d_q_lo && d <= d_q_hi {
            let tq = qlen + AD_HALF - m;
            let hv = h_odd[tq] as i32;
            if hv > best_end_score {
                best_end_score = hv;
                best_end_j = d - qlen;
            }
        }
        d += 1;
    }

    // Phase 2a: Hot paired `(even, odd)` interior before `i == qlen` enters the band.
    while d < pre_q_end {
        let m = d >> 1;
        let r_off = ROW_PAD_L + m - AD_HALF;
        let q_start_e = Q_PAD_L + m - AD_HALF - 1;
        let q_start_o = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);
        {
            let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
            ad_step_n::<48, HAS_N, false>(
                &q_pad[q_start_e..],
                &r_rev_pad[r_start..],
                &mut h_even[0..],
                &h_odd[0..],
                &f_odd[0..],
                &e_odd[1..],
                &mut f_even[0..],
                &mut e_even[0..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            f_even[0] = INDEL_NEG_INF_I16;
            trace_diag[0] &= !8u8;
            let qb = q_pad[q_start_e + AD_ODD_LANES];
            let rb = r_rev_pad[r_start + AD_ODD_LANES];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let diag = h_even[AD_ODD_LANES].saturating_add(sub);
            let open_f = h_odd[AD_ODD_LANES].saturating_add(gap_open);
            let ext_f = f_odd[AD_ODD_LANES].saturating_add(gap_ext);
            let f_sc = ext_f.max(open_f);
            h_even[AD_ODD_LANES] = diag.max(f_sc);
            f_even[AD_ODD_LANES] = f_sc;
            e_even[AD_ODD_LANES] = INDEL_NEG_INF_I16;
            trace_diag[AD_ODD_LANES] = (if f_sc > diag { 1u8 | 2u8 } else { 0u8 })
                | if ext_f >= open_f { 8u8 } else { 0u8 };

            let rm = row_max[r_off].max(h_even[0]) as i32;
            if rm > global_peak {
                global_peak = rm;
            }
            if rm < global_peak - INDEL_X_DROP {
                return None;
            }
            let rem_max = ((qlen - next_check_row) as i32) * (match_sc as i32);
            if rm + rem_max < min_score {
                return None;
            }
            next_check_row += 1;
        }
        {
            let d1 = d + 1;
            let trace_diag = &mut dp_trace[d1 * AD_STRIDE..(d1 + 1) * AD_STRIDE];
            ad_step_n::<48, HAS_N, true>(
                &q_pad[q_start_o..],
                &r_rev_pad[r_start..],
                &mut h_odd[1..],
                &h_even,
                &f_even[0..],
                &e_even[1..],
                &mut f_odd[1..],
                &mut e_odd[1..],
                &mut trace_diag[0..],
                &mut row_max[r_off + 1..],
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
        }
        d += 2;
    }

    // Phase 2b: Paired interior after `i == qlen` enters, shrinking active width `48 -> 32 -> 16`.
    let p2b_48_end = full_interior_end.min(2 * qlen.saturating_sub(6));
    while d < p2b_48_end {
        let m = d >> 1;
        let tq = qlen + AD_HALF - m;
        let r_off = ROW_PAD_L + m - AD_HALF;
        let q_start_e = Q_PAD_L + m - AD_HALF - 1;
        let q_start_o = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);
        {
            let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
            ad_step_n::<48, HAS_N, false>(
                &q_pad[q_start_e..],
                &r_rev_pad[r_start..],
                &mut h_even[0..],
                &h_odd[0..],
                &f_odd[0..],
                &e_odd[1..],
                &mut f_even[0..],
                &mut e_even[0..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            f_even[0] = INDEL_NEG_INF_I16;
            trace_diag[0] &= !8u8;
            let qb = q_pad[q_start_e + AD_ODD_LANES];
            let rb = r_rev_pad[r_start + AD_ODD_LANES];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let diag = h_even[AD_ODD_LANES].saturating_add(sub);
            let open_f = h_odd[AD_ODD_LANES].saturating_add(gap_open);
            let ext_f = f_odd[AD_ODD_LANES].saturating_add(gap_ext);
            let f_sc = ext_f.max(open_f);
            h_even[AD_ODD_LANES] = diag.max(f_sc);
            f_even[AD_ODD_LANES] = f_sc;
            e_even[AD_ODD_LANES] = INDEL_NEG_INF_I16;
            trace_diag[AD_ODD_LANES] = (if f_sc > diag { 1u8 | 2u8 } else { 0u8 })
                | if ext_f >= open_f { 8u8 } else { 0u8 };

            let rm = row_max[r_off].max(h_even[0]) as i32;
            if rm > global_peak {
                global_peak = rm;
            }
            if rm < global_peak - INDEL_X_DROP {
                return None;
            }
            let rem_max = ((qlen - next_check_row) as i32) * (match_sc as i32);
            if rm + rem_max < min_score {
                return None;
            }
            next_check_row += 1;
            if d >= d_q_lo && d <= d_q_hi {
                let hv = h_even[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        }
        {
            let d1 = d + 1;
            let trace_diag = &mut dp_trace[d1 * AD_STRIDE..(d1 + 1) * AD_STRIDE];
            ad_step_n::<48, HAS_N, true>(
                &q_pad[q_start_o..],
                &r_rev_pad[r_start..],
                &mut h_odd[1..],
                &h_even,
                &f_even[0..],
                &e_even[1..],
                &mut f_odd[1..],
                &mut e_odd[1..],
                &mut trace_diag[0..],
                &mut row_max[r_off + 1..],
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            if d1 >= d_q_lo && d1 <= d_q_hi {
                let hv = h_odd[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d1 - qlen;
                }
            }
        }
        d += 2;
    }

    let p2b_32_end = full_interior_end.min(2 * (qlen + 10));
    while d < p2b_32_end {
        let m = d >> 1;
        let tq = qlen + AD_HALF - m;
        let r_off = ROW_PAD_L + m - AD_HALF;
        let q_start_e = Q_PAD_L + m - AD_HALF - 1;
        let q_start_o = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);
        {
            let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
            ad_step_n::<32, HAS_N, false>(
                &q_pad[q_start_e..],
                &r_rev_pad[r_start..],
                &mut h_even[0..],
                &h_odd[0..],
                &f_odd[0..],
                &e_odd[1..],
                &mut f_even[0..],
                &mut e_even[0..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            f_even[0] = INDEL_NEG_INF_I16;
            trace_diag[0] &= !8u8;
            let rm = row_max[r_off].max(h_even[0]) as i32;
            if rm > global_peak {
                global_peak = rm;
            }
            if rm < global_peak - INDEL_X_DROP {
                return None;
            }
            let rem_max = ((qlen - next_check_row) as i32) * (match_sc as i32);
            if rm + rem_max < min_score {
                return None;
            }
            next_check_row += 1;
            if d >= d_q_lo && d <= d_q_hi {
                let hv = h_even[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        }
        {
            let d1 = d + 1;
            let trace_diag = &mut dp_trace[d1 * AD_STRIDE..(d1 + 1) * AD_STRIDE];
            ad_step_n::<32, HAS_N, true>(
                &q_pad[q_start_o..],
                &r_rev_pad[r_start..],
                &mut h_odd[1..],
                &h_even,
                &f_even[0..],
                &e_even[1..],
                &mut f_odd[1..],
                &mut e_odd[1..],
                &mut trace_diag[0..],
                &mut row_max[r_off + 1..],
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            if d1 >= d_q_lo && d1 <= d_q_hi {
                let hv = h_odd[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d1 - qlen;
                }
            }
        }
        d += 2;
    }

    while d < full_interior_end {
        let m = d >> 1;
        let tq = qlen + AD_HALF - m;
        let r_off = ROW_PAD_L + m - AD_HALF;
        let q_start_e = Q_PAD_L + m - AD_HALF - 1;
        let q_start_o = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);
        {
            let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
            ad_step_n::<16, HAS_N, false>(
                &q_pad[q_start_e..],
                &r_rev_pad[r_start..],
                &mut h_even[0..],
                &h_odd[0..],
                &f_odd[0..],
                &e_odd[1..],
                &mut f_even[0..],
                &mut e_even[0..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            f_even[0] = INDEL_NEG_INF_I16;
            trace_diag[0] &= !8u8;
            let rm = row_max[r_off].max(h_even[0]) as i32;
            if rm > global_peak {
                global_peak = rm;
            }
            if rm < global_peak - INDEL_X_DROP {
                return None;
            }
            let rem_max = ((qlen - next_check_row) as i32) * (match_sc as i32);
            if rm + rem_max < min_score {
                return None;
            }
            next_check_row += 1;
            if d >= d_q_lo && d <= d_q_hi {
                let hv = h_even[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        }
        {
            let d1 = d + 1;
            let trace_diag = &mut dp_trace[d1 * AD_STRIDE..(d1 + 1) * AD_STRIDE];
            ad_step_n::<16, HAS_N, true>(
                &q_pad[q_start_o..],
                &r_rev_pad[r_start..],
                &mut h_odd[1..],
                &h_even,
                &f_even[0..],
                &e_even[1..],
                &mut f_odd[1..],
                &mut e_odd[1..],
                &mut trace_diag[0..],
                &mut row_max[r_off + 1..],
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            if d1 >= d_q_lo && d1 <= d_q_hi {
                let hv = h_odd[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d1 - qlen;
                }
            }
        }
        d += 2;
    }

    // Single final corner cell `(qlen, qlen + INDEL_HALF_BAND)` when `r_used == qlen + INDEL_HALF_BAND`.
    if d == d_max && r_used == qlen + INDEL_HALF_BAND && d > INDEL_HALF_BAND {
        let qb = query[qlen - 1];
        let rb = reference[r_used - 1];
        let mut sub = if qb == rb { match_sc } else { mm_pen };
        if HAS_N && (qb == b'N' || rb == b'N') {
            sub = ambig_sc;
        }
        let diag = h_even[0].saturating_add(sub);
        let open_e = h_odd[1].saturating_add(gap_open);
        let ext_e = e_odd[1].saturating_add(gap_ext);
        let e_sc = ext_e.max(open_e);
        let h_sc = diag.max(e_sc);
        dp_trace[d * AD_STRIDE] = ((e_sc > diag) as u8) | (((ext_e >= open_e) as u8) << 2);
        let rm = row_max[ROW_PAD_L + qlen].max(h_sc) as i32;
        if rm > global_peak {
            global_peak = rm;
        }
        if rm < global_peak - INDEL_X_DROP || rm < min_score {
            return None;
        }
        let hv = h_sc as i32;
        if hv > best_end_score {
            best_end_score = hv;
            best_end_j = r_used;
        }
        if best_end_score < min_score || best_end_j == 0 {
            return None;
        }
        return Some(banded_gotoh_traceback_ad(dp_trace, qlen, best_end_score, best_end_j));
    }

    // Phase 3: Remaining anti-diagonals when `r_used < qlen + INDEL_HALF_BAND`.
    while d <= d_max {
        let m = d >> 1;
        let trace_diag = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
        if (d & 1) == 1 {
            let q_start = Q_PAD_L + m - AD_HALF;
            let r_start = R_PAD_L + r_used - (m + AD_HALF);
            ad_step_n::<48, HAS_N, false>(
                &q_pad[q_start..],
                &r_rev_pad[r_start..],
                &mut h_odd[1..],
                &h_even,
                &f_even[0..],
                &e_even[1..],
                &mut f_odd[1..],
                &mut e_odd[1..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            let j_top = m + 1 + AD_HALF;
            let t_lo = j_top.saturating_sub(r_used).max(1);
            let t_hi = j_top.min(AD_ODD_LANES);
            if t_lo <= t_hi {
                let r_off = ROW_PAD_L + m - AD_HALF;
                for t in t_lo..=t_hi {
                    row_max[r_off + t] = row_max[r_off + t].max(h_odd[t]);
                }
            }
            if d >= d_q_lo && d <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = h_odd[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        } else {
            let q_start = Q_PAD_L + m - AD_HALF - 1;
            let r_start = R_PAD_L + r_used - (m + AD_HALF);
            ad_step_n::<48, HAS_N, false>(
                &q_pad[q_start..],
                &r_rev_pad[r_start..],
                &mut h_even[0..],
                &h_odd[0..],
                &f_odd[0..],
                &e_odd[1..],
                &mut f_even[0..],
                &mut e_even[0..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_open,
                gap_ext,
            );
            f_even[0] = INDEL_NEG_INF_I16;
            trace_diag[0] &= !8u8;
            let qb = q_pad[q_start + AD_ODD_LANES];
            let rb = r_rev_pad[r_start + AD_ODD_LANES];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let diag = h_even[AD_ODD_LANES].saturating_add(sub);
            let open_f = h_odd[AD_ODD_LANES].saturating_add(gap_open);
            let ext_f = f_odd[AD_ODD_LANES].saturating_add(gap_ext);
            let f_sc = ext_f.max(open_f);
            h_even[AD_ODD_LANES] = diag.max(f_sc);
            f_even[AD_ODD_LANES] = f_sc;
            e_even[AD_ODD_LANES] = INDEL_NEG_INF_I16;
            trace_diag[AD_ODD_LANES] = (if f_sc > diag { 1u8 | 2u8 } else { 0u8 })
                | if ext_f >= open_f { 8u8 } else { 0u8 };

            let j_top = m + AD_HALF;
            let t_lo = j_top.saturating_sub(r_used);
            let t_hi = j_top.min(AD_ODD_LANES);
            if t_lo <= t_hi {
                let r_off = ROW_PAD_L + m - AD_HALF;
                for t in t_lo..=t_hi {
                    row_max[r_off + t] = row_max[r_off + t].max(h_even[t]);
                }
            }
            if d >= d_q_lo && d <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = h_even[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        }
        if next_check_row <= qlen {
            let done_d = next_check_row + (next_check_row + INDEL_HALF_BAND).min(r_used);
            if d == done_d {
                let rm = row_max[ROW_PAD_L + next_check_row] as i32;
                if rm > global_peak {
                    global_peak = rm;
                }
                if rm < global_peak - INDEL_X_DROP {
                    return None;
                }
                let rem_max = ((qlen - next_check_row) as i32) * (match_sc as i32);
                if rm + rem_max < min_score {
                    return None;
                }
                next_check_row += 1;
            }
        }
        d += 1;
    }

    if best_end_score < min_score || best_end_j == 0 {
        return None;
    }
    Some(banded_gotoh_traceback_ad(dp_trace, qlen, best_end_score, best_end_j))
}

/// Anti-diagonal traceback for `banded_gotoh_align_i8`.
///
/// Each byte encodes 4 independent flags per cell `(i, j)` in Suzuki-Kasahara shifted-extension form:
/// - bit 0 (`1`): `max(E(i,j), F(i,j)) > diag(i,j)` (`0` = diag, `1` = gap)
/// - bit 1 (`2`): `F(i,j) > E(i,j)` (when bit 0 is set: `0` = E deletion, `1` = F insertion)
/// - bit 2 (`4`): `ext_e(i, j+1) >= open_e(i, j+1)` (checked after stepping `cj -= 1`)
/// - bit 3 (`8`): `ext_f(i+1, j) >= open_f(i+1, j)` (checked after stepping `ci -= 1`)
#[inline]
fn banded_gotoh_traceback_ad_i8(
    dp_trace: &[u8],
    qlen: usize,
    best_end_score: i32,
    best_end_j: usize,
) -> (i32, usize, Vec<CigarOp>) {
    let mut ops_rev: Vec<CigarOp> = Vec::with_capacity(8);
    let mut ci = qlen;
    let mut cj = best_end_j;
    let mut state = 0u8; // 0 = H, 1 = E (del from ref, j--), 2 = F (ins in query, i--)

    while ci > 0 {
        if state == 0 {
            let mut mlen = 0u32;
            let d0 = ci + cj;
            let mut idx = d0 * AD_STRIDE + (ci + AD_HALF - ((d0 + 1) >> 1));
            loop {
                let tb = dp_trace[idx];
                if (tb & 1) == 0 {
                    mlen += 1;
                    ci -= 1;
                    cj -= 1;
                    if ci == 0 {
                        break;
                    }
                    // Stepping (ci - 1, cj - 1) decrements d by 2 while keeping lane t identical.
                    idx -= 2 * AD_STRIDE;
                } else {
                    state = if (tb & 2) == 0 { 1 } else { 2 };
                    break;
                }
            }
            if mlen > 0 {
                ops_rev.push(CigarOp::M(mlen));
            }
        } else if state == 1 {
            let mut dlen = 0u32;
            loop {
                dlen += 1;
                cj -= 1;
                let d = ci + cj;
                let t = ci + AD_HALF - ((d + 1) >> 1);
                if (dp_trace[d * AD_STRIDE + t] & 4) == 0 {
                    state = 0;
                    break;
                }
            }
            ops_rev.push(CigarOp::D(dlen));
        } else {
            let mut ilen = 0u32;
            loop {
                ilen += 1;
                ci -= 1;
                if ci == 0 {
                    break;
                }
                let d = ci + cj;
                let t = ci + AD_HALF - ((d + 1) >> 1);
                if (dp_trace[d * AD_STRIDE + t] & 8) == 0 {
                    state = 0;
                    break;
                }
            }
            ops_rev.push(CigarOp::I(ilen));
        }
    }
    ops_rev.reverse();
    (best_end_score, cj, ops_rev)
}

#[derive(Copy, Clone)]
struct ScoresI8 {
    match_sc: i8,
    mm_pen: i8,
    ambig_sc: i8,
    gap_open: i8,
    gap_ext: i8,
}

struct AdStateI8 {
    h_even: [i16; AD_EVEN_LANES],
    u_even: [i8; AD_EVEN_LANES],
    v_even: [i8; AD_EVEN_LANES],
    x_even: [i8; AD_EVEN_LANES],
    y_even: [i8; AD_EVEN_LANES],
    u_odd: [i8; AD_ODD_LANES + 2],
    v_odd: [i8; AD_ODD_LANES + 2],
    x_odd: [i8; AD_ODD_LANES + 2],
    y_odd: [i8; AD_ODD_LANES + 2],
}

/// Fixed-width `N`-lane even anti-diagonal Suzuki-Kasahara `i8` DP kernel.
/// Updates `u_out`, `v_out`, `x_out`, `y_out`, optional `trace_out`, and `h_even += z as i16`.
#[allow(clippy::too_many_arguments)]
fn ad_step_i8_even<const N: usize, const HAS_N: bool, const TRACE: bool>(
    q_slice: &[u8],
    r_slice: &[u8],
    v_up: &[i8],
    y_up: &[i8],
    u_lt: &[i8],
    x_lt: &[i8],
    u_out: &mut [i8],
    v_out: &mut [i8],
    x_out: &mut [i8],
    y_out: &mut [i8],
    h_even: &mut [i16],
    trace_out: &mut [u8],
    sc: ScoresI8,
) {
    let q_sl: &[u8; N] = q_slice[..N].try_into().unwrap();
    let r_sl: &[u8; N] = r_slice[..N].try_into().unwrap();
    let vu: &[i8; N] = v_up[..N].try_into().unwrap();
    let yu: &[i8; N] = y_up[..N].try_into().unwrap();
    let ul: &[i8; N] = u_lt[..N].try_into().unwrap();
    let xl: &[i8; N] = x_lt[..N].try_into().unwrap();
    let uo: &mut [i8; N] = (&mut u_out[..N]).try_into().unwrap();
    let vo: &mut [i8; N] = (&mut v_out[..N]).try_into().unwrap();
    let xo: &mut [i8; N] = (&mut x_out[..N]).try_into().unwrap();
    let yo: &mut [i8; N] = (&mut y_out[..N]).try_into().unwrap();
    let he: &mut [i16; N] = (&mut h_even[..N]).try_into().unwrap();

    if TRACE {
        let tr: &mut [u8; N] = (&mut trace_out[..N]).try_into().unwrap();
        for k in 0..N {
            let qb = q_sl[k];
            let rb = r_sl[k];
            let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = sc.ambig_sc;
            }
            let u_l = ul[k];
            let v_u = vu[k];
            let a = xl[k].wrapping_add(u_l);
            let b = yu[k].wrapping_add(v_u);
            let a_ge = a.wrapping_add(sc.gap_ext);
            let b_ge = b.wrapping_add(sc.gap_ext);
            let ef = a.max(b);
            let z = sub.max(ef);
            uo[k] = z.wrapping_sub(v_u);
            vo[k] = z.wrapping_sub(u_l);
            let a_ext = a_ge.wrapping_sub(z);
            let b_ext = b_ge.wrapping_sub(z);
            xo[k] = a_ext.max(sc.gap_open);
            yo[k] = b_ext.max(sc.gap_open);
            he[k] = he[k].wrapping_add(z as i16);
            tr[k] = ((ef > sub) as u8)
                | (((b > a) as u8) << 1)
                | (((a_ext >= sc.gap_open) as u8) << 2)
                | (((b_ext >= sc.gap_open) as u8) << 3);
        }
    } else {
        for k in 0..N {
            let qb = q_sl[k];
            let rb = r_sl[k];
            let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = sc.ambig_sc;
            }
            let u_l = ul[k];
            let v_u = vu[k];
            let a = xl[k].wrapping_add(u_l);
            let b = yu[k].wrapping_add(v_u);
            let a_ge = a.wrapping_add(sc.gap_ext);
            let b_ge = b.wrapping_add(sc.gap_ext);
            let ef = a.max(b);
            let z = sub.max(ef);
            uo[k] = z.wrapping_sub(v_u);
            vo[k] = z.wrapping_sub(u_l);
            xo[k] = a_ge.wrapping_sub(z).max(sc.gap_open);
            yo[k] = b_ge.wrapping_sub(z).max(sc.gap_open);
            he[k] = he[k].wrapping_add(z as i16);
        }
    }
}

/// Fixed-width `N`-lane odd anti-diagonal Suzuki-Kasahara `i8` DP kernel.
/// When `PAIR_RMAX` is true, merges both `H_even(i, j-1)` and `H_odd(i, j) = H_even + v`
/// into `rmax_out` via `h_even_lt[k] + v_new.max(0) as i16`, eliminating `h_odd`.
#[allow(clippy::too_many_arguments)]
fn ad_step_i8_odd<const N: usize, const HAS_N: bool, const PAIR_RMAX: bool, const TRACE: bool>(
    q_slice: &[u8],
    r_slice: &[u8],
    v_up: &[i8],
    y_up: &[i8],
    u_lt: &[i8],
    x_lt: &[i8],
    u_out: &mut [i8],
    v_out: &mut [i8],
    x_out: &mut [i8],
    y_out: &mut [i8],
    h_even_lt: &[i16],
    trace_out: &mut [u8],
    rmax_out: &mut [i16],
    sc: ScoresI8,
) {
    let q_sl: &[u8; N] = q_slice[..N].try_into().unwrap();
    let r_sl: &[u8; N] = r_slice[..N].try_into().unwrap();
    let vu: &[i8; N] = v_up[..N].try_into().unwrap();
    let yu: &[i8; N] = y_up[..N].try_into().unwrap();
    let ul: &[i8; N] = u_lt[..N].try_into().unwrap();
    let xl: &[i8; N] = x_lt[..N].try_into().unwrap();
    let uo: &mut [i8; N] = (&mut u_out[..N]).try_into().unwrap();
    let vo: &mut [i8; N] = (&mut v_out[..N]).try_into().unwrap();
    let xo: &mut [i8; N] = (&mut x_out[..N]).try_into().unwrap();
    let yo: &mut [i8; N] = (&mut y_out[..N]).try_into().unwrap();

    if PAIR_RMAX {
        let hl: &[i16; N] = h_even_lt[..N].try_into().unwrap();
        let rm: &mut [i16; N] = (&mut rmax_out[..N]).try_into().unwrap();
        if TRACE {
            let tr: &mut [u8; N] = (&mut trace_out[..N]).try_into().unwrap();
            for k in 0..N {
                let qb = q_sl[k];
                let rb = r_sl[k];
                let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = sc.ambig_sc;
                }
                let u_l = ul[k];
                let v_u = vu[k];
                let a = xl[k].wrapping_add(u_l);
                let b = yu[k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(sc.gap_ext);
                let b_ge = b.wrapping_add(sc.gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                let v_new = z.wrapping_sub(u_l);
                uo[k] = z.wrapping_sub(v_u);
                vo[k] = v_new;
                let a_ext = a_ge.wrapping_sub(z);
                let b_ext = b_ge.wrapping_sub(z);
                xo[k] = a_ext.max(sc.gap_open);
                yo[k] = b_ext.max(sc.gap_open);
                rm[k] = rm[k].max(hl[k].wrapping_add(v_new.max(0) as i16));
                tr[k] = ((ef > sub) as u8)
                    | (((b > a) as u8) << 1)
                    | (((a_ext >= sc.gap_open) as u8) << 2)
                    | (((b_ext >= sc.gap_open) as u8) << 3);
            }
        } else {
            for k in 0..N {
                let qb = q_sl[k];
                let rb = r_sl[k];
                let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = sc.ambig_sc;
                }
                let u_l = ul[k];
                let v_u = vu[k];
                let a = xl[k].wrapping_add(u_l);
                let b = yu[k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(sc.gap_ext);
                let b_ge = b.wrapping_add(sc.gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                let v_new = z.wrapping_sub(u_l);
                uo[k] = z.wrapping_sub(v_u);
                vo[k] = v_new;
                xo[k] = a_ge.wrapping_sub(z).max(sc.gap_open);
                yo[k] = b_ge.wrapping_sub(z).max(sc.gap_open);
                rm[k] = rm[k].max(hl[k].wrapping_add(v_new.max(0) as i16));
            }
        }
    } else if TRACE {
        let tr: &mut [u8; N] = (&mut trace_out[..N]).try_into().unwrap();
        for k in 0..N {
            let qb = q_sl[k];
            let rb = r_sl[k];
            let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = sc.ambig_sc;
            }
            let u_l = ul[k];
            let v_u = vu[k];
            let a = xl[k].wrapping_add(u_l);
            let b = yu[k].wrapping_add(v_u);
            let a_ge = a.wrapping_add(sc.gap_ext);
            let b_ge = b.wrapping_add(sc.gap_ext);
            let ef = a.max(b);
            let z = sub.max(ef);
            uo[k] = z.wrapping_sub(v_u);
            vo[k] = z.wrapping_sub(u_l);
            let a_ext = a_ge.wrapping_sub(z);
            let b_ext = b_ge.wrapping_sub(z);
            xo[k] = a_ext.max(sc.gap_open);
            yo[k] = b_ext.max(sc.gap_open);
            tr[k] = ((ef > sub) as u8)
                | (((b > a) as u8) << 1)
                | (((a_ext >= sc.gap_open) as u8) << 2)
                | (((b_ext >= sc.gap_open) as u8) << 3);
        }
    } else {
        for k in 0..N {
            let qb = q_sl[k];
            let rb = r_sl[k];
            let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = sc.ambig_sc;
            }
            let u_l = ul[k];
            let v_u = vu[k];
            let a = xl[k].wrapping_add(u_l);
            let b = yu[k].wrapping_add(v_u);
            let a_ge = a.wrapping_add(sc.gap_ext);
            let b_ge = b.wrapping_add(sc.gap_ext);
            let ef = a.max(b);
            let z = sub.max(ef);
            uo[k] = z.wrapping_sub(v_u);
            vo[k] = z.wrapping_sub(u_l);
            xo[k] = a_ge.wrapping_sub(z).max(sc.gap_open);
            yo[k] = b_ge.wrapping_sub(z).max(sc.gap_open);
        }
    }
}

/// Paired `(odd, even)` ramp-up loop for Phase 1 (`d <= INDEL_HALF_BAND`) when
/// `qlen > INDEL_HALF_BAND && r_used > INDEL_HALF_BAND`, updating `row_max` in SIMD
/// and resetting each newly entering row `d` / `d + 1` at `j = 0`.
#[allow(clippy::too_many_arguments)]
fn phase1_band_i8<const N: usize, const OFF: usize, const HAS_N: bool, const TRACE: bool>(
    d_start: usize,
    d_end_incl: usize,
    q_pad: &[u8],
    r_rev_pad: &[u8],
    r_used: usize,
    st: &mut AdStateI8,
    dp_trace: &mut [u8],
    row_max: &mut [i16],
    sc: ScoresI8,
) {
    let match_sc = sc.match_sc;
    let mm_pen = sc.mm_pen;
    let ambig_sc = sc.ambig_sc;
    let gap_open = sc.gap_open;
    let gap_ext = sc.gap_ext;
    let gap_open_i16 = gap_open as i16;
    let gap_ext_i16 = gap_ext as i16;

    let mut u_ev = st.u_even;
    let mut v_ev = st.v_even;
    let mut x_ev = st.x_even;
    let mut y_ev = st.y_even;
    let mut h_ev = st.h_even;
    let mut u_od = [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2];
    let mut v_od = [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2];
    let mut x_od = [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2];
    let mut y_od = [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2];

    let mut d = d_start;
    while d <= d_end_incl {
        let m = d >> 1;

        let q_start_o = Q_PAD_L + m - AD_HALF + OFF;
        let r_start_o = R_PAD_L + r_used - (m + AD_HALF) + OFF;
        let r_off_o = ROW_PAD_L + m - AD_HALF;
        let qo: &[u8; N] = q_pad[q_start_o..q_start_o + N].try_into().unwrap();
        let ro: &[u8; N] = r_rev_pad[r_start_o..r_start_o + N].try_into().unwrap();
        let rm: &mut [i16; N] = (&mut row_max[r_off_o + OFF + 1..r_off_o + OFF + 1 + N])
            .try_into()
            .unwrap();

        if TRACE {
            let to_s = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
            let to: &mut [u8; N] = (&mut to_s[OFF..OFF + N]).try_into().unwrap();
            for k in 0..N {
                let qb = qo[k];
                let rb = ro[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_ev[OFF + k + 1];
                let v_u = v_ev[OFF + k];
                let a = x_ev[OFF + k + 1].wrapping_add(u_l);
                let b = y_ev[OFF + k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                let v_new = z.wrapping_sub(u_l);
                u_od[OFF + k + 1] = z.wrapping_sub(v_u);
                v_od[OFF + k + 1] = v_new;
                let a_ext = a_ge.wrapping_sub(z);
                let b_ext = b_ge.wrapping_sub(z);
                x_od[OFF + k + 1] = a_ext.max(gap_open);
                y_od[OFF + k + 1] = b_ext.max(gap_open);
                rm[k] = rm[k].max(h_ev[OFF + k + 1].wrapping_add(v_new.max(0) as i16));
                to[k] = ((ef > sub) as u8)
                    | (((b > a) as u8) << 1)
                    | (((a_ext >= gap_open) as u8) << 2)
                    | (((b_ext >= gap_open) as u8) << 3);
            }
            let t0_o = AD_HALF - m;
            to_s[t0_o - 1] = 0;
            let tc_o = m + 1 + AD_HALF;
            to_s[tc_o - 1] = 1 | 2 | 8;
        } else {
            for k in 0..N {
                let qb = qo[k];
                let rb = ro[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_ev[OFF + k + 1];
                let v_u = v_ev[OFF + k];
                let a = x_ev[OFF + k + 1].wrapping_add(u_l);
                let b = y_ev[OFF + k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                let v_new = z.wrapping_sub(u_l);
                u_od[OFF + k + 1] = z.wrapping_sub(v_u);
                v_od[OFF + k + 1] = v_new;
                x_od[OFF + k + 1] = a_ge.wrapping_sub(z).max(gap_open);
                y_od[OFF + k + 1] = b_ge.wrapping_sub(z).max(gap_open);
                rm[k] = rm[k].max(h_ev[OFF + k + 1].wrapping_add(v_new.max(0) as i16));
            }
        }
        let t0_o = AD_HALF - m;
        v_od[t0_o] = 0;
        y_od[t0_o] = gap_open;
        u_od[t0_o] = INDEL_SENTINEL_HALF_I8;
        x_od[t0_o] = INDEL_SENTINEL_HALF_I8;

        let tc_o = m + 1 + AD_HALF;
        let f0_o = gap_open_i16 + ((d - 1) as i16) * gap_ext_i16;
        u_od[tc_o] = if d == 1 { gap_open } else { gap_ext };
        x_od[tc_o] = gap_open;
        v_od[tc_o] = INDEL_SENTINEL_HALF_I8;
        y_od[tc_o] = INDEL_SENTINEL_HALF_I8;
        row_max[r_off_o + tc_o] = f0_o;

        let m_e = m + 1;
        let q_start_e = Q_PAD_L + m_e - AD_HALF - 1 + OFF;
        let r_start_e = R_PAD_L + r_used - (m_e + AD_HALF) + OFF;
        let qe: &[u8; N] = q_pad[q_start_e..q_start_e + N].try_into().unwrap();
        let re: &[u8; N] = r_rev_pad[r_start_e..r_start_e + N].try_into().unwrap();

        if TRACE {
            let te_s = &mut dp_trace[(d + 1) * AD_STRIDE..(d + 2) * AD_STRIDE];
            let te: &mut [u8; N] = (&mut te_s[OFF..OFF + N]).try_into().unwrap();
            for k in 0..N {
                let qb = qe[k];
                let rb = re[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_od[OFF + k + 1];
                let v_u = v_od[OFF + k];
                let a = x_od[OFF + k + 1].wrapping_add(u_l);
                let b = y_od[OFF + k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                u_ev[OFF + k] = z.wrapping_sub(v_u);
                v_ev[OFF + k] = z.wrapping_sub(u_l);
                let a_ext = a_ge.wrapping_sub(z);
                let b_ext = b_ge.wrapping_sub(z);
                x_ev[OFF + k] = a_ext.max(gap_open);
                y_ev[OFF + k] = b_ext.max(gap_open);
                h_ev[OFF + k] = h_ev[OFF + k].wrapping_add(z as i16);
                te[k] = ((ef > sub) as u8)
                    | (((b > a) as u8) << 1)
                    | (((a_ext >= gap_open) as u8) << 2)
                    | (((b_ext >= gap_open) as u8) << 3);
            }
            let t0_e = AD_HALF - m_e;
            te_s[t0_e] = 0;
            let tc_e = m_e + AD_HALF;
            te_s[tc_e] = 1 | 2 | 8;
        } else {
            for k in 0..N {
                let qb = qe[k];
                let rb = re[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_od[OFF + k + 1];
                let v_u = v_od[OFF + k];
                let a = x_od[OFF + k + 1].wrapping_add(u_l);
                let b = y_od[OFF + k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                u_ev[OFF + k] = z.wrapping_sub(v_u);
                v_ev[OFF + k] = z.wrapping_sub(u_l);
                x_ev[OFF + k] = a_ge.wrapping_sub(z).max(gap_open);
                y_ev[OFF + k] = b_ge.wrapping_sub(z).max(gap_open);
                h_ev[OFF + k] = h_ev[OFF + k].wrapping_add(z as i16);
            }
        }
        let t0_e = AD_HALF - m_e;
        h_ev[t0_e] = 0;
        v_ev[t0_e] = 0;
        y_ev[t0_e] = gap_open;
        u_ev[t0_e] = INDEL_SENTINEL_HALF_I8;
        x_ev[t0_e] = INDEL_SENTINEL_HALF_I8;

        let tc_e = m_e + AD_HALF;
        let f0_e = gap_open_i16 + (d as i16) * gap_ext_i16;
        h_ev[tc_e] = f0_e;
        u_ev[tc_e] = gap_ext;
        x_ev[tc_e] = gap_open;
        v_ev[tc_e] = INDEL_SENTINEL_HALF_I8;
        y_ev[tc_e] = INDEL_SENTINEL_HALF_I8;
        row_max[ROW_PAD_L + d + 1] = f0_e;

        d += 2;
    }

    st.u_even = u_ev;
    st.v_even = v_ev;
    st.x_even = x_ev;
    st.y_even = y_ev;
    st.h_even = h_ev;
}

/// Paired `(even, odd)` interior loop for Phase 2a (`CHECK_END = false`) and Phase 2b
/// (`CHECK_END = true`, `N` in `{48, 32, 16}`). Returns `false` if pruned by X-drop or `rem_max`.
#[allow(clippy::too_many_arguments)]
fn phase2_loop_i8<const N: usize, const HAS_N: bool, const CHECK_END: bool, const TRACE: bool>(
    d_start: usize,
    d_end: usize,
    qlen: usize,
    r_used: usize,
    d_q_lo: usize,
    d_q_hi: usize,
    min_score: i32,
    q_pad: &[u8],
    r_rev_pad: &[u8],
    st: &mut AdStateI8,
    dp_trace: &mut [u8],
    row_max: &mut [i16],
    sc: ScoresI8,
    global_peak: &mut i32,
    next_check_row: &mut usize,
    best_end_score: &mut i32,
    best_end_j: &mut usize,
) -> bool {
    let match_sc = sc.match_sc;
    let mm_pen = sc.mm_pen;
    let ambig_sc = sc.ambig_sc;
    let gap_open = sc.gap_open;
    let gap_ext = sc.gap_ext;
    let match_sc_i32 = match_sc as i32;

    let mut u_od = st.u_odd;
    let mut v_od = st.v_odd;
    let mut x_od = st.x_odd;
    let mut y_od = st.y_odd;
    let mut h_ev = st.h_even;
    let mut gp = *global_peak;
    let mut ncr = *next_check_row;
    let mut bes = *best_end_score;
    let mut bej = *best_end_j;

    let mut u_ev = [0i8; AD_EVEN_LANES];
    let mut x_ev = [0i8; AD_EVEN_LANES];
    let mut d = d_start;

    while d < d_end {
        let m = d >> 1;
        let r_off = ROW_PAD_L + m - AD_HALF;
        let q_start_e = Q_PAD_L + m - AD_HALF - 1;
        let q_start_o = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);

        let qe: &[u8; N] = q_pad[q_start_e..q_start_e + N].try_into().unwrap();
        let qo: &[u8; N] = q_pad[q_start_o..q_start_o + N].try_into().unwrap();
        let rs: &[u8; N] = r_rev_pad[r_start..r_start + N].try_into().unwrap();

        let mut v_ev = [0i8; AD_ODD_LANES];
        let mut y_ev = [0i8; AD_ODD_LANES];

        if TRACE {
            let te_s = &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE];
            let te: &mut [u8; N] = (&mut te_s[..N]).try_into().unwrap();
            for k in 0..N {
                let qb = qe[k];
                let rb = rs[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_od[k + 1];
                let v_u = v_od[k];
                let a = x_od[k + 1].wrapping_add(u_l);
                let b = y_od[k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                u_ev[k] = z.wrapping_sub(v_u);
                v_ev[k] = z.wrapping_sub(u_l);
                let a_ext = a_ge.wrapping_sub(z);
                let b_ext = b_ge.wrapping_sub(z);
                x_ev[k] = a_ext.max(gap_open);
                y_ev[k] = b_ext.max(gap_open);
                h_ev[k] = h_ev[k].wrapping_add(z as i16);
                te[k] = ((ef > sub) as u8)
                    | (((b > a) as u8) << 1)
                    | (((a_ext >= gap_open) as u8) << 2)
                    | (((b_ext >= gap_open) as u8) << 3);
            }
            if N == AD_ODD_LANES {
                let qb = q_pad[q_start_e + AD_ODD_LANES];
                let rb = r_rev_pad[r_start + AD_ODD_LANES];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let b = y_od[AD_ODD_LANES].wrapping_add(v_od[AD_ODD_LANES]);
                let z = sub.max(b);
                h_ev[AD_ODD_LANES] = h_ev[AD_ODD_LANES].wrapping_add(z as i16);
                u_ev[AD_ODD_LANES] = z.wrapping_sub(v_od[AD_ODD_LANES]);
                x_ev[AD_ODD_LANES] = gap_open;
                te_s[AD_ODD_LANES] = if b > sub { 1u8 | 2u8 } else { 0u8 };
            }
        } else {
            for k in 0..N {
                let qb = qe[k];
                let rb = rs[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_od[k + 1];
                let v_u = v_od[k];
                let a = x_od[k + 1].wrapping_add(u_l);
                let b = y_od[k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                u_ev[k] = z.wrapping_sub(v_u);
                v_ev[k] = z.wrapping_sub(u_l);
                x_ev[k] = a_ge.wrapping_sub(z).max(gap_open);
                y_ev[k] = b_ge.wrapping_sub(z).max(gap_open);
                h_ev[k] = h_ev[k].wrapping_add(z as i16);
            }
            if N == AD_ODD_LANES {
                let qb = q_pad[q_start_e + AD_ODD_LANES];
                let rb = r_rev_pad[r_start + AD_ODD_LANES];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let b = y_od[AD_ODD_LANES].wrapping_add(v_od[AD_ODD_LANES]);
                let z = sub.max(b);
                h_ev[AD_ODD_LANES] = h_ev[AD_ODD_LANES].wrapping_add(z as i16);
                u_ev[AD_ODD_LANES] = z.wrapping_sub(v_od[AD_ODD_LANES]);
                x_ev[AD_ODD_LANES] = gap_open;
            }
        }

        let rm_done = row_max[r_off].max(h_ev[0]) as i32;
        if rm_done > gp {
            gp = rm_done;
        }
        if rm_done < gp - INDEL_X_DROP {
            return false;
        }
        let rem_max = ((qlen - ncr) as i32) * match_sc_i32;
        if rm_done + rem_max < min_score {
            return false;
        }
        ncr += 1;

        if CHECK_END && d >= d_q_lo && d <= d_q_hi {
            let tq = qlen + AD_HALF - m;
            let hv = h_ev[tq] as i32;
            if hv > bes {
                bes = hv;
                bej = d - qlen;
            }
        }

        let rm_sl: &mut [i16; N] = (&mut row_max[r_off + 1..r_off + 1 + N])
            .try_into()
            .unwrap();
        if TRACE {
            let to_s = &mut dp_trace[(d + 1) * AD_STRIDE..(d + 2) * AD_STRIDE];
            let to: &mut [u8; N] = (&mut to_s[..N]).try_into().unwrap();
            for k in 0..N {
                let qb = qo[k];
                let rb = rs[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_ev[k + 1];
                let v_u = v_ev[k];
                let a = x_ev[k + 1].wrapping_add(u_l);
                let b = y_ev[k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                let v_new = z.wrapping_sub(u_l);
                u_od[k + 1] = z.wrapping_sub(v_u);
                v_od[k + 1] = v_new;
                let a_ext = a_ge.wrapping_sub(z);
                let b_ext = b_ge.wrapping_sub(z);
                x_od[k + 1] = a_ext.max(gap_open);
                y_od[k + 1] = b_ext.max(gap_open);
                rm_sl[k] = rm_sl[k].max(h_ev[k + 1].wrapping_add(v_new.max(0) as i16));
                to[k] = ((ef > sub) as u8)
                    | (((b > a) as u8) << 1)
                    | (((a_ext >= gap_open) as u8) << 2)
                    | (((b_ext >= gap_open) as u8) << 3);
            }
        } else {
            for k in 0..N {
                let qb = qo[k];
                let rb = rs[k];
                let mut sub = if qb == rb { match_sc } else { mm_pen };
                if HAS_N && (qb == b'N' || rb == b'N') {
                    sub = ambig_sc;
                }
                let u_l = u_ev[k + 1];
                let v_u = v_ev[k];
                let a = x_ev[k + 1].wrapping_add(u_l);
                let b = y_ev[k].wrapping_add(v_u);
                let a_ge = a.wrapping_add(gap_ext);
                let b_ge = b.wrapping_add(gap_ext);
                let ef = a.max(b);
                let z = sub.max(ef);
                let v_new = z.wrapping_sub(u_l);
                u_od[k + 1] = z.wrapping_sub(v_u);
                v_od[k + 1] = v_new;
                x_od[k + 1] = a_ge.wrapping_sub(z).max(gap_open);
                y_od[k + 1] = b_ge.wrapping_sub(z).max(gap_open);
                rm_sl[k] = rm_sl[k].max(h_ev[k + 1].wrapping_add(v_new.max(0) as i16));
            }
        }

        if CHECK_END {
            let d1 = d + 1;
            if d1 >= d_q_lo && d1 <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = h_ev[tq].wrapping_add(v_od[tq] as i16) as i32;
                if hv > bes {
                    bes = hv;
                    bej = d1 - qlen;
                }
            }
        }
        d += 2;
    }

    st.u_odd = u_od;
    st.v_odd = v_od;
    st.x_odd = x_od;
    st.y_odd = y_od;
    st.h_even = h_ev;
    *global_peak = gp;
    *next_check_row = ncr;
    *best_end_score = bes;
    *best_end_j = bej;
    true
}

/// Core Suzuki-Kasahara `i8` DP engine on pre-padded `(q_pad, r_rev_pad)`, specialized over
/// `TRACE: bool` so score-only pre-screens skip all traceback bitmask ops and `dp_trace` writes.
#[allow(clippy::too_many_arguments)]
fn banded_gotoh_i8_core<const HAS_N: bool, const TRACE: bool>(
    query: &[u8],
    reference: &[u8],
    q_pad: &[u8],
    r_rev_pad: &[u8],
    r_used: usize,
    cfg: &AlignConfig,
    min_score: i32,
    dp_trace: &mut [u8],
) -> Option<(i32, usize)> {
    let qlen = query.len();
    let d_max = qlen + r_used;

    let row_need = qlen + ROW_PAD_L + ROW_PAD_R + 1;
    let mut row_stack = [INDEL_NEG_INF_I16; 256];
    let mut row_vec: Vec<i16>;
    let row_max: &mut [i16] = if row_need <= row_stack.len() {
        &mut row_stack[..row_need]
    } else {
        row_vec = vec![INDEL_NEG_INF_I16; row_need];
        &mut row_vec
    };

    let sc = ScoresI8 {
        match_sc: cfg.match_score as i8,
        mm_pen: cfg.mismatch_penalty as i8,
        ambig_sc: cfg.ambig_score as i8,
        gap_open: cfg.gap_open as i8,
        gap_ext: cfg.gap_extend as i8,
    };
    let match_sc_i32 = sc.match_sc as i32;
    let gap_open_i16 = sc.gap_open as i16;
    let gap_ext_i16 = sc.gap_ext as i16;

    let mut st = AdStateI8 {
        h_even: [INDEL_NEG_INF_I16; AD_EVEN_LANES],
        u_even: [INDEL_SENTINEL_HALF_I8; AD_EVEN_LANES],
        v_even: [INDEL_SENTINEL_HALF_I8; AD_EVEN_LANES],
        x_even: [INDEL_SENTINEL_HALF_I8; AD_EVEN_LANES],
        y_even: [INDEL_SENTINEL_HALF_I8; AD_EVEN_LANES],
        u_odd: [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2],
        v_odd: [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2],
        x_odd: [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2],
        y_odd: [INDEL_SENTINEL_HALF_I8; AD_ODD_LANES + 2],
    };
    st.h_even[AD_HALF] = 0;
    st.v_even[AD_HALF] = 0;
    st.y_even[AD_HALF] = sc.gap_open;
    st.u_even[AD_HALF] = sc.gap_open;
    st.x_even[AD_HALF] = sc.gap_open;

    let j0_hi = r_used.min(INDEL_HALF_BAND);
    let i0_hi = qlen.min(INDEL_HALF_BAND);
    let d_q_lo = qlen + qlen.saturating_sub(INDEL_HALF_BAND);
    let d_q_hi = qlen + (qlen + INDEL_HALF_BAND).min(r_used);

    let mut best_end_score = INDEL_NEG_INF;
    let mut best_end_j = 0usize;
    let mut global_peak = 0i32;
    let mut next_check_row = 1usize;

    let full_interior_end = if 2 * r_used > INDEL_HALF_BAND + 1 {
        (2 * r_used - INDEL_HALF_BAND - 1).min(d_max)
    } else {
        0
    };
    let pre_q_end = full_interior_end.min(d_q_lo.saturating_sub(1));

    let mut d = 1usize;
    let mut dummy_rmax = [INDEL_NEG_INF_I16; AD_ODD_LANES];
    let mut dummy_trace = [0u8; AD_STRIDE];

    // Phase 1: Ramp-up (`d = 1..=min(INDEL_HALF_BAND, d_max)`), growing width `16 -> 32 -> 48`.
    if qlen > INDEL_HALF_BAND && r_used > INDEL_HALF_BAND {
        phase1_band_i8::<16, 16, HAS_N, TRACE>(
            1, 13, q_pad, r_rev_pad, r_used, &mut st, dp_trace, row_max, sc,
        );
        phase1_band_i8::<32, 8, HAS_N, TRACE>(
            15, 29, q_pad, r_rev_pad, r_used, &mut st, dp_trace, row_max, sc,
        );
        phase1_band_i8::<48, 0, HAS_N, TRACE>(
            31, 47, q_pad, r_rev_pad, r_used, &mut st, dp_trace, row_max, sc,
        );
        d = INDEL_HALF_BAND + 1;
    } else {
        let phase1_end = INDEL_HALF_BAND.min(d_max);
        while d <= phase1_end {
            let m = d >> 1;
            let trace_diag: &mut [u8] = if TRACE {
                &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE]
            } else {
                &mut dummy_trace
            };
            if (d & 1) == 1 {
                let q_start = Q_PAD_L + m - AD_HALF;
                let r_start = R_PAD_L + r_used - (m + AD_HALF);
                if d <= 15 {
                    ad_step_i8_odd::<16, HAS_N, false, TRACE>(
                        &q_pad[q_start + 16..],
                        &r_rev_pad[r_start + 16..],
                        &st.v_even[16..],
                        &st.y_even[16..],
                        &st.u_even[17..],
                        &st.x_even[17..],
                        &mut st.u_odd[17..],
                        &mut st.v_odd[17..],
                        &mut st.x_odd[17..],
                        &mut st.y_odd[17..],
                        &st.h_even[17..],
                        &mut trace_diag[16..],
                        &mut dummy_rmax,
                        sc,
                    );
                } else if d <= 31 {
                    ad_step_i8_odd::<32, HAS_N, false, TRACE>(
                        &q_pad[q_start + 8..],
                        &r_rev_pad[r_start + 8..],
                        &st.v_even[8..],
                        &st.y_even[8..],
                        &st.u_even[9..],
                        &st.x_even[9..],
                        &mut st.u_odd[9..],
                        &mut st.v_odd[9..],
                        &mut st.x_odd[9..],
                        &mut st.y_odd[9..],
                        &st.h_even[9..],
                        &mut trace_diag[8..],
                        &mut dummy_rmax,
                        sc,
                    );
                } else {
                    ad_step_i8_odd::<48, HAS_N, false, TRACE>(
                        &q_pad[q_start..],
                        &r_rev_pad[r_start..],
                        &st.v_even[0..],
                        &st.y_even[0..],
                        &st.u_even[1..],
                        &st.x_even[1..],
                        &mut st.u_odd[1..],
                        &mut st.v_odd[1..],
                        &mut st.x_odd[1..],
                        &mut st.y_odd[1..],
                        &st.h_even[1..],
                        &mut trace_diag[0..],
                        &mut dummy_rmax,
                        sc,
                    );
                }
                if d <= j0_hi {
                    let t0 = AD_HALF - m;
                    st.v_odd[t0] = 0;
                    st.y_odd[t0] = sc.gap_open;
                    st.u_odd[t0] = INDEL_SENTINEL_HALF_I8;
                    st.x_odd[t0] = INDEL_SENTINEL_HALF_I8;
                    if TRACE {
                        trace_diag[t0 - 1] = 0;
                    }
                }
                let tc = m + 1 + AD_HALF;
                if d <= i0_hi {
                    st.u_odd[tc] = if d == 1 { sc.gap_open } else { sc.gap_ext };
                    st.x_odd[tc] = sc.gap_open;
                    st.v_odd[tc] = INDEL_SENTINEL_HALF_I8;
                    st.y_odd[tc] = INDEL_SENTINEL_HALF_I8;
                    if TRACE {
                        trace_diag[tc - 1] = 1 | 2 | 8;
                    }
                }
                let t_lo = tc
                    .saturating_sub(r_used)
                    .max(AD_HALF.saturating_sub(m).max(1));
                let t_hi = tc.min(AD_ODD_LANES);
                if t_lo <= t_hi {
                    let r_off = ROW_PAD_L + m - AD_HALF;
                    let t_end = if d <= i0_hi && t_hi == tc {
                        let f0 = gap_open_i16 + ((d - 1) as i16) * gap_ext_i16;
                        row_max[r_off + tc] = row_max[r_off + tc].max(f0);
                        t_hi - 1
                    } else {
                        t_hi
                    };
                    if t_lo <= t_end {
                        for t in t_lo..=t_end {
                            let hv = st.h_even[t].wrapping_add(st.v_odd[t] as i16);
                            row_max[r_off + t] = row_max[r_off + t].max(hv);
                        }
                    }
                }
                if d >= d_q_lo && d <= d_q_hi {
                    let tq = qlen + AD_HALF - m;
                    let hv = if d == qlen {
                        (gap_open_i16 + ((qlen - 1) as i16) * gap_ext_i16) as i32
                    } else {
                        st.h_even[tq].wrapping_add(st.v_odd[tq] as i16) as i32
                    };
                    if hv > best_end_score {
                        best_end_score = hv;
                        best_end_j = d - qlen;
                    }
                }
            } else {
                let q_start = Q_PAD_L + m - AD_HALF - 1;
                let r_start = R_PAD_L + r_used - (m + AD_HALF);
                if d <= 14 {
                    ad_step_i8_even::<16, HAS_N, TRACE>(
                        &q_pad[q_start + 16..],
                        &r_rev_pad[r_start + 16..],
                        &st.v_odd[16..],
                        &st.y_odd[16..],
                        &st.u_odd[17..],
                        &st.x_odd[17..],
                        &mut st.u_even[16..],
                        &mut st.v_even[16..],
                        &mut st.x_even[16..],
                        &mut st.y_even[16..],
                        &mut st.h_even[16..],
                        &mut trace_diag[16..],
                        sc,
                    );
                } else if d <= 30 {
                    ad_step_i8_even::<32, HAS_N, TRACE>(
                        &q_pad[q_start + 8..],
                        &r_rev_pad[r_start + 8..],
                        &st.v_odd[8..],
                        &st.y_odd[8..],
                        &st.u_odd[9..],
                        &st.x_odd[9..],
                        &mut st.u_even[8..],
                        &mut st.v_even[8..],
                        &mut st.x_even[8..],
                        &mut st.y_even[8..],
                        &mut st.h_even[8..],
                        &mut trace_diag[8..],
                        sc,
                    );
                } else {
                    ad_step_i8_even::<48, HAS_N, TRACE>(
                        &q_pad[q_start..],
                        &r_rev_pad[r_start..],
                        &st.v_odd[0..],
                        &st.y_odd[0..],
                        &st.u_odd[1..],
                        &st.x_odd[1..],
                        &mut st.u_even[0..],
                        &mut st.v_even[0..],
                        &mut st.x_even[0..],
                        &mut st.y_even[0..],
                        &mut st.h_even[0..],
                        &mut trace_diag[0..],
                        sc,
                    );
                    let qb = q_pad[q_start + AD_ODD_LANES];
                    let rb = r_rev_pad[r_start + AD_ODD_LANES];
                    let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
                    if HAS_N && (qb == b'N' || rb == b'N') {
                        sub = sc.ambig_sc;
                    }
                    let b = st.y_odd[AD_ODD_LANES].wrapping_add(st.v_odd[AD_ODD_LANES]);
                    let z = sub.max(b);
                    st.h_even[AD_ODD_LANES] = st.h_even[AD_ODD_LANES].wrapping_add(z as i16);
                    st.u_even[AD_ODD_LANES] = z.wrapping_sub(st.v_odd[AD_ODD_LANES]);
                    st.x_even[AD_ODD_LANES] = sc.gap_open;
                    if TRACE {
                        trace_diag[AD_ODD_LANES] = if b > sub { 1u8 | 2u8 } else { 0u8 };
                    }
                }
                if d <= j0_hi {
                    let t0 = AD_HALF - m;
                    st.h_even[t0] = 0;
                    st.v_even[t0] = 0;
                    st.y_even[t0] = sc.gap_open;
                    st.u_even[t0] = INDEL_SENTINEL_HALF_I8;
                    st.x_even[t0] = INDEL_SENTINEL_HALF_I8;
                    if TRACE {
                        trace_diag[t0] = 0;
                    }
                }
                if d <= i0_hi {
                    let tc = m + AD_HALF;
                    let f0 = gap_open_i16 + ((d - 1) as i16) * gap_ext_i16;
                    st.h_even[tc] = f0;
                    st.u_even[tc] = sc.gap_ext;
                    st.x_even[tc] = sc.gap_open;
                    st.v_even[tc] = INDEL_SENTINEL_HALF_I8;
                    st.y_even[tc] = INDEL_SENTINEL_HALF_I8;
                    if TRACE {
                        trace_diag[tc] = 1 | 2 | 8;
                    }
                }
                let j_top = m + AD_HALF;
                let t_lo = j_top.saturating_sub(r_used).max(AD_HALF - m);
                let t_hi = j_top.min(AD_ODD_LANES);
                if t_lo <= t_hi {
                    let r_off = ROW_PAD_L + m - AD_HALF;
                    for t in t_lo..=t_hi {
                        row_max[r_off + t] = row_max[r_off + t].max(st.h_even[t]);
                    }
                }
                if d >= d_q_lo && d <= d_q_hi {
                    let tq = qlen + AD_HALF - m;
                    let hv = st.h_even[tq] as i32;
                    if hv > best_end_score {
                        best_end_score = hv;
                        best_end_j = d - qlen;
                    }
                }
            }
            let done_d = next_check_row + (next_check_row + INDEL_HALF_BAND).min(r_used);
            if d == done_d {
                let rm = row_max[ROW_PAD_L + next_check_row] as i32;
                if rm > global_peak {
                    global_peak = rm;
                }
                if rm < global_peak - INDEL_X_DROP {
                    return None;
                }
                let rem_max = ((qlen - next_check_row) as i32) * match_sc_i32;
                if rm + rem_max < min_score {
                    return None;
                }
                next_check_row += 1;
            }
            d += 1;
        }
    }

    // Phase 2 entry: odd `d = INDEL_HALF_BAND + 1` (aligns loop to even/odd pairs).
    if d <= full_interior_end && (d & 1) == 1 {
        let m = d >> 1;
        let q_start = Q_PAD_L + m - AD_HALF;
        let r_start = R_PAD_L + r_used - (m + AD_HALF);
        let r_off = ROW_PAD_L + m - AD_HALF + 1;
        let trace_diag: &mut [u8] = if TRACE {
            &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE]
        } else {
            &mut dummy_trace
        };
        ad_step_i8_odd::<48, HAS_N, true, TRACE>(
            &q_pad[q_start..],
            &r_rev_pad[r_start..],
            &st.v_even[0..],
            &st.y_even[0..],
            &st.u_even[1..],
            &st.x_even[1..],
            &mut st.u_odd[1..],
            &mut st.v_odd[1..],
            &mut st.x_odd[1..],
            &mut st.y_odd[1..],
            &st.h_even[1..],
            &mut trace_diag[0..],
            &mut row_max[r_off..],
            sc,
        );
        if d >= d_q_lo && d <= d_q_hi {
            let tq = qlen + AD_HALF - m;
            let hv = st.h_even[tq].wrapping_add(st.v_odd[tq] as i16) as i32;
            if hv > best_end_score {
                best_end_score = hv;
                best_end_j = d - qlen;
            }
        }
        d += 1;
    }

    // Phase 2a: Hot paired `(even, odd)` interior before `i == qlen` enters the band.
    if d < pre_q_end {
        if !phase2_loop_i8::<48, HAS_N, false, TRACE>(
            d,
            pre_q_end,
            qlen,
            r_used,
            d_q_lo,
            d_q_hi,
            min_score,
            q_pad,
            r_rev_pad,
            &mut st,
            dp_trace,
            row_max,
            sc,
            &mut global_peak,
            &mut next_check_row,
            &mut best_end_score,
            &mut best_end_j,
        ) {
            return None;
        }
        d += (pre_q_end - d).div_ceil(2) * 2;
    }

    // Phase 2b: Paired interior after `i == qlen` enters, shrinking active width `48 -> 32 -> 16`.
    let p2b_48_end = full_interior_end.min(2 * qlen.saturating_sub(6));
    if d < p2b_48_end {
        if !phase2_loop_i8::<48, HAS_N, true, TRACE>(
            d,
            p2b_48_end,
            qlen,
            r_used,
            d_q_lo,
            d_q_hi,
            min_score,
            q_pad,
            r_rev_pad,
            &mut st,
            dp_trace,
            row_max,
            sc,
            &mut global_peak,
            &mut next_check_row,
            &mut best_end_score,
            &mut best_end_j,
        ) {
            return None;
        }
        d += (p2b_48_end - d).div_ceil(2) * 2;
    }

    let p2b_32_end = full_interior_end.min(2 * (qlen + 10));
    if d < p2b_32_end {
        if !phase2_loop_i8::<32, HAS_N, true, TRACE>(
            d,
            p2b_32_end,
            qlen,
            r_used,
            d_q_lo,
            d_q_hi,
            min_score,
            q_pad,
            r_rev_pad,
            &mut st,
            dp_trace,
            row_max,
            sc,
            &mut global_peak,
            &mut next_check_row,
            &mut best_end_score,
            &mut best_end_j,
        ) {
            return None;
        }
        d += (p2b_32_end - d).div_ceil(2) * 2;
    }

    if d < full_interior_end {
        if !phase2_loop_i8::<16, HAS_N, true, TRACE>(
            d,
            full_interior_end,
            qlen,
            r_used,
            d_q_lo,
            d_q_hi,
            min_score,
            q_pad,
            r_rev_pad,
            &mut st,
            dp_trace,
            row_max,
            sc,
            &mut global_peak,
            &mut next_check_row,
            &mut best_end_score,
            &mut best_end_j,
        ) {
            return None;
        }
        d += (full_interior_end - d).div_ceil(2) * 2;
    }

    // Single final corner cell `(qlen, qlen + INDEL_HALF_BAND)` when `r_used == qlen + INDEL_HALF_BAND`.
    if d == d_max && r_used == qlen + INDEL_HALF_BAND && d > INDEL_HALF_BAND {
        let qb = query[qlen - 1];
        let rb = reference[r_used - 1];
        let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
        if HAS_N && (qb == b'N' || rb == b'N') {
            sub = sc.ambig_sc;
        }
        let a = st.x_odd[1].wrapping_add(st.u_odd[1]);
        let z = sub.max(a);
        let h_sc = st.h_even[0].wrapping_add(z as i16);
        if TRACE {
            dp_trace[d * AD_STRIDE] = (a > sub) as u8;
        }
        let rm = row_max[ROW_PAD_L + qlen].max(h_sc) as i32;
        if rm > global_peak {
            global_peak = rm;
        }
        if rm < global_peak - INDEL_X_DROP || rm < min_score {
            return None;
        }
        let hv = h_sc as i32;
        if hv > best_end_score {
            best_end_score = hv;
            best_end_j = r_used;
        }
        if best_end_score < min_score || best_end_j == 0 {
            return None;
        }
        return Some((best_end_score, best_end_j));
    }

    // Phase 3: Remaining anti-diagonals when `r_used < qlen + INDEL_HALF_BAND`.
    while d <= d_max {
        let m = d >> 1;
        let trace_diag: &mut [u8] = if TRACE {
            &mut dp_trace[d * AD_STRIDE..(d + 1) * AD_STRIDE]
        } else {
            &mut dummy_trace
        };
        if (d & 1) == 1 {
            let q_start = Q_PAD_L + m - AD_HALF;
            let r_start = R_PAD_L + r_used - (m + AD_HALF);
            ad_step_i8_odd::<48, HAS_N, false, TRACE>(
                &q_pad[q_start..],
                &r_rev_pad[r_start..],
                &st.v_even[0..],
                &st.y_even[0..],
                &st.u_even[1..],
                &st.x_even[1..],
                &mut st.u_odd[1..],
                &mut st.v_odd[1..],
                &mut st.x_odd[1..],
                &mut st.y_odd[1..],
                &st.h_even[1..],
                &mut trace_diag[0..],
                &mut dummy_rmax,
                sc,
            );
            let j_top = m + 1 + AD_HALF;
            let t_lo = j_top.saturating_sub(r_used).max(1);
            let t_hi = j_top.min(AD_ODD_LANES);
            if t_lo <= t_hi {
                let r_off = ROW_PAD_L + m - AD_HALF;
                for t in t_lo..=t_hi {
                    let hv = st.h_even[t].wrapping_add(st.v_odd[t] as i16);
                    row_max[r_off + t] = row_max[r_off + t].max(hv);
                }
            }
            if d >= d_q_lo && d <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = st.h_even[tq].wrapping_add(st.v_odd[tq] as i16) as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        } else {
            let q_start = Q_PAD_L + m - AD_HALF - 1;
            let r_start = R_PAD_L + r_used - (m + AD_HALF);
            ad_step_i8_even::<48, HAS_N, TRACE>(
                &q_pad[q_start..],
                &r_rev_pad[r_start..],
                &st.v_odd[0..],
                &st.y_odd[0..],
                &st.u_odd[1..],
                &st.x_odd[1..],
                &mut st.u_even[0..],
                &mut st.v_even[0..],
                &mut st.x_even[0..],
                &mut st.y_even[0..],
                &mut st.h_even[0..],
                &mut trace_diag[0..],
                sc,
            );
            let qb = q_pad[q_start + AD_ODD_LANES];
            let rb = r_rev_pad[r_start + AD_ODD_LANES];
            let mut sub = if qb == rb { sc.match_sc } else { sc.mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = sc.ambig_sc;
            }
            let b = st.y_odd[AD_ODD_LANES].wrapping_add(st.v_odd[AD_ODD_LANES]);
            let z = sub.max(b);
            st.h_even[AD_ODD_LANES] = st.h_even[AD_ODD_LANES].wrapping_add(z as i16);
            st.u_even[AD_ODD_LANES] = z.wrapping_sub(st.v_odd[AD_ODD_LANES]);
            st.x_even[AD_ODD_LANES] = sc.gap_open;
            if TRACE {
                trace_diag[AD_ODD_LANES] = if b > sub { 1u8 | 2u8 } else { 0u8 };
            }

            let j_top = m + AD_HALF;
            let t_lo = j_top.saturating_sub(r_used);
            let t_hi = j_top.min(AD_ODD_LANES);
            if t_lo <= t_hi {
                let r_off = ROW_PAD_L + m - AD_HALF;
                for t in t_lo..=t_hi {
                    row_max[r_off + t] = row_max[r_off + t].max(st.h_even[t]);
                }
            }
            if d >= d_q_lo && d <= d_q_hi {
                let tq = qlen + AD_HALF - m;
                let hv = st.h_even[tq] as i32;
                if hv > best_end_score {
                    best_end_score = hv;
                    best_end_j = d - qlen;
                }
            }
        }
        if next_check_row <= qlen {
            let done_d = next_check_row + (next_check_row + INDEL_HALF_BAND).min(r_used);
            if d == done_d {
                let rm = row_max[ROW_PAD_L + next_check_row] as i32;
                if rm > global_peak {
                    global_peak = rm;
                }
                if rm < global_peak - INDEL_X_DROP {
                    return None;
                }
                let rem_max = ((qlen - next_check_row) as i32) * match_sc_i32;
                if rm + rem_max < min_score {
                    return None;
                }
                next_check_row += 1;
            }
        }
        d += 1;
    }

    if best_end_score < min_score || best_end_j == 0 {
        return None;
    }
    Some((best_end_score, best_end_j))
}

#[inline]
fn ungapped_exact_score<const HAS_N: bool>(query: &[u8], ref_sub: &[u8], cfg: &AlignConfig) -> i32 {
    let mut sc = 0i32;
    let m = cfg.match_score;
    let mm = cfg.mismatch_penalty;
    let amb = cfg.ambig_score;
    for (&qb, &rb) in query.iter().zip(ref_sub.iter()) {
        if HAS_N && (qb == b'N' || rb == b'N') {
            sc += amb;
        } else if qb == rb {
            sc += m;
        } else {
            sc += mm;
        }
    }
    sc
}

/// Suzuki-Kasahara `i8` difference-encoded anti-diagonal (`d = i + j`) banded Gotoh affine-gap DP
/// (`±INDEL_HALF_BAND`, `const HAS_N: bool`), bitwise identical to `banded_gotoh_align_i32`.
///
/// Uses a two-phase `TRACE = false` score-only pre-screen on the padded buffers:
/// - If X-drop / `min_score` prunes the read (`None`), returns immediately without writing `dp_trace`.
/// - If `best_end_score == ungapped_exact_score(j0)` for in-band `j0 = best_end_j - qlen`, strict
///   diagonal tie-breaking (`ef > sub`) proves the optimal alignment is `[CigarOp::M(qlen)]` with
///   zero indels, returning immediately without running `TRACE = true`.
/// - Only runs `TRACE = true` + traceback when a gapped alignment strictly beats ungapped.
fn banded_gotoh_align_i8<const HAS_N: bool>(
    query: &[u8],
    reference: &[u8],
    cfg: &AlignConfig,
    min_score: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<(i32, usize, Vec<CigarOp>)> {
    let qlen = query.len();
    let rlen = reference.len();
    if qlen > rlen + INDEL_HALF_BAND {
        return None;
    }
    let r_used = rlen.min(qlen + INDEL_HALF_BAND);
    let d_max = qlen + r_used;

    let q_need = qlen + Q_PAD_L + Q_PAD_R;
    let r_need = r_used + R_PAD_L + R_PAD_R;

    let mut q_stack = [1u8; 256];
    let mut r_stack = [2u8; 320];
    let mut q_vec: Vec<u8>;
    let mut r_vec: Vec<u8>;

    let q_pad: &mut [u8] = if q_need <= q_stack.len() {
        &mut q_stack[..q_need]
    } else {
        q_vec = vec![1u8; q_need];
        &mut q_vec
    };
    let r_rev_pad: &mut [u8] = if r_need <= r_stack.len() {
        &mut r_stack[..r_need]
    } else {
        r_vec = vec![2u8; r_need];
        &mut r_vec
    };

    q_pad[Q_PAD_L..Q_PAD_L + qlen].copy_from_slice(query);
    for (dst, &src) in r_rev_pad[R_PAD_L..R_PAD_L + r_used]
        .iter_mut()
        .zip(reference[..r_used].iter().rev())
    {
        *dst = src;
    }

    // Pass 1: score-only (`TRACE = false`, zero traceback bitmask ALU ops or `dp_trace` stores).
    let (best_end_score, best_end_j) = banded_gotoh_i8_core::<HAS_N, false>(
        query,
        reference,
        q_pad,
        r_rev_pad,
        r_used,
        cfg,
        min_score,
        &mut [],
    )?;

    // Exact ungapped diagonal check: since diagonal `M` wins all ties (`ef > sub`), an in-band
    // ungapped diagonal achieving `best_end_score` proves the traceback is `[CigarOp::M(qlen)]`.
    if let Some(j0) = best_end_j.checked_sub(qlen) {
        if j0 <= INDEL_HALF_BAND
            && ungapped_exact_score::<HAS_N>(query, &reference[j0..best_end_j], cfg)
                == best_end_score
        {
            return Some((best_end_score, j0, vec![CigarOp::M(qlen as u32)]));
        }
    }

    // Pass 2: rerun with `TRACE = true` reusing the already-padded buffers.
    let needed = (d_max + 1) * AD_STRIDE;
    if dp_trace.len() < needed {
        dp_trace.resize(needed, 0);
    }
    let (sc2, j2) = banded_gotoh_i8_core::<HAS_N, true>(
        query,
        reference,
        q_pad,
        r_rev_pad,
        r_used,
        cfg,
        min_score,
        dp_trace,
    )?;
    Some(banded_gotoh_traceback_ad_i8(dp_trace, qlen, sc2, j2))
}

/// Pure-Rust banded affine-gap Gotoh global-query / free-end-reference aligner (`HALF_BAND = 40`,
/// `BW = 81`, `X_DROP = 100`) aligning `query` against `reference` starting near expected diagonal
/// `ref_start_est = 0` (i.e., `query[0]` starts within `±INDEL_HALF_BAND` of `reference[0]`).
///
/// Specifically allows free leading reference skip (`j0 in 0..=INDEL_HALF_BAND`) so the caller
/// only needs an approximate start coordinate within `±40 bp`!
///
/// Returns `(score, ref_start_used, ops)` or `None` if no valid alignment beats `min_score`.
pub fn banded_gotoh_align(
    query: &[u8],
    reference: &[u8],
    cfg: &AlignConfig,
    min_score: i32,
    dp_trace: &mut Vec<u8>,
) -> Option<(i32, usize, Vec<CigarOp>)> {
    let qlen = query.len();
    let rlen = reference.len();
    if qlen == 0 || rlen == 0 {
        return None;
    }
    if !indel_fits_i16(qlen, rlen, cfg) {
        return banded_gotoh_align_i32(query, reference, cfg, min_score, dp_trace);
    }
    let r_used = rlen.min(qlen + INDEL_HALF_BAND);
    let has_n = memchr::memchr(b'N', query).is_some()
        || memchr::memchr(b'N', &reference[..r_used]).is_some();
    if indel_fits_i8(cfg) {
        if has_n {
            banded_gotoh_align_i8::<true>(query, reference, cfg, min_score, dp_trace)
        } else {
            banded_gotoh_align_i8::<false>(query, reference, cfg, min_score, dp_trace)
        }
    } else if has_n {
        banded_gotoh_align_i16::<true>(query, reference, cfg, min_score, dp_trace)
    } else {
        banded_gotoh_align_i16::<false>(query, reference, cfg, min_score, dp_trace)
    }
}

/// Compute longest single-base homopolymer or 2-bp tandem-repeat (microsatellite) run count
/// immediately touching index `idx_pos` in `seq`.
fn homopolymer_around(seq: &[u8], idx_pos: usize) -> u8 {
    let mut best = 1usize;
    for &p in &[
        idx_pos.saturating_sub(1),
        idx_pos,
        (idx_pos + 1).min(seq.len().saturating_sub(1)),
    ] {
        if p >= seq.len() {
            continue;
        }
        let b = seq[p];
        if !matches!(b, b'A' | b'C' | b'G' | b'T') {
            continue;
        }
        let mut l = p;
        while l > 0 && seq[l - 1] == b {
            l -= 1;
        }
        let mut r = p;
        while r + 1 < seq.len() && seq[r + 1] == b {
            r += 1;
        }
        best = best.max(r - l + 1);

        // Also check 2-bp dinucleotide tandem repeats (e.g., CACACACA, GTGTGTGT)
        if p + 1 < seq.len() {
            let b2 = seq[p + 1];
            if b2 != b && matches!(b2, b'A' | b'C' | b'G' | b'T') {
                let mut units = 1usize;
                let mut ll = p;
                while ll >= 2 && seq[ll - 2] == b && seq[ll - 1] == b2 {
                    ll -= 2;
                    units += 1;
                }
                let mut rr = p + 2;
                while rr + 1 < seq.len() && seq[rr] == b && seq[rr + 1] == b2 {
                    rr += 2;
                    units += 1;
                }
                if units >= 4 {
                    best = best.max(units);
                }
            }
        }
    }
    best.min(u8::MAX as usize) as u8
}

fn left_normalize_indel_small(
    chrom_id: u32,
    g_start: u32,
    g_ref: &[u8],
    mut pos: u32,
    ref_a: &mut SmallVec<[u8; 32]>,
    alt_a: &mut SmallVec<[u8; 32]>,
) -> IndelKey {
    // Step 1: while alleles end with the same base, trim right; if either becomes empty, prepend left base
    loop {
        if ref_a.len() > 1 && alt_a.len() > 1 && ref_a.last() == alt_a.last() {
            ref_a.pop();
            alt_a.pop();
            continue;
        }
        if ref_a.last() == alt_a.last() && pos > g_start {
            let prev_idx = (pos - 1 - g_start) as usize;
            if prev_idx < g_ref.len() {
                let prev_base = g_ref[prev_idx];
                ref_a.pop();
                alt_a.pop();
                ref_a.insert(0, prev_base);
                alt_a.insert(0, prev_base);
                pos -= 1;
                continue;
            }
        }
        break;
    }
    // Step 2: trim common prefix down to 1 anchor base
    while ref_a.len() > 1 && alt_a.len() > 1 && ref_a[0] == alt_a[0] {
        ref_a.remove(0);
        alt_a.remove(0);
        pos += 1;
    }

    IndelKey {
        chrom_id,
        pos,
        ref_seq: CompactAlleleStr::from_utf8_lossy_bytes(ref_a),
        alt_seq: CompactAlleleStr::from_utf8_lossy_bytes(alt_a),
    }
}

/// Left-normalize a canonical genomic `+`-strand indel `(pos_1based, ref_alleles, alt_alleles)`
/// inside a contiguous genomic `+`-strand reference slice `g_ref` whose index `0` corresponds to
/// 1-based genomic coordinate `g_start` (Tan et al. 2015 parsimony + left-alignment).
pub fn left_normalize_indel(
    chrom_id: u32,
    g_start: u32,
    g_ref: &[u8],
    pos: u32,
    ref_a: Vec<u8>,
    alt_a: Vec<u8>,
) -> IndelKey {
    let mut ref_s: SmallVec<[u8; 32]> = SmallVec::from_vec(ref_a);
    let mut alt_s: SmallVec<[u8; 32]> = SmallVec::from_vec(alt_a);
    left_normalize_indel_small(chrom_id, g_start, g_ref, pos, &mut ref_s, &mut alt_s)
}

/// Realign a read (oriented 5'->3' on `gene_id`'s CSG strand, with matching oriented qualities)
/// around `(anchor_node, anchor_node_off, anchor_read_pos)` using the wider `±48 bp` Gotoh DP
/// and extract any well-anchored (`>= MIN_INDEL_FLANK_BP` on both sides) canonical left-normalized indels.
#[allow(clippy::too_many_arguments)]
pub fn realign_oriented_read_for_indels(
    idx: &MmapIndex,
    gene_id: u32,
    anchor_node: u16,
    anchor_node_off: u32,
    anchor_read_pos: u32,
    oriented_seq: &[u8],
    oriented_qual: &[u8],
    cfg: &AlignConfig,
    scratch: &mut IndelScratch,
) -> Option<(i32, SmallVec<[ExtractedIndel; 2]>)> {
    realign_oriented_read_for_indels_min_score(
        idx,
        gene_id,
        anchor_node,
        anchor_node_off,
        anchor_read_pos,
        oriented_seq,
        oriented_qual,
        cfg,
        None,
        scratch,
    )
}

/// Same as [`realign_oriented_read_for_indels`], allowing callers with a stricter score acceptance
/// floor (such as unmapped rescue at `0.68`) to prune earlier inside Gotoh DP.
#[allow(clippy::too_many_arguments)]
pub(crate) fn realign_oriented_read_for_indels_min_score(
    idx: &MmapIndex,
    gene_id: u32,
    anchor_node: u16,
    anchor_node_off: u32,
    anchor_read_pos: u32,
    oriented_seq: &[u8],
    oriented_qual: &[u8],
    cfg: &AlignConfig,
    min_score_floor: Option<i32>,
    scratch: &mut IndelScratch,
) -> Option<(i32, SmallVec<[ExtractedIndel; 2]>)> {
    let qlen = oriented_seq.len();
    if qlen < 2 * MIN_INDEL_FLANK_BP + 4 {
        return None;
    }

    let pad_left = (anchor_read_pos as usize) + INDEL_HALF_BAND;
    let pad_right = (qlen.saturating_sub(anchor_read_pos as usize)) + INDEL_HALF_BAND + 20;
    let (anchor_in_ref, is_pos) = build_spliced_ref_window(
        idx,
        gene_id,
        anchor_node,
        anchor_node_off,
        pad_left,
        pad_right,
        scratch,
    );
    if scratch.ref_seq.len() < qlen / 2 {
        return None;
    }

    // Anchor-side-aware centering so BOTH left-anchored and right-anchored reads retain wide
    // deletion and insertion corridors inside `INDEL_HALF_BAND = 48`:
    // - Left-anchored (`anchor_read_pos` in 5' half): `lead = 12` -> `j0 = 12`, leaving `+36 bp`
    //   deletion room and `>= 48 bp` insertion room on the right.
    // - Right-anchored (`anchor_read_pos` in 3' half): `lead = 32` -> up to `32 bp` left deletion
    //   (`j0 >= 0`) and `16 bp` left insertion (`j0 <= 48`).
    let expected_ref_start = anchor_in_ref.saturating_sub(anchor_read_pos as usize);
    let lead = if (anchor_read_pos as usize) * 2 <= qlen {
        12
    } else {
        32
    };
    let win_start = expected_ref_start.saturating_sub(lead);
    let win_end = (expected_ref_start + qlen + INDEL_HALF_BAND).min(scratch.ref_seq.len());
    if win_end <= win_start + 12 {
        return None;
    }

    let ref_slice = &scratch.ref_seq[win_start..win_end];
    // Allow clean single-indel alignments up to ~35 bp (e.g., 24 bp deletions) while relying on
    // `num_indel_ops == 1` + `mismatches <= 5%` + `near_splice_seam` to reject noisy splice clips.
    let base_min_score = ((qlen as f32) * (cfg.match_score as f32) * 0.60).floor() as i32;
    let min_score = min_score_floor.map_or(base_min_score, |f| f.max(base_min_score));

    let (score, ref_off0, ops) =
        banded_gotoh_align(oriented_seq, ref_slice, cfg, min_score, &mut scratch.dp_trace)?;

    // Reject reads with 0 indels or >= 3 raw gap ops (noisy multi-gap splice/repeat misalignment)
    let num_indel_ops = ops
        .iter()
        .filter(|op| matches!(op, CigarOp::I(_) | CigarOp::D(_)))
        .count();
    if num_indel_ops == 0 {
        return Some((score, SmallVec::new()));
    }
    if num_indel_ops >= 3 {
        return None;
    }

    // Also reject high-mismatch alignments outside the indel (> 5% mismatched aligned bases)
    let mut total_mismatches = 0usize;
    {
        let mut qi_chk = 0usize;
        let mut rj_chk = ref_off0;
        let mut aligned_bases = 0usize;
        for op in &ops {
            match *op {
                CigarOp::M(len) => {
                    let l = len as usize;
                    for k in 0..l {
                        let qb = oriented_seq[qi_chk + k];
                        let rb = ref_slice[rj_chk + k];
                        aligned_bases += 1;
                        if qb != rb && qb != b'N' && rb != b'N' {
                            total_mismatches += 1;
                        }
                    }
                    qi_chk += l;
                    rj_chk += l;
                }
                CigarOp::D(len) => rj_chk += len as usize,
                CigarOp::I(len) => qi_chk += len as usize,
            }
        }
        if total_mismatches > (aligned_bases / 20).max(3) {
            return None;
        }
    }

    // Lazily materialize genomic coordinates ONLY for alignments that actually have 1-2 indels
    // and pass the <= 5% mismatch filter.
    let nodes = idx.gene_nodes(gene_id);
    materialize_ref_gpos_window(
        nodes,
        is_pos,
        &scratch.window_slices,
        win_start,
        win_end,
        &mut scratch.ref_gpos,
    );
    let gpos_slice = scratch.ref_gpos.as_slice();

    // Helper: ensure a deletion `[rj_lo .. rj_hi)` stays strictly within one contiguous exon
    // (never crosses a CSG exon-exon splice seam).
    let del_spans_splice_seam = |rj_lo: usize, rj_hi: usize| -> bool {
        let lo = rj_lo.max(1);
        let hi = rj_hi.min(gpos_slice.len());
        for k in lo..hi {
            if gpos_slice[k].abs_diff(gpos_slice[k - 1]) != 1 {
                return true;
            }
        }
        false
    };

    let chrom_id = idx.genes()[gene_id as usize].chrom_id;
    let mut indels: SmallVec<[ExtractedIndel; 2]> = SmallVec::new();
    let mut qi = 0usize;
    let mut rj = ref_off0;

    // Helper: count mismatches in the `win` bases immediately adjacent to an indel anchor
    // (rejects noisy Gotoh gap-slippage / unannotated-splice overhangs on `>5 bp` indels).
    let flank_mismatches = |q_left_end: usize, r_left_end: usize, q_right_start: usize, r_right_start: usize, win: usize| -> usize {
        let mut mm = 0usize;
        let l_len = win.min(q_left_end).min(r_left_end);
        for k in 1..=l_len {
            let qb = oriented_seq[q_left_end - k];
            let rb = ref_slice[r_left_end - k];
            if qb != rb && qb != b'N' && rb != b'N' {
                mm += 1;
            }
        }
        let r_len = win
            .min(qlen.saturating_sub(q_right_start))
            .min(ref_slice.len().saturating_sub(r_right_start));
        for k in 0..r_len {
            let qb = oriented_seq[q_right_start + k];
            let rb = ref_slice[r_right_start + k];
            if qb != rb && qb != b'N' && rb != b'N' {
                mm += 1;
            }
        }
        mm
    };

    for op in &ops {
        match *op {
            CigarOp::M(len) => {
                qi += len as usize;
                rj += len as usize;
            }
            CigarOp::D(len) => {
                let dlen = len as usize;
                let left_flank = qi;
                let right_flank = qlen.saturating_sub(qi);
                let min_flank = if dlen > 5 {
                    MIN_LONG_INDEL_FLANK_BP
                } else {
                    MIN_INDEL_FLANK_BP
                };
                if left_flank >= min_flank
                    && right_flank >= min_flank
                    && rj > 0
                    && rj + dlen < ref_slice.len()
                    && !del_spans_splice_seam(rj, rj + dlen)
                {
                    let bq_lo = qi.saturating_sub(3);
                    let bq_hi = (qi + 3).min(oriented_qual.len());
                    let mean_bq = mean_phred(&oriented_qual[bq_lo..bq_hi]);
                    let short_flank_ok = left_flank.min(right_flank) >= 8
                        || (mean_bq >= 28 && total_mismatches <= 2);
                    let long_flank_clean = dlen <= 5
                        || flank_mismatches(qi, rj, qi, rj + dlen, 8) <= 1;
                    if short_flank_ok && long_flank_clean {
                        let (key, hlen) = canonicalize_transcript_indel(
                            chrom_id,
                            is_pos,
                            ref_slice,
                            gpos_slice,
                            rj,
                            dlen,
                            &[],
                        );
                        let end_dist = left_flank.min(right_flank) as u32;
                        indels.push(ExtractedIndel {
                            key,
                            score,
                            mean_bq,
                            end_dist,
                            homopolymer_len: hlen,
                        });
                    }
                }
                rj += dlen;
            }
            CigarOp::I(len) => {
                let ilen = len as usize;
                let left_flank = qi;
                let right_flank = qlen.saturating_sub(qi + ilen);
                let min_flank = if ilen > 5 {
                    MIN_LONG_INDEL_FLANK_BP
                } else {
                    MIN_INDEL_FLANK_BP
                };
                if left_flank >= min_flank
                    && right_flank >= min_flank
                    && rj > 0
                    && rj < ref_slice.len()
                {
                    // Check anchor stays inside exon (not across an intron jump)
                    let contiguous = gpos_slice[rj].abs_diff(gpos_slice[rj - 1]) == 1;
                    if contiguous {
                        let mean_bq = mean_phred(&oriented_qual[qi..qi + ilen]);
                        let short_flank_ok = left_flank.min(right_flank) >= 8
                            || (mean_bq >= 28 && total_mismatches <= 2);
                        let long_flank_clean = ilen <= 5
                            || flank_mismatches(qi, rj, qi + ilen, rj, 8) <= 1;
                        if short_flank_ok && long_flank_clean {
                            let ins_seq = &oriented_seq[qi..qi + ilen];
                            let (key, hlen) = canonicalize_transcript_indel(
                                chrom_id,
                                is_pos,
                                ref_slice,
                                gpos_slice,
                                rj,
                                0,
                                ins_seq,
                            );
                            let end_dist = left_flank.min(right_flank) as u32;
                            indels.push(ExtractedIndel {
                                key,
                                score,
                                mean_bq,
                                end_dist,
                                homopolymer_len: hlen,
                            });
                        }
                    }
                }
                qi += ilen;
            }
        }
    }

    Some((score, indels))
}

#[inline]
fn mean_phred(quals: &[u8]) -> u8 {
    if quals.is_empty() {
        return 30;
    }
    let sum: u32 = quals.iter().map(|&q| q.saturating_sub(33) as u32).sum();
    (sum / (quals.len() as u32)).min(u8::MAX as u32) as u8
}

/// Convert a transcript-strand deletion (`del_len > 0`) or insertion (`ins_seq` non-empty)
/// at index `rj` inside `ref_slice`/`gpos_slice` into a left-normalized `+`-strand genomic `IndelKey`.
fn canonicalize_transcript_indel(
    chrom_id: u32,
    is_pos_strand: bool,
    ref_slice: &[u8],
    gpos_slice: &[u32],
    rj: usize,
    del_len: usize,
    ins_seq: &[u8],
) -> (IndelKey, u8) {
    // Extract maximal contiguous exonic window around `rj` in genomic `+`-strand order for left-normalization!
    let mut lo = rj;
    while lo > 0 && gpos_slice[lo].abs_diff(gpos_slice[lo - 1]) == 1 {
        lo -= 1;
    }
    let mut hi = (rj + del_len).min(ref_slice.len().saturating_sub(1));
    while hi + 1 < ref_slice.len() && gpos_slice[hi + 1].abs_diff(gpos_slice[hi]) == 1 {
        hi += 1;
    }

    if is_pos_strand {
        let g_start = gpos_slice[lo];
        let g_ref = &ref_slice[lo..=hi];
        let anchor_pos = gpos_slice[rj - 1];
        let anchor_base = ref_slice[rj - 1];
        let mut ref_a: SmallVec<[u8; 32]> = SmallVec::new();
        let mut alt_a: SmallVec<[u8; 32]> = SmallVec::new();
        if del_len > 0 {
            ref_a.push(anchor_base);
            ref_a.extend_from_slice(&ref_slice[rj..rj + del_len]);
            alt_a.push(anchor_base);
        } else {
            ref_a.push(anchor_base);
            alt_a.push(anchor_base);
            alt_a.extend_from_slice(ins_seq);
        }
        let key = left_normalize_indel_small(chrom_id, g_start, g_ref, anchor_pos, &mut ref_a, &mut alt_a);
        let hlen = homopolymer_around(g_ref, (key.pos - g_start) as usize);
        (key, hlen)
    } else {
        // On `-` strand, `ref_slice[lo..=hi]` runs in DESCENDING genomic order; reverse & complement
        // to produce exact `+`-strand genomic context!
        let g_start = gpos_slice[hi];
        let g_ref: SmallVec<[u8; 256]> = ref_slice[lo..=hi]
            .iter()
            .rev()
            .map(|&b| complement_base(b))
            .collect();

        let mut ref_a: SmallVec<[u8; 32]> = SmallVec::new();
        let mut alt_a: SmallVec<[u8; 32]> = SmallVec::new();
        if del_len > 0 {
            // Deleted bases in transcript order are `ref_slice[rj .. rj + del_len]`.
            // In genomic `+` coordinates, their leftmost deleted base is at `gpos_slice[rj + del_len - 1]`.
            // The genomic anchor base immediately to the LEFT is `gpos_slice[rj + del_len]` (index `rj + del_len` in ref_slice).
            let anchor_idx_tx = rj + del_len;
            let anchor_pos = gpos_slice[anchor_idx_tx];
            let anchor_base = complement_base(ref_slice[anchor_idx_tx]);
            ref_a.push(anchor_base);
            for &b in ref_slice[rj..rj + del_len].iter().rev() {
                ref_a.push(complement_base(b));
            }
            alt_a.push(anchor_base);
            let key = left_normalize_indel_small(chrom_id, g_start, &g_ref, anchor_pos, &mut ref_a, &mut alt_a);
            let hlen = homopolymer_around(&g_ref, (key.pos - g_start) as usize);
            (key, hlen)
        } else {
            // Insertion between transcript `rj - 1` (higher genomic pos) and `rj` (lower genomic pos).
            // The genomic `+`-strand anchor base to the LEFT is at `rj` (`gpos_slice[rj]`)!
            let anchor_pos = gpos_slice[rj];
            let anchor_base = complement_base(ref_slice[rj]);
            ref_a.push(anchor_base);
            alt_a.push(anchor_base);
            for &b in ins_seq.iter().rev() {
                alt_a.push(complement_base(b));
            }
            let key = left_normalize_indel_small(chrom_id, g_start, &g_ref, anchor_pos, &mut ref_a, &mut alt_a);
            let hlen = homopolymer_around(&g_ref, (key.pos - g_start) as usize);
            (key, hlen)
        }
    }
}

/// Check if a mapped `ReadAlignment` warrants local wider Gotoh indel realignment.
#[inline]
pub fn alignment_needs_indel_realign(aln: &ReadAlignment) -> bool {
    if aln.soft_left >= MIN_SOFTCLIP_FOR_INDEL_RESCUE
        || aln.soft_right >= MIN_SOFTCLIP_FOR_INDEL_RESCUE
    {
        return true;
    }
    let mut mm = 0u32;
    for s in &aln.segs {
        if s.indels > 0 {
            return true;
        }
        mm = mm.saturating_add(s.mismatches);
    }
    mm >= 3
}

/// Extract a reliable anchor `(node_id, node_offset, oriented_read_pos)` from a mapped alignment.
#[inline]
pub fn anchor_from_alignment(aln: &ReadAlignment) -> Option<(u16, u32, u32)> {
    // Pick the longest segment as the safest anchor, returning its midpoint when ungapped so
    // `anchor_read_pos` accurately reflects whether the read is left-anchored or right-anchored!
    let mut rpos = aln.soft_left;
    let mut best: Option<(u32, u16, u32, u32)> = None;
    for seg in &aln.segs {
        if seg.read_len > 0 && best.is_none_or(|b| seg.matches > b.0) {
            let (noff, rp) = if seg.indels == 0 && seg.ref_len == seg.read_len {
                let mid = seg.read_len / 2;
                (seg.node_offset + mid, rpos + mid)
            } else if aln.soft_left > aln.soft_right {
                (seg.node_offset + seg.ref_len, rpos + seg.read_len)
            } else {
                (seg.node_offset, rpos)
            };
            best = Some((seg.matches, seg.node_id, noff, rp));
        }
        rpos += seg.read_len;
    }
    best.map(|(_, nid, noff, rp)| (nid, noff, rp))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sim::Rng64;

    #[test]
    fn banded_gotoh_i16_matches_i32_exact_across_random_and_edge_cases() {
        let mut rng = Rng64::new(0x5EED_6070_2026);
        let cfg = AlignConfig::default();
        let mut tb_i16 = Vec::new();
        let mut tb_i32 = Vec::new();

        for case in 0..500usize {
            let rlen = match case % 10 {
                0 => 1 + (rng.next_u64() as usize % 15),
                1 => 35 + (rng.next_u64() as usize % 20),
                2 => 75 + (rng.next_u64() as usize % 20),
                _ => 120 + (rng.next_u64() as usize % 140),
            };
            let mut reference = rng.random_dna(rlen);
            // Inject homopolymers / repeats on 20% of cases to stress tie-breaking
            if case % 5 == 0 && rlen > 20 {
                for b in &mut reference[10..rlen.min(35)] {
                    *b = b'A';
                }
            }
            // Inject N bases on 25% of cases
            let with_n = case % 4 == 0;
            if with_n && rlen > 5 {
                for _ in 0..4 {
                    let p = (rng.next_u64() as usize) % rlen;
                    reference[p] = b'N';
                }
            }

            let lead = (rng.next_u64() as usize) % (INDEL_HALF_BAND.min(rlen) + 1);
            let max_q = (rlen.saturating_sub(lead)).max(1);
            let qlen = (1 + (rng.next_u64() as usize % max_q.min(160))).min(160);
            let mut query = Vec::with_capacity(qlen + 40);
            let end = (lead + qlen).min(rlen);
            query.extend_from_slice(&reference[lead..end]);

            // Mutate with substitutions, deletions (up to 35 bp), insertions (up to 35 bp)
            match case % 6 {
                0 => {}
                1 if query.len() > 25 => {
                    let del_len = 1 + (rng.next_u64() as usize % 30).min(query.len() - 12);
                    let pos = 5 + (rng.next_u64() as usize % (query.len() - del_len - 5));
                    query.drain(pos..pos + del_len);
                }
                2 if query.len() > 15 => {
                    let ins_len = 1 + (rng.next_u64() as usize % 30);
                    let pos = 5 + (rng.next_u64() as usize % (query.len() - 8));
                    let ins = rng.random_dna(ins_len);
                    query.splice(pos..pos, ins);
                }
                3 => {
                    for _ in 0..8 {
                        if !query.is_empty() {
                            let p = (rng.next_u64() as usize) % query.len();
                            query[p] = b"ACGT"[(rng.next_u64() as usize) % 4];
                        }
                    }
                }
                4 => {
                    // Completely unrelated sequence to stress X-drop / min_score pruning
                    query = rng.random_dna(qlen);
                }
                _ => {
                    if with_n && !query.is_empty() {
                        let p = (rng.next_u64() as usize) % query.len();
                        query[p] = b'N';
                    }
                }
            }
            if query.is_empty() {
                continue;
            }
            let min_score = ((query.len() as i32) * cfg.match_score) / 2;
            let got = banded_gotoh_align(&query, &reference, &cfg, min_score, &mut tb_i16);
            let exp = banded_gotoh_align_i32(&query, &reference, &cfg, min_score, &mut tb_i32);
            assert_eq!(
                got, exp,
                "case {case} mismatch (qlen={}, rlen={}, lead={}, with_n={})",
                query.len(),
                reference.len(),
                lead,
                with_n
            );
        }
    }
}
