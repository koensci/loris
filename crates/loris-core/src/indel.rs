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

/// Half-band width (`±40 bp`, band width `81`), cleanly capturing clinical indels up to ~36 bp
/// (e.g., 15–24 bp *EGFR* ex19del `E746_A750del` / `S752_I759del` and 3–18 bp ex20ins).
pub const INDEL_HALF_BAND: usize = 40;
const INDEL_BW: usize = 2 * INDEL_HALF_BAND + 1; // 81
const INDEL_NEG_INF: i32 = -1_000_000_000;
/// Wide X-drop threshold (`100`) so a 24 bp deletion (affine cost `-29`) or 36 bp indel (`-41`)
/// never terminates early.
pub const INDEL_X_DROP: i32 = 100;

/// Minimum aligned bases on EACH side of an indel anchor inside the read to emit a confident call.
pub const MIN_INDEL_FLANK_BP: usize = 8;

/// Minimum soft-clip length on a mapped read to trigger local indel realignment.
pub const MIN_SOFTCLIP_FOR_INDEL_RESCUE: u32 = 8;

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
    /// Per-base 1-based genomic coordinate of every base in `ref_seq`.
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
    scratch.ref_gpos.clear();

    let push_slice = |nid: u16, s: u32, e: u32, out_seq: &mut Vec<u8>, out_pos: &mut Vec<u32>| {
        let nd = &nodes[nid as usize];
        let base_off = nd.gene_seq_offset as usize;
        out_seq.extend_from_slice(&gene_seq[base_off + (s as usize)..base_off + (e as usize)]);
        for off in s..e {
            let gp = if is_pos {
                nd.genomic_coord + off
            } else {
                nd.genomic_coord + nd.len - 1 - off
            };
            out_pos.push(gp);
        }
    };

    for &(nid, s, e) in &left_nodes {
        push_slice(nid, s, e, &mut scratch.ref_seq, &mut scratch.ref_gpos);
    }
    let anchor_pos_in_ref = scratch.ref_seq.len() + (anchor_off - anchor_start) as usize;
    push_slice(
        anchor_node,
        anchor_start,
        anchor_end,
        &mut scratch.ref_seq,
        &mut scratch.ref_gpos,
    );
    for &(nid, s, e) in &right_nodes {
        push_slice(nid, s, e, &mut scratch.ref_seq, &mut scratch.ref_gpos);
    }

    (anchor_pos_in_ref, is_pos)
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

    // Traceback from (qlen, best_end_j) back to i == 0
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
    Some((best_end_score, cj, ops_rev))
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
/// around `(anchor_node, anchor_node_off, anchor_read_pos)` using the wider `±40 bp` Gotoh DP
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

    // Center the free-start window so query[0] aligns near `ref_slice[INDEL_HALF_BAND / 2]`
    let expected_ref_start = anchor_in_ref.saturating_sub(anchor_read_pos as usize);
    let win_start = expected_ref_start.saturating_sub(INDEL_HALF_BAND / 2);
    let win_end = (expected_ref_start + qlen + INDEL_HALF_BAND).min(scratch.ref_seq.len());
    if win_end <= win_start + 12 {
        return None;
    }

    let ref_slice = &scratch.ref_seq[win_start..win_end];
    let gpos_slice = &scratch.ref_gpos[win_start..win_end];
    // Allow clean single-indel alignments up to ~35 bp (e.g., 24 bp deletions) while relying on
    // `num_indel_ops == 1` + `mismatches <= 5%` + `near_splice_seam` to reject noisy splice clips.
    let min_score = ((qlen as f32) * (cfg.match_score as f32) * 0.60).floor() as i32;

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
    {
        let mut qi_chk = 0usize;
        let mut rj_chk = ref_off0;
        let mut aligned_bases = 0usize;
        let mut mismatches = 0usize;
        for op in &ops {
            match *op {
                CigarOp::M(len) => {
                    let l = len as usize;
                    for k in 0..l {
                        let qb = oriented_seq[qi_chk + k];
                        let rb = ref_slice[rj_chk + k];
                        aligned_bases += 1;
                        if qb != rb && qb != b'N' && rb != b'N' {
                            mismatches += 1;
                        }
                    }
                    qi_chk += l;
                    rj_chk += l;
                }
                CigarOp::D(len) => rj_chk += len as usize,
                CigarOp::I(len) => qi_chk += len as usize,
            }
        }
        if mismatches > (aligned_bases / 20).max(3) {
            return None;
        }
    }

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
                if left_flank >= MIN_INDEL_FLANK_BP
                    && right_flank >= MIN_INDEL_FLANK_BP
                    && rj > 0
                    && rj + dlen < ref_slice.len()
                    && !del_spans_splice_seam(rj, rj + dlen)
                {
                    let (key, hlen) = canonicalize_transcript_indel(
                        chrom_id,
                        is_pos,
                        ref_slice,
                        gpos_slice,
                        rj,
                        dlen,
                        &[],
                    );
                    let bq_lo = qi.saturating_sub(3);
                    let bq_hi = (qi + 3).min(oriented_qual.len());
                    let mean_bq = mean_phred(&oriented_qual[bq_lo..bq_hi]);
                    let end_dist = left_flank.min(right_flank) as u32;
                    indels.push(ExtractedIndel {
                        key,
                        score,
                        mean_bq,
                        end_dist,
                        homopolymer_len: hlen,
                    });
                }
                rj += dlen;
            }
            CigarOp::I(len) => {
                let ilen = len as usize;
                let left_flank = qi;
                let right_flank = qlen.saturating_sub(qi + ilen);
                if left_flank >= MIN_INDEL_FLANK_BP
                    && right_flank >= MIN_INDEL_FLANK_BP
                    && rj > 0
                    && rj < ref_slice.len()
                {
                    // Check anchor stays inside exon (not across an intron jump)
                    let contiguous = gpos_slice[rj].abs_diff(gpos_slice[rj - 1]) == 1;
                    if contiguous {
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
                        let mean_bq = mean_phred(&oriented_qual[qi..qi + ilen]);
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
    aln.soft_left >= MIN_SOFTCLIP_FOR_INDEL_RESCUE
        || aln.soft_right >= MIN_SOFTCLIP_FOR_INDEL_RESCUE
        || aln.segs.iter().any(|s| s.indels > 0)
}

/// Extract a reliable anchor `(node_id, node_offset, oriented_read_pos)` from a mapped alignment.
#[inline]
pub fn anchor_from_alignment(aln: &ReadAlignment) -> Option<(u16, u32, u32)> {
    // Pick the longest ungapped segment as the safest anchor!
    let mut rpos = aln.soft_left;
    let mut best: Option<(u32, u16, u32, u32)> = None;
    for seg in &aln.segs {
        if seg.read_len > 0 && best.is_none_or(|b| seg.matches > b.0) {
            best = Some((seg.matches, seg.node_id, seg.node_offset, rpos));
        }
        rpos += seg.read_len;
    }
    best.map(|(_, nid, noff, rp)| (nid, noff, rp))
}
