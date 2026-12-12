//! Phase 4 specialized variant rescue modules (zero `.lidx v2` bloat):
//! 1. **Long ITD / Tandem Duplication Clip-Consensus Rescue (`24–180 bp`, e.g., `FLT3-ITD`):**
//!    Clusters high-BQ soft-clipped reads (`>= 15 bp`) sharing a CSG breakpoint, builds a
//!    position-wise consensus overhang, and matches it back against the local exon sequence
//!    (`24..=180 bp` upstream for right-clips or downstream for left-clips) to recover large
//!    tandem duplications that exceed the `±40 bp` Gotoh indel band width.
//! 2. **Canonical `±20 bp` Intronic Splice-Flank (`GT/AG`) Genotyping:**
//!    Aligns exon-boundary soft-clipped consensus overhangs against compact `±20 bp` intronic
//!    flank reference sequences (from `.lann` `SpliceFlanks` or a supplied table) to recover
//!    retained-intron / read-through canonical `±1–2 bp` splice donor/acceptor mutations.

use crate::indel::IndelKey;
use crate::lann::format::{complement_base, LannBinding, MmapAnn};
use crate::pileup::UniqueStartTracker;
use langur_core::index::MmapIndex;
use rustc_hash::FxHashMap;

/// Minimum soft-clip length (bp) to enter clip-consensus clustering.
pub const MIN_RESCUE_CLIP_LEN: usize = 15;
/// Maximum soft-clip overhang length retained for consensus voting.
pub const MAX_RESCUE_CLIP_LEN: usize = 48;
/// Maximum number of individual clipped reads accumulated per breakpoint.
const MAX_CLIPS_PER_BREAKPOINT: u32 = 64;

/// Breakpoint key for soft-clip clustering inside a gene's CSG.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct ClipBreakKey {
    pub gene_id: u32,
    /// 0-based CSG coordinate of the first clipped base (for right-clip: `aligned_end`;
    /// for left-clip: `aligned_start`).
    pub csg_pos: u32,
    /// `true` = 3' (right) soft-clip extending downstream of `csg_pos`;
    /// `false` = 5' (left) soft-clip extending upstream of `csg_pos` (stored reversed outward from breakpoint).
    pub is_right_clip: bool,
}

/// Compact per-breakpoint base-vote table for building a soft-clip consensus overhang.
///
/// For `is_right_clip == true`, `pos_votes[d]` votes for the base `d` bp downstream of `csg_pos`.
/// For `is_right_clip == false`, `pos_votes[d]` votes for the base `d + 1` bp upstream of `csg_pos`
/// (i.e., moving outward away from the aligned exon into the left soft-clip!).
#[derive(Clone, Debug)]
pub struct ClipCluster {
    pub total_clips: u32,
    pub fwd_clips: u32,
    pub rev_clips: u32,
    pub bq_sum: u32,
    pub unique_starts: UniqueStartTracker,
    /// `[A, C, G, T]` vote counts at distance `d in 0..MAX_RESCUE_CLIP_LEN` from breakpoint.
    pub pos_votes: [[u16; 4]; MAX_RESCUE_CLIP_LEN],
}

impl Default for ClipCluster {
    fn default() -> Self {
        Self {
            total_clips: 0,
            fwd_clips: 0,
            rev_clips: 0,
            bq_sum: 0,
            unique_starts: UniqueStartTracker::default(),
            pos_votes: [[0u16; 4]; MAX_RESCUE_CLIP_LEN],
        }
    }
}

impl ClipCluster {
    #[inline]
    fn base_idx(b: u8) -> Option<usize> {
        match b {
            b'A' | b'a' => Some(0),
            b'C' | b'c' => Some(1),
            b'G' | b'g' => Some(2),
            b'T' | b't' => Some(3),
            _ => None,
        }
    }

    /// Record one oriented clipped sequence (`outward` order: index 0 is immediately adjacent to breakpoint).
    pub fn record_outward_clip(
        &mut self,
        outward_seq: &[u8],
        mean_bq: u8,
        is_fwd: bool,
        frag_hash: u32,
    ) {
        self.total_clips = self.total_clips.saturating_add(1);
        if is_fwd {
            self.fwd_clips = self.fwd_clips.saturating_add(1);
        } else {
            self.rev_clips = self.rev_clips.saturating_add(1);
        }
        self.bq_sum = self.bq_sum.saturating_add(mean_bq as u32);
        self.unique_starts.record(frag_hash);

        if self.total_clips <= MAX_CLIPS_PER_BREAKPOINT {
            for (d, &b) in outward_seq.iter().take(MAX_RESCUE_CLIP_LEN).enumerate() {
                if let Some(bi) = Self::base_idx(b) {
                    self.pos_votes[d][bi] = self.pos_votes[d][bi].saturating_add(1);
                }
            }
        }
    }

    pub fn merge_from(&mut self, other: &Self) {
        self.total_clips = self.total_clips.saturating_add(other.total_clips);
        self.fwd_clips = self.fwd_clips.saturating_add(other.fwd_clips);
        self.rev_clips = self.rev_clips.saturating_add(other.rev_clips);
        self.bq_sum = self.bq_sum.saturating_add(other.bq_sum);
        self.unique_starts.merge_from(&other.unique_starts);
        for d in 0..MAX_RESCUE_CLIP_LEN {
            for b in 0..4 {
                self.pos_votes[d][b] = self.pos_votes[d][b].saturating_add(other.pos_votes[d][b]);
            }
        }
    }

    /// Build consensus sequence outward from the breakpoint, stopping once coverage drops below
    /// `min_pos_cov` or consensus agreement drops below 70%.
    pub fn build_consensus(&self, min_pos_cov: u16) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        let mut out = Vec::with_capacity(MAX_RESCUE_CLIP_LEN);
        for votes in self.pos_votes.iter().take(MAX_RESCUE_CLIP_LEN) {
            let tot: u32 = votes.iter().map(|&v| v as u32).sum();
            if tot < (min_pos_cov as u32) {
                break;
            }
            let (mut best_b, mut best_v) = (0usize, 0u16);
            for (b, &v) in votes.iter().enumerate() {
                if v > best_v {
                    best_v = v;
                    best_b = b;
                }
            }
            if (best_v as u32) * 10 < tot * 7 {
                break;
            }
            out.push(BASES[best_b]);
        }
        out
    }
}

/// Maximum non-templated spacer bases allowed at an ITD junction (common in clinical `FLT3-ITD`).
pub const MAX_ITD_SPACER_BP: usize = 12;

/// Recovered long internal tandem duplication (`24–180 bp`, with optional `0–12 bp` non-templated
/// junction spacer, e.g., clinical `FLT3-ITD`) from soft-clip consensus clustering.
#[derive(Clone, Debug)]
pub struct LongItdCall {
    pub key: IndelKey,
    pub gene_id: u32,
    pub dup_len: usize,
    pub spacer_len: usize,
    pub alt_count: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
    pub mean_bq: f64,
    pub unique_starts: u32,
    pub consensus_len: usize,
    pub match_identity: f64,
}

/// Extract a clean soft-clip breakpoint from a seeded-but-`Unmapped` read (e.g., a 100 bp read
/// split 50/50 across a 66 bp `FLT3-ITD` breakpoint that falls below `min_valid_score` and exceeds
/// the `±40 bp` Gotoh band!).
///
/// Extends ungapped left and right from the exact CSG seed anchor `(nid, noff, rpos)` allowing at
/// most 1 isolated mismatch, then records any `>= 15 bp` high-BQ mismatching tail into `clusters`
/// provided the anchored exact match is `>= 28 bp`.
#[allow(clippy::too_many_arguments)]
pub fn record_seeded_unmapped_clip(
    idx: &MmapIndex,
    gene_id: u32,
    nid: u16,
    noff: u32,
    rpos: u32,
    oseq: &[u8],
    oqual: &[u8],
    is_fwd: bool,
    frag_hash: u32,
    min_bq: u8,
    clusters: &mut FxHashMap<ClipBreakKey, ClipCluster>,
) {
    let nodes = idx.gene_nodes(gene_id);
    let Some(nd) = nodes.get(nid as usize) else {
        return;
    };
    let gene_seq = idx.gene_seq(gene_id);
    let anchor_csg = (nd.gene_seq_offset + noff) as usize;
    let anchor_q = rpos as usize;
    if anchor_csg >= gene_seq.len() || anchor_q >= oseq.len() {
        return;
    }

    // Extend right from anchor until 3 mismatches occur within any 5-bp step (or sequence ends)
    let mut r_q = anchor_q;
    let mut r_c = anchor_csg;
    let mut last_good_rq = anchor_q;
    let mut last_good_rc = anchor_csg;
    let mut consec_mm = 0u32;
    while r_q < oseq.len() && r_c < gene_seq.len() {
        if oseq[r_q] == gene_seq[r_c] {
            consec_mm = 0;
            last_good_rq = r_q + 1;
            last_good_rc = r_c + 1;
        } else {
            consec_mm += 1;
            if consec_mm >= 2 {
                break;
            }
        }
        r_q += 1;
        r_c += 1;
    }

    // Extend left from anchor
    let mut l_q = anchor_q;
    let mut l_c = anchor_csg;
    let mut last_good_lq = anchor_q;
    let mut last_good_lc = anchor_csg;
    consec_mm = 0;
    while l_q > 0 && l_c > 0 {
        l_q -= 1;
        l_c -= 1;
        if oseq[l_q] == gene_seq[l_c] {
            consec_mm = 0;
            last_good_lq = l_q;
            last_good_lc = l_c;
        } else {
            consec_mm += 1;
            if consec_mm >= 2 {
                break;
            }
        }
    }

    let matched_len = last_good_rq.saturating_sub(last_good_lq);
    if matched_len < 28 {
        return;
    }

    // Right mismatching tail >= 15 bp -> right-clip at `last_good_rc`
    let sr = oseq.len().saturating_sub(last_good_rq);
    if sr >= MIN_RESCUE_CLIP_LEN {
        let q_slice = &oqual[last_good_rq..];
        let q_sum: u32 = q_slice.iter().map(|&q| q.saturating_sub(33) as u32).sum();
        let mean_q = (q_sum / (q_slice.len().max(1) as u32)) as u8;
        if mean_q >= min_bq {
            let key = ClipBreakKey {
                gene_id,
                csg_pos: last_good_rc as u32,
                is_right_clip: true,
            };
            clusters
                .entry(key)
                .or_default()
                .record_outward_clip(&oseq[last_good_rq..], mean_q, is_fwd, frag_hash);
        }
    }

    // Left mismatching tail >= 15 bp -> left-clip at `last_good_lc`
    let sl = last_good_lq;
    if sl >= MIN_RESCUE_CLIP_LEN {
        let q_slice = &oqual[..sl];
        let q_sum: u32 = q_slice.iter().map(|&q| q.saturating_sub(33) as u32).sum();
        let mean_q = (q_sum / (q_slice.len().max(1) as u32)) as u8;
        if mean_q >= min_bq {
            let key = ClipBreakKey {
                gene_id,
                csg_pos: last_good_lc as u32,
                is_right_clip: false,
            };
            let take_n = sl.min(MAX_RESCUE_CLIP_LEN);
            let mut rev_out = [0u8; MAX_RESCUE_CLIP_LEN];
            for (d, slot) in rev_out.iter_mut().take(take_n).enumerate() {
                *slot = oseq[sl - 1 - d];
            }
            clusters
                .entry(key)
                .or_default()
                .record_outward_clip(&rev_out[..take_n], mean_q, is_fwd, frag_hash);
        }
    }
}

/// Map a CSG offset inside `gene_id` to its 1-based genomic coordinate (returns `None` if OOB).
fn csg_off_to_genomic(idx: &MmapIndex, gene_id: u32, csg_off: u32) -> Option<(u32, bool)> {
    let g = &idx.genes()[gene_id as usize];
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(gene_id);
    let ni = nodes.partition_point(|nd| nd.gene_seq_offset + nd.len <= csg_off);
    let nd = nodes.get(ni)?;
    if csg_off < nd.gene_seq_offset || csg_off >= nd.gene_seq_offset + nd.len {
        return None;
    }
    let rel = csg_off - nd.gene_seq_offset;
    let gpos = if is_pos {
        nd.genomic_coord + rel
    } else {
        nd.genomic_coord + nd.len - 1 - rel
    };
    Some((gpos, is_pos))
}

/// Detect long internal tandem duplications (`24–180 bp`, e.g., `FLT3-ITD`) from soft-clip clusters.
///
/// For a right-clip at CSG position `p`, an ITD of length `L` inserts a copy of
/// `gene_seq[p - L .. p]` immediately at `p`, so the right-clip consensus matches
/// `gene_seq[p - L .. p - L + k]`. Symmetrically, for a left-clip at `p`, an ITD of length `L`
/// inserts a copy of `gene_seq[p .. p + L]` immediately before `p`, so the reversed left-clip
/// consensus matches `gene_seq[p + L - k .. p + L]` (reversed).
pub fn detect_long_itds_from_clips(
    idx: &MmapIndex,
    clusters: &FxHashMap<ClipBreakKey, ClipCluster>,
    min_clips: u32,
    min_unique_starts: u32,
) -> Vec<LongItdCall> {
    let mut keys: Vec<ClipBreakKey> = clusters.keys().copied().collect();
    keys.sort_unstable();

    let mut raw_calls: Vec<LongItdCall> = Vec::new();
    let min_dup_len = 24usize;
    let max_dup_len = 180usize;

    for key in keys {
        let cl = &clusters[&key];
        if cl.total_clips < min_clips || cl.unique_starts.count() < min_unique_starts {
            continue;
        }
        let min_pos_cov = (cl.total_clips.min(MAX_CLIPS_PER_BREAKPOINT) / 3).max(3) as u16;
        let cons = cl.build_consensus(min_pos_cov);
        if cons.len() < MIN_RESCUE_CLIP_LEN {
            continue;
        }

        let gene_seq = idx.gene_seq(key.gene_id);
        let csg_pos = key.csg_pos as usize;
        if csg_pos == 0 || csg_pos >= gene_seq.len() {
            continue;
        }

        // (dup_len, spacer_len, matched_len, identity)
        let mut best_dup: Option<(usize, usize, usize, f64)> = None;
        let max_spacer = MAX_ITD_SPACER_BP.min(cons.len().saturating_sub(MIN_RESCUE_CLIP_LEN));

        if key.is_right_clip {
            // Right-clip at `csg_pos`: optional `spacer in 0..=max_spacer` followed by copy of
            // `gene_seq[csg_pos - L .. csg_pos]` for `L in min_dup_len..=max_dup_len`.
            let max_l = max_dup_len.min(csg_pos);
            for spacer in 0..=max_spacer {
                let tail = &cons[spacer..];
                let max_k = tail.len();
                for l in min_dup_len..=max_l {
                    let start = csg_pos - l;
                    let cmp_len = max_k.min(l);
                    if cmp_len < MIN_RESCUE_CLIP_LEN {
                        continue;
                    }
                    let mut matches = 0usize;
                    for i in 0..cmp_len {
                        if tail[i] == gene_seq[start + i] {
                            matches += 1;
                        }
                    }
                    let id = (matches as f64) / (cmp_len as f64);
                    if id >= 0.90 {
                        let better = match best_dup {
                            None => true,
                            Some((_, bs, bl, bid)) => {
                                (id > bid + 0.02)
                                    || ((id - bid).abs() <= 0.02
                                        && (spacer < bs || (spacer == bs && cmp_len > bl)))
                            }
                        };
                        if better {
                            best_dup = Some((l, spacer, cmp_len, id));
                        }
                    }
                }
            }
        } else {
            // Left-clip at `csg_pos`: `cons[0..spacer]` is optional non-templated spacer immediately
            // upstream of `csg_pos`, and `cons[spacer..]` matches `gene_seq[csg_pos + L - 1 ..]` reversed.
            let max_l = max_dup_len.min(gene_seq.len().saturating_sub(csg_pos));
            for spacer in 0..=max_spacer {
                let tail = &cons[spacer..];
                let max_k = tail.len();
                for l in min_dup_len..=max_l {
                    let end = csg_pos + l;
                    let cmp_len = max_k.min(l);
                    if cmp_len < MIN_RESCUE_CLIP_LEN {
                        continue;
                    }
                    let mut matches = 0usize;
                    for i in 0..cmp_len {
                        if tail[i] == gene_seq[end - 1 - i] {
                            matches += 1;
                        }
                    }
                    let id = (matches as f64) / (cmp_len as f64);
                    if id >= 0.90 {
                        let better = match best_dup {
                            None => true,
                            Some((_, bs, bl, bid)) => {
                                (id > bid + 0.02)
                                    || ((id - bid).abs() <= 0.02
                                        && (spacer < bs || (spacer == bs && cmp_len > bl)))
                            }
                        };
                        if better {
                            best_dup = Some((l, spacer, cmp_len, id));
                        }
                    }
                }
            }
        }

        let Some((dup_len, spacer_len, matched_len, identity)) = best_dup else {
            continue;
        };

        // Reconstruct full inserted transcript-sense sequence (spacer + tandem copy)
        let (dup_start_csg, dup_end_csg, ins_sense): (usize, usize, Vec<u8>) = if key.is_right_clip {
            let mut v = Vec::with_capacity(spacer_len + dup_len);
            v.extend_from_slice(&cons[..spacer_len]);
            v.extend_from_slice(&gene_seq[csg_pos - dup_len..csg_pos]);
            (csg_pos - dup_len, csg_pos, v)
        } else {
            let mut v = Vec::with_capacity(dup_len + spacer_len);
            v.extend_from_slice(&gene_seq[csg_pos..csg_pos + dup_len]);
            for &b in cons[..spacer_len].iter().rev() {
                v.push(b);
            }
            (csg_pos, csg_pos + dup_len, v)
        };
        let anchor_csg = dup_start_csg.saturating_sub(1);
        let Some((anchor_gpos, is_pos)) = csg_off_to_genomic(idx, key.gene_id, anchor_csg as u32)
        else {
            continue;
        };
        let chrom_id = idx.genes()[key.gene_id as usize].chrom_id;

        let (g_pos, ref_b, ins_genomic): (u32, u8, Vec<u8>) = if is_pos {
            let rb = gene_seq[anchor_csg];
            (anchor_gpos, rb, ins_sense)
        } else {
            // Minus strand: `dup_end_csg` sits at lower genomic coordinate
            let Some((lo_gpos, _)) =
                csg_off_to_genomic(idx, key.gene_id, (dup_end_csg - 1) as u32)
            else {
                continue;
            };
            let g_anchor = lo_gpos.saturating_sub(1).max(1);
            let rb_csg = if dup_end_csg < gene_seq.len() {
                complement_base(gene_seq[dup_end_csg])
            } else {
                complement_base(gene_seq[dup_end_csg - 1])
            };
            let ins_rc: Vec<u8> = ins_sense
                .iter()
                .rev()
                .map(|&b| complement_base(b))
                .collect();
            (g_anchor, rb_csg, ins_rc)
        };

        let mut alt_seq = String::with_capacity(1 + ins_genomic.len());
        alt_seq.push(ref_b as char);
        alt_seq.push_str(&String::from_utf8_lossy(&ins_genomic));

        raw_calls.push(LongItdCall {
            key: IndelKey {
                chrom_id,
                pos: g_pos,
                ref_seq: (ref_b as char).to_string(),
                alt_seq,
            },
            gene_id: key.gene_id,
            dup_len,
            spacer_len,
            alt_count: cl.total_clips,
            alt_fwd: cl.fwd_clips,
            alt_rev: cl.rev_clips,
            mean_bq: (cl.bq_sum as f64) / (cl.total_clips.max(1) as f64),
            unique_starts: cl.unique_starts.count(),
            consensus_len: matched_len,
            match_identity: identity,
        });
    }

    // Deduplicate reciprocal left/right breakpoint calls for the exact same ITD (keep higher support, sum clips)
    let mut merged: FxHashMap<IndelKey, LongItdCall> = FxHashMap::default();
    for call in raw_calls {
        merged
            .entry(call.key.clone())
            .and_modify(|e| {
                e.alt_count = e.alt_count.saturating_add(call.alt_count);
                e.alt_fwd = e.alt_fwd.saturating_add(call.alt_fwd);
                e.alt_rev = e.alt_rev.saturating_add(call.alt_rev);
                e.unique_starts = e.unique_starts.max(call.unique_starts);
                e.match_identity = e.match_identity.max(call.match_identity);
            })
            .or_insert(call);
    }

    let mut out: Vec<LongItdCall> = merged.into_values().collect();
    out.sort_by_key(|a| (a.key.chrom_id, a.key.pos, a.dup_len));
    out
}

/// One canonical `±20 bp` intronic splice-flank reference site (donor `5'` or acceptor `3'` boundary).
#[derive(Clone, Debug)]
pub struct SpliceFlankSite {
    pub gene_id: u32,
    pub chrom_id: u32,
    /// 0-based CSG offset of the exon boundary (`node.gene_seq_offset + node.len` for donor right-clip;
    /// `node.gene_seq_offset` for acceptor left-clip).
    pub boundary_csg_pos: u32,
    /// `true` = 5' splice donor (intron extends downstream of `boundary_csg_pos`, right soft-clip);
    /// `false` = 3' splice acceptor (intron extends upstream of `boundary_csg_pos`, left soft-clip).
    pub is_donor: bool,
    /// 1-based genomic coordinate of the first intronic base (`+1` for donor, `-1` for acceptor).
    pub intron_base1_gpos: u32,
    /// `true` if the gene is on genomic `+` strand.
    pub is_pos_strand: bool,
    /// Up to `20 bp` intronic reference sequence in outward order from the exon boundary
    /// (on the gene's transcript sense strand: e.g., `GT...` for donor, reversed `GA...` for acceptor `...AG`).
    pub outward_intron_ref: Vec<u8>,
}

/// Recovered intronic `±1..20 bp` splice-site mutation from exon-boundary soft-clipped / retained-intron reads.
#[derive(Clone, Debug)]
pub struct SpliceFlankMutCall {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub gene_id: u32,
    pub is_donor: bool,
    /// Signed intronic offset from exon boundary (`+1..=+20` for donor, `-20..=-1` for acceptor).
    pub intron_offset: i8,
    pub alt_count: u32,
    pub total_flank_clips: u32,
    pub unique_starts: u32,
    pub is_canonical_gt_ag: bool,
}

/// Bind `.lann` `SpliceFlanks` records onto `.lidx` `(gene_id, boundary_csg_pos)` sites for
/// direct exon-boundary soft-clip genotyping during `call_variants`.
pub fn bind_lann_splice_flanks(
    idx: &MmapIndex,
    ann: &MmapAnn,
    binding: &LannBinding,
) -> Vec<SpliceFlankSite> {
    if ann.splice_flanks().is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    let genes = idx.genes();

    for (lcid, c) in idx.chroms().iter().enumerate() {
        let Some(acid) = binding.lidx_to_ann_chrom.get(lcid).copied().flatten() else {
            continue;
        };
        let flanks = ann.chrom_splice_flanks(acid);
        if flanks.is_empty() {
            continue;
        }
        // Index all gene exon-boundary coordinates on this chromosome:
        // key = `(intron_base1_gpos, is_pos_strand, is_donor)` -> `(gene_id, boundary_csg_pos)`
        let mut boundary_map: FxHashMap<(u32, bool, bool), Vec<(u32, u32)>> = FxHashMap::default();
        let g_start = c.first_gene as usize;
        let g_end = g_start + (c.num_genes as usize);
        for (gid, g) in genes.iter().enumerate().take(g_end).skip(g_start) {
            let nodes = idx.gene_nodes(gid as u32);
            if nodes.len() < 2 {
                continue;
            }
            let is_pos = g.is_pos_strand();
            for nd in nodes {
                if nd.len == 0 {
                    continue;
                }
                if is_pos {
                    // Donor right-clip immediately after exon end (`genomic_coord + len`)
                    boundary_map
                        .entry((nd.genomic_coord + nd.len, true, true))
                        .or_default()
                        .push((gid as u32, nd.gene_seq_offset + nd.len));
                    // Acceptor left-clip immediately before exon start (`genomic_coord - 1`)
                    if nd.genomic_coord > 1 {
                        boundary_map
                            .entry((nd.genomic_coord - 1, true, false))
                            .or_default()
                            .push((gid as u32, nd.gene_seq_offset));
                    }
                } else {
                    // Minus-strand donor right-clip immediately after 3' CSG end (`genomic_coord - 1`)
                    if nd.genomic_coord > 1 {
                        boundary_map
                            .entry((nd.genomic_coord - 1, false, true))
                            .or_default()
                            .push((gid as u32, nd.gene_seq_offset + nd.len));
                    }
                    // Minus-strand acceptor left-clip immediately before 5' CSG start (`genomic_coord + len`)
                    boundary_map
                        .entry((nd.genomic_coord + nd.len, false, false))
                        .or_default()
                        .push((gid as u32, nd.gene_seq_offset));
                }
            }
        }

        for sf in flanks {
            let key = (sf.intron_pos, sf.is_pos_strand(), sf.is_donor());
            let Some(targets) = boundary_map.get(&key) else {
                continue;
            };
            let seq = sf.decode_outward_seq();
            for &(gid, csg_pos) in targets {
                out.push(SpliceFlankSite {
                    gene_id: gid,
                    chrom_id: lcid as u32,
                    boundary_csg_pos: csg_pos,
                    is_donor: sf.is_donor(),
                    intron_base1_gpos: sf.intron_pos,
                    is_pos_strand: sf.is_pos_strand(),
                    outward_intron_ref: seq.clone(),
                });
            }
        }
    }

    out
}

/// Genotype canonical `±1–20 bp` intronic splice-flank mutations directly from exon-boundary
/// soft-clip clusters against `SpliceFlankSite` reference sequences.
pub fn call_splice_flank_mutations(
    clusters: &FxHashMap<ClipBreakKey, ClipCluster>,
    flanks: &[SpliceFlankSite],
    min_clips: u32,
    min_unique_starts: u32,
) -> Vec<SpliceFlankMutCall> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut calls = Vec::new();

    for site in flanks {
        let key = ClipBreakKey {
            gene_id: site.gene_id,
            csg_pos: site.boundary_csg_pos,
            is_right_clip: site.is_donor,
        };
        let Some(cl) = clusters.get(&key) else {
            continue;
        };
        if cl.total_clips < min_clips || cl.unique_starts.count() < min_unique_starts {
            continue;
        }
        let cmp_len = site.outward_intron_ref.len().min(MAX_RESCUE_CLIP_LEN);
        if cmp_len < 10 {
            continue;
        }
        let cons = cl.build_consensus((min_clips / 2).max(2) as u16);
        let ov = cons.len().min(cmp_len);
        if ov < 10 {
            continue;
        }

        // Verify the soft-clip genuinely reads into this intron (>= 80% identity over `ov` bases)
        let mut matches = 0usize;
        for d in 0..ov {
            if cons[d] == site.outward_intron_ref[d] {
                matches += 1;
            }
        }
        if (matches as f64) / (ov as f64) < 0.80 {
            continue;
        }

        // Scan intronic positions `d in 0..ov` for clean single-base substitutions
        for d in 0..ov {
            let ref_sense = site.outward_intron_ref[d];
            let votes = &cl.pos_votes[d];
            let tot: u32 = votes.iter().map(|&v| v as u32).sum();
            if tot < min_clips {
                continue;
            }
            for (bi, &vc) in votes.iter().enumerate() {
                let alt_sense = BASES[bi];
                if alt_sense == ref_sense || (vc as u32) < min_clips {
                    continue;
                }
                if (vc as f64) / (tot as f64) < 0.25 {
                    continue;
                }
                // Convert outward intronic offset `d` to canonical genomic `+`-strand `(pos, ref, alt)`
                let gpos = if site.is_donor == site.is_pos_strand {
                    site.intron_base1_gpos.saturating_add(d as u32)
                } else {
                    site.intron_base1_gpos.saturating_sub(d as u32)
                };
                let (ref_g, alt_g) = if site.is_pos_strand {
                    (ref_sense, alt_sense)
                } else {
                    (complement_base(ref_sense), complement_base(alt_sense))
                };
                let signed_off = if site.is_donor {
                    (d + 1) as i8
                } else {
                    -((d + 1) as i8)
                };
                calls.push(SpliceFlankMutCall {
                    chrom_id: site.chrom_id,
                    pos: gpos,
                    ref_base: ref_g,
                    alt_base: alt_g,
                    gene_id: site.gene_id,
                    is_donor: site.is_donor,
                    intron_offset: signed_off,
                    alt_count: vc as u32,
                    total_flank_clips: tot,
                    unique_starts: cl.unique_starts.count(),
                    is_canonical_gt_ag: d < 2,
                });
            }
        }
    }

    calls.sort_by_key(|c| (c.chrom_id, c.pos, c.alt_base));
    calls
}
