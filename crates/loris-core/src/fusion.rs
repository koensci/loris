//! Single-pass zero-BAM canonical/exonic gene fusion detector (`<prefix>.fusions.tsv`).
//!
//! Operates strictly on `VariantFilterOutcome::Unmapped` reads already carrying L1-resident
//! `langur-core` seed hits (`scratch.seed.gene_candidates` / `scratch.seed_r2.gene_candidates`):
//! 1. **Discordant Inter-Genic Spanning Mate Pairs:** independently verifies each mate with
//!    Loris's strict `paralog_margin` & `decoy_margin` single-mate filter; transcript-sense
//!    orientation (`read_is_sense == true`) identifies the 5' partner (`Gene A`) and antisense
//!    orientation (`read_is_sense == false`) identifies the 3' partner (`Gene B`).
//! 2. **Split-Junction Breakpoint Reads:** detects single unmapped reads whose 5' and 3' halves
//!    seed cleanly in two different genes on matching transcript strand, locates the exact
//!    breakpoint maximizing `prefix(GeneA) + suffix(GeneB)` (preferring annotated CSG exon
//!    boundaries), and requires the split alignment to strictly beat both parent genes alone.
//! 3. **Specificity Guards:** 17-mer breakpoint-exon homology check (`HOMOLOGOUS_PARTNERS`),
//!    same-strand cis-neighbor guard (`READTHROUGH`), `chrM`/rRNA/HLA/Ig/TCR filter
//!    (`IMMUNE_OR_RIBO`), promiscuous partner cap (`PROMISCUOUS_PARTNER`), distinct start-coordinate
//!    deduplication (`PCR_STACK`), and optional `OrfAnnotator` reading-frame classification
//!    (`In_Frame`, `Out_of_Frame`, `5UTR_to_CDS`).

use crate::align_filter::{filter_single_for_variants, DecoyNodeMask, VariantFilterOutcome};
use crate::error::{LorisError, Result};
use crate::lann::format::{canonical_chrom, encode_base_2bit};
use crate::orf::OrfAnnotator;
use crate::pileup::UniqueStartTracker;
use langur_core::align::seed::GeneAnchor;
use langur_core::align::{align_single_read, AlignConfig, AlignScratch, StrandMode};
use langur_core::index::MmapIndex;
use langur_core::seq::{append_normalized, append_revcomp_normalized};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Minimum single-side anchor length (bp) for a split-junction fusion read.
const MIN_SPLIT_ANCHOR: usize = 20;
/// Maximum allowed mismatches on each side of a split-junction fusion read.
const MAX_SPLIT_SIDE_MM: usize = 2;
/// Minimum match advantage of the split fusion over continuing end-to-end in either parent gene.
const MIN_SPLIT_ADVANTAGE_OVER_PARENT: i32 = 6;
/// Maximum genomic distance (bp) for same-strand cis-neighbor readthrough tagging.
const READTHROUGH_MAX_DIST_BP: u32 = 250_000;

/// Configuration for post-pass fusion calling & filtering.
#[derive(Clone, Debug)]
pub struct FusionConfig {
    /// Minimum split-junction reads when no spanning pairs exist (default `2`).
    pub min_split_only_reads: u32,
    /// Minimum distinct split positions when no spanning pairs exist (default `2`).
    pub min_split_only_starts: u32,
    /// Minimum spanning pairs when `>= 1` split read confirms the breakpoint (default `2`).
    pub min_span_with_split: u32,
    /// Minimum spanning pairs (and distinct starts) for spanning-only calls without split reads (default `8`).
    pub min_span_only_pairs: u32,
    /// Maximum shared 17-mers allowed between `GeneA` and `GeneB` breakpoint exons (default `2`).
    pub max_shared_17mers: usize,
    /// Maximum distinct fusion partners allowed per gene before tagging `PROMISCUOUS_PARTNER` (default `4`).
    pub max_partners_per_gene: usize,
}

impl Default for FusionConfig {
    fn default() -> Self {
        Self {
            min_split_only_reads: 2,
            min_split_only_starts: 2,
            min_span_with_split: 2,
            min_span_only_pairs: 8,
            max_shared_17mers: 2,
            max_partners_per_gene: 4,
        }
    }
}

/// Spanning discordant-mate evidence for one ordered `(gene_5p, gene_3p)` pair.
#[derive(Clone, Debug, Default)]
pub struct FusionSpanObs {
    pub spanning_pairs: u32,
    pub unique_starts: UniqueStartTracker,
    /// Furthest 3' CSG offset reached in `gene_5p` by sense mates.
    pub a_max_csg_off: u32,
    /// Earliest 5' CSG offset reached in `gene_3p` by antisense mates.
    pub b_min_csg_off: u32,
}

impl FusionSpanObs {
    pub fn merge_from(&mut self, other: &Self) {
        if self.spanning_pairs == 0 {
            self.a_max_csg_off = other.a_max_csg_off;
            self.b_min_csg_off = other.b_min_csg_off;
        } else if other.spanning_pairs > 0 {
            self.a_max_csg_off = self.a_max_csg_off.max(other.a_max_csg_off);
            self.b_min_csg_off = self.b_min_csg_off.min(other.b_min_csg_off);
        }
        self.spanning_pairs = self.spanning_pairs.saturating_add(other.spanning_pairs);
        self.unique_starts.merge_from(&other.unique_starts);
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        if self.spanning_pairs == 0 {
            self.a_max_csg_off = other.a_max_csg_off;
            self.b_min_csg_off = other.b_min_csg_off;
        } else if other.spanning_pairs > 0 {
            self.a_max_csg_off = self.a_max_csg_off.max(other.a_max_csg_off);
            self.b_min_csg_off = self.b_min_csg_off.min(other.b_min_csg_off);
        }
        self.spanning_pairs = self.spanning_pairs.saturating_add(other.spanning_pairs);
        self.unique_starts.merge_owned(other.unique_starts);
    }
}

const _: () = assert!(std::mem::size_of::<FusionSpanObs>() == 32);

/// Breakpoint key for split-junction fusion reads: `(gene_5p, gene_3p, genomic_bp_5p, genomic_bp_3p)`.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct FusionSplitKey {
    pub gene_a: u32,
    pub gene_b: u32,
    pub bp_a: u32,
    pub bp_b: u32,
}

/// Split-junction evidence at one exact `(gene_5p, gene_3p, bp_5p, bp_3p)` breakpoint.
#[derive(Clone, Debug, Default)]
pub struct FusionSplitObs {
    pub split_reads: u32,
    pub unique_starts: UniqueStartTracker,
    pub max_min_anchor: u16,
    pub is_exon_boundary: bool,
    pub a_csg_off: u32,
    pub b_csg_off: u32,
}

impl FusionSplitObs {
    pub fn merge_from(&mut self, other: &Self) {
        self.split_reads = self.split_reads.saturating_add(other.split_reads);
        self.unique_starts.merge_from(&other.unique_starts);
        self.max_min_anchor = self.max_min_anchor.max(other.max_min_anchor);
        self.is_exon_boundary |= other.is_exon_boundary;
        if self.a_csg_off == 0 {
            self.a_csg_off = other.a_csg_off;
        }
        if self.b_csg_off == 0 {
            self.b_csg_off = other.b_csg_off;
        }
    }

    pub(crate) fn merge_owned(&mut self, other: Self) {
        self.split_reads = self.split_reads.saturating_add(other.split_reads);
        self.unique_starts.merge_owned(other.unique_starts);
        self.max_min_anchor = self.max_min_anchor.max(other.max_min_anchor);
        self.is_exon_boundary |= other.is_exon_boundary;
        if self.a_csg_off == 0 {
            self.a_csg_off = other.a_csg_off;
        }
        if self.b_csg_off == 0 {
            self.b_csg_off = other.b_csg_off;
        }
    }
}

const _: () = assert!(std::mem::size_of::<FusionSplitObs>() == 32);

/// Per-chunk / global deterministic accumulator for fusion evidence.
#[derive(Clone, Debug, Default)]
pub struct FusionAccum {
    pub spanning: FxHashMap<(u32, u32), FusionSpanObs>,
    pub splits: FxHashMap<FusionSplitKey, FusionSplitObs>,
}

impl FusionAccum {
    pub fn merge_from(&mut self, other: Self) {
        for (k, v) in other.spanning {
            self.spanning
                .entry(k)
                .and_modify(|e| e.merge_from(&v))
                .or_insert(v);
        }
        for (k, v) in other.splits {
            self.splits
                .entry(k)
                .and_modify(|e| e.merge_from(&v))
                .or_insert(v);
        }
    }
}

/// One called & annotated gene fusion record.
#[derive(Clone, Debug)]
pub struct FusionCall {
    pub gene_5p: String,
    pub gene_3p: String,
    pub chrom_5p: String,
    pub breakpoint_5p: u32,
    pub strand_5p: char,
    pub chrom_3p: String,
    pub breakpoint_3p: u32,
    pub strand_3p: char,
    pub split_reads: u32,
    pub split_unique_starts: u32,
    pub spanning_pairs: u32,
    pub span_unique_starts: u32,
    pub max_min_anchor: u16,
    pub exon_boundary: bool,
    pub reading_frame: &'static str,
    pub confidence: &'static str,
    pub filters: Vec<&'static str>,
}

impl FusionCall {
    #[inline]
    pub fn is_pass(&self) -> bool {
        self.filters.is_empty()
    }

    pub fn filter_string(&self) -> String {
        if self.filters.is_empty() {
            "PASS".to_owned()
        } else {
            self.filters.join(";")
        }
    }
}

#[inline]
fn genes_overlap_or_same(idx: &MmapIndex, g1: u32, g2: u32) -> bool {
    if g1 == g2 {
        return true;
    }
    let a = &idx.genes()[g1 as usize];
    let b = &idx.genes()[g2 as usize];
    a.chrom_id == b.chrom_id && a.genomic_start <= b.genomic_end && b.genomic_start <= a.genomic_end
}

#[inline]
fn is_excluded_chrom_or_gene(idx: &MmapIndex, gid: u32) -> bool {
    let g = &idx.genes()[gid as usize];
    let cname = idx.get_str(idx.chroms()[g.chrom_id as usize].name);
    if canonical_chrom(cname) == "MT" {
        return true;
    }
    let gname = idx.get_str(g.gene_name);
    is_immune_or_ribo_name(gname)
}

fn is_immune_or_ribo_name(gname: &str) -> bool {
    let u = gname.to_ascii_uppercase();
    u.starts_with("HLA-")
        || u.starts_with("IGH")
        || u.starts_with("IGK")
        || u.starts_with("IGL")
        || u.starts_with("TRAV")
        || u.starts_with("TRBV")
        || u.starts_with("TRGV")
        || u.starts_with("TRDV")
        || u.starts_with("TRAC")
        || u.starts_with("TRBC")
        || u.starts_with("RPL")
        || u.starts_with("RPS")
        || u.starts_with("MRPL")
        || u.starts_with("MRPS")
        || u.starts_with("MT-")
        || u.starts_with("RNA18")
        || u.starts_with("RNA28")
        || u.starts_with("RNA5S")
}

fn is_paralog_family_pair(name_a: &str, name_b: &str) -> bool {
    let norm = |s: &str| -> String {
        let base = s.split('-').next().unwrap_or(s).to_ascii_uppercase();
        base.trim_end_matches(|c: char| c.is_ascii_uppercase() || c.is_ascii_digit())
            .to_owned()
    };
    let a_up = name_a.to_ascii_uppercase();
    let b_up = name_b.to_ascii_uppercase();
    // Catch identical gene-family prefix before trailing single-letter/digit paralog suffix (e.g. ZNF33A/ZNF33B, TMEM14B/TMEM14C, BOLA2-SMG1P6/BOLA2B)
    let root_a = a_up.split('-').next().unwrap_or(&a_up);
    let root_b = b_up.split('-').next().unwrap_or(&b_up);
    if root_a.len() >= 4 && root_b.len() >= 4 {
        // Catch pseudogene pairs like `MYL6` / `MYL6P5`, `PTEN` / `PTENP1`, `GAPDH` / `GAPDHP1`
        if root_a.starts_with(root_b) || root_b.starts_with(root_a) {
            return true;
        }
        let stem_a = root_a.trim_end_matches(|c: char| c.is_ascii_uppercase());
        let stem_b = root_b.trim_end_matches(|c: char| c.is_ascii_uppercase());
        if stem_a.len() >= 4 && stem_a == stem_b {
            return true;
        }
        let pref = root_a
            .bytes()
            .zip(root_b.bytes())
            .take_while(|(x, y)| x == y)
            .count();
        if pref >= 5 && pref + 2 >= root_a.len().max(root_b.len()) {
            return true;
        }
    }
    let _ = norm;
    false
}

/// Screen a mapped read carrying a large (`>= 20 bp`) soft-clip for a split-junction fusion
/// whose clipped tail aligns cleanly into a second non-overlapping gene!
/// Recovers canonical exon-boundary split reads (e.g. `EML4-ALK`) that `align_paired_reads`
/// soft-clipped into one partner gene rather than marking `Unmapped`.
#[allow(clippy::too_many_arguments)]
pub fn screen_clipped_mapped_read_for_fusion(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    aln: &langur_core::align::ReadAlignment,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    scratch: &mut AlignScratch,
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    let rlen = raw_seq.len();
    let left_clip = aln.soft_left as usize;
    let right_clip = aln.soft_right as usize;
    if left_clip < MIN_SPLIT_ANCHOR && right_clip < MIN_SPLIT_ANCHOR {
        return;
    }
    let read_end = rlen.saturating_sub(right_clip);
    let aligned_len = read_end.saturating_sub(left_clip);
    if aligned_len < MIN_SPLIT_ANCHOR {
        return;
    }
    let primary_gid = aln.gene_id;
    if is_excluded_chrom_or_gene(idx, primary_gid) {
        return;
    }
    orient_buf.clear();
    if aln.read_is_sense {
        append_normalized(raw_seq, orient_buf);
    } else {
        append_revcomp_normalized(raw_seq, orient_buf);
    }
    if orient_buf.len() != rlen {
        return;
    }

    // Align ONLY the clipped tail (>= 20 bp) to find the partner gene (fast, only triggers on large clips!)
    let (clip_is_right, clip_slice) = if right_clip >= left_clip {
        (true, &orient_buf[read_end..])
    } else {
        (false, &orient_buf[..left_clip])
    };
    if clip_slice.len() < MIN_SPLIT_ANCHOR {
        return;
    }

    let mut se_cfg = cfg.clone();
    se_cfg.strand_mode = StrandMode::ForwardFR;
    let min_clip_sc = ((clip_slice.len() as f32) * (cfg.match_score as f32) * 0.85).floor() as i32;
    let out = align_single_read(idx, clip_slice, &se_cfg, scratch);
    let langur_core::align::SingleAlignOutcome::Mapped(alns) = out else {
        return;
    };
    let Some(partner) = alns.first() else {
        return;
    };
    if partner.score < min_clip_sc || !partner.read_is_sense {
        return;
    }
    if let Some(second) = alns.get(1) {
        if second.gene_id != partner.gene_id && partner.score - second.score < 6 {
            return;
        }
    }
    let partner_gid = partner.gene_id;
    if genes_overlap_or_same(idx, primary_gid, partner_gid)
        || is_excluded_chrom_or_gene(idx, partner_gid)
    {
        return;
    }
    let pg = &idx.genes()[partner_gid as usize];
    if decoy_mask.node_has_decoy[(pg.node_offset as usize) + (partner.first_node() as usize)] {
        return;
    }

    // Order (5' partner = gene_a, 3' partner = gene_b) and refine exact cut coordinate!
    let (ga, gb, a_csg_off_approx, b_csg_off_approx, cut_approx) = if clip_is_right {
        let n_a = idx.gene_nodes(primary_gid);
        let n_b = idx.gene_nodes(partner_gid);
        let a_end = n_a[aln.last_node() as usize].gene_seq_offset + aln.end_offset_in_last_node();
        let b_beg = n_b[partner.first_node() as usize].gene_seq_offset + partner.start_offset_in_first_node();
        (primary_gid, partner_gid, a_end.saturating_sub(1), b_beg, read_end)
    } else {
        let n_a = idx.gene_nodes(partner_gid);
        let n_b = idx.gene_nodes(primary_gid);
        let a_end = n_a[partner.last_node() as usize].gene_seq_offset + partner.end_offset_in_last_node();
        let b_beg = n_b[aln.first_node() as usize].gene_seq_offset + aln.start_offset_in_first_node();
        (partner_gid, primary_gid, a_end.saturating_sub(1), b_beg, left_clip)
    };

    let Some((bp_a, _, _, dist_a_end)) = csg_off_to_genomic(idx, ga, a_csg_off_approx) else {
        return;
    };
    let Some((bp_b, _, dist_b_start, _)) = csg_off_to_genomic(idx, gb, b_csg_off_approx) else {
        return;
    };
    let is_bnd = dist_a_end <= 4 && dist_b_start <= 4;
    let min_anchor = cut_approx.min(rlen - cut_approx) as u16;
    if (min_anchor as usize) < MIN_SPLIT_ANCHOR {
        return;
    }

    let key = FusionSplitKey {
        gene_a: ga,
        gene_b: gb,
        bp_a,
        bp_b,
    };
    let start_hash = ((cut_approx as u32) << 16) ^ (bp_a & 0xFFFF);
    let entry = acc.splits.entry(key).or_default();
    entry.split_reads = entry.split_reads.saturating_add(1);
    entry.unique_starts.record(start_hash);
    entry.max_min_anchor = entry.max_min_anchor.max(min_anchor);
    entry.is_exon_boundary |= is_bnd;
    entry.a_csg_off = a_csg_off_approx;
    entry.b_csg_off = b_csg_off_approx;
}

/// Convert a 0-based `csg_off` inside `gene_id` to `(genomic_pos, node_idx, dist_to_node_start, dist_to_node_end)`.
fn csg_off_to_genomic(idx: &MmapIndex, gene_id: u32, csg_off: u32) -> Option<(u32, u16, u32, u32)> {
    let g = &idx.genes()[gene_id as usize];
    let nodes = idx.gene_nodes(gene_id);
    let ni = nodes.partition_point(|n| n.gene_seq_offset + n.len <= csg_off);
    let nd = nodes.get(ni)?;
    if csg_off < nd.gene_seq_offset || csg_off >= nd.gene_seq_offset + nd.len {
        return None;
    }
    let rel = csg_off - nd.gene_seq_offset;
    let dist_start = rel;
    let dist_end = (nd.len - 1).saturating_sub(rel);
    let gpos = if g.is_pos_strand() {
        nd.genomic_coord + rel
    } else {
        nd.genomic_coord + nd.len - 1 - rel
    };
    Some((gpos, ni as u16, dist_start, dist_end))
}

/// Inspect one unmapped read's fresh `seed` candidates for a split inter-genic fusion junction.
fn detect_split_fusion_on_read(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    cands: &[langur_core::align::seed::GeneCandidate],
    seed_workspace: &langur_core::align::seed::SeedScratch,
    raw_seq: &[u8],
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    let rlen = raw_seq.len();
    if rlen < 2 * MIN_SPLIT_ANCHOR || cands.len() < 2 {
        return;
    }

    // Extract top <= 4 distinct-gene candidates with clean CsgNode anchors.
    // On short reads (<= 85 bp), requiring >= 2 minimizers (k=17, w=8) on BOTH halves leaves
    // only a ~5-15 bp central split window; relaxing to >= 1 seed hit on <= 85 bp unmapped reads
    // widens split-fusion sensitivity ~4-5x while keeping all downstream MIN_SPLIT_ANCHOR (20 bp),
    // end-to-end match, MIN_SPLIT_ADVANTAGE_OVER_PARENT (6), and exon-boundary guards intact.
    let min_seed_hits: u32 = if rlen <= 85 { 1 } else { 2 };
    let max_cands_scan: usize = if rlen <= 85 { 8 } else { 6 };
    struct AnchorCand {
        gene_id: u32,
        is_sense: bool,
        csg_anchor_off: u32,
        read_pos: u32,
        node_id: u16,
    }
    let mut top: Vec<AnchorCand> = Vec::with_capacity(4);
    for c in cands.iter().take(max_cands_scan) {
        if c.hit_count() < min_seed_hits {
            continue;
        }
        let gid = c.gene_id();
        if is_excluded_chrom_or_gene(idx, gid) {
            continue;
        }
        if top.iter().any(|t| t.gene_id == gid) {
            continue;
        }
        let anchor = seed_workspace.candidate_anchors(c).find_map(|a| match a {
            GeneAnchor::CsgNode {
                node_id,
                node_offset,
                oriented_read_pos,
            } => Some((node_id, node_offset, oriented_read_pos)),
            GeneAnchor::AnnoJunction { .. } => None,
        });
        let Some((nid, noff, rpos)) = anchor else {
            continue;
        };
        let g = &idx.genes()[gid as usize];
        if decoy_mask.node_has_decoy[(g.node_offset as usize) + (nid as usize)] {
            continue;
        }
        let nd = &idx.gene_nodes(gid)[nid as usize];
        top.push(AnchorCand {
            gene_id: gid,
            is_sense: c.read_is_sense(),
            csg_anchor_off: nd.gene_seq_offset + noff,
            read_pos: rpos,
            node_id: nid,
        });
        if top.len() >= 4 {
            break;
        }
    }
    if top.len() < 2 {
        return;
    }

    // Find best pair `(left, right)` on the SAME transcript strand with non-overlapping genes
    let mut best_pair: Option<(usize, usize)> = None;
    let mut best_sep: u32 = 0;
    for i in 0..top.len() {
        for j in (i + 1)..top.len() {
            if top[i].is_sense != top[j].is_sense {
                continue;
            }
            if genes_overlap_or_same(idx, top[i].gene_id, top[j].gene_id) {
                continue;
            }
            let (li, ri) = if top[i].read_pos <= top[j].read_pos {
                (i, j)
            } else {
                (j, i)
            };
            let sep = top[ri].read_pos.saturating_sub(top[li].read_pos);
            if sep >= 18 && sep > best_sep {
                best_sep = sep;
                best_pair = Some((li, ri));
            }
        }
    }
    let Some((li, ri)) = best_pair else {
        return;
    };
    let left = &top[li];
    let right = &top[ri];

    orient_buf.clear();
    if left.is_sense {
        append_normalized(raw_seq, orient_buf);
    } else {
        append_revcomp_normalized(raw_seq, orient_buf);
    }
    if orient_buf.len() != rlen {
        return;
    }

    let seq_a = idx.gene_seq(left.gene_id);
    let seq_b = idx.gene_seq(right.gene_id);
    let a_start = (left.csg_anchor_off as i64) - (left.read_pos as i64);
    let b_start = (right.csg_anchor_off as i64) - (right.read_pos as i64);

    // Prefix match counts in Gene A and suffix match counts in Gene B (stack-allocated for <=511 bp)
    let mut pref_stack = [0i32; 512];
    let mut suff_stack = [0i32; 512];
    let mut pref_heap: Vec<i32>;
    let mut suff_heap: Vec<i32>;
    let (pref_a, suff_b): (&mut [i32], &mut [i32]) = if rlen < 512 {
        (&mut pref_stack[..=rlen], &mut suff_stack[..=rlen])
    } else {
        pref_heap = vec![0i32; rlen + 1];
        suff_heap = vec![0i32; rlen + 1];
        (&mut pref_heap[..], &mut suff_heap[..])
    };
    pref_a[0] = 0;
    let mut full_a_matches = 0i32;
    for p in 0..rlen {
        let ai = a_start + (p as i64);
        let m = if ai >= 0 && (ai as usize) < seq_a.len() && seq_a[ai as usize] == orient_buf[p] {
            1
        } else {
            0
        };
        pref_a[p + 1] = pref_a[p] + m;
        full_a_matches += m;
    }

    suff_b[rlen] = 0;
    let mut full_b_matches = 0i32;
    for p in (0..rlen).rev() {
        let bi = b_start + (p as i64);
        let m = if bi >= 0 && (bi as usize) < seq_b.len() && seq_b[bi as usize] == orient_buf[p] {
            1
        } else {
            0
        };
        suff_b[p] = suff_b[p + 1] + m;
        full_b_matches += m;
    }

    // Sweep cut in MIN_SPLIT_ANCHOR..=(rlen - MIN_SPLIT_ANCHOR), breaking ties by exact CSG exon boundary!
    let mut best_cut = 0usize;
    let mut best_score = -1i32;
    let mut best_is_boundary = false;
    let mut best_bp_a = 0u32;
    let mut best_bp_b = 0u32;
    let mut best_csg_a = 0u32;
    let mut best_csg_b = 0u32;

    for cut in MIN_SPLIT_ANCHOR..=(rlen - MIN_SPLIT_ANCHOR) {
        let lm = pref_a[cut];
        let rm = suff_b[cut];
        let l_mm = (cut as i32) - lm;
        let r_mm = ((rlen - cut) as i32) - rm;
        if l_mm > (MAX_SPLIT_SIDE_MM as i32) || r_mm > (MAX_SPLIT_SIDE_MM as i32) {
            continue;
        }
        let a_end_i = a_start + (cut as i64) - 1;
        let b_beg_i = b_start + (cut as i64);
        if a_end_i < 0
            || (a_end_i as usize) >= seq_a.len()
            || b_beg_i < 0
            || (b_beg_i as usize) >= seq_b.len()
        {
            continue;
        }
        let Some((bp_a, _, _, dist_a_end)) = csg_off_to_genomic(idx, left.gene_id, a_end_i as u32) else {
            continue;
        };
        let Some((bp_b, _, dist_b_start, _)) = csg_off_to_genomic(idx, right.gene_id, b_beg_i as u32) else {
            continue;
        };
        let is_bnd = dist_a_end <= 2 && dist_b_start <= 2;
        let total = lm + rm;
        // Prefer higher match count; break ties within 0 mismatches in favor of exact exon boundary
        if total > best_score || (total == best_score && is_bnd && !best_is_boundary) {
            best_score = total;
            best_cut = cut;
            best_is_boundary = is_bnd;
            best_bp_a = bp_a;
            best_bp_b = bp_b;
            best_csg_a = a_end_i as u32;
            best_csg_b = b_beg_i as u32;
        }
    }

    if best_cut == 0 {
        return;
    }
    // Critical paralog guard: split must beat BOTH parent genes end-to-end by >= MIN_SPLIT_ADVANTAGE_OVER_PARENT
    let best_single = full_a_matches.max(full_b_matches);
    if best_score < best_single + MIN_SPLIT_ADVANTAGE_OVER_PARENT {
        return;
    }
    let min_anchor = best_cut.min(rlen - best_cut) as u16;
    let key = FusionSplitKey {
        gene_a: left.gene_id,
        gene_b: right.gene_id,
        bp_a: best_bp_a,
        bp_b: best_bp_b,
    };
    let start_hash = ((best_cut as u32) << 16) ^ ((left.node_id as u32) << 8) ^ (right.node_id as u32);
    let entry = acc.splits.entry(key).or_default();
    entry.split_reads = entry.split_reads.saturating_add(1);
    entry.unique_starts.record(start_hash);
    entry.max_min_anchor = entry.max_min_anchor.max(min_anchor);
    entry.is_exon_boundary |= best_is_boundary;
    entry.a_csg_off = best_csg_a;
    entry.b_csg_off = best_csg_b;
}

/// Screen an unmapped PE fragment `(s1, s2)` for BOTH split-junction reads and discordant
/// inter-genic spanning mate pairs. Uses `scratch.seed` / `scratch.seed_r2` already populated by
/// `align_paired_reads` before any extra single-mate alignment is attempted!
#[allow(clippy::too_many_arguments)]
pub fn screen_unmapped_pair_for_fusions(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    scratch: &mut AlignScratch,
    s1: &[u8],
    s2: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    // 1. Check split-junction fusion on R1 and R2 using already-computed seed workspaces (zero extra seeding!)
    if scratch.seed.gene_candidates.len() >= 2 {
        detect_split_fusion_on_read(
            idx,
            decoy_mask,
            &scratch.seed.gene_candidates,
            &scratch.seed,
            s1,
            orient_buf,
            acc,
        );
    }
    if scratch.seed_r2.gene_candidates.len() >= 2 {
        detect_split_fusion_on_read(
            idx,
            decoy_mask,
            &scratch.seed_r2.gene_candidates,
            &scratch.seed_r2,
            s2,
            orient_buf,
            acc,
        );
    }

    // 2. Fast pre-filter for discordant inter-genic spanning mate pairs
    let (Some(c1), Some(c2)) = (
        scratch.seed.gene_candidates.first(),
        scratch.seed_r2.gene_candidates.first(),
    ) else {
        return;
    };
    if c1.hit_count() < 3 || c2.hit_count() < 3 {
        return;
    }
    let g1 = c1.gene_id();
    let g2 = c2.gene_id();
    if genes_overlap_or_same(idx, g1, g2)
        || is_excluded_chrom_or_gene(idx, g1)
        || is_excluded_chrom_or_gene(idx, g2)
    {
        return;
    }
    // Enforce expected strand opposition for inward-facing PE fusion transcripts before aligning!
    let s1_sense = c1.read_is_sense();
    let s2_sense = c2.read_is_sense();
    if s1_sense == s2_sense {
        return;
    }
    match cfg.strand_mode {
        StrandMode::ForwardFR => {
            if !s1_sense {
                return;
            }
        }
        StrandMode::ReverseRF => {
            if s1_sense {
                return;
            }
        }
        StrandMode::Unstranded | StrandMode::Auto => {}
    }

    // Run strict single-mate alignment + paralog/decoy margin gating independently on R1 and R2!
    // (Use Unstranded for single-mate check so both sense and antisense mates align cleanly, then
    // verify their exact `read_is_sense` orientation matches the library strand!)
    // Exact score-bound pruning: any alignment scoring below `min_sc - paralog_margin` can neither
    // pass `score >= min_sc` nor act as a blocking paralog for a valid primary, and `adapter_rescue`
    // only runs when normal alignment finds nothing >= `min_valid_score` (so it can never reach `min_sc`).
    let c1_hits = c1.hit_count();
    let c2_hits = c2.hit_count();
    let min_sc1 = ((s1.len() as f32) * (cfg.match_score as f32) * 0.80).floor() as i32;
    let min_sc2 = ((s2.len() as f32) * (cfg.match_score as f32) * 0.80).floor() as i32;

    let align_and_check_mate = |seq: &[u8],
                                min_sc: i32,
                                expected_sense: Option<bool>,
                                scratch: &mut AlignScratch|
     -> Option<langur_core::align::ReadAlignment> {
        let mut se_cfg = cfg.clone();
        se_cfg.strand_mode = StrandMode::Unstranded;
        se_cfg.adapter_rescue = false;
        let max_sc = (seq.len() as i32).saturating_mul(cfg.match_score);
        if max_sc > 0 && cfg.min_score_abs == 0 {
            let safe_floor = min_sc
                .saturating_sub(paralog_margin)
                .saturating_sub(2)
                .max(0);
            let raised = (safe_floor as f32) / (max_sc as f32);
            if raised > se_cfg.min_score_frac {
                se_cfg.min_score_frac = raised;
            }
        }
        let out = align_single_read(idx, seq, &se_cfg, scratch);
        // Reject below `min_sc` BEFORE running paralog canonical footprints & decoy screening!
        if let langur_core::align::SingleAlignOutcome::Mapped(ref alns) = out {
            let mut top_sc = i32::MIN;
            for a in alns {
                if a.score > top_sc {
                    top_sc = a.score;
                }
            }
            if top_sc < min_sc {
                return None;
            }
        } else {
            return None;
        }
        let VariantFilterOutcome::Pass { primary: a, .. } = filter_single_for_variants(
            idx,
            decoy_mask,
            out,
            seq,
            &se_cfg,
            paralog_margin,
            decoy_margin,
            scratch,
        ) else {
            return None;
        };
        if a.score < min_sc || is_excluded_chrom_or_gene(idx, a.gene_id) {
            return None;
        }
        if let Some(exp) = expected_sense {
            if a.read_is_sense != exp {
                return None;
            }
        }
        Some(a)
    };

    let (exp_s1, exp_s2) = match cfg.strand_mode {
        StrandMode::ForwardFR => (Some(true), Some(false)),
        StrandMode::ReverseRF => (Some(false), Some(true)),
        StrandMode::Unstranded | StrandMode::Auto => (None, None),
    };

    // Align the lower-hit-count mate first to maximize early-exit before touching the other mate
    // (100% symmetric/commutative: both mates must pass before recording into `acc.spanning`).
    let (a1, a2) = if c1_hits <= c2_hits {
        let Some(a1) = align_and_check_mate(s1, min_sc1, exp_s1, scratch) else {
            return;
        };
        let Some(a2) = align_and_check_mate(s2, min_sc2, exp_s2, scratch) else {
            return;
        };
        (a1, a2)
    } else {
        let Some(a2) = align_and_check_mate(s2, min_sc2, exp_s2, scratch) else {
            return;
        };
        let Some(a1) = align_and_check_mate(s1, min_sc1, exp_s1, scratch) else {
            return;
        };
        (a1, a2)
    };

    if genes_overlap_or_same(idx, a1.gene_id, a2.gene_id) || a1.read_is_sense == a2.read_is_sense {
        return;
    }

    // Determine ordered (5' partner = sense mate, 3' partner = antisense mate)
    let (m5, m3) = if a1.read_is_sense {
        (&a1, &a2)
    } else {
        (&a2, &a1)
    };

    let n5 = idx.gene_nodes(m5.gene_id);
    let n3 = idx.gene_nodes(m3.gene_id);
    let a_end = n5
        .get(m5.last_node() as usize)
        .map(|nd| nd.gene_seq_offset + m5.end_offset_in_last_node())
        .unwrap_or(0);
    let b_beg = n3
        .get(m3.first_node() as usize)
        .map(|nd| nd.gene_seq_offset + m3.start_offset_in_first_node())
        .unwrap_or(0);

    let start_hash = a_end.wrapping_mul(0x9E37_79B1) ^ b_beg.rotate_left(16);
    let entry = acc.spanning.entry((m5.gene_id, m3.gene_id)).or_default();
    if entry.spanning_pairs == 0 {
        entry.a_max_csg_off = a_end;
        entry.b_min_csg_off = b_beg;
    } else {
        entry.a_max_csg_off = entry.a_max_csg_off.max(a_end);
        entry.b_min_csg_off = entry.b_min_csg_off.min(b_beg);
    }
    entry.spanning_pairs = entry.spanning_pairs.saturating_add(1);
    entry.unique_starts.record(start_hash);
}

/// Screen a single-end unmapped read for a split-junction gene fusion.
pub fn screen_unmapped_single_for_fusions(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    scratch: &AlignScratch,
    s: &[u8],
    orient_buf: &mut Vec<u8>,
    acc: &mut FusionAccum,
) {
    if scratch.seed.gene_candidates.len() >= 2 {
        detect_split_fusion_on_read(
            idx,
            decoy_mask,
            &scratch.seed.gene_candidates,
            &scratch.seed,
            s,
            orient_buf,
            acc,
        );
    }
}

/// Count shared canonical 17-mers between `seq_a` and `seq_b` windows around the breakpoint to catch paralogs.
fn count_shared_17mers(seq_a: &[u8], center_a: usize, seq_b: &[u8], center_b: usize, half_win: usize) -> usize {
    const K: usize = 17;
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    const RC_SHIFT: u32 = (2 * (K - 1)) as u32;

    let collect_win = |seq: &[u8], center: usize| -> FxHashSet<u64> {
        let mut set = FxHashSet::default();
        if seq.len() < K {
            return set;
        }
        let s = center.saturating_sub(half_win);
        let e = (center + half_win).min(seq.len());
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        for &b in &seq[s..e] {
            let Some(c) = encode_base_2bit(b) else {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            };
            let cu = c as u64;
            fwd = ((fwd << 2) | cu) & MASK;
            rc = (rc >> 2) | ((3 - cu) << RC_SHIFT);
            valid += 1;
            if valid >= K {
                set.insert(fwd.min(rc));
            }
        }
        set
    };

    let sa = collect_win(seq_a, center_a);
    if sa.is_empty() {
        return 0;
    }
    let sb = collect_win(seq_b, center_b);
    sa.intersection(&sb).count()
}

/// Intermediate gene-fusion candidates extracted from `FusionAccum` before ORF reading-frame
/// annotation, allowing callers to drop `ProfileResult` before loading `OrfAnnotator`.
#[derive(Clone, Debug)]
pub struct StagedFusionCandidates {
    entries: Vec<(FusionCall, u32, u32)>,
}

/// Extract and filter gene fusion candidates from `FusionAccum` without requiring `OrfAnnotator`.
/// Pair with [`finalize_fusion_candidates`].
pub fn extract_fusion_candidates(
    idx: &MmapIndex,
    accum: &FusionAccum,
    cfg: &FusionConfig,
) -> StagedFusionCandidates {
    let genes = idx.genes();
    let chroms = idx.chroms();

    // Group split clusters by ordered `(gene_a, gene_b)` and pick dominant breakpoint per pair
    let mut best_split_by_pair: FxHashMap<(u32, u32), (FusionSplitKey, &FusionSplitObs)> =
        FxHashMap::default();
    for (&k, obs) in &accum.splits {
        let pair = (k.gene_a, k.gene_b);
        let replace = match best_split_by_pair.get(&pair) {
            None => true,
            Some((_, prev)) => {
                (obs.split_reads, obs.is_exon_boundary, obs.max_min_anchor)
                    > (prev.split_reads, prev.is_exon_boundary, prev.max_min_anchor)
            }
        };
        if replace {
            best_split_by_pair.insert(pair, (k, obs));
        }
    }

    let mut all_pairs: FxHashSet<(u32, u32)> = FxHashSet::default();
    all_pairs.extend(best_split_by_pair.keys().copied());
    for (&pair, sp) in &accum.spanning {
        if sp.spanning_pairs >= cfg.min_span_only_pairs
            && sp.unique_starts.count() >= cfg.min_span_only_pairs.saturating_sub(1).max(2)
        {
            all_pairs.insert(pair);
        }
    }

    struct RawCandidate {
        gene_a: u32,
        gene_b: u32,
        bp_a: u32,
        bp_b: u32,
        csg_a: usize,
        csg_b: usize,
        split_reads: u32,
        split_starts: u32,
        span_pairs: u32,
        span_starts: u32,
        max_min_anchor: u16,
        exon_boundary: bool,
        filters: Vec<&'static str>,
    }

    let mut raw_cands: Vec<RawCandidate> = Vec::new();
    let mut sorted_pairs: Vec<(u32, u32)> = all_pairs.into_iter().collect();
    sorted_pairs.sort_unstable();

    for (ga, gb) in sorted_pairs {
        let split_opt = best_split_by_pair.get(&(ga, gb)).copied();
        let span_opt = accum.spanning.get(&(ga, gb));

        let (split_reads, split_starts, max_min_anchor, exon_boundary, bp_a, bp_b, csg_a, csg_b) =
            if let Some((sk, so)) = split_opt {
                (
                    so.split_reads,
                    so.unique_starts.count(),
                    so.max_min_anchor,
                    so.is_exon_boundary,
                    sk.bp_a,
                    sk.bp_b,
                    so.a_csg_off as usize,
                    so.b_csg_off as usize,
                )
            } else if let Some(sp) = span_opt {
                let gpos_a = csg_off_to_genomic(idx, ga, sp.a_max_csg_off)
                    .map(|x| x.0)
                    .unwrap_or(genes[ga as usize].genomic_end);
                let gpos_b = csg_off_to_genomic(idx, gb, sp.b_min_csg_off)
                    .map(|x| x.0)
                    .unwrap_or(genes[gb as usize].genomic_start);
                (
                    0,
                    0,
                    0,
                    false,
                    gpos_a,
                    gpos_b,
                    sp.a_max_csg_off as usize,
                    sp.b_min_csg_off as usize,
                )
            } else {
                continue;
            };

        let span_pairs = span_opt.map(|s| s.spanning_pairs).unwrap_or(0);
        let span_starts = span_opt.map(|s| s.unique_starts.count()).unwrap_or(0);

        // Require minimum support before considering a candidate at all
        let meets_basic = (split_reads >= cfg.min_split_only_reads && split_starts >= cfg.min_split_only_starts)
            || (split_reads >= 1 && span_pairs >= cfg.min_span_with_split && span_starts >= 2)
            || (span_pairs >= cfg.min_span_only_pairs && span_starts >= 4);
        if !meets_basic {
            continue;
        }

        let mut filters: Vec<&'static str> = Vec::new();
        let g_a = &genes[ga as usize];
        let g_b = &genes[gb as usize];
        let name_a = idx.get_str(g_a.gene_name);
        let name_b = idx.get_str(g_b.gene_name);

        if is_immune_or_ribo_name(name_a) || is_immune_or_ribo_name(name_b) {
            filters.push("IMMUNE_OR_RIBO");
        }

        // Same-strand cis-neighbor readthrough guard (<= 250 kb)
        if g_a.chrom_id == g_b.chrom_id && g_a.is_pos_strand() == g_b.is_pos_strand() {
            let is_upstream_neighbor = if g_a.is_pos_strand() {
                g_b.genomic_start >= g_a.genomic_start
                    && g_b.genomic_start.saturating_sub(g_a.genomic_end) <= READTHROUGH_MAX_DIST_BP
            } else {
                g_a.genomic_start >= g_b.genomic_start
                    && g_a.genomic_start.saturating_sub(g_b.genomic_end) <= READTHROUGH_MAX_DIST_BP
            };
            if is_upstream_neighbor {
                filters.push("READTHROUGH");
            }
        }

        // Paralog / homologous-exon 17-mer overlap & gene-family guard
        let shared_17 = count_shared_17mers(idx.gene_seq(ga), csg_a, idx.gene_seq(gb), csg_b, 400);
        if shared_17 > cfg.max_shared_17mers || is_paralog_family_pair(name_a, name_b) {
            filters.push("HOMOLOGOUS_PARTNERS");
        }

        if split_reads > 0 && max_min_anchor < 22 && span_pairs == 0 {
            filters.push("SHORT_ANCHOR");
        }

        raw_cands.push(RawCandidate {
            gene_a: ga,
            gene_b: gb,
            bp_a,
            bp_b,
            csg_a,
            csg_b,
            split_reads,
            split_starts,
            span_pairs,
            span_starts,
            max_min_anchor,
            exon_boundary,
            filters,
        });
    }

    // Promiscuous partner guard (counts distinct non-homologous/non-readthrough partners per gene)
    let mut partner_counts: FxHashMap<u32, usize> = FxHashMap::default();
    for c in &raw_cands {
        if c.filters.is_empty() {
            *partner_counts.entry(c.gene_a).or_insert(0) += 1;
            *partner_counts.entry(c.gene_b).or_insert(0) += 1;
        }
    }

    let mut entries: Vec<(FusionCall, u32, u32)> = Vec::with_capacity(raw_cands.len());
    for mut c in raw_cands {
        let pa = partner_counts.get(&c.gene_a).copied().unwrap_or(0);
        let pb = partner_counts.get(&c.gene_b).copied().unwrap_or(0);
        if c.filters.is_empty() && (pa > cfg.max_partners_per_gene || pb > cfg.max_partners_per_gene) {
            c.filters.push("PROMISCUOUS_PARTNER");
        }

        let g_a = &genes[c.gene_a as usize];
        let g_b = &genes[c.gene_b as usize];
        let name_a = idx.get_str(g_a.gene_name);
        let name_b = idx.get_str(g_b.gene_name);
        let chrom_a = idx.get_str(chroms[g_a.chrom_id as usize].name).to_owned();
        let chrom_b = idx.get_str(chroms[g_b.chrom_id as usize].name).to_owned();

        let confidence = if !c.filters.is_empty() {
            "Filtered"
        } else if c.split_reads >= 2 && c.span_pairs >= 2 && c.exon_boundary {
            "High"
        } else if (c.split_reads >= 2 && c.span_pairs >= 1)
            || (c.split_reads >= 3 && c.exon_boundary)
        {
            "Medium"
        } else {
            "Low"
        };

        let _ = (c.csg_a, c.csg_b);
        entries.push((
            FusionCall {
                gene_5p: name_a.to_owned(),
                gene_3p: name_b.to_owned(),
                chrom_5p: chrom_a,
                breakpoint_5p: c.bp_a,
                strand_5p: if g_a.is_pos_strand() { '+' } else { '-' },
                chrom_3p: chrom_b,
                breakpoint_3p: c.bp_b,
                strand_3p: if g_b.is_pos_strand() { '+' } else { '-' },
                split_reads: c.split_reads,
                split_unique_starts: c.split_starts,
                spanning_pairs: c.span_pairs,
                span_unique_starts: c.span_starts,
                max_min_anchor: c.max_min_anchor,
                exon_boundary: c.exon_boundary,
                reading_frame: "Unknown",
                confidence,
                filters: c.filters,
            },
            g_a.chrom_id,
            g_b.chrom_id,
        ));
    }

    StagedFusionCandidates { entries }
}

/// Annotate staged fusion candidates' reading frames with `OrfAnnotator` and sort deterministically.
pub fn finalize_fusion_candidates(
    staged: StagedFusionCandidates,
    orf: Option<&OrfAnnotator>,
) -> Vec<FusionCall> {
    let mut out: Vec<FusionCall> = staged
        .entries
        .into_iter()
        .map(|(mut call, cid_a, cid_b)| {
            if let Some(o) = orf {
                call.reading_frame = o.annotate_fusion_frame(
                    cid_a,
                    &call.gene_5p,
                    call.breakpoint_5p,
                    cid_b,
                    &call.gene_3p,
                    call.breakpoint_3p,
                );
            }
            call
        })
        .collect();

    let conf_rank = |c: &str| -> u8 {
        match c {
            "High" => 3,
            "Medium" => 2,
            "Low" => 1,
            _ => 0,
        }
    };
    out.sort_unstable_by(|a, b| {
        b.is_pass()
            .cmp(&a.is_pass())
            .then_with(|| conf_rank(b.confidence).cmp(&conf_rank(a.confidence)))
            .then_with(|| (b.split_reads + b.spanning_pairs).cmp(&(a.split_reads + a.spanning_pairs)))
            .then_with(|| a.gene_5p.cmp(&b.gene_5p))
            .then_with(|| a.gene_3p.cmp(&b.gene_3p))
    });
    out
}

/// Call, filter, and ORF-annotate gene fusions from accumulated single-pass evidence.
pub fn call_fusions(
    idx: &MmapIndex,
    accum: &FusionAccum,
    orf: Option<&OrfAnnotator>,
    cfg: &FusionConfig,
) -> Vec<FusionCall> {
    let staged = extract_fusion_candidates(idx, accum, cfg);
    finalize_fusion_candidates(staged, orf)
}

/// Write called gene fusions (`<prefix>.fusions.tsv`).
pub fn write_fusions_tsv(path: &Path, calls: &[FusionCall]) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Gene_5p\tGene_3p\tChrom_5p\tBreakpoint_5p\tStrand_5p\tChrom_3p\tBreakpoint_3p\tStrand_3p\tSplit_Reads\tSplit_Unique_Starts\tSpanning_Pairs\tSpan_Unique_Starts\tMax_Min_Anchor\tExon_Boundary\tReading_Frame\tConfidence\tFilter"
    )?;
    for c in calls {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c.gene_5p,
            c.gene_3p,
            c.chrom_5p,
            c.breakpoint_5p,
            c.strand_5p,
            c.chrom_3p,
            c.breakpoint_3p,
            c.strand_3p,
            c.split_reads,
            c.split_unique_starts,
            c.spanning_pairs,
            c.span_unique_starts,
            c.max_min_anchor,
            c.exon_boundary,
            c.reading_frame,
            c.confidence,
            c.filter_string(),
        )?;
    }
    w.flush()?;
    Ok(())
}
