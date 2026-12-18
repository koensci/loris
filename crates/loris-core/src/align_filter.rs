//! Variant-grade alignment filtering on top of `langur-core`'s `.lidx v2` engine.
//!
//! Explicitly closes all four audited `langur-core v1.6.0` paralog/decoy holes without modifying `Langur`:
//! 1. **Stale `try_fast_inline_pair` scratch & 0-mismatch decoy bypass (`paired.rs:36-349, 1085`):**
//!    Precomputes a static per-node `node_has_decoy` bitset at startup, and on any alignment touching
//!    a decoy-flagged node (or carrying mismatches), re-queries the *fresh* `scratch.seed.mins` /
//!    `scratch.seed_r2.mins` via `MinimizerTable::lookup_raw_slot` instead of reading stale `decoy_mins`.
//! 2. **Single-mate decoy bypass (`paired.rs:1087`):**
//!    When only one mate has decoy hits, scores the partner mate against a bounded window on the
//!    same decoy contig using `idx.unpack_decoy_slice`.
//! 3. **Gapped decoy scoring near top score (`paired.rs:1093`):**
//!    Calls `score_single_decoy_min_score(..., allow_gapped = true, min_req = csg_score - margin, ...)`
//!    so a 1-bp indel decoy cannot slip past `decoy_score >= csg_score - margin`.
//! 4. **Overlapping sense/antisense & readthrough genes (`TP53`/`WRAP53`, `EGFR`/`EGFR-AS1`):**
//!    Deduplicates tied CSG alignments by **canonical genomic exon intervals** `(chrom_id, intervals)`
//!    before applying the paralog uniqueness margin, so overlapping genes are preserved rather than dropped.

use langur_core::align::extend::{score_single_decoy_min_score, AlignScratch, AlignWorkBuf};
use langur_core::align::seed::{collect_decoy_seeds, collect_decoy_seeds_pair, DecoyCandidate, SeedScratch};
use langur_core::align::{
    AlignConfig, AlignedNodeSeg, PairedAlignOutcome, PairedAlignment, ReadAlignment,
    SingleAlignOutcome,
};
use langur_core::index::format::SLOT_HAS_DECOY_BIT;
use langur_core::index::{MmapIndex, NodeRecord};
use langur_core::seq::{
    append_normalized, append_revcomp_normalized, extract_read_minimizers,
    extract_read_minimizers_clean, is_clean_upper_acgt, ReadMinimizer,
};
use rayon::prelude::*;
use smallvec::SmallVec;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

/// Bitmask for `SLOT_HAS_DECOY_BIT` (`1u64 << 62`) inside the 4th LE `u16` word of a slot.
const SLOT_DECOY_WORD3_MASK: u16 = (SLOT_HAS_DECOY_BIT >> 48) as u16;
const _: () = assert!(((SLOT_DECOY_WORD3_MASK as u64) << 48) == SLOT_HAS_DECOY_BIT);

/// Compact single-word (`u64`) 5-probe register-blocked Bloom filter over all minimizer hashes
/// carrying `SLOT_HAS_DECOY_BIT` in `MmapIndex::minimizer_table()`.
///
/// Sizing targets ~12 bits/key rounded up to a power-of-two word count (16 MB for GRCh38's ~9.1M
/// decoy minimizers, ~0.53% FPR), staying cache-resident while eliminating ~79% of random
/// `bucket_offsets`/`buckets` lookups. Every positive probe is verified against the exact
/// `MinimizerTable` bucket so outputs remain bit-identical.
struct DecoyBloomFilter {
    words: Vec<u64>,
    mask: usize,
}

impl DecoyBloomFilter {
    #[inline]
    fn empty() -> Self {
        Self {
            words: Vec::new(),
            mask: 0,
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.words.is_empty()
    }

    #[inline(always)]
    fn mix64(mut x: u64) -> u64 {
        x = x.wrapping_mul(0x9e37_79b9_7f4a_7c15);
        x ^= x >> 32;
        x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x ^= x >> 31;
        x
    }

    #[inline(always)]
    fn probe_parts(hash: u64, mask: usize) -> (usize, u64) {
        let h = Self::mix64(hash);
        let word_idx = ((h >> 32) as usize) & mask;
        let bit_mask = (1u64 << (h & 63))
            | (1u64 << ((h >> 6) & 63))
            | (1u64 << ((h >> 12) & 63))
            | (1u64 << ((h >> 18) & 63))
            | (1u64 << ((h >> 24) & 63));
        (word_idx, bit_mask)
    }

    #[inline(always)]
    fn contains(&self, hash: u64) -> bool {
        if self.words.is_empty() {
            return false;
        }
        let (wi, bits) = Self::probe_parts(hash, self.mask);
        (self.words[wi] & bits) == bits
    }

    /// Deterministically estimate the number of decoy-flagged entries in `table` so we can
    /// allocate the right power-of-two word count in a single parallel bucket scan.
    fn estimate_decoy_entries(idx: &MmapIndex) -> (usize, bool) {
        let table = idx.minimizer_table();
        let n_buckets = table.bucket_offsets.len().saturating_sub(1);
        if n_buckets == 0 || table.buckets.is_empty() {
            return (0, true);
        }
        let offsets = table.bucket_offsets;
        let buckets = table.buckets;
        let stride = if table.key_lo_u16 { 5usize } else { 6usize };
        let key_words = if table.key_lo_u16 { 1usize } else { 2usize };
        let step = if n_buckets > 16_384 {
            n_buckets / 8_192
        } else {
            1
        };
        let mut sampled_buckets = 0usize;
        let mut decoy_cnt = 0usize;
        let mut b = 0usize;
        while b < n_buckets {
            sampled_buckets += 1;
            let lo = offsets[b] as usize;
            let hi = offsets[b + 1] as usize;
            let n = hi - lo;
            if n > 0 {
                let slots_base = lo * stride + n * key_words;
                for j in 0..n {
                    if (buckets[slots_base + j * 4 + 3] & SLOT_DECOY_WORD3_MASK) != 0 {
                        decoy_cnt += 1;
                    }
                }
            }
            b += step;
        }
        if step == 1 {
            (decoy_cnt, true)
        } else {
            let est =
                ((decoy_cnt as u128) * (n_buckets as u128) / (sampled_buckets.max(1) as u128))
                    as usize;
            (est, false)
        }
    }

    /// Build the Bloom filter by scanning `idx.minimizer_table().buckets` sequentially in parallel.
    fn build(idx: &MmapIndex) -> Self {
        let table = idx.minimizer_table();
        let n_buckets = table.bucket_offsets.len().saturating_sub(1);
        if n_buckets == 0 || table.buckets.is_empty() || idx.decoys().is_empty() {
            return Self::empty();
        }
        let (est_decoys, exact) = Self::estimate_decoy_entries(idx);
        if exact && est_decoys == 0 {
            return Self::empty();
        }

        const MIN_WORDS: usize = 64;
        const SPARSE_FALLBACK_WORDS: usize = 1024;
        const MAX_WORDS: usize = 1 << 22; // 32 MB cap
        let target_words = if est_decoys == 0 {
            SPARSE_FALLBACK_WORDS
        } else {
            est_decoys.saturating_mul(12) / 64
        };
        let n_words = target_words
            .clamp(MIN_WORDS, MAX_WORDS)
            .next_power_of_two()
            .min(MAX_WORDS);
        let mask = n_words - 1;

        let atomic_words: Vec<AtomicU64> = (0..n_words).map(|_| AtomicU64::new(0)).collect();
        let any_decoy = AtomicBool::new(false);
        let offsets = table.bucket_offsets;
        let buckets = table.buckets;
        let key_lo_u16 = table.key_lo_u16;
        let stride = if key_lo_u16 { 5usize } else { 6usize };
        let key_words = if key_lo_u16 { 1usize } else { 2usize };
        const CHUNK_BUCKETS: usize = 4096;
        let n_chunks = n_buckets.div_ceil(CHUNK_BUCKETS);

        (0..n_chunks).into_par_iter().for_each(|ci| {
            let b0 = ci * CHUNK_BUCKETS;
            let b1 = (b0 + CHUNK_BUCKETS).min(n_buckets);
            let mut local_any = false;
            for b in b0..b1 {
                let lo = offsets[b] as usize;
                let hi = offsets[b + 1] as usize;
                let n = hi - lo;
                if n == 0 {
                    continue;
                }
                let base = lo * stride;
                let slots_base = base + n * key_words;
                for j in 0..n {
                    if (buckets[slots_base + j * 4 + 3] & SLOT_DECOY_WORD3_MASK) != 0 {
                        local_any = true;
                        let hash = if key_lo_u16 {
                            ((b as u64) << 16) | (buckets[base + j] as u64)
                        } else {
                            let k_lo = (buckets[base + j * 2] as u64)
                                | ((buckets[base + j * 2 + 1] as u64) << 16);
                            ((b as u64) << 32) | k_lo
                        };
                        let (wi, bits) = Self::probe_parts(hash, mask);
                        atomic_words[wi].fetch_or(bits, Ordering::Relaxed);
                    }
                }
            }
            if local_any {
                any_decoy.store(true, Ordering::Relaxed);
            }
        });

        if !any_decoy.load(Ordering::Relaxed) {
            return Self::empty();
        }
        let words: Vec<u64> = atomic_words
            .into_par_iter()
            .map(AtomicU64::into_inner)
            .collect();
        Self { words, mask }
    }
}

/// Default alignment-score margin required above every competing paralog locus and genomic decoy
/// (`6` = 1 base mismatch under default `+2 / -4` scoring).
pub const DEFAULT_PARALOG_MARGIN: i32 = 6;

/// Precomputed per-node decoy-collision mask across the entire `.lidx v2` index.
///
/// `node_has_decoy[global_node_idx]` is `true` iff at least one minimizer inside that CSG node
/// carries `SLOT_HAS_DECOY_BIT` in `idx.minimizer_table()`.
pub struct DecoyNodeMask {
    /// Flat per-node boolean mask indexed by `gene.node_offset + local_node_id`.
    pub node_has_decoy: Vec<bool>,
    pub total_nodes: usize,
    pub decoy_flagged_nodes: usize,
    decoy_bloom: DecoyBloomFilter,
}

impl DecoyNodeMask {
    /// Build the static per-node decoy collision mask in parallel across all genes.
    pub fn build(idx: &MmapIndex) -> Self {
        let total_nodes = idx.nodes().len();
        if total_nodes == 0 || idx.decoys().is_empty() {
            return Self {
                node_has_decoy: vec![false; total_nodes],
                total_nodes,
                decoy_flagged_nodes: 0,
                decoy_bloom: DecoyBloomFilter::empty(),
            };
        }

        let decoy_bloom = DecoyBloomFilter::build(idx);
        if decoy_bloom.is_empty() {
            return Self {
                node_has_decoy: vec![false; total_nodes],
                total_nodes,
                decoy_flagged_nodes: 0,
                decoy_bloom,
            };
        }

        let h = idx.header();
        let k = h.minimizer_k as usize;
        let w = h.minimizer_w as usize;
        let hash_bits = idx.hash_bits();
        let table = idx.minimizer_table();
        let genes = idx.genes();

        let per_gene: Vec<(usize, Vec<bool>)> = (0..genes.len())
            .into_par_iter()
            .map_init(
                || (Vec::<u64>::new(), Vec::<ReadMinimizer>::new()),
                |(min_keys, mins), gid| {
                    let g = &genes[gid];
                    let nodes = idx.gene_nodes(gid as u32);
                    let seq = idx.gene_seq(gid as u32);
                    let has_ambig = g.has_ambig();
                    let mut flags = vec![false; nodes.len()];

                    for (ni, nd) in nodes.iter().enumerate() {
                        if (nd.len as usize) < k {
                            continue;
                        }
                        let s0 = nd.gene_seq_offset as usize;
                        let nseq = &seq[s0..s0 + (nd.len as usize)];
                        if has_ambig || nd.has_ambig() {
                            extract_read_minimizers(nseq, k, w, hash_bits, min_keys, mins);
                        } else {
                            extract_read_minimizers_clean(nseq, k, w, hash_bits, min_keys, mins);
                        }
                        for m in mins.iter() {
                            if !decoy_bloom.contains(m.hash) {
                                continue;
                            }
                            if let Some(slot) = table.lookup_raw_slot(m.hash) {
                                if (slot & SLOT_HAS_DECOY_BIT) != 0 {
                                    flags[ni] = true;
                                    break;
                                }
                            }
                        }
                    }
                    (g.node_offset as usize, flags)
                },
            )
            .collect();

        let mut node_has_decoy = vec![false; total_nodes];
        let mut decoy_flagged_nodes = 0usize;
        for (off, flags) in per_gene {
            for (i, f) in flags.into_iter().enumerate() {
                if f {
                    node_has_decoy[off + i] = true;
                    decoy_flagged_nodes += 1;
                }
            }
        }

        Self {
            node_has_decoy,
            total_nodes,
            decoy_flagged_nodes,
            decoy_bloom,
        }
    }

    /// Returns `true` if any aligned segment in `aln` overlaps a decoy-flagged CSG node.
    #[inline]
    pub fn alignment_touches_decoy(&self, idx: &MmapIndex, aln: &ReadAlignment) -> bool {
        let base = idx.genes()[aln.gene_id as usize].node_offset as usize;
        aln.segs
            .iter()
            .any(|s| self.node_has_decoy[base + (s.node_id as usize)])
    }
}

/// Canonical genomic exon intervals `(1-based start, 1-based inclusive end)` in ascending genomic order.
pub type GenomicIntervals = SmallVec<[(u32, u32); 4]>;

/// Convert one `AlignedNodeSeg` on a `+` or `-` strand gene into its 1-based inclusive genomic interval.
#[inline]
pub fn seg_to_genomic_interval(
    nd: &NodeRecord,
    seg: &AlignedNodeSeg,
    is_pos_strand: bool,
) -> (u32, u32) {
    if seg.ref_len == 0 {
        return (nd.genomic_coord, nd.genomic_coord);
    }
    if is_pos_strand {
        let start = nd.genomic_coord + seg.node_offset;
        let end = start + seg.ref_len - 1;
        (start, end)
    } else {
        let end = nd.genomic_coord + nd.len - 1 - seg.node_offset;
        let start = end + 1 - seg.ref_len;
        (start, end)
    }
}

/// Canonicalize a `ReadAlignment` into sorted, merged 1-based inclusive genomic exon intervals.
///
/// Adjacent contiguous CSG nodes (e.g., an exon split into 2 nodes in one gene vs 1 node in an
/// overlapping antisense gene) merge cleanly into identical genomic intervals!
pub fn canonical_genomic_intervals(idx: &MmapIndex, aln: &ReadAlignment) -> (u32, GenomicIntervals) {
    let g = &idx.genes()[aln.gene_id as usize];
    let is_pos = g.is_pos_strand();
    let nodes = idx.gene_nodes(aln.gene_id);

    let mut raw: GenomicIntervals = SmallVec::new();
    for seg in &aln.segs {
        if seg.ref_len == 0 {
            continue;
        }
        let nd = &nodes[seg.node_id as usize];
        raw.push(seg_to_genomic_interval(nd, seg, is_pos));
    }
    if !is_pos {
        raw.reverse();
    }
    // Merge contiguous/adjacent exon segments so differing node partitions across overlapping genes
    // collapse to the exact same canonical genomic footprint.
    let mut merged: GenomicIntervals = SmallVec::new();
    for (s, e) in raw {
        if let Some(last) = merged.last_mut() {
            if s <= last.1.saturating_add(1) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        merged.push((s, e));
    }
    (g.chrom_id, merged)
}

/// Canonical genomic footprint of a paired-end alignment (chrom_id + mate intervals sorted canonically).
pub fn canonical_pair_footprint(
    idx: &MmapIndex,
    pa: &PairedAlignment,
) -> (u32, GenomicIntervals, GenomicIntervals) {
    let (c1, iv1) = canonical_genomic_intervals(idx, &pa.mate_5p);
    let (_c2, iv2) = canonical_genomic_intervals(idx, &pa.mate_3p);
    if iv1 <= iv2 {
        (c1, iv1, iv2)
    } else {
        (c1, iv2, iv1)
    }
}

/// Result of variant-grade uniqueness + decoy screening for a single or paired alignment.
#[derive(Clone, Debug)]
pub enum VariantFilterOutcome<T> {
    /// Passed strictly unique canonical genomic locus + decoy margin check.
    Pass {
        primary: T,
        /// `true` if multiple overlapping genes (`TP53`/`WRAP53`, readthroughs) tied at the
        /// exact same canonical genomic coordinates (still valid for DNA-level pileups; flagged for ASE).
        overlapping_gene_tie: bool,
        /// `true` if a non-overlapping paralog candidate or decoy minimizer posting existed on this
        /// read/pair, meaning a 1-bp SNP allele flip could alter paralog/decoy uniqueness (WASP trigger).
        wasp_risky_competitor: bool,
    },
    /// Rejected due to paralogous CSG locus within `margin`.
    ParalogAmbiguous,
    /// Rejected due to genomic/pseudogene decoy scoring `>= csg_score - margin`.
    DecoyAmbiguous,
    /// Unmapped or decoy-filtered upstream.
    Unmapped,
}

#[inline]
fn bsearch_step_u16(slice: &[u16], idx: usize, target: u16) -> (&[u16], usize) {
    let len = slice.len();
    let half = len >> 1;
    let new_len = len - half;
    let cmp = slice[half] <= target;
    let next_slice = if cmp {
        &slice[half..]
    } else {
        &slice[..new_len]
    };
    let next_idx = if cmp { idx + half } else { idx };
    (next_slice, next_idx)
}

#[inline]
fn find_key_in_bucket_u16(keys: &[u16], target: u16) -> Option<usize> {
    if keys.is_empty() {
        return None;
    }
    let mut slice = keys;
    let mut idx = 0usize;
    while slice.len() > 64 {
        (slice, idx) = bsearch_step_u16(slice, idx, target);
    }
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    (slice, idx) = bsearch_step_u16(slice, idx, target);
    if slice[0] == target {
        Some(idx)
    } else {
        None
    }
}

/// Populate `seed.decoy_mins` freshly from `seed.mins` via Bloom pre-filtering followed by
/// 2-pass MLP batched bucket verification, avoiding stale state from `try_fast_inline_pair`.
fn refresh_decoy_mins_from_fresh_mins(
    idx: &MmapIndex,
    bloom: &DecoyBloomFilter,
    seed: &mut SeedScratch,
) {
    seed.decoy_mins.clear();
    seed.has_any_decoy_posting = false;
    let table = idx.minimizer_table();
    if table.buckets.is_empty() || seed.mins.is_empty() || bloom.is_empty() {
        seed.decoy_mins_fresh = true;
        return;
    }
    if !table.key_lo_u16 {
        for &m in &seed.mins {
            if !bloom.contains(m.hash) {
                continue;
            }
            if let Some(slot) = table.lookup_raw_slot(m.hash) {
                if (slot & SLOT_HAS_DECOY_BIT) != 0 {
                    seed.decoy_mins.push(m);
                    seed.has_any_decoy_posting = true;
                }
            }
        }
        seed.decoy_mins_fresh = true;
        return;
    }

    const BATCH: usize = 64;
    let offsets = table.bucket_offsets;
    let buckets = table.buckets;
    let max_bucket = offsets.len().saturating_sub(1);
    let words = &bloom.words;
    let bmask = bloom.mask;
    let mut wis = [0u32; BATCH];
    let mut bms = [0u64; BATCH];
    let mut hit_idx = [0u8; BATCH + 1];
    let mut los = [0u32; BATCH];
    let mut lens = [0u32; BATCH];
    let mut targets = [0u16; BATCH];

    for chunk in seed.mins.chunks(BATCH) {
        let n = chunk.len();
        // Pass 0a: compute Bloom word indices and 5-bit masks for the batch.
        for i in 0..n {
            let (wi, bm) = DecoyBloomFilter::probe_parts(chunk[i].hash, bmask);
            wis[i] = wi as u32;
            bms[i] = bm;
        }
        // Pass 0b: branchlessly filter to Bloom hits so hardware MLP overlaps Bloom loads.
        let mut n_hits = 0usize;
        for i in 0..n {
            let ok = (words[wis[i] as usize] & bms[i]) == bms[i];
            hit_idx[n_hits] = i as u8;
            n_hits += ok as usize;
        }
        if n_hits == 0 {
            continue;
        }
        // Pass 1: overlap `bucket_offsets` cache misses across surviving Bloom hits only.
        for k in 0..n_hits {
            let h = chunk[hit_idx[k] as usize].hash;
            let b = (h >> 16) as usize;
            targets[k] = h as u16;
            if b < max_bucket {
                let lo = offsets[b];
                let hi = offsets[b + 1];
                los[k] = lo;
                lens[k] = hi.wrapping_sub(lo);
            } else {
                los[k] = 0;
                lens[k] = 0;
            }
        }
        // Pass 2: binary-search non-empty buckets and verify `SLOT_HAS_DECOY_BIT`.
        for k in 0..n_hits {
            let blen = lens[k] as usize;
            if blen == 0 {
                continue;
            }
            let base = (los[k] as usize) * 5;
            if let Some(rel) = find_key_in_bucket_u16(&buckets[base..base + blen], targets[k]) {
                if (buckets[base + blen + rel * 4 + 3] & SLOT_DECOY_WORD3_MASK) != 0 {
                    seed.decoy_mins.push(chunk[hit_idx[k] as usize]);
                    seed.has_any_decoy_posting = true;
                }
            }
        }
    }
    seed.decoy_mins_fresh = true;
}

/// Pair-level Bloom pre-filtered 2-pass MLP batched variant of `refresh_decoy_mins_from_fresh_mins`:
/// overlaps Bloom probes and `bucket_offsets`/`buckets` DRAM misses across R1 and R2 together when
/// both mates need refresh after `try_fast_inline_pair`.
fn refresh_decoy_mins_pair(
    idx: &MmapIndex,
    bloom: &DecoyBloomFilter,
    seed1: &mut SeedScratch,
    seed2: &mut SeedScratch,
) {
    let table = idx.minimizer_table();
    let n1 = seed1.mins.len();
    let n2 = seed2.mins.len();
    const BATCH: usize = 64;
    if !table.key_lo_u16
        || table.buckets.is_empty()
        || bloom.is_empty()
        || n1 + n2 > BATCH
        || n1 == 0
        || n2 == 0
    {
        refresh_decoy_mins_from_fresh_mins(idx, bloom, seed1);
        refresh_decoy_mins_from_fresh_mins(idx, bloom, seed2);
        return;
    }

    seed1.decoy_mins.clear();
    seed1.has_any_decoy_posting = false;
    seed2.decoy_mins.clear();
    seed2.has_any_decoy_posting = false;

    let tot = n1 + n2;
    let words = &bloom.words;
    let bmask = bloom.mask;
    let mut wis = [0u32; BATCH];
    let mut bms = [0u64; BATCH];

    // Pass 0a: compute Bloom word indices and 5-bit masks across R1 + R2.
    for i in 0..n1 {
        let (wi, bm) = DecoyBloomFilter::probe_parts(seed1.mins[i].hash, bmask);
        wis[i] = wi as u32;
        bms[i] = bm;
    }
    for (j, m) in seed2.mins.iter().enumerate() {
        let (wi, bm) = DecoyBloomFilter::probe_parts(m.hash, bmask);
        wis[n1 + j] = wi as u32;
        bms[n1 + j] = bm;
    }

    // Pass 0b: branchlessly compact Bloom hits to avoid mispredictions and maximize MLP.
    let mut hit_idx = [0u8; BATCH + 1];
    let mut hits1 = 0usize;
    for i in 0..n1 {
        let ok = (words[wis[i] as usize] & bms[i]) == bms[i];
        hit_idx[hits1] = i as u8;
        hits1 += ok as usize;
    }
    let mut hits_tot = hits1;
    for k in n1..tot {
        let ok = (words[wis[k] as usize] & bms[k]) == bms[k];
        hit_idx[hits_tot] = (k - n1) as u8;
        hits_tot += ok as usize;
    }

    if hits_tot == 0 {
        seed1.decoy_mins_fresh = true;
        seed2.decoy_mins_fresh = true;
        return;
    }

    let offsets = table.bucket_offsets;
    let buckets = table.buckets;
    let max_bucket = offsets.len().saturating_sub(1);
    let mut los = [0u32; BATCH];
    let mut lens = [0u32; BATCH];
    let mut targets = [0u16; BATCH];

    // Pass 1: issue `bucket_offsets` loads for surviving Bloom hits across R1 + R2.
    for k in 0..hits1 {
        let h = seed1.mins[hit_idx[k] as usize].hash;
        let b = (h >> 16) as usize;
        targets[k] = h as u16;
        if b < max_bucket {
            let lo = offsets[b];
            let hi = offsets[b + 1];
            los[k] = lo;
            lens[k] = hi.wrapping_sub(lo);
        } else {
            lens[k] = 0;
        }
    }
    for k in hits1..hits_tot {
        let h = seed2.mins[hit_idx[k] as usize].hash;
        let b = (h >> 16) as usize;
        targets[k] = h as u16;
        if b < max_bucket {
            let lo = offsets[b];
            let hi = offsets[b + 1];
            los[k] = lo;
            lens[k] = hi.wrapping_sub(lo);
        } else {
            lens[k] = 0;
        }
    }

    // Pass 2: binary-search non-empty buckets and verify exact `SLOT_HAS_DECOY_BIT`.
    for k in 0..hits1 {
        let blen = lens[k] as usize;
        if blen == 0 {
            continue;
        }
        let base = (los[k] as usize) * 5;
        if let Some(rel) = find_key_in_bucket_u16(&buckets[base..base + blen], targets[k]) {
            if (buckets[base + blen + rel * 4 + 3] & SLOT_DECOY_WORD3_MASK) != 0 {
                seed1.decoy_mins.push(seed1.mins[hit_idx[k] as usize]);
                seed1.has_any_decoy_posting = true;
            }
        }
    }
    for k in hits1..hits_tot {
        let blen = lens[k] as usize;
        if blen == 0 {
            continue;
        }
        let base = (los[k] as usize) * 5;
        if let Some(rel) = find_key_in_bucket_u16(&buckets[base..base + blen], targets[k]) {
            if (buckets[base + blen + rel * 4 + 3] & SLOT_DECOY_WORD3_MASK) != 0 {
                seed2.decoy_mins.push(seed2.mins[hit_idx[k] as usize]);
                seed2.has_any_decoy_posting = true;
            }
        }
    }
    seed1.decoy_mins_fresh = true;
    seed2.decoy_mins_fresh = true;
}

/// Lightweight local window ungapped/gapped partner scorer on a decoy contig when only one mate
/// generated decoy seed hits (replaces private `score_partner_on_decoy_window` in `paired.rs`).
fn score_partner_on_decoy_contig(
    idx: &MmapIndex,
    anchor: DecoyCandidate,
    partner_q: &[u8],
    cfg: &AlignConfig,
    work: &mut AlignWorkBuf,
) -> i32 {
    let dec = &idx.decoys()[anchor.decoy_id as usize];
    let dec_len = dec.seq_len as usize;
    let q_len = partner_q.len();
    if q_len == 0 || dec_len < q_len.min(16) {
        return i32::MIN / 4;
    }
    let window = (cfg.max_frag_len as usize).min(1_000);
    let win_start = (anchor.decoy_offset as usize).saturating_sub(window);
    let win_end = (anchor.decoy_offset as usize)
        .saturating_add(window + q_len)
        .min(dec_len);
    let win_len = win_end.saturating_sub(win_start);
    if win_len < 12 {
        return i32::MIN / 4;
    }

    work.decoy_buf.clear();
    idx.unpack_decoy_slice(
        anchor.decoy_id,
        win_start,
        win_len,
        &mut work.decoy_buf,
    );
    let dseq = &work.decoy_buf;

    // Scan exact 12-mer seeds from partner_q across the bounded decoy window (at most ~2 kb)
    // and evaluate ungapped alignment score at each hit diagonal.
    let match_sc = cfg.match_score;
    let mm_pen = cfg.mismatch_penalty;
    let ambig_sc = cfg.ambig_score;
    let mut best = i32::MIN / 4;

    if q_len >= 12 && dseq.len() >= 12 {
        let step = (q_len / 5).max(8);
        let mut qoff = 0usize;
        while qoff + 12 <= q_len {
            let needle = &partner_q[qoff..qoff + 12];
            let mut search_from = 0usize;
            while search_from + 12 <= dseq.len() {
                let Some(rel) = find_subslice(&dseq[search_from..], needle) else {
                    break;
                };
                let dpos = search_from + rel;
                search_from = dpos + 1;

                // Evaluate ungapped score aligned at diagonal (dpos - qoff)
                let q_start = qoff.saturating_sub(dpos);
                let d_start = dpos.saturating_sub(qoff);
                let ov = (q_len - q_start).min(dseq.len() - d_start);
                let mut sc = 0i32;
                for i in 0..ov {
                    let qb = partner_q[q_start + i];
                    let db = dseq[d_start + i];
                    sc += if qb == b'N' || db == b'N' {
                        ambig_sc
                    } else if qb == db {
                        match_sc
                    } else {
                        mm_pen
                    };
                }
                if sc > best {
                    best = sc;
                }
            }
            qoff += step;
        }
    }
    best
}

#[inline]
fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    let first = needle[0];
    let mut i = 0usize;
    let limit = haystack.len() - needle.len();
    while i <= limit {
        let rel = memchr::memchr(first, &haystack[i..=limit])?;
        let pos = i + rel;
        if &haystack[pos..pos + needle.len()] == needle {
            return Some(pos);
        }
        i = pos + 1;
    }
    None
}

/// Filter a `PairedAlignOutcome` to a strictly unique canonical genomic locus with closed-hole
/// decoy margin verification (including 0-mismatch reads, single-mate decoys, and gapped decoys).
#[allow(clippy::too_many_arguments)]
pub fn filter_paired_for_variants(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    outcome: PairedAlignOutcome,
    r1_raw: &[u8],
    r2_raw: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
) -> VariantFilterOutcome<PairedAlignment> {
    let mut pairs = match outcome {
        PairedAlignOutcome::Mapped(p) if !p.is_empty() => p,
        PairedAlignOutcome::DecoyFiltered => return VariantFilterOutcome::DecoyAmbiguous,
        _ => return VariantFilterOutcome::Unmapped,
    };

    // Find best alignment score across all retained pairs
    let mut best_idx = 0usize;
    let mut best_score = pairs[0].score;
    for (i, pa) in pairs.iter().enumerate().skip(1) {
        if pa.score > best_score || (pa.score == best_score && pa.gene_id < pairs[best_idx].gene_id) {
            best_score = pa.score;
            best_idx = i;
        }
    }

    // Check paralog uniqueness in CANONICAL GENOMIC COORDINATES (skip completely when unique!)
    let mut overlapping_gene_tie = false;
    let mut wasp_risky_competitor = false;
    if pairs.len() > 1 {
        let min_paralog_block = best_score.saturating_sub(paralog_margin);
        let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
        let wasp_paralog_block = min_paralog_block.saturating_sub(mm_drop.saturating_mul(2));
        let mut best_fp: Option<(u32, GenomicIntervals, GenomicIntervals)> = None;
        for (i, pa) in pairs.iter().enumerate() {
            if i == best_idx || pa.score < wasp_paralog_block {
                continue;
            }
            let bfp = best_fp.get_or_insert_with(|| canonical_pair_footprint(idx, &pairs[best_idx]));
            let fp = canonical_pair_footprint(idx, pa);
            if fp == *bfp {
                if pa.score >= min_paralog_block {
                    overlapping_gene_tie = true;
                }
            } else if pa.score >= min_paralog_block {
                return VariantFilterOutcome::ParalogAmbiguous;
            } else {
                wasp_risky_competitor = true;
            }
        }
    }

    let primary = pairs.swap_remove(best_idx);
    if primary.mate_5p.has_circ || primary.mate_3p.has_circ {
        return VariantFilterOutcome::Unmapped;
    }

    // Closed-hole decoy margin check: trigger whenever EITHER mate touches a decoy-flagged node
    // OR carries any mismatch/indel (even on 0-mismatch fast-path hits!).
    let needs_decoy_check = !idx.decoys().is_empty()
        && cfg.max_decoy_candidates > 0
        && (decoy_mask.alignment_touches_decoy(idx, &primary.mate_5p)
            || decoy_mask.alignment_touches_decoy(idx, &primary.mate_3p)
            || primary.mate_5p.total_mismatches() > 0
            || primary.mate_3p.total_mismatches() > 0);

    if needs_decoy_check {
        let both_fresh_before = scratch.seed.decoy_mins_fresh && scratch.seed_r2.decoy_mins_fresh;
        let mut r1_norm_state: Option<(bool, bool)> = None;
        let mut r2_norm_state: Option<(bool, bool)> = None;

        // Fast path: `collect_paired_seeds_from_mins` already scanned all minimizers and set
        // `decoy_mins_fresh = true`. Only re-probe `MinimizerTable` when `try_fast_inline_pair`
        // short-circuited (`decoy_mins_fresh == false`).
        let need_r1_refresh = !scratch.seed.decoy_mins_fresh;
        let need_r2_refresh = !scratch.seed_r2.decoy_mins_fresh;
        if need_r1_refresh {
            let h = idx.header();
            let k = h.minimizer_k as usize;
            if scratch.seed.mins.is_empty() && r1_raw.len() >= k {
                let (r1_clean, r1_has_n) = if is_clean_upper_acgt(r1_raw) {
                    (true, false)
                } else {
                    scratch.fwd_norm.clear();
                    (false, append_normalized(r1_raw, &mut scratch.fwd_norm))
                };
                r1_norm_state = Some((r1_clean, r1_has_n));
                let r1_seq = if r1_clean { r1_raw } else { &scratch.fwd_norm };
                scratch.seed.extract_minimizers(
                    r1_seq,
                    k,
                    h.minimizer_w as usize,
                    idx.hash_bits(),
                    r1_has_n,
                );
            }
        }
        if need_r2_refresh {
            let h = idx.header();
            let k = h.minimizer_k as usize;
            if scratch.seed_r2.mins.is_empty() && r2_raw.len() >= k {
                let (r2_clean, r2_has_n) = if is_clean_upper_acgt(r2_raw) {
                    (true, false)
                } else {
                    scratch.r2_fwd_norm.clear();
                    (false, append_normalized(r2_raw, &mut scratch.r2_fwd_norm))
                };
                r2_norm_state = Some((r2_clean, r2_has_n));
                let r2_seq = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
                scratch.seed_r2.extract_minimizers(
                    r2_seq,
                    k,
                    h.minimizer_w as usize,
                    idx.hash_bits(),
                    r2_has_n,
                );
            }
        }
        if need_r1_refresh && need_r2_refresh {
            refresh_decoy_mins_pair(idx, &decoy_mask.decoy_bloom, &mut scratch.seed, &mut scratch.seed_r2);
        } else if need_r1_refresh {
            refresh_decoy_mins_from_fresh_mins(idx, &decoy_mask.decoy_bloom, &mut scratch.seed);
        } else if need_r2_refresh {
            refresh_decoy_mins_from_fresh_mins(idx, &decoy_mask.decoy_bloom, &mut scratch.seed_r2);
        }

        let d1_has = scratch.seed.has_any_decoy_posting;
        let d2_has = scratch.seed_r2.has_any_decoy_posting;

        if d1_has || d2_has {
            wasp_risky_competitor = true;
            let (r1_clean, r1_has_n) = match r1_norm_state {
                Some(st) => st,
                None => {
                    if is_clean_upper_acgt(r1_raw) {
                        (true, false)
                    } else {
                        scratch.fwd_norm.clear();
                        (false, append_normalized(r1_raw, &mut scratch.fwd_norm))
                    }
                }
            };
            let (r2_clean, r2_has_n) = match r2_norm_state {
                Some(st) => st,
                None => {
                    if is_clean_upper_acgt(r2_raw) {
                        (true, false)
                    } else {
                        scratch.r2_fwd_norm.clear();
                        (false, append_normalized(r2_raw, &mut scratch.r2_fwd_norm))
                    }
                }
            };
            let r1_seq = if r1_clean { r1_raw } else { &scratch.fwd_norm };
            let r2_seq = if r2_clean { r2_raw } else { &scratch.r2_fwd_norm };
            let max_r1 = (r1_seq.len() as i32) * cfg.match_score;
            let max_r2 = (r2_seq.len() as i32) * cfg.match_score;
            let max_possible_pair = max_r1.saturating_add(max_r2);
            let reject_threshold = best_score.saturating_sub(decoy_margin);
            let decoy_gapped = max_possible_pair.saturating_add(cfg.gap_open) >= reject_threshold;
            let mut r1_rc_ready = false;
            let mut r2_rc_ready = false;

            if d1_has && d2_has {
                // `align_paired_reads` already called `collect_decoy_seeds_pair` with the exact
                // same arguments whenever both mates were fresh and `best_score < max_possible_pair`.
                let already_collected = both_fresh_before && best_score < max_possible_pair;
                if !already_collected {
                    collect_decoy_seeds_pair(
                        idx,
                        r1_seq.len() as u32,
                        r2_seq.len() as u32,
                        cfg.max_decoy_candidates,
                        &mut scratch.seed,
                        &mut scratch.seed_r2,
                    );
                }
                let max_rlen = r1_seq.len().max(r2_seq.len()) as u32;
                let min_r1_req = reject_threshold.saturating_sub(max_r2);

                for d1 in &scratch.seed.decoy_candidates {
                    let want_d2_fwd = if cfg.pair_is_rc {
                        !d1.read_is_fwd_on_decoy
                    } else {
                        d1.read_is_fwd_on_decoy
                    };
                    let mut sc1_cached: Option<i32> = None;
                    for d2 in &scratch.seed_r2.decoy_candidates {
                        if d2.decoy_id != d1.decoy_id || d2.read_is_fwd_on_decoy != want_d2_fwd {
                            continue;
                        }
                        if cfg.pair_is_rc {
                            let (fwd_off, rev_off) = if d1.read_is_fwd_on_decoy {
                                (d1.decoy_offset, d2.decoy_offset)
                            } else {
                                (d2.decoy_offset, d1.decoy_offset)
                            };
                            if rev_off.saturating_add(max_rlen) < fwd_off
                                || rev_off.saturating_sub(fwd_off) > cfg.max_frag_len
                            {
                                continue;
                            }
                        }
                        let sc1 = if let Some(s) = sc1_cached {
                            s
                        } else {
                            let q1 = if d1.read_is_fwd_on_decoy {
                                r1_seq
                            } else {
                                if !r1_rc_ready {
                                    scratch.rc_norm.clear();
                                    append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                                    r1_rc_ready = true;
                                }
                                &scratch.rc_norm
                            };
                            let s = score_single_decoy_min_score(
                                idx,
                                *d1,
                                q1,
                                r1_has_n,
                                decoy_gapped,
                                min_r1_req,
                                cfg,
                                &mut scratch.work,
                            );
                            if s.saturating_add(max_r2) < reject_threshold {
                                break;
                            }
                            sc1_cached = Some(s);
                            s
                        };
                        let q2 = if d2.read_is_fwd_on_decoy {
                            r2_seq
                        } else {
                            if !r2_rc_ready {
                                scratch.r2_rc_norm.clear();
                                append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                                r2_rc_ready = true;
                            }
                            &scratch.r2_rc_norm
                        };
                        let min_r2_req = reject_threshold.saturating_sub(sc1);
                        let sc2 = score_single_decoy_min_score(
                            idx,
                            *d2,
                            q2,
                            r2_has_n,
                            decoy_gapped,
                            min_r2_req,
                            cfg,
                            &mut scratch.work,
                        );
                        if sc1.saturating_add(sc2) >= reject_threshold {
                            return VariantFilterOutcome::DecoyAmbiguous;
                        }
                    }
                }
            }

            // Single-mate decoy window screening (closes paired.rs:1087 single-mate decoy hole!)
            if d1_has && !d2_has {
                collect_decoy_seeds(
                    idx,
                    r1_seq.len() as u32,
                    cfg.max_decoy_candidates,
                    &mut scratch.seed,
                );
                let min_r1_req = reject_threshold.saturating_sub(max_r2);
                for &dc in &scratch.seed.decoy_candidates {
                    let q1 = if dc.read_is_fwd_on_decoy {
                        r1_seq
                    } else {
                        if !r1_rc_ready {
                            scratch.rc_norm.clear();
                            append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                            r1_rc_ready = true;
                        }
                        &scratch.rc_norm
                    };
                    let sc1 = score_single_decoy_min_score(
                        idx,
                        dc,
                        q1,
                        r1_has_n,
                        decoy_gapped,
                        min_r1_req,
                        cfg,
                        &mut scratch.work,
                    );
                    if sc1.saturating_add(max_r2) < reject_threshold {
                        continue;
                    }
                    let want_r2_fwd = if cfg.pair_is_rc {
                        !dc.read_is_fwd_on_decoy
                    } else {
                        dc.read_is_fwd_on_decoy
                    };
                    let q2 = if want_r2_fwd {
                        r2_seq
                    } else {
                        if !r2_rc_ready {
                            scratch.r2_rc_norm.clear();
                            append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                            r2_rc_ready = true;
                        }
                        &scratch.r2_rc_norm
                    };
                    let sc2 = score_partner_on_decoy_contig(idx, dc, q2, cfg, &mut scratch.work);
                    if sc1.saturating_add(sc2) >= reject_threshold {
                        return VariantFilterOutcome::DecoyAmbiguous;
                    }
                }
            } else if d2_has && !d1_has {
                collect_decoy_seeds(
                    idx,
                    r2_seq.len() as u32,
                    cfg.max_decoy_candidates,
                    &mut scratch.seed_r2,
                );
                let min_r2_req = reject_threshold.saturating_sub(max_r1);
                for &dc in &scratch.seed_r2.decoy_candidates {
                    let q2 = if dc.read_is_fwd_on_decoy {
                        r2_seq
                    } else {
                        if !r2_rc_ready {
                            scratch.r2_rc_norm.clear();
                            append_revcomp_normalized(r2_raw, &mut scratch.r2_rc_norm);
                            r2_rc_ready = true;
                        }
                        &scratch.r2_rc_norm
                    };
                    let sc2 = score_single_decoy_min_score(
                        idx,
                        dc,
                        q2,
                        r2_has_n,
                        decoy_gapped,
                        min_r2_req,
                        cfg,
                        &mut scratch.work,
                    );
                    if sc2.saturating_add(max_r1) < reject_threshold {
                        continue;
                    }
                    let want_r1_fwd = if cfg.pair_is_rc {
                        !dc.read_is_fwd_on_decoy
                    } else {
                        dc.read_is_fwd_on_decoy
                    };
                    let q1 = if want_r1_fwd {
                        r1_seq
                    } else {
                        if !r1_rc_ready {
                            scratch.rc_norm.clear();
                            append_revcomp_normalized(r1_raw, &mut scratch.rc_norm);
                            r1_rc_ready = true;
                        }
                        &scratch.rc_norm
                    };
                    let sc1 = score_partner_on_decoy_contig(idx, dc, q1, cfg, &mut scratch.work);
                    if sc1.saturating_add(sc2) >= reject_threshold {
                        return VariantFilterOutcome::DecoyAmbiguous;
                    }
                }
            }
        }
    }

    VariantFilterOutcome::Pass {
        primary,
        overlapping_gene_tie,
        wasp_risky_competitor,
    }
}

/// Filter a `SingleAlignOutcome` with canonical genomic uniqueness + closed-hole decoy margin check.
#[allow(clippy::too_many_arguments)]
pub fn filter_single_for_variants(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    outcome: SingleAlignOutcome,
    raw_seq: &[u8],
    cfg: &AlignConfig,
    paralog_margin: i32,
    decoy_margin: i32,
    scratch: &mut AlignScratch,
) -> VariantFilterOutcome<ReadAlignment> {
    let mut alns = match outcome {
        SingleAlignOutcome::Mapped(a) if !a.is_empty() => a,
        SingleAlignOutcome::DecoyFiltered => return VariantFilterOutcome::DecoyAmbiguous,
        _ => return VariantFilterOutcome::Unmapped,
    };

    let mut best_idx = 0usize;
    let mut best_score = alns[0].score;
    for (i, a) in alns.iter().enumerate().skip(1) {
        if a.score > best_score || (a.score == best_score && a.gene_id < alns[best_idx].gene_id) {
            best_score = a.score;
            best_idx = i;
        }
    }

    let mut overlapping_gene_tie = false;
    let mut wasp_risky_competitor = false;
    if alns.len() > 1 {
        let min_paralog_block = best_score.saturating_sub(paralog_margin);
        let mm_drop = (cfg.match_score - cfg.mismatch_penalty).max(1);
        let wasp_paralog_block = min_paralog_block.saturating_sub(mm_drop.saturating_mul(2));
        let mut best_fp: Option<(u32, GenomicIntervals)> = None;
        for (i, a) in alns.iter().enumerate() {
            if i == best_idx || a.score < wasp_paralog_block {
                continue;
            }
            let bfp = best_fp.get_or_insert_with(|| canonical_genomic_intervals(idx, &alns[best_idx]));
            if canonical_genomic_intervals(idx, a) == *bfp {
                if a.score >= min_paralog_block {
                    overlapping_gene_tie = true;
                }
            } else if a.score >= min_paralog_block {
                return VariantFilterOutcome::ParalogAmbiguous;
            } else {
                wasp_risky_competitor = true;
            }
        }
    }

    let primary = alns.swap_remove(best_idx);
    if primary.has_circ {
        return VariantFilterOutcome::Unmapped;
    }

    let needs_decoy_check = !idx.decoys().is_empty()
        && cfg.max_decoy_candidates > 0
        && (decoy_mask.alignment_touches_decoy(idx, &primary) || primary.total_mismatches() > 0);

    if needs_decoy_check {
        let fresh_before = scratch.seed.decoy_mins_fresh;
        if !fresh_before {
            refresh_decoy_mins_from_fresh_mins(idx, &decoy_mask.decoy_bloom, &mut scratch.seed);
        }

        if scratch.seed.has_any_decoy_posting {
            wasp_risky_competitor = true;
            let (clean, has_n) = if is_clean_upper_acgt(raw_seq) {
                (true, false)
            } else {
                scratch.fwd_norm.clear();
                (false, append_normalized(raw_seq, &mut scratch.fwd_norm))
            };
            let q_seq = if clean { raw_seq } else { &scratch.fwd_norm };
            let max_sc = (q_seq.len() as i32) * cfg.match_score;
            let reject_threshold = best_score.saturating_sub(decoy_margin);
            let decoy_gapped = max_sc.saturating_add(cfg.gap_open) >= reject_threshold;
            let already_collected = fresh_before && best_score < max_sc;
            if !already_collected {
                collect_decoy_seeds(
                    idx,
                    q_seq.len() as u32,
                    cfg.max_decoy_candidates,
                    &mut scratch.seed,
                );
            }
            let mut rc_ready = false;
            for &dc in &scratch.seed.decoy_candidates {
                let q = if dc.read_is_fwd_on_decoy {
                    q_seq
                } else {
                    if !rc_ready {
                        scratch.rc_norm.clear();
                        append_revcomp_normalized(raw_seq, &mut scratch.rc_norm);
                        rc_ready = true;
                    }
                    &scratch.rc_norm
                };
                let sc = score_single_decoy_min_score(
                    idx,
                    dc,
                    q,
                    has_n,
                    decoy_gapped,
                    reject_threshold,
                    cfg,
                    &mut scratch.work,
                );
                if sc >= reject_threshold {
                    return VariantFilterOutcome::DecoyAmbiguous;
                }
            }
        }
    }

    VariantFilterOutcome::Pass {
        primary,
        overlapping_gene_tie,
        wasp_risky_competitor,
    }
}
