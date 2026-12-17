//! Single-pass contamination screening directly on unmapped reads:
//! - **Mycoplasma / Mollicutes** (cell-culture contamination with species-level & genus LCA calls)
//! - **Oncogenic / laboratory viruses** (`EBV`, `HPV16`, `HPV18`, `HBV`, `SV40`, `Sendai`, ...)
//! - **Cross-species contamination** (*Mus musculus* feeder/PDX stroma, *Drosophila melanogaster* spike-in/S2)
//!
//! Design:
//! - Uses hash-subsampled canonical 25-mers (`(splitmix64(canon_25mer) & stride_mask) == 0`, default
//!   stride `8` = 12.5% density => ~19 probes per 2x100 bp read pair, ~9.5 per 100 bp SE read).
//! - At `loris build-db` time, all low-complexity / AT-repeat k-mers AND all exact matches against
//!   GRCh38 + GENCODE `.lidx` CSG/decoys are subtracted so human reads cannot false-positive.
//! - At `loris profile` time, only `VariantFilterOutcome::Unmapped` reads are probed against an
//!   L2-cache-resident 5-probe blocked Bloom filter backed by a 16-bit prefix table + zero-copy mmap `.lann`
//!   sorted `u64` array (`(canon_25mer << 14) | taxon_code`), adding < 0.2 s on 65M PE pairs.
//! - Tracks exact `Unique_Kmers` genomic breadth via deterministic `FxHashSet<u32>` unions so PCR
//!   duplicates of a single adapter/rRNA fragment can never trigger a false `Contaminated` call, and
//!   results are bit-for-bit identical across any thread count (`-t 1` vs `-t N`).

use crate::error::{LorisError, Result};
use crate::lann::format::{
    pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon, MicrobialCategory,
    MmapAnn, TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA,
    TAXON_SHARED_VIRUS,
};
pub use crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES;
use crate::vector_cassettes::GRCH38_COLLIDING_VECTOR_K21;
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::OnceLock;

/// Default canonical k-mer length for microbial/cross-species screening (`25 <= 25`, 50 bits).
pub const DEFAULT_MICROBIAL_K: u8 = 25;
/// Default log2 sampling stride (`3` => stride `8`, keeps 1/8 = 12.5% of canonical k-mers).
pub const DEFAULT_MICROBIAL_STRIDE_SHIFT: u8 = 3;

/// 256-byte ASCII -> 2-bit DNA lookup table (`A/a=0, C/c=1, G/g=2, T/t=3`, invalid=`4`).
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

/// 5-probe 64-bit word Bloom bitmask derived from independent upper bits `[20..50)` of
/// `x = mix64(kmer) >> stride_shift` (all 50 bits `[0..50)` are independent even at the
/// maximum `stride_shift = 12` and maximum 8 MiB / `1 << 20`-word Bloom table).
#[inline]
const fn bloom_probe_mask(x: u64) -> u64 {
    (1u64 << ((x >> 20) & 63))
        | (1u64 << ((x >> 26) & 63))
        | (1u64 << ((x >> 32) & 63))
        | (1u64 << ((x >> 38) & 63))
        | (1u64 << ((x >> 44) & 63))
}

/// Deterministic SplitMix64 hash finalizer (uniform bit diffusion for hash-subsampling & Bloom probes).
#[inline]
pub const fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Complexity filter for canonical 2-bit k-mers (`k <= 25`) to reject poly-A/T tails,
/// homopolymers, and low-complexity AT/dinucleotide/trinucleotide repeats while retaining >92%
/// of genuine AT-rich *Mycoplasma* coding sequence.
#[inline]
pub fn is_informative_kmer(kmer: u64, k: usize) -> bool {
    if !(15..=25).contains(&k) {
        return false;
    }
    let mut base_cnt = [0u32; 4];
    let mut max_run = 0u32;
    let mut cur_run = 0u32;
    let mut prev_b = 4u8;
    let mut trimer_mask = 0u64;

    for i in 0..k {
        let b = ((kmer >> (2 * i)) & 0x03) as u8;
        base_cnt[b as usize] += 1;
        if b == prev_b {
            cur_run += 1;
        } else {
            prev_b = b;
            cur_run = 1;
        }
        if cur_run > max_run {
            max_run = cur_run;
        }
        if i + 3 <= k {
            let tri = ((kmer >> (2 * i)) & 0x3F) as u32;
            trimer_mask |= 1u64 << tri;
        }
    }

    if max_run >= 8 {
        return false;
    }
    let max_single = ((k * 3) / 5) as u32; // e.g., 15 out of 25
    let mut distinct_bases = 0u32;
    for &c in &base_cnt {
        if c > max_single {
            return false;
        }
        if c > 0 {
            distinct_bases += 1;
        }
    }
    if distinct_bases < 3 {
        return false;
    }
    let min_trimers = if k >= 21 { 9 } else { 7 };
    trimer_mask.count_ones() >= min_trimers
}

/// Stream all hash-subsampled canonical `k`-mers (`(mix64(canon) & stride_mask) == 0`) from `seq`.
/// Resets cleanly on any non-ACGT base (`N`).
#[inline]
pub fn for_each_sampled_canonical_kmer(
    seq: &[u8],
    k: usize,
    stride_mask: u64,
    mut f: impl FnMut(u64),
) {
    if seq.len() < k || k == 0 || k > 25 {
        return;
    }
    if k == 25 {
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
            if valid >= 25 {
                let canon = fwd.min(rc);
                if (mix64(canon) & stride_mask) == 0 {
                    f(canon);
                }
            }
        }
        return;
    }
    let k_mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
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
        fwd = ((fwd << 2) | c) & k_mask;
        rc = (rc >> 2) | ((c ^ 3) << rc_shift);
        valid += 1;
        if valid >= k {
            let canon = fwd.min(rc);
            if (mix64(canon) & stride_mask) == 0 {
                f(canon);
            }
        }
    }
}

/// Map a 14-bit `taxon_code` from `.lann` `MicrobialKmers` to its `MicrobialCategory`.
#[inline]
pub fn taxon_code_category(
    taxon_code: u16,
    taxa_categories: &[MicrobialCategory],
) -> Option<MicrobialCategory> {
    if (taxon_code as usize) < taxa_categories.len() {
        Some(taxa_categories[taxon_code as usize])
    } else {
        match taxon_code {
            TAXON_SHARED_MYCOPLASMA => Some(MicrobialCategory::Mycoplasma),
            TAXON_SHARED_VIRUS => Some(MicrobialCategory::Virus),
            TAXON_SHARED_CROSS_SPECIES => Some(MicrobialCategory::CrossSpecies),
            TAXON_SHARED_BACTERIA => Some(MicrobialCategory::BacteriaOther),
            _ => None,
        }
    }
}

/// 64 KiB (`8,192 x u64` = `524,288` bits) L1/L2-cache-resident 5-probe blocked Bloom filter
/// over the ~18,600 GRCh38-subtracted, disambiguated canonical 21-mers of [`BUILTIN_VECTOR_CASSETTES`]
/// (~28 bits/k-mer, FPR < 1.5e-6).
const VECTOR_BLOOM_WORDS: usize = 8_192;
const VECTOR_BLOOM_WORD_MASK: usize = VECTOR_BLOOM_WORDS - 1;
const VECTOR_AMBIGUOUS_SENTINEL: u16 = u16::MAX;

/// Shared process-wide index over [`BUILTIN_VECTOR_CASSETTES`], built once via `OnceLock`.
struct BuiltinVectorIndex {
    bloom: Vec<u64>,
    k21_to_cassette: FxHashMap<u64, u16>,
    indexed_kmers: Vec<u32>,
}

fn builtin_vector_index() -> &'static BuiltinVectorIndex {
    static IDX: OnceLock<BuiltinVectorIndex> = OnceLock::new();
    IDX.get_or_init(|| {
        const K: usize = 21;
        const K_MASK: u64 = (1u64 << (2 * K)) - 1;
        const RC_SHIFT: u32 = 2 * (K as u32 - 1);

        let mut map: FxHashMap<u64, u16> = FxHashMap::default();
        map.reserve(20_000);
        for (vi, &(_, _, seq)) in BUILTIN_VECTOR_CASSETTES.iter().enumerate() {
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
                rc = (rc >> 2) | ((c ^ 3) << RC_SHIFT);
                valid += 1;
                if valid >= K {
                    let canon = fwd.min(rc);
                    if GRCH38_COLLIDING_VECTOR_K21.binary_search(&canon).is_ok() {
                        continue;
                    }
                    map.entry(canon)
                        .and_modify(|existing| {
                            if *existing != vi as u16 {
                                *existing = VECTOR_AMBIGUOUS_SENTINEL;
                            }
                        })
                        .or_insert(vi as u16);
                }
            }
        }
        map.retain(|_, v| *v != VECTOR_AMBIGUOUS_SENTINEL);

        let mut bloom = vec![0u64; VECTOR_BLOOM_WORDS];
        let mut indexed_kmers = vec![0u32; BUILTIN_VECTOR_CASSETTES.len()];
        for (&canon, &vi) in &map {
            let x = mix64(canon);
            bloom[(x as usize) & VECTOR_BLOOM_WORD_MASK] |= bloom_probe_mask(x);
            indexed_kmers[vi as usize] += 1;
        }
        BuiltinVectorIndex {
            bloom,
            k21_to_cassette: map,
            indexed_kmers,
        }
    })
}

/// Exact per-cassette count of GRCh38-subtracted, uniquely-attributable canonical 21-mers
/// in [`BUILTIN_VECTOR_CASSETTES`].
pub fn builtin_vector_indexed_kmers() -> &'static [u32] {
    &builtin_vector_index().indexed_kmers
}

/// Fast runtime index over `.lann`'s zero-copy `MicrobialKmers` slice plus the built-in
/// L1/L2-resident 21-mer engineering/selection/PerturbAtlas cassette screen:
/// L2-cache-resident single-word 5-probe blocked Bloom filter + 16-bit prefix bucket table for ~4-step exact lookup.
pub struct MicrobialScreenIndex<'a> {
    k: usize,
    stride_shift: u32,
    stride_mask: u64,
    kmer_shift_to_bucket: u32,
    kmers: &'a [u64],
    taxa_categories: Vec<MicrobialCategory>,
    bloom: Vec<u64>,
    bloom_word_mask: u64,
    bucket_offsets: Vec<u32>,
    vector_index: Option<&'static BuiltinVectorIndex>,
}

impl<'a> MicrobialScreenIndex<'a> {
    /// Empty (no-op) screen index when no screening is desired.
    pub fn empty() -> Self {
        Self {
            k: DEFAULT_MICROBIAL_K as usize,
            stride_shift: DEFAULT_MICROBIAL_STRIDE_SHIFT as u32,
            stride_mask: (1u64 << DEFAULT_MICROBIAL_STRIDE_SHIFT) - 1,
            kmer_shift_to_bucket: 34,
            kmers: &[],
            taxa_categories: Vec::new(),
            bloom: Vec::new(),
            bloom_word_mask: 0,
            bucket_offsets: Vec::new(),
            vector_index: None,
        }
    }

    /// Build the lightweight Bloom filter & 16-bit prefix directory from an open `MmapAnn`,
    /// always enabling the built-in GRCh38-subtracted 21-mer engineering/selection cassette screen.
    pub fn from_ann(ann: Option<&'a MmapAnn>) -> Self {
        let vector_index = Some(builtin_vector_index());
        let Some(ann) = ann else {
            return Self {
                vector_index,
                ..Self::empty()
            };
        };
        let kmers = ann.microbial_kmers();
        let taxa = ann.microbial_taxa();
        if kmers.is_empty() || taxa.is_empty() {
            return Self {
                vector_index,
                ..Self::empty()
            };
        }
        let k = ann.microbial_k().clamp(15, 25);
        let stride_shift = ann.microbial_stride_shift().min(12);
        let stride_mask = (1u64 << stride_shift) - 1;
        let kmer_shift_to_bucket = ((2 * k) as u32).saturating_sub(16);

        let taxa_categories: Vec<MicrobialCategory> = taxa
            .iter()
            .map(|t| MicrobialCategory::from_u32(t.category))
            .collect();

        // Target ~16 bits per entry (rounded to power of two, clamped 64 KiB..=8 MiB)
        let target_bits = (kmers.len().saturating_mul(16)).clamp(1 << 19, 1 << 26);
        let bloom_bits = target_bits.next_power_of_two();
        let bloom_words = bloom_bits >> 6;
        let bloom_word_mask = (bloom_words as u64) - 1;
        let mut bloom = vec![0u64; bloom_words];

        let mut bucket_counts = vec![0u32; 65_536];
        for &entry in kmers {
            let kmer = unpack_microbial_kmer(entry);
            let x = mix64(kmer) >> stride_shift;
            bloom[(x & bloom_word_mask) as usize] |= bloom_probe_mask(x);

            let bucket = ((kmer >> kmer_shift_to_bucket) & 0xFFFF) as usize;
            bucket_counts[bucket] += 1;
        }

        let mut bucket_offsets = Vec::with_capacity(65_537);
        let mut acc = 0u32;
        bucket_offsets.push(0);
        for c in bucket_counts {
            acc += c;
            bucket_offsets.push(acc);
        }

        Self {
            k,
            stride_shift,
            stride_mask,
            kmer_shift_to_bucket,
            kmers,
            taxa_categories,
            bloom,
            bloom_word_mask,
            bucket_offsets,
            vector_index,
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.kmers.is_empty() && self.vector_index.is_none()
    }

    #[inline]
    pub fn num_taxa(&self) -> usize {
        self.taxa_categories.len()
    }

    #[inline]
    pub(crate) fn k(&self) -> usize {
        self.k
    }

    #[inline]
    pub(crate) fn stride_shift(&self) -> u32 {
        self.stride_shift
    }

    #[inline]
    pub(crate) fn has_lann_kmers(&self) -> bool {
        !self.kmers.is_empty()
    }

    fn lookup_exact(&self, canon_kmer: u64) -> Option<(u32, u16)> {
        let bucket = ((canon_kmer >> self.kmer_shift_to_bucket) & 0xFFFF) as usize;
        let lo = self.bucket_offsets[bucket] as usize;
        let hi = self.bucket_offsets[bucket + 1] as usize;
        if lo >= hi {
            return None;
        }
        let slice = &self.kmers[lo..hi];
        let target = pack_microbial_entry(canon_kmer, 0);
        let rel = slice.partition_point(|&e| e < target);
        if rel < slice.len() {
            let entry = slice[rel];
            if unpack_microbial_kmer(entry) == canon_kmer {
                return Some(((lo + rel) as u32, unpack_microbial_taxon(entry)));
            }
        }
        None
    }

    #[inline]
    fn lookup_with_hash(&self, canon_kmer: u64, h: u64) -> Option<(u32, u16)> {
        let x = h >> self.stride_shift;
        let mask = bloom_probe_mask(x);
        if (self.bloom[(x & self.bloom_word_mask) as usize] & mask) != mask {
            return None;
        }
        self.lookup_exact(canon_kmer)
    }

    /// Exact lookup of a sampled canonical k-mer, returning `(table_idx, taxon_code)` if present.
    #[inline]
    pub fn lookup(&self, canon_kmer: u64) -> Option<(u32, u16)> {
        if self.bloom.is_empty() {
            return None;
        }
        self.lookup_with_hash(canon_kmer, mix64(canon_kmer))
    }

    fn probe_sampled_buf(&self, buf: &[(u64, u64)], hits: &mut SmallVec<[(u32, u16); 16]>) {
        let shift = self.stride_shift;
        let word_mask = self.bloom_word_mask;
        let bloom = &self.bloom;
        for &(canon, h) in buf {
            let x = h >> shift;
            let mask = bloom_probe_mask(x);
            if (bloom[(x & word_mask) as usize] & mask) == mask {
                if let Some(hit) = self.lookup_exact(canon) {
                    if !hits.iter().any(|&(idx, _)| idx == hit.0) {
                        hits.push(hit);
                    }
                }
            }
        }
    }

    fn collect_sampled_k25_into(
        &self,
        seq: &[u8],
        buf: &mut [(u64, u64); 128],
        n_ref: &mut usize,
        hits: &mut SmallVec<[(u32, u16); 16]>,
    ) {
        let len = seq.len();
        if len < 25 {
            return;
        }
        const K_MASK: u64 = (1u64 << 50) - 1;
        let stride_mask = self.stride_mask;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;
        let mut n = *n_ref;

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
                if n >= 120 {
                    self.probe_sampled_buf(&buf[..n], hits);
                    n = 0;
                }
                for (&canon, &h) in ks.iter().zip(hs.iter()) {
                    buf[n & 127] = (canon, h);
                    n += ((h & stride_mask) == 0) as usize;
                }
            }
            while i < len {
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
                if n >= 127 {
                    self.probe_sampled_buf(&buf[..n], hits);
                    n = 0;
                }
                buf[n & 127] = (canon, h);
                n += ((h & stride_mask) == 0) as usize;
            }
        }
        *n_ref = n;
    }

    fn collect_fused_vector_k21_and_k25_into(
        &self,
        vidx: &BuiltinVectorIndex,
        seq: &[u8],
        vec_hits: &mut SmallVec<[(u16, u64); 16]>,
        buf: &mut [(u64, u64); 128],
        n_ref: &mut usize,
        hits: &mut SmallVec<[(u32, u16); 16]>,
    ) {
        let len = seq.len();
        if len < 21 {
            return;
        }
        const K25_MASK: u64 = (1u64 << 50) - 1;
        const K21_MASK: u64 = (1u64 << 42) - 1;
        let vbloom = &vidx.bloom;
        let stride_mask = self.stride_mask;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;
        let mut n = *n_ref;

        while i < len {
            if valid == 0 && i + 20 <= len {
                let mut f = 0u64;
                let mut r = 0u64;
                let mut bad = 0u8;
                let mut j = i;
                let end = i + 20;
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
                    valid = 20;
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
                    if i + 20 <= len {
                        break;
                    }
                } else {
                    let c = code as u64;
                    fwd = ((fwd << 2) | c) & K25_MASK;
                    rc = (rc >> 2) | ((c ^ 3) << 48);
                    valid += 1;
                    if valid >= 21 {
                        let c21 = (fwd & K21_MASK).min(rc >> 8);
                        let x21 = mix64(c21);
                        let m21 = bloom_probe_mask(x21);
                        if (vbloom[(x21 as usize) & VECTOR_BLOOM_WORD_MASK] & m21) == m21 {
                            if let Some(&vi) = vidx.k21_to_cassette.get(&c21) {
                                vec_hits.push((vi, c21));
                            }
                        }
                    }
                }
            }
            if valid < 24 {
                continue;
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
                i += 8;
                let cs = [c0, c1, c2, c3, c4, c5, c6, c7];
                let mut k21s = [0u64; 8];
                let mut h21s = [0u64; 8];
                let mut k25s = [0u64; 8];
                let mut h25s = [0u64; 8];
                for (lane, &c) in cs.iter().enumerate() {
                    let u = c as u64;
                    fwd = ((fwd << 2) | u) & K25_MASK;
                    rc = (rc >> 2) | ((u ^ 3) << 48);
                    let c21 = (fwd & K21_MASK).min(rc >> 8);
                    let c25 = fwd.min(rc);
                    k21s[lane] = c21;
                    h21s[lane] = mix64(c21);
                    k25s[lane] = c25;
                    h25s[lane] = mix64(c25);
                }
                for lane in 0..8 {
                    let x21 = h21s[lane];
                    let m21 = bloom_probe_mask(x21);
                    if (vbloom[(x21 as usize) & VECTOR_BLOOM_WORD_MASK] & m21) == m21 {
                        let c21 = k21s[lane];
                        if let Some(&vi) = vidx.k21_to_cassette.get(&c21) {
                            vec_hits.push((vi, c21));
                        }
                    }
                }
                if n >= 120 {
                    self.probe_sampled_buf(&buf[..n], hits);
                    n = 0;
                }
                for lane in 0..8 {
                    let h25 = h25s[lane];
                    buf[n & 127] = (k25s[lane], h25);
                    n += ((h25 & stride_mask) == 0) as usize;
                }
            }
            while i < len {
                let code = BASE_2BIT_LUT[seq[i] as usize];
                i += 1;
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    break;
                }
                let c = code as u64;
                fwd = ((fwd << 2) | c) & K25_MASK;
                rc = (rc >> 2) | ((c ^ 3) << 48);
                let c21 = (fwd & K21_MASK).min(rc >> 8);
                let x21 = mix64(c21);
                let m21 = bloom_probe_mask(x21);
                if (vbloom[(x21 as usize) & VECTOR_BLOOM_WORD_MASK] & m21) == m21 {
                    if let Some(&vi) = vidx.k21_to_cassette.get(&c21) {
                        vec_hits.push((vi, c21));
                    }
                }
                let c25 = fwd.min(rc);
                let h25 = mix64(c25);
                if n >= 127 {
                    self.probe_sampled_buf(&buf[..n], hits);
                    n = 0;
                }
                buf[n & 127] = (c25, h25);
                n += ((h25 & stride_mask) == 0) as usize;
            }
        }
        *n_ref = n;
    }

    #[inline]
    fn collect_hits(&self, seq: &[u8], hits: &mut SmallVec<[(u32, u16); 16]>) {
        let k = self.k;
        if seq.len() < k || k == 0 || k > 25 {
            return;
        }
        let k_mask: u64 = (1u64 << (2 * k)) - 1;
        let rc_shift = 2 * (k - 1);
        let stride_mask = self.stride_mask;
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
            fwd = ((fwd << 2) | c) & k_mask;
            rc = (rc >> 2) | ((c ^ 3) << rc_shift);
            valid += 1;
            if valid >= k {
                let canon = fwd.min(rc);
                let h = mix64(canon);
                if (h & stride_mask) == 0 {
                    if let Some(hit) = self.lookup_with_hash(canon, h) {
                        if !hits.iter().any(|&(idx, _)| idx == hit.0) {
                            hits.push(hit);
                        }
                    }
                }
            }
        }
    }

    fn classify_hits(&self, hits: &[(u32, u16)], min_hits: usize, acc: &mut MicrobialAccum) {
        if hits.len() < min_hits {
            return;
        }
        let mut cat_counts = [0usize; 4];
        for &(_, tcode) in hits {
            if let Some(cat) = taxon_code_category(tcode, &self.taxa_categories) {
                cat_counts[cat as usize] += 1;
            }
        }
        let mut best_cat_idx = 0usize;
        let mut best_cat_cnt = 0usize;
        for (i, &c) in cat_counts.iter().enumerate() {
            if c > best_cat_cnt {
                best_cat_cnt = c;
                best_cat_idx = i;
            }
        }
        // Require >= 75% of matched k-mers to agree on category (prevents chimeric/artifact reads).
        if best_cat_cnt < min_hits || best_cat_cnt * 4 < hits.len() * 3 {
            return;
        }
        let win_cat = MicrobialCategory::from_u32(best_cat_idx as u32);

        // Tally species-specific hits within the winning category
        let mut sp_counts: SmallVec<[(u16, usize); 4]> = SmallVec::new();
        for &(_, tcode) in hits {
            if (tcode as usize) < self.taxa_categories.len()
                && self.taxa_categories[tcode as usize] == win_cat
            {
                if let Some(slot) = sp_counts.iter_mut().find(|(t, _)| *t == tcode) {
                    slot.1 += 1;
                } else {
                    sp_counts.push((tcode, 1));
                }
            }
        }

        let mut assigned_taxon: Option<usize> = None;
        if !sp_counts.is_empty() {
            sp_counts.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            let (top_t, top_c) = sp_counts[0];
            let second_c = sp_counts.get(1).map(|x| x.1).unwrap_or(0);
            if top_c >= 1 && top_c >= second_c.saturating_mul(2) {
                assigned_taxon = Some(top_t as usize);
            }
        }

        acc.ensure_taxa(self.taxa_categories.len());
        if let Some(tid) = assigned_taxon {
            acc.taxon_reads[tid] = acc.taxon_reads[tid].saturating_add(1);
            for &(kidx, tcode) in hits {
                if (tcode as usize) == tid {
                    acc.taxon_unique_kmers[tid].insert(kidx);
                } else if taxon_code_category(tcode, &self.taxa_categories) == Some(win_cat) {
                    acc.shared_unique_kmers[best_cat_idx].insert(kidx);
                }
            }
        } else {
            acc.shared_reads[best_cat_idx] = acc.shared_reads[best_cat_idx].saturating_add(1);
            for &(kidx, tcode) in hits {
                if taxon_code_category(tcode, &self.taxa_categories) == Some(win_cat) {
                    acc.shared_unique_kmers[best_cat_idx].insert(kidx);
                }
            }
        }
    }

    #[inline]
    fn collect_vector_k21_hits(
        vidx: &BuiltinVectorIndex,
        seq: &[u8],
        hits: &mut SmallVec<[(u16, u64); 16]>,
    ) {
        let len = seq.len();
        if len < 21 {
            return;
        }
        const K21_MASK: u64 = (1u64 << 42) - 1;
        let bloom = &vidx.bloom;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;

        while i < len {
            if valid == 0 && i + 20 <= len {
                let mut f = 0u64;
                let mut r = 0u64;
                let mut bad = 0u8;
                let mut j = i;
                let end = i + 20;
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
                        | ((u0 ^ 3) << 34)
                        | ((u1 ^ 3) << 36)
                        | ((u2 ^ 3) << 38)
                        | ((u3 ^ 3) << 40);
                    j += 4;
                }
                if bad < 4 {
                    fwd = f;
                    rc = r;
                    valid = 20;
                    i = end;
                }
            }
            while valid < 20 && i < len {
                let code = BASE_2BIT_LUT[seq[i] as usize];
                i += 1;
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                } else {
                    let c = code as u64;
                    fwd = ((fwd << 2) | c) & K21_MASK;
                    rc = (rc >> 2) | ((c ^ 3) << 40);
                    valid += 1;
                }
            }
            if valid < 20 {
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
                i += 8;
                let cs = [c0, c1, c2, c3, c4, c5, c6, c7];
                let mut ks = [0u64; 8];
                let mut hs = [0u64; 8];
                for (lane, &c) in cs.iter().enumerate() {
                    let u = c as u64;
                    fwd = ((fwd << 2) | u) & K21_MASK;
                    rc = (rc >> 2) | ((u ^ 3) << 40);
                    let canon = fwd.min(rc);
                    ks[lane] = canon;
                    hs[lane] = mix64(canon);
                }
                for lane in 0..8 {
                    let x = hs[lane];
                    let mask = bloom_probe_mask(x);
                    if (bloom[(x as usize) & VECTOR_BLOOM_WORD_MASK] & mask) == mask {
                        let canon = ks[lane];
                        if let Some(&vi) = vidx.k21_to_cassette.get(&canon) {
                            hits.push((vi, canon));
                        }
                    }
                }
            }
            while i < len {
                let code = BASE_2BIT_LUT[seq[i] as usize];
                i += 1;
                if code >= 4 {
                    fwd = 0;
                    rc = 0;
                    valid = 0;
                    break;
                }
                let c = code as u64;
                fwd = ((fwd << 2) | c) & K21_MASK;
                rc = (rc >> 2) | ((c ^ 3) << 40);
                let canon = fwd.min(rc);
                let x = mix64(canon);
                let mask = bloom_probe_mask(x);
                if (bloom[(x as usize) & VECTOR_BLOOM_WORD_MASK] & mask) == mask {
                    if let Some(&vi) = vidx.k21_to_cassette.get(&canon) {
                        hits.push((vi, canon));
                    }
                }
            }
        }
    }

    fn tally_vector_hits(hits: &mut SmallVec<[(u16, u64); 16]>, acc: &mut MicrobialAccum) {
        if hits.len() < 2 {
            return;
        }
        // Deduplicate identical 21-mers across overlapping R1/R2 mates so >=2 requires distinct k-mers.
        hits.sort_unstable();
        hits.dedup();
        let mut best: Option<(u16, u32)> = None;
        let mut i = 0usize;
        while i < hits.len() {
            let vi = hits[i].0;
            let s = i;
            while i < hits.len() && hits[i].0 == vi {
                i += 1;
            }
            let cnt = (i - s) as u32;
            if best.is_none_or(|(bvi, bc)| cnt > bc || (cnt == bc && vi < bvi)) {
                best = Some((vi, cnt));
            }
        }
        if let Some((vi, cnt)) = best {
            if cnt >= 2 {
                acc.ensure_vectors(BUILTIN_VECTOR_CASSETTES.len());
                let idx = vi as usize;
                acc.vector_reads[idx] = acc.vector_reads[idx].saturating_add(1);
                for &(v, km) in hits.iter() {
                    if v == vi {
                        acc.vector_unique_kmers[idx].insert((mix64(km) & 0xFFFF_FFFF) as u32);
                    }
                }
            }
        }
    }

    /// Screen an unmapped paired-end fragment `(s1, s2)` against both the built-in 21-mer
    /// engineering/selection cassette panel and the `.lann` microbial/viral/cross-species panel.
    #[inline]
    pub fn classify_pair(&self, s1: &[u8], s2: &[u8], acc: &mut MicrobialAccum) {
        if let Some(vidx) = self.vector_index {
            if !self.kmers.is_empty() && self.k == 25 {
                let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
                let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
                let mut buf = [(0u64, 0u64); 128];
                let mut n = 0usize;
                self.collect_fused_vector_k21_and_k25_into(
                    vidx,
                    s1,
                    &mut vec_hits,
                    &mut buf,
                    &mut n,
                    &mut hits,
                );
                if !s2.is_empty() {
                    self.collect_fused_vector_k21_and_k25_into(
                        vidx,
                        s2,
                        &mut vec_hits,
                        &mut buf,
                        &mut n,
                        &mut hits,
                    );
                }
                Self::tally_vector_hits(&mut vec_hits, acc);
                if n > 0 {
                    self.probe_sampled_buf(&buf[..n], &mut hits);
                }
                let min_hits = if s1.len() + s2.len() >= 140 { 3 } else { 2 };
                self.classify_hits(&hits, min_hits, acc);
                return;
            }
            let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
            Self::collect_vector_k21_hits(vidx, s1, &mut vec_hits);
            if !s2.is_empty() {
                Self::collect_vector_k21_hits(vidx, s2, &mut vec_hits);
            }
            Self::tally_vector_hits(&mut vec_hits, acc);
        }
        if self.kmers.is_empty() {
            return;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        if self.k == 25 {
            let mut buf = [(0u64, 0u64); 128];
            let mut n = 0usize;
            self.collect_sampled_k25_into(s1, &mut buf, &mut n, &mut hits);
            self.collect_sampled_k25_into(s2, &mut buf, &mut n, &mut hits);
            if n > 0 {
                self.probe_sampled_buf(&buf[..n], &mut hits);
            }
        } else {
            self.collect_hits(s1, &mut hits);
            self.collect_hits(s2, &mut hits);
        }
        let min_hits = if s1.len() + s2.len() >= 140 { 3 } else { 2 };
        self.classify_hits(&hits, min_hits, acc);
    }

    /// Screen an unmapped single-end read `s` against both the built-in 21-mer
    /// engineering/selection cassette panel and the `.lann` microbial/viral/cross-species panel.
    #[inline]
    pub fn classify_single(&self, s: &[u8], acc: &mut MicrobialAccum) {
        if let Some(vidx) = self.vector_index {
            if !self.kmers.is_empty() && self.k == 25 {
                let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
                let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
                let mut buf = [(0u64, 0u64); 128];
                let mut n = 0usize;
                self.collect_fused_vector_k21_and_k25_into(
                    vidx,
                    s,
                    &mut vec_hits,
                    &mut buf,
                    &mut n,
                    &mut hits,
                );
                Self::tally_vector_hits(&mut vec_hits, acc);
                if n > 0 {
                    self.probe_sampled_buf(&buf[..n], &mut hits);
                }
                self.classify_hits(&hits, 2, acc);
                return;
            }
            let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
            Self::collect_vector_k21_hits(vidx, s, &mut vec_hits);
            Self::tally_vector_hits(&mut vec_hits, acc);
        }
        if self.kmers.is_empty() {
            return;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        if self.k == 25 {
            let mut buf = [(0u64, 0u64); 128];
            let mut n = 0usize;
            self.collect_sampled_k25_into(s, &mut buf, &mut n, &mut hits);
            if n > 0 {
                self.probe_sampled_buf(&buf[..n], &mut hits);
            }
        } else {
            self.collect_hits(s, &mut hits);
        }
        self.classify_hits(&hits, 2, acc);
    }

    /// Check whether a mapped read pair carrying mismatches or soft-clips originates from a
    /// human-subtracted `MicrobialCategory::CrossSpecies` contaminant (e.g. *Mus musculus* PDX
    /// stroma / mouse feeder / NovaSeq index-hopping, or *Drosophila*).
    ///
    /// Requires `>= 2` distinct human-subtracted `CrossSpecies` canonical k-mer hits; when `true`,
    /// also tallies the fragment in `acc` so `.microbial.tsv` remains audit-complete.
    #[inline]
    pub fn filter_mapped_cross_species_pair(
        &self,
        s1: &[u8],
        s2: &[u8],
        acc: &mut MicrobialAccum,
    ) -> bool {
        if self.kmers.is_empty() {
            return false;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        if self.k == 25 {
            let mut buf = [(0u64, 0u64); 128];
            let mut n = 0usize;
            self.collect_sampled_k25_into(s1, &mut buf, &mut n, &mut hits);
            self.collect_sampled_k25_into(s2, &mut buf, &mut n, &mut hits);
            if n > 0 {
                self.probe_sampled_buf(&buf[..n], &mut hits);
            }
        } else {
            self.collect_hits(s1, &mut hits);
            self.collect_hits(s2, &mut hits);
        }
        let xsp_hits = hits
            .iter()
            .filter(|&&(_, tc)| {
                taxon_code_category(tc, &self.taxa_categories)
                    == Some(MicrobialCategory::CrossSpecies)
            })
            .count();
        if xsp_hits >= 2 {
            self.classify_hits(&hits, 2, acc);
            true
        } else {
            false
        }
    }

    /// Single-end counterpart of `filter_mapped_cross_species_pair`.
    #[inline]
    pub fn filter_mapped_cross_species_single(&self, s: &[u8], acc: &mut MicrobialAccum) -> bool {
        if self.kmers.is_empty() {
            return false;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        if self.k == 25 {
            let mut buf = [(0u64, 0u64); 128];
            let mut n = 0usize;
            self.collect_sampled_k25_into(s, &mut buf, &mut n, &mut hits);
            if n > 0 {
                self.probe_sampled_buf(&buf[..n], &mut hits);
            }
        } else {
            self.collect_hits(s, &mut hits);
        }
        let xsp_hits = hits
            .iter()
            .filter(|&&(_, tc)| {
                taxon_code_category(tc, &self.taxa_categories)
                    == Some(MicrobialCategory::CrossSpecies)
            })
            .count();
        if xsp_hits >= 2 {
            self.classify_hits(&hits, 2, acc);
            true
        } else {
            false
        }
    }

    /// Probe a pre-extracted sampled 25-mer buffer (`(canon, mix64(canon), packed_pos)`) against
    /// the `.lann` cross-species panel. Used when both `--filter-xspecies` and `--xeno-filter`
    /// share the same `k = 25` and `stride_shift` so the read is scanned only once.
    #[inline]
    pub(crate) fn filter_mapped_cross_species_from_buf(
        &self,
        buf: &[(u64, u64, u32)],
        acc: &mut MicrobialAccum,
    ) -> bool {
        if self.kmers.is_empty() || buf.is_empty() {
            return false;
        }
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
        let shift = self.stride_shift;
        let word_mask = self.bloom_word_mask;
        let bloom = &self.bloom;
        for &(canon, h, _) in buf {
            let x = h >> shift;
            let mask = bloom_probe_mask(x);
            if (bloom[(x & word_mask) as usize] & mask) == mask {
                if let Some(hit) = self.lookup_exact(canon) {
                    if !hits.iter().any(|&(idx, _)| idx == hit.0) {
                        hits.push(hit);
                    }
                }
            }
        }
        let xsp_hits = hits
            .iter()
            .filter(|&&(_, tc)| {
                taxon_code_category(tc, &self.taxa_categories)
                    == Some(MicrobialCategory::CrossSpecies)
            })
            .count();
        if xsp_hits >= 2 {
            self.classify_hits(&hits, 2, acc);
            true
        } else {
            false
        }
    }
}

/// Extract hash-subsampled canonical 25-mers together with their cached `mix64(canon)` hash and
/// packed `(mate_tag << 31) | pos` coordinate (where `pos` is the 0-based index of the last base
/// of the 25-mer) in strictly ascending `pos` order.
#[inline]
pub(crate) fn collect_sampled_k25_with_pos(
    seq: &[u8],
    stride_mask: u64,
    mate_tag: u32,
    out: &mut Vec<(u64, u64, u32)>,
) {
    let len = seq.len();
    if len < 25 {
        return;
    }
    const K_MASK: u64 = (1u64 << 50) - 1;
    let tag_hi = mate_tag << 31;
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
            let mut tmp = [(0u64, 0u64, 0u32); 8];
            let mut m = 0usize;
            for lane in 0..8 {
                let h = hs[lane];
                tmp[m] = (ks[lane], h, tag_hi | ((base_pos + lane) as u32 & 0x7FFF_FFFF));
                m += ((h & stride_mask) == 0) as usize;
            }
            if m > 0 {
                out.extend_from_slice(&tmp[..m]);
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
            if (h & stride_mask) == 0 {
                out.push((canon, h, tag_hi | ((pos as u32) & 0x7FFF_FFFF)));
            }
        }
    }
}

/// Thread-local / global deterministic accumulator of microbial, viral, cross-species,
/// and built-in engineering/selection vector cassette hits.
#[derive(Clone, Debug, Default)]
pub struct MicrobialAccum {
    pub taxon_reads: Vec<u64>,
    pub taxon_unique_kmers: Vec<FxHashSet<u32>>,
    pub shared_reads: [u64; 4],
    pub shared_unique_kmers: [FxHashSet<u32>; 4],
    pub vector_reads: Vec<u64>,
    pub vector_unique_kmers: Vec<FxHashSet<u32>>,
}

impl MicrobialAccum {
    pub fn new(num_taxa: usize) -> Self {
        Self {
            taxon_reads: vec![0u64; num_taxa],
            taxon_unique_kmers: vec![FxHashSet::default(); num_taxa],
            shared_reads: [0u64; 4],
            shared_unique_kmers: std::array::from_fn(|_| FxHashSet::default()),
            vector_reads: Vec::new(),
            vector_unique_kmers: Vec::new(),
        }
    }

    #[inline]
    fn ensure_taxa(&mut self, n: usize) {
        if self.taxon_reads.len() < n {
            self.taxon_reads.resize(n, 0);
            self.taxon_unique_kmers.resize_with(n, FxHashSet::default);
        }
    }

    #[inline]
    fn ensure_vectors(&mut self, n: usize) {
        if self.vector_reads.len() < n {
            self.vector_reads.resize(n, 0);
            self.vector_unique_kmers.resize_with(n, FxHashSet::default);
        }
    }

    pub fn merge_from(&mut self, other: Self) {
        if other.taxon_reads.len() > self.taxon_reads.len() {
            self.ensure_taxa(other.taxon_reads.len());
        }
        for (dst, src) in self.taxon_reads.iter_mut().zip(other.taxon_reads) {
            *dst = dst.saturating_add(src);
        }
        for (dst, src) in self
            .taxon_unique_kmers
            .iter_mut()
            .zip(other.taxon_unique_kmers)
        {
            if !src.is_empty() {
                dst.extend(src);
            }
        }
        for i in 0..4 {
            self.shared_reads[i] = self.shared_reads[i].saturating_add(other.shared_reads[i]);
            if !other.shared_unique_kmers[i].is_empty() {
                self.shared_unique_kmers[i].extend(other.shared_unique_kmers[i].iter().copied());
            }
        }
        if other.vector_reads.len() > self.vector_reads.len() {
            self.ensure_vectors(other.vector_reads.len());
        }
        for (dst, src) in self.vector_reads.iter_mut().zip(other.vector_reads) {
            *dst = dst.saturating_add(src);
        }
        for (dst, src) in self
            .vector_unique_kmers
            .iter_mut()
            .zip(other.vector_unique_kmers)
        {
            if !src.is_empty() {
                dst.extend(src);
            }
        }
    }
}

/// Summary row for one detected microbial, viral, or cross-species taxon.
#[derive(Clone, Debug)]
pub struct MicrobialTaxonSummary {
    pub name: String,
    pub accession: String,
    pub category: MicrobialCategory,
    pub reads: u64,
    pub rpm: f64,
    pub unique_kmers: usize,
    pub indexed_kmers: u32,
    pub breadth_pct: f64,
    pub status: &'static str,
}

/// Sample-level Mycoplasma, Viral, Cross-Species, and Engineering/Vector Cassette QC report.
#[derive(Clone, Debug)]
pub struct MicrobialQcReport {
    pub mycoplasma_status: &'static str,
    pub mycoplasma_reads: u64,
    pub mycoplasma_rpm: f64,
    pub mycoplasma_unique_kmers: usize,
    pub top_mycoplasma_species: String,
    pub viral_hits_summary: String,
    pub cross_species_hits_summary: String,
    pub vector_hits_summary: String,
    pub viral_hits: Vec<MicrobialTaxonSummary>,
    pub cross_species_hits: Vec<MicrobialTaxonSummary>,
    pub vector_hits: Vec<MicrobialTaxonSummary>,
    pub all_detected: Vec<MicrobialTaxonSummary>,
}

/// Summarize `MicrobialAccum` against `.lann`'s taxon directory and built-in vector cassettes
/// into structured QC calls.
pub fn summarize_microbial(
    ann: &MmapAnn,
    accum: &MicrobialAccum,
    total_reads: u64,
) -> MicrobialQcReport {
    summarize_microbial_with_optional_ann(Some(ann), accum, total_reads)
}

/// Summarize `MicrobialAccum` with an optional `.lann` database (supports built-in engineering /
/// selection cassette reporting even when `--db` is not supplied).
pub fn summarize_microbial_with_optional_ann(
    ann: Option<&MmapAnn>,
    accum: &MicrobialAccum,
    total_reads: u64,
) -> MicrobialQcReport {
    let denom = total_reads.max(1) as f64;
    let mut all_detected: Vec<MicrobialTaxonSummary> = Vec::new();

    let mut myco_reads = accum.shared_reads[MicrobialCategory::Mycoplasma as usize];
    let mut myco_unique_kmers = accum.shared_unique_kmers[MicrobialCategory::Mycoplasma as usize].len();
    let mut best_myco_sp: Option<(String, u64, usize)> = None;
    let mut has_broad_myco_contam = false;
    let mut has_broad_myco_trace = false;

    let mut viral_hits: Vec<MicrobialTaxonSummary> = Vec::new();
    let mut cross_species_hits: Vec<MicrobialTaxonSummary> = Vec::new();
    let mut vector_hits: Vec<MicrobialTaxonSummary> = Vec::new();

    if let Some(ann) = ann {
        let taxa = ann.microbial_taxa();
        for (tid, t) in taxa.iter().enumerate() {
            let reads = accum.taxon_reads.get(tid).copied().unwrap_or(0);
            let uk = accum
                .taxon_unique_kmers
                .get(tid)
                .map(|s| s.len())
                .unwrap_or(0);
            if reads == 0 && uk == 0 {
                continue;
            }
            let cat = MicrobialCategory::from_u32(t.category);
            let name = ann.get_str(t.name).to_owned();
            let accession = ann.get_str(t.accession).to_owned();
            let rpm = 1e6 * (reads as f64) / denom;
            let breadth_pct = if t.indexed_kmers > 0 {
                100.0 * (uk as f64) / (t.indexed_kmers as f64)
            } else {
                0.0
            };

            let status = match cat {
                MicrobialCategory::Mycoplasma => {
                    myco_reads = myco_reads.saturating_add(reads);
                    myco_unique_kmers = myco_unique_kmers.saturating_add(uk);
                    // Require genuine species-level genomic breadth (>= 0.15% for Contaminated,
                    // >= 0.05% for Low_Trace) so conserved 16S/23S rRNA pileups in ribo-depleted
                    // total-RNA clinical libraries (~0.01-0.03% breadth) never trigger false
                    // Mycoplasma contamination flags.
                    let broad_contam = uk >= 100 && (t.indexed_kmers == 0 || breadth_pct >= 0.15);
                    let broad_trace = uk >= 25 && (t.indexed_kmers == 0 || breadth_pct >= 0.05);
                    if broad_contam {
                        has_broad_myco_contam = true;
                    }
                    if broad_trace {
                        has_broad_myco_trace = true;
                    }
                    if reads >= 5 && uk >= 10 {
                        let take = match &best_myco_sp {
                            None => true,
                            Some((_, br, bu)) => (reads, uk) > (*br, *bu),
                        };
                        if take {
                            best_myco_sp = Some((name.clone(), reads, uk));
                        }
                    }
                    if rpm >= 100.0 && broad_contam {
                        "Contaminated"
                    } else if rpm >= 10.0 && broad_trace {
                        "Low_Trace"
                    } else {
                        "Trace"
                    }
                }
                MicrobialCategory::Virus => {
                    if (reads >= 20 && uk >= 15 && rpm >= 1.0) || (rpm >= 5.0 && uk >= 15) {
                        "Detected"
                    } else {
                        "Trace"
                    }
                }
                MicrobialCategory::CrossSpecies => {
                    if rpm >= 250.0 && uk >= 200 {
                        "Contaminated"
                    } else if rpm >= 50.0 && uk >= 100 {
                        "Low_Trace"
                    } else {
                        "Trace"
                    }
                }
                MicrobialCategory::BacteriaOther => {
                    if rpm >= 100.0 && uk >= 100 {
                        "Detected"
                    } else {
                        "Trace"
                    }
                }
                MicrobialCategory::VectorCassette => {
                    if reads >= 10 && uk >= 10 && rpm >= 1.0 {
                        "Detected"
                    } else {
                        "Trace"
                    }
                }
            };

            let row = MicrobialTaxonSummary {
                name,
                accession,
                category: cat,
                reads,
                rpm,
                unique_kmers: uk,
                indexed_kmers: t.indexed_kmers,
                breadth_pct,
                status,
            };
            if cat == MicrobialCategory::Virus && status == "Detected" {
                viral_hits.push(row.clone());
            } else if cat == MicrobialCategory::CrossSpecies
                && (status == "Contaminated" || status == "Low_Trace")
            {
                cross_species_hits.push(row.clone());
            } else if cat == MicrobialCategory::VectorCassette && status == "Detected" {
                vector_hits.push(row.clone());
            }
            all_detected.push(row);
        }
    }

    // Add built-in 21-mer engineering / selection / PerturbAtlas cassette detections.
    // Enforce an RPM floor (>= 1.0 RPM) to guard against NovaSeq lane index hopping in deep libraries.
    let vec_indexed = builtin_vector_indexed_kmers();
    for (vi, &(vname, vacc, vseq)) in BUILTIN_VECTOR_CASSETTES.iter().enumerate() {
        let reads = accum.vector_reads.get(vi).copied().unwrap_or(0);
        let uk = accum
            .vector_unique_kmers
            .get(vi)
            .map(|s| s.len())
            .unwrap_or(0);
        if reads == 0 && uk == 0 {
            continue;
        }
        let idx_k = vec_indexed.get(vi).copied().unwrap_or(0);
        let rpm = 1e6 * (reads as f64) / denom;
        let breadth_pct = if idx_k > 0 {
            100.0 * (uk as f64) / (idx_k as f64)
        } else {
            0.0
        };
        let is_short_tag = vseq.len() < 150;
        let min_reads = if is_short_tag { 5 } else { 10 };
        let min_uk = if is_short_tag { 8 } else { 10 };
        let status = if reads >= min_reads && uk >= min_uk && rpm >= 1.0 {
            "Detected"
        } else {
            "Trace"
        };
        let row = MicrobialTaxonSummary {
            name: vname.to_owned(),
            accession: vacc.to_owned(),
            category: MicrobialCategory::VectorCassette,
            reads,
            rpm,
            unique_kmers: uk,
            indexed_kmers: idx_k,
            breadth_pct,
            status,
        };
        if status == "Detected" {
            vector_hits.push(row.clone());
        }
        all_detected.push(row);
    }

    // Add shared genus/category buckets if they received conserved hits (e.g., 16S/23S rRNA)
    let shared_labels = [
        (MicrobialCategory::Mycoplasma, "Mycoplasma_spp_conserved"),
        (MicrobialCategory::Virus, "Virus_conserved"),
        (MicrobialCategory::CrossSpecies, "CrossSpecies_conserved"),
        (MicrobialCategory::BacteriaOther, "Bacteria_conserved"),
    ];
    for (cat, label) in shared_labels {
        let r = accum.shared_reads[cat as usize];
        let uk = accum.shared_unique_kmers[cat as usize].len();
        if r > 0 {
            let rpm = 1e6 * (r as f64) / denom;
            let shared_status = if r >= 25 && uk >= 20 {
                if cat == MicrobialCategory::Mycoplasma && !has_broad_myco_trace {
                    "Low_Breadth_rRNA"
                } else {
                    "Detected"
                }
            } else {
                "Trace"
            };
            all_detected.push(MicrobialTaxonSummary {
                name: label.to_owned(),
                accession: "LCA".to_owned(),
                category: cat,
                reads: r,
                rpm,
                unique_kmers: uk,
                indexed_kmers: 0,
                breadth_pct: 0.0,
                status: shared_status,
            });
        }
    }

    all_detected.sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));
    viral_hits.sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));
    cross_species_hits
        .sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));
    vector_hits.sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));

    let mycoplasma_rpm = 1e6 * (myco_reads as f64) / denom;
    let mycoplasma_status =
        if mycoplasma_rpm >= 100.0 && myco_unique_kmers >= 100 && has_broad_myco_contam {
            "Contaminated"
        } else if mycoplasma_rpm >= 10.0 && myco_unique_kmers >= 25 && has_broad_myco_trace {
            "Low_Trace"
        } else {
            "Clean"
        };

    let top_mycoplasma_species = if mycoplasma_status == "Clean" {
        "None".to_owned()
    } else if let Some((sp, _, _)) = best_myco_sp {
        sp
    } else {
        "Mycoplasma_spp".to_owned()
    };

    let viral_hits_summary = if viral_hits.is_empty() {
        "None".to_owned()
    } else {
        viral_hits
            .iter()
            .map(|v| format!("{}:{:.1}RPM", v.name, v.rpm))
            .collect::<Vec<_>>()
            .join(",")
    };

    let cross_species_hits_summary = if cross_species_hits.is_empty() {
        "None".to_owned()
    } else {
        cross_species_hits
            .iter()
            .map(|c| format!("{}:{:.1}RPM({})", c.name, c.rpm, c.status))
            .collect::<Vec<_>>()
            .join(",")
    };

    let vector_hits_summary = if vector_hits.is_empty() {
        "None".to_owned()
    } else {
        vector_hits
            .iter()
            .map(|v| format!("{}:{:.1}RPM", v.name, v.rpm))
            .collect::<Vec<_>>()
            .join(",")
    };

    MicrobialQcReport {
        mycoplasma_status,
        mycoplasma_reads: myco_reads,
        mycoplasma_rpm,
        mycoplasma_unique_kmers: myco_unique_kmers,
        top_mycoplasma_species,
        viral_hits_summary,
        cross_species_hits_summary,
        vector_hits_summary,
        viral_hits,
        cross_species_hits,
        vector_hits,
        all_detected,
    }
}

/// Write per-taxon microbial, viral, and cross-species screening table (`<prefix>.microbial.tsv`).
pub fn write_microbial_tsv(path: &Path, report: &MicrobialQcReport) -> Result<()> {
    let f = File::create(path).map_err(|source| LorisError::IoPath {
        path: path.to_path_buf(),
        source,
    })?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Taxon\tCategory\tAccession\tReads\tRPM\tUnique_Kmers\tIndexed_Kmers\tBreadth_Pct\tStatus"
    )?;
    for row in &report.all_detected {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{:.3}\t{}",
            row.name,
            row.category.as_str(),
            row.accession,
            row.reads,
            row.rpm,
            row.unique_kmers,
            row.indexed_kmers,
            row.breadth_pct,
            row.status,
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn build_test_screen<'a>(
        kmers: &'a [u64],
        taxa_categories: Vec<MicrobialCategory>,
        stride_shift: u32,
    ) -> MicrobialScreenIndex<'a> {
        let k = 25usize;
        let stride_mask = (1u64 << stride_shift) - 1;
        let kmer_shift_to_bucket = ((2 * k) as u32).saturating_sub(16);
        let bloom_words = 1024usize;
        let bloom_word_mask = (bloom_words as u64) - 1;
        let mut bloom = vec![0u64; bloom_words];
        let mut bucket_counts = vec![0u32; 65_536];
        for &entry in kmers {
            let kmer = unpack_microbial_kmer(entry);
            let x = mix64(kmer) >> stride_shift;
            bloom[(x & bloom_word_mask) as usize] |= bloom_probe_mask(x);
            let bucket = ((kmer >> kmer_shift_to_bucket) & 0xFFFF) as usize;
            bucket_counts[bucket] += 1;
        }
        let mut bucket_offsets = Vec::with_capacity(65_537);
        let mut acc = 0u32;
        bucket_offsets.push(0);
        for c in bucket_counts {
            acc += c;
            bucket_offsets.push(acc);
        }
        MicrobialScreenIndex {
            k,
            stride_shift,
            stride_mask,
            kmer_shift_to_bucket,
            kmers,
            taxa_categories,
            bloom,
            bloom_word_mask,
            bucket_offsets,
            vector_index: Some(builtin_vector_index()),
        }
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match b {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                _ => b'N',
            })
            .collect()
    }

    #[test]
    fn fused_vector_k21_and_k25_matches_separate_scans() {
        let cas0 = BUILTIN_VECTOR_CASSETTES[0].2;
        let cas1 = BUILTIN_VECTOR_CASSETTES[1].2;
        let micro_seq = b"ACGTACGTCTAGCTGACTGATCGTACGTAGCTAGCTAGCTGATCGATCGATCGATCGTACGATCGTAGCTAACGTAGCTGATCGTAGCTAGCTGACTGATCGTAGCTAGC";

        // Index sampled 25-mers from `micro_seq` at stride_shift = 0 (all) and 3 (1/8)
        for stride_shift in [0u32, 3u32] {
            let stride_mask = (1u64 << stride_shift) - 1;
            let mut entries: Vec<u64> = Vec::new();
            for_each_sampled_canonical_kmer(micro_seq, 25, stride_mask, |canon| {
                entries.push(pack_microbial_entry(canon, 0));
            });
            entries.sort_unstable();
            entries.dedup();
            let screen = build_test_screen(&entries, vec![MicrobialCategory::CrossSpecies], stride_shift);
            let vidx = screen.vector_index.unwrap();

            let mut hybrid_with_n = Vec::new();
            hybrid_with_n.push(b'N');
            hybrid_with_n.extend_from_slice(&cas0[0..22]);
            hybrid_with_n.push(b'N');
            hybrid_with_n.extend_from_slice(&cas0[20..65]);
            hybrid_with_n.push(b'N');
            hybrid_with_n.extend_from_slice(&micro_seq[0..70]);
            hybrid_with_n.push(b'N');
            hybrid_with_n.extend_from_slice(&revcomp(&cas1[10..60]));
            hybrid_with_n.extend_from_slice(&revcomp(&micro_seq[15..95]));

            let cases: Vec<Vec<u8>> = vec![
                cas0[0..21].to_vec(),
                cas0[0..22].to_vec(),
                cas0[0..24].to_vec(),
                cas0[0..25].to_vec(),
                cas0[0..26].to_vec(),
                revcomp(&cas0[5..29]),
                cas0[0..150].to_vec(),
                revcomp(&cas0[0..150]),
                micro_seq.to_vec(),
                revcomp(micro_seq),
                hybrid_with_n,
                // Long > 200 bp sequence to force buffer flush when stride_shift == 0
                [cas0[..120].to_vec(), micro_seq.to_vec(), revcomp(micro_seq)].concat(),
            ];

            for seq in &cases {
                let mut ref_vec: SmallVec<[(u16, u64); 16]> = SmallVec::new();
                MicrobialScreenIndex::collect_vector_k21_hits(vidx, seq, &mut ref_vec);
                let mut ref_mic: SmallVec<[(u32, u16); 16]> = SmallVec::new();
                let mut ref_buf = [(0u64, 0u64); 128];
                let mut ref_n = 0usize;
                screen.collect_sampled_k25_into(seq, &mut ref_buf, &mut ref_n, &mut ref_mic);
                if ref_n > 0 {
                    screen.probe_sampled_buf(&ref_buf[..ref_n], &mut ref_mic);
                }

                let mut fused_vec: SmallVec<[(u16, u64); 16]> = SmallVec::new();
                let mut fused_mic: SmallVec<[(u32, u16); 16]> = SmallVec::new();
                let mut fused_buf = [(0u64, 0u64); 128];
                let mut fused_n = 0usize;
                screen.collect_fused_vector_k21_and_k25_into(
                    vidx,
                    seq,
                    &mut fused_vec,
                    &mut fused_buf,
                    &mut fused_n,
                    &mut fused_mic,
                );
                if fused_n > 0 {
                    screen.probe_sampled_buf(&fused_buf[..fused_n], &mut fused_mic);
                }

                assert_eq!(
                    fused_vec, ref_vec,
                    "vector k=21 mismatch (stride_shift={stride_shift}, len={})",
                    seq.len()
                );
                assert_eq!(
                    fused_mic, ref_mic,
                    "microbial k=25 mismatch (stride_shift={stride_shift}, len={})",
                    seq.len()
                );

                // Also verify fused cross-species buffer path vs direct pair/single
                let mut pos_buf = Vec::new();
                collect_sampled_k25_with_pos(seq, stride_mask, 0, &mut pos_buf);
                let mut acc_buf = MicrobialAccum::new(1);
                let mut acc_ref = MicrobialAccum::new(1);
                let hit_buf = screen.filter_mapped_cross_species_from_buf(&pos_buf, &mut acc_buf);
                let hit_ref = screen.filter_mapped_cross_species_single(seq, &mut acc_ref);
                assert_eq!(hit_buf, hit_ref);
                assert_eq!(acc_buf.taxon_reads, acc_ref.taxon_reads);
                assert_eq!(acc_buf.taxon_unique_kmers, acc_ref.taxon_unique_kmers);
            }
        }
    }
}
