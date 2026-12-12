//! Deterministic synthetic RNA-seq genome, variant, indel, pseudogene, and cell-line
//! mixture simulator for unit tests, regression tests, and freeze-before-test calibration.

use crate::lann::format::{complement_base, CellLineGenotype};
use std::io::Write;
use std::path::Path;

/// Simple deterministic xorshift64* PRNG (zero external RNG dependencies, 100% reproducible).
#[derive(Clone, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 { 0x9E37_79B9_7F4A_7C15 } else { seed },
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % bound
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Generate a random A/C/G/T DNA sequence of length `len`.
    pub fn random_dna(&mut self, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..len).map(|_| BASES[self.next_usize(4)]).collect()
    }
}

/// Reverse-complement an uppercase ASCII DNA slice.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

/// A synthetic transcript (concatenated exons in 5'->3' sense order) for generating reads.
#[derive(Clone, Debug)]
pub struct SimTranscript {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Apply a point substitution (`0-based` offset in transcript `seq`) and return a mutated copy.
pub fn apply_snv(tx_seq: &[u8], pos0: usize, alt_base: u8) -> Vec<u8> {
    let mut out = tx_seq.to_vec();
    out[pos0] = alt_base;
    out
}

/// Apply a deletion (`[pos0 .. pos0 + del_len)`) in transcript `seq` and return a mutated copy.
pub fn apply_deletion(tx_seq: &[u8], pos0: usize, del_len: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(tx_seq.len().saturating_sub(del_len));
    out.extend_from_slice(&tx_seq[..pos0]);
    out.extend_from_slice(&tx_seq[(pos0 + del_len).min(tx_seq.len())..]);
    out
}

/// Apply an insertion before `pos0` in transcript `seq` and return a mutated copy.
pub fn apply_insertion(tx_seq: &[u8], pos0: usize, ins: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(tx_seq.len() + ins.len());
    out.extend_from_slice(&tx_seq[..pos0]);
    out.extend_from_slice(ins);
    out.extend_from_slice(&tx_seq[pos0..]);
    out
}

/// Owned `(seq, qual)` read record produced by the synthetic simulator.
pub type SimRead = (Vec<u8>, Vec<u8>);

/// Simulate paired-end reads (FR: R1 sense, R2 reverse-complement; or RF: R1 RC, R2 sense)
/// from `tx_seq` with uniform fragment start, fixed/jittered fragment length, and Phred quality `qual_byte`.
#[allow(clippy::too_many_arguments)]
pub fn simulate_pe_reads(
    rng: &mut Rng64,
    tx_seq: &[u8],
    n_pairs: usize,
    read_len: usize,
    frag_len_min: usize,
    frag_len_max: usize,
    reverse_stranded_rf: bool,
    err_rate: f64,
    qual_byte: u8,
) -> (Vec<SimRead>, Vec<SimRead>) {
    let mut r1s = Vec::with_capacity(n_pairs);
    let mut r2s = Vec::with_capacity(n_pairs);
    if tx_seq.len() < read_len {
        return (r1s, r2s);
    }
    let f_min = frag_len_min.max(read_len).min(tx_seq.len());
    let f_max = frag_len_max.max(f_min).min(tx_seq.len());
    let qual = vec![qual_byte; read_len];

    for _ in 0..n_pairs {
        let flen = f_min + rng.next_usize(f_max - f_min + 1);
        let max_start = tx_seq.len() - flen;
        let start = rng.next_usize(max_start + 1);
        let frag = &tx_seq[start..start + flen];

        let mut fwd = frag[..read_len].to_vec();
        let mut rev = revcomp(&frag[flen - read_len..]);
        if err_rate > 0.0 {
            inject_errors(rng, &mut fwd, err_rate);
            inject_errors(rng, &mut rev, err_rate);
        }
        if reverse_stranded_rf {
            r1s.push((rev, qual.clone()));
            r2s.push((fwd, qual.clone()));
        } else {
            r1s.push((fwd, qual.clone()));
            r2s.push((rev, qual.clone()));
        }
    }
    (r1s, r2s)
}

fn inject_errors(rng: &mut Rng64, seq: &mut [u8], err_rate: f64) {
    const BASES: [u8; 4] = *b"ACGT";
    for b in seq.iter_mut() {
        if rng.next_f64() < err_rate {
            let mut nb = BASES[rng.next_usize(4)];
            while nb == *b {
                nb = BASES[rng.next_usize(4)];
            }
            *b = nb;
        }
    }
}

/// Write a slice of `(seq, qual)` pairs to a plain FASTQ file.
pub fn write_fastq(path: &Path, reads: &[(Vec<u8>, Vec<u8>)], prefix: &str) -> std::io::Result<()> {
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    for (i, (seq, qual)) in reads.iter().enumerate() {
        writeln!(f, "@{prefix}_{i}")?;
        f.write_all(seq)?;
        writeln!(f)?;
        writeln!(f, "+")?;
        f.write_all(qual)?;
        writeln!(f)?;
    }
    f.flush()
}

/// Simulate allele read counts `(ref_count, alt_count)` for a 2-cell-line mixture
/// `(1 - alpha) * line_a + alpha * line_b` at a single SNP with optional LOH/ASE dropout
/// (`het_alt_frac` in `[0.0, 1.0]`, default `0.5`) and sequencing error `err_rate`.
pub fn simulate_mixture_snp_counts(
    rng: &mut Rng64,
    gt_a: CellLineGenotype,
    gt_b: CellLineGenotype,
    alpha: f64,
    depth: u32,
    het_alt_frac: f64,
    err_rate: f64,
) -> (u32, u32) {
    let gt_to_p = |gt: CellLineGenotype| -> f64 {
        match gt {
            CellLineGenotype::HomRef => 0.0,
            CellLineGenotype::Het => het_alt_frac,
            CellLineGenotype::HomAlt => 1.0,
            CellLineGenotype::Missing => 0.5,
        }
    };
    let p_true = (1.0 - alpha) * gt_to_p(gt_a) + alpha * gt_to_p(gt_b);
    let p_obs = p_true * (1.0 - err_rate) + (1.0 - p_true) * (err_rate / 3.0);
    let mut alt = 0u32;
    for _ in 0..depth {
        if rng.next_f64() < p_obs {
            alt += 1;
        }
    }
    (depth - alt, alt)
}
