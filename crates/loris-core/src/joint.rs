//! Single-pass joint Loris + Langur `quant` + optional novel-SJ/PAS discovery engine.
//!
//! Aligns every read (or read pair) **once** against the shared `.lidx v2` splice graph using
//! `langur-core`'s Part A/B single-pass hooks (`record_*_outcome_into_shard`,
//! `finish_quant_from_counts`, `observe_*_outcome_for_discover`, `resolve_single_pass_discover`),
//! supporting both paired-end (`-1`/`-2` or `--interleaved -1 -` from `sracha`) and single-end
//! (`-1 -` or files) streams while keeping Peak #2 post-pass memory cleanly separated.

use crate::align_filter::DecoyNodeMask;
use crate::error::{LorisError, Result};
use crate::io::{PairedQualFastqReader, QualFastqChunk, QualFastqReader};
use crate::microbial::MicrobialScreenIndex;
use crate::pileup::{
    finalize_deferred_profile, probe_strand_paired, probe_strand_single,
    process_paired_chunk_with_joint, process_single_chunk_with_joint,
    run_single_pass_profile_compact_deferred, ChunkAccum, CompactAlleleObsMap, GeneDepthStore,
    JointDiscoverPairedCtx, JointDiscoverSingleCtx, JointQuantChunkCtx, PendingPostPass,
    ProfileConfig, ProfileResult, ShardedGlobalAccum, TrackedSiteIndex, WorkerState,
};
use langur_core::align::{AlignConfig, AlignScratch, StrandMode};
use langur_core::discover::{
    build_discover_paired_align_cfgs, build_discover_single_align_cfg,
    resolve_single_pass_discover, write_discovered_pas_bed, write_discovered_sj_tsv,
    DiscoverConfig, DiscoverSummary, DiscoveredJunction, DiscoveredPasSite,
    SinglePassDiscoverCollector, SinglePassDiscoverWorker,
};
use langur_core::index::MmapIndex;
use langur_core::io::{
    finish_quant_from_counts, probe_strand_and_adapters_paired, probe_strand_and_adapters_single,
    QuantConfig, QuantSummary,
};
use langur_core::quant::{build_apa_index, ApaIndex, QuantShard, SampleCounts};
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::sync::{mpsc, Arc, Mutex};
use std::time::Instant;

const AUTO_PROBE_LIMIT: usize = 50_000;

/// Single-pass novel splice-junction and de novo PAS sidecar discovery options (no `.lidx` rebuild).
#[derive(Clone, Debug)]
pub struct JointDiscoverOptions {
    /// Reference genome FASTA (`.fa`, ideally with companion `.fai`) for Pass-2 resolution.
    pub genome_fasta: PathBuf,
    /// Optional output path for discovered novel splice junctions (`.tsv`).
    pub sj_out: Option<PathBuf>,
    /// Optional output path for discovered de novo poly(A) cleavage sites (`.bed`).
    pub pas_out: Option<PathBuf>,
    /// Langur discovery configuration (`min_reads`, `discover_pas`, etc.).
    pub config: DiscoverConfig,
}

/// Optional Langur outputs to piggyback onto Loris's single alignment pass.
#[derive(Clone, Debug, Default)]
pub struct JointOptions {
    /// Optional Langur `quant` configuration (emits `.psi.gz`, `.gene.tpm.gz`, `.isoform.tpm.gz`,
    /// `.jnc.gz`, `.map.gz`, plus `.apa.gz` when `apa.enabled && apa.pas_bed.is_some()`).
    pub quant: Option<QuantConfig>,
    /// Optional single-pass novel splice-junction / de novo PAS sidecar discovery.
    pub discover: Option<JointDiscoverOptions>,
}

struct PendingQuantState {
    sample_counts: SampleCounts,
    locked_primer: Option<Arc<Vec<f64>>>,
    apa_idx: Option<ApaIndex>,
    active_cfg: QuantConfig,
    is_paired: bool,
    align_secs: f64,
}

struct PendingDiscoverState {
    collector: SinglePassDiscoverCollector,
    genome_fasta: PathBuf,
    sj_out: Option<PathBuf>,
    pas_out: Option<PathBuf>,
    active_cfg: DiscoverConfig,
}

/// Output tuple returned by [`PendingJointOutputs::finish_discover`].
pub type JointDiscoverResult = (
    Vec<DiscoveredJunction>,
    Vec<DiscoveredPasSite>,
    DiscoverSummary,
);

/// Deferred post-pass handle for Langur `quant` and/or single-pass `discover` outputs.
///
/// Finalize and drop Loris's `ProfileResult` / `PendingPostPass` *before* calling
/// [`Self::finish_quant`] and [`Self::finish_discover`] so Peak #2 memory never overlaps.
#[derive(Default)]
pub struct PendingJointOutputs {
    quant: Option<PendingQuantState>,
    discover: Option<PendingDiscoverState>,
}

impl PendingJointOutputs {
    pub fn has_quant(&self) -> bool {
        self.quant.is_some()
    }

    pub fn has_discover(&self) -> bool {
        self.discover.is_some()
    }

    /// Consume the accumulated `SampleCounts`, run Langur Stage-1 VBEM + Stage-2 streaming PSI/APA
    /// + QC + parallel-gzip writers, and free all `quant` memory before returning.
    pub fn finish_quant(&mut self, idx: &MmapIndex) -> Result<Option<QuantSummary>> {
        let Some(state) = self.quant.take() else {
            return Ok(None);
        };
        let summary = finish_quant_from_counts(
            idx,
            state.sample_counts,
            state.locked_primer,
            state.apa_idx.as_ref(),
            &state.active_cfg,
            state.is_paired,
            state.align_secs,
        )?;
        Ok(Some(summary))
    }

    /// Consume the Pass-1 clip/PAS collector, resolve canonical novel junctions & PAS via `.fai`,
    /// and write configured sidecar files (`sj_out` / `pas_out`).
    pub fn finish_discover(&mut self, idx: &MmapIndex) -> Result<Option<JointDiscoverResult>> {
        let Some(state) = self.discover.take() else {
            return Ok(None);
        };
        let (jncs, pas, summary) =
            resolve_single_pass_discover(idx, state.collector, &state.genome_fasta, &state.active_cfg)?;
        if let Some(ref sj_path) = state.sj_out {
            if let Some(parent) = sj_path.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent).map_err(|source| LorisError::IoPath {
                        path: parent.to_path_buf(),
                        source,
                    })?;
                }
            }
            write_discovered_sj_tsv(sj_path, &jncs)?;
        }
        if let Some(ref pas_path) = state.pas_out {
            if let Some(parent) = pas_path.parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent).map_err(|source| LorisError::IoPath {
                        path: parent.to_path_buf(),
                        source,
                    })?;
                }
            }
            write_discovered_pas_bed(pas_path, &pas)?;
        }
        Ok(Some((jncs, pas, summary)))
    }
}

struct JointWorkerSlot {
    ws: WorkerState,
    disc: Option<(AlignScratch, SinglePassDiscoverWorker)>,
}

/// Left-aligned pairwise binary reduction matching Langur's `WaveTree` merge order exactly.
fn reduce_wave_shards(mut shards: Vec<QuantShard>) -> Option<QuantShard> {
    if shards.is_empty() {
        return None;
    }
    while shards.len() > 1 {
        let mut next = Vec::with_capacity(shards.len().div_ceil(2));
        let mut it = shards.into_iter();
        while let Some(mut left) = it.next() {
            if let Some(right) = it.next() {
                left.merge_from(right);
            }
            next.push(left);
        }
        shards = next;
    }
    shards.pop()
}

/// Run Loris profiling together with optional Langur `quant` and/or single-pass novel-SJ/PAS
/// discovery in one shared alignment pass (supporting both PE and SE, including stdin pipes).
pub fn run_single_pass_joint_compact_deferred(
    idx: &MmapIndex,
    decoy_mask: &DecoyNodeMask,
    tracked: &TrackedSiteIndex,
    microbial: Option<&MicrobialScreenIndex<'_>>,
    cfg: &ProfileConfig,
    joint: &JointOptions,
) -> Result<(
    ProfileResult<CompactAlleleObsMap>,
    PendingPostPass,
    PendingJointOutputs,
)> {
    if joint.quant.is_none() && joint.discover.is_none() {
        let (profile, pending) =
            run_single_pass_profile_compact_deferred(idx, decoy_mask, tracked, microbial, cfg)?;
        return Ok((profile, pending, PendingJointOutputs::default()));
    }

    let t0 = Instant::now();
    if cfg.interleaved && cfg.r2.is_some() {
        return Err(LorisError::InvalidParam(
            "cannot combine --interleaved with --r2".into(),
        ));
    }
    if cfg.r1 == Path::new("-") && cfg.r2.as_deref() == Some(Path::new("-")) {
        return Err(LorisError::InvalidParam(
            "cannot read both --r1 and --r2 from stdin ('-'); use --interleaved -1 - instead"
                .into(),
        ));
    }

    let mut active_quant = joint.quant.clone();
    let apa_idx: Option<ApaIndex> = if let Some(ref qcfg) = active_quant {
        if qcfg.apa.enabled && qcfg.apa.pas_bed.is_some() {
            Some(build_apa_index(idx, &qcfg.apa)?)
        } else {
            None
        }
    } else {
        None
    };

    let mut active_disc = joint.discover.clone();
    if let Some(ref mut dopt) = active_disc {
        if dopt.pas_out.is_some() {
            dopt.config.discover_pas = true;
        }
        dopt.config.validate()?;
    }

    let depths = GeneDepthStore::new(idx);
    let num_microbial_taxa = microbial.map(|m| m.num_taxa()).unwrap_or(0);
    let mut align_cfg = cfg.align.clone();
    if let Some(ref qcfg) = active_quant {
        align_cfg.allow_circ = qcfg.align.allow_circ;
        align_cfg.adapter_rescue = qcfg.align.adapter_rescue;
        align_cfg.pair_is_rc = qcfg.align.pair_is_rc;
        if align_cfg.strand_mode == StrandMode::Auto && qcfg.align.strand_mode != StrandMode::Auto {
            align_cfg.strand_mode = qcfg.align.strand_mode;
        }
    } else {
        align_cfg.allow_circ = false;
    }

    let is_paired = cfg.r2.is_some() || cfg.interleaved;
    let n_threads = rayon::current_num_threads().max(1);
    let (chunk_size, chunks_per_wave) = if let Some(ref qcfg) = active_quant {
        (qcfg.chunk_size.max(1), qcfg.chunks_per_wave.max(1))
    } else {
        (cfg.chunk_size.max(256), (n_threads * 2).max(4))
    };

    let sharded = (n_threads > 1)
        .then(|| ShardedGlobalAccum::new(tracked.num_fp_snps, num_microbial_taxa));
    let sharded_ref = sharded.as_ref();

    let mut sample_counts = active_quant
        .as_ref()
        .map(|_| SampleCounts::with_index_capacity(idx));
    let mut locked_primer: Option<Arc<Vec<f64>>> = None;

    let disc_collector = if let Some(ref dopt) = active_disc {
        Some(SinglePassDiscoverCollector::new(idx, &dopt.config)?)
    } else {
        None
    };

    let num_slots = if n_threads > 1 { n_threads + 1 } else { 1 };
    let t_align0 = Instant::now();

    let worker_accs: Vec<ChunkAccum> = if is_paired {
        let mut reader = if cfg.interleaved {
            PairedQualFastqReader::open_interleaved(&cfg.r1, cfg.force_gz)?
        } else {
            PairedQualFastqReader::open(
                &cfg.r1,
                cfg.r2.as_deref().expect("paired mode has r2"),
                cfg.force_gz,
            )?
        };
        let make_chunk = || {
            (
                QualFastqChunk::with_capacity(chunk_size),
                QualFastqChunk::with_capacity(chunk_size),
            )
        };

        // Buffer Wave 0 so Auto-strand & adapter probing works identically on stdin/pipes.
        let mut wave0: Vec<(QualFastqChunk, QualFastqChunk)> = Vec::with_capacity(chunks_per_wave);
        let mut eof_reached = false;
        while wave0.len() < chunks_per_wave {
            let mut pair = make_chunk();
            reader.fill_chunks(&mut pair.0, &mut pair.1, chunk_size)?;
            if pair.0.is_empty() {
                eof_reached = true;
                break;
            }
            wave0.push(pair);
        }

        if wave0.is_empty() {
            if align_cfg.strand_mode == StrandMode::Auto {
                align_cfg.strand_mode = StrandMode::Unstranded;
            }
            if let Some(ref mut qcfg) = active_quant {
                qcfg.align.strand_mode = align_cfg.strand_mode;
            }
            Vec::new()
        } else {
            // Probe strand + 3' adapters once on Wave 0.
            if let Some(ref mut qcfg) = active_quant {
                let total_wave0: usize = wave0.iter().map(|(c1, _)| c1.len()).sum();
                let mut pair_slices: Vec<(&[u8], &[u8])> = Vec::with_capacity(total_wave0);
                for (c1, c2) in &wave0 {
                    for i in 0..c1.len() {
                        pair_slices.push((c1.seq(i), c2.seq(i)));
                    }
                }
                qcfg.align.strand_mode = align_cfg.strand_mode;
                let (resolved_strand, resolved_prof) =
                    probe_strand_and_adapters_paired(idx, &pair_slices, qcfg, AUTO_PROBE_LIMIT);
                qcfg.align.strand_mode = resolved_strand;
                qcfg.align.adapter_profile = resolved_prof.clone();
                align_cfg.strand_mode = resolved_strand;
                align_cfg.adapter_profile = resolved_prof;
            } else if align_cfg.strand_mode == StrandMode::Auto {
                align_cfg.strand_mode = probe_strand_paired(idx, &wave0, &align_cfg);
            }

            let disc_cfgs: Option<(AlignConfig, AlignConfig)> =
                if let Some(ref mut dopt) = active_disc {
                    dopt.config.strand_mode = align_cfg.strand_mode;
                    dopt.config.pair_is_rc = align_cfg.pair_is_rc;
                    Some(build_discover_paired_align_cfgs(
                        align_cfg.strand_mode,
                        &dopt.config,
                    ))
                } else {
                    None
                };

            let slots: Vec<Mutex<JointWorkerSlot>> = (0..num_slots)
                .map(|_| {
                    let disc = disc_collector.as_ref().zip(disc_cfgs.as_ref()).map(
                        |(col, (c1, _))| (AlignScratch::new(c1), col.new_worker()),
                    );
                    Mutex::new(JointWorkerSlot {
                        ws: WorkerState::new(&align_cfg, tracked.num_fp_snps, num_microbial_taxa),
                        disc,
                    })
                })
                .collect();

            let run_wave = |wave: &[(QualFastqChunk, QualFastqChunk)],
                            pw_ref: Option<&[f64]>|
             -> Vec<QuantShard> {
                let qcfg_ref = active_quant.as_ref();
                let apa_ref = apa_idx.as_ref();
                let dopt_ref = active_disc.as_ref();
                let dcfgs_ref = disc_cfgs.as_ref();
                let dcol_ref = disc_collector.as_ref();
                let align_cfg_ref = &align_cfg;

                let chunk_shards: Vec<Option<QuantShard>> = wave
                    .par_iter()
                    .map(|(c1, c2)| {
                        let slot_idx = if num_slots == 1 {
                            0
                        } else {
                            rayon::current_thread_index().unwrap_or(num_slots - 1) % num_slots
                        };
                        let mut guard = slots[slot_idx].lock().unwrap();
                        let JointWorkerSlot { ws, disc } = &mut *guard;

                        let mut qctx = qcfg_ref.map(|qc| JointQuantChunkCtx {
                            cfg: qc,
                            locked_primer: pw_ref,
                            apa_idx: apa_ref,
                            shard: QuantShard::with_chunk_hint(
                                pw_ref.is_some() || !qc.bias_correct,
                                c1.len(),
                            ),
                        });
                        let mut dctx = match (dopt_ref, dcfgs_ref, disc.as_mut()) {
                            (Some(dopt), Some((dc1, dc2)), Some((dscratch, dworker))) => {
                                Some(JointDiscoverPairedCtx {
                                    cfg: &dopt.config,
                                    align_cfg1: dc1,
                                    align_cfg2: dc2,
                                    scratch: dscratch,
                                    worker: dworker,
                                })
                            }
                            _ => None,
                        };

                        process_paired_chunk_with_joint(
                            idx,
                            decoy_mask,
                            tracked,
                            &depths,
                            microbial,
                            align_cfg_ref,
                            cfg,
                            c1,
                            c2,
                            ws,
                            qctx.as_mut(),
                            dctx.as_mut(),
                        );

                        if let Some(sh) = sharded_ref {
                            sh.maybe_flush_worker(ws, slot_idx);
                        }
                        if let (Some(col), Some((_, dworker))) = (dcol_ref, disc.as_mut()) {
                            dworker.maybe_flush_into(col);
                        }
                        qctx.map(|q| q.shard)
                    })
                    .collect();
                chunk_shards.into_iter().flatten().collect()
            };

            if eof_reached {
                let w0_shards = run_wave(&wave0, None);
                if let (Some(sc), Some(qcfg)) = (sample_counts.as_mut(), active_quant.as_ref()) {
                    if let Some(wave_shard) = reduce_wave_shards(w0_shards) {
                        sc.merge_shard(wave_shard);
                    }
                    if qcfg.bias_correct && locked_primer.is_none() {
                        locked_primer = sc.lock_primer_weights();
                    }
                }
            } else {
                // Overlap FASTQ reading/decompression AND `QuantShard` wave merging with Rayon alignment.
                let chan_cap = chunks_per_wave + 2;
                let (filled_tx, filled_rx) =
                    mpsc::sync_channel::<Result<(QualFastqChunk, QualFastqChunk)>>(chan_cap);
                let (free_tx, free_rx) =
                    mpsc::sync_channel::<(QualFastqChunk, QualFastqChunk)>(chan_cap + chunks_per_wave);
                for _ in 0..chan_cap {
                    let _ = free_tx.send(make_chunk());
                }

                let need_wave0_lock = active_quant
                    .as_ref()
                    .is_some_and(|qc| qc.bias_correct);

                let stream_res: Result<()> = std::thread::scope(|scope| {
                    let producer = scope.spawn(move || {
                        while let Ok(mut pair) = free_rx.recv() {
                            match reader.fill_chunks(&mut pair.0, &mut pair.1, chunk_size) {
                                Ok(()) => {
                                    if pair.0.is_empty() {
                                        break;
                                    }
                                    if filled_tx.send(Ok(pair)).is_err() {
                                        break;
                                    }
                                }
                                Err(e) => {
                                    let _ = filled_tx.send(Err(e));
                                    break;
                                }
                            }
                        }
                    });

                    // Wave 0 runs first; when `--bias-correct` is on, merge Wave 0 synchronously
                    // to lock deterministic primer weights before launching the async merger thread.
                    let mut w0_shards = Some(run_wave(&wave0, None));
                    for pair in wave0.drain(..) {
                        let _ = free_tx.try_send(pair);
                    }
                    if need_wave0_lock {
                        if let Some(sc) = sample_counts.as_mut() {
                            if let Some(wave_shard) =
                                w0_shards.take().and_then(reduce_wave_shards)
                            {
                                sc.merge_shard(wave_shard);
                            }
                            locked_primer = sc.lock_primer_weights();
                        }
                    }

                    // Background merger thread owns `SampleCounts` for Waves 1..N (and Wave 0 when
                    // `!bias_correct`), overlapping `reduce_wave_shards + merge_shard` with alignment.
                    let (merge_tx, merger_handle) = if let Some(mut sc) = sample_counts.take() {
                        let (mtx, mrx) = mpsc::sync_channel::<Vec<QuantShard>>(1);
                        let handle = scope.spawn(move || {
                            while let Ok(shards) = mrx.recv() {
                                if let Some(wave_shard) = reduce_wave_shards(shards) {
                                    sc.merge_shard(wave_shard);
                                }
                            }
                            sc
                        });
                        if let Some(shards0) = w0_shards.take() {
                            if !shards0.is_empty() {
                                let _ = mtx.send(shards0);
                            }
                        }
                        (Some(mtx), Some(handle))
                    } else {
                        (None, None)
                    };

                    let pw_ref = locked_primer.as_deref().map(Vec::as_slice);
                    let mut wave_buf = Vec::with_capacity(chunks_per_wave);
                    let mut err_out: Option<LorisError> = None;
                    loop {
                        wave_buf.clear();
                        while wave_buf.len() < chunks_per_wave {
                            match filled_rx.recv() {
                                Ok(Ok(pair)) => wave_buf.push(pair),
                                Ok(Err(e)) => {
                                    err_out = Some(e);
                                    break;
                                }
                                Err(_) => break,
                            }
                        }
                        if err_out.is_some() || wave_buf.is_empty() {
                            break;
                        }
                        let shards = run_wave(&wave_buf, pw_ref);
                        for pair in wave_buf.drain(..) {
                            let _ = free_tx.try_send(pair);
                        }
                        if let Some(ref mtx) = merge_tx {
                            let _ = mtx.send(shards);
                        }
                    }

                    drop(merge_tx);
                    drop(free_tx);
                    drop(filled_rx);
                    if let Some(handle) = merger_handle {
                        match handle.join() {
                            Ok(sc) => sample_counts = Some(sc),
                            Err(payload) => std::panic::resume_unwind(payload),
                        }
                    }
                    if let Err(payload) = producer.join() {
                        std::panic::resume_unwind(payload);
                    }
                    if let Some(e) = err_out {
                        return Err(e);
                    }
                    Ok(())
                });
                stream_res?;
            }

            let mut accs = Vec::new();
            for (slot_idx, slot_m) in slots.into_iter().enumerate() {
                let mut slot = slot_m.into_inner().unwrap();
                if let (Some(col), Some((_, ref mut dworker))) =
                    (disc_collector.as_ref(), slot.disc.as_mut())
                {
                    dworker.flush_into(col);
                }
                if let Some(acc) = slot.ws.finish_into(sharded_ref, slot_idx) {
                    accs.push(acc);
                }
            }
            accs
        }
    } else {
        let mut reader = QualFastqReader::open(&cfg.r1, cfg.force_gz)?;
        let make_chunk = || QualFastqChunk::with_capacity(chunk_size);

        let mut wave0: Vec<QualFastqChunk> = Vec::with_capacity(chunks_per_wave);
        let mut eof_reached = false;
        while wave0.len() < chunks_per_wave {
            let mut ch = make_chunk();
            reader.fill_chunk(&mut ch, chunk_size)?;
            if ch.is_empty() {
                eof_reached = true;
                break;
            }
            wave0.push(ch);
        }

        if wave0.is_empty() {
            if align_cfg.strand_mode == StrandMode::Auto {
                align_cfg.strand_mode = StrandMode::Unstranded;
            }
            if let Some(ref mut qcfg) = active_quant {
                qcfg.align.strand_mode = align_cfg.strand_mode;
            }
            Vec::new()
        } else {
            if let Some(ref mut qcfg) = active_quant {
                let total_wave0: usize = wave0.iter().map(QualFastqChunk::len).sum();
                let mut seq_slices: Vec<&[u8]> = Vec::with_capacity(total_wave0);
                for ch in &wave0 {
                    for i in 0..ch.len() {
                        seq_slices.push(ch.seq(i));
                    }
                }
                qcfg.align.strand_mode = align_cfg.strand_mode;
                let (resolved_strand, resolved_prof) =
                    probe_strand_and_adapters_single(idx, &seq_slices, qcfg, AUTO_PROBE_LIMIT);
                qcfg.align.strand_mode = resolved_strand;
                qcfg.align.adapter_profile = resolved_prof.clone();
                align_cfg.strand_mode = resolved_strand;
                align_cfg.adapter_profile = resolved_prof;
            } else if align_cfg.strand_mode == StrandMode::Auto {
                align_cfg.strand_mode = probe_strand_single(idx, &wave0, &align_cfg);
            }

            let disc_cfg_se: Option<AlignConfig> = if let Some(ref mut dopt) = active_disc {
                dopt.config.strand_mode = align_cfg.strand_mode;
                Some(build_discover_single_align_cfg(
                    align_cfg.strand_mode,
                    &dopt.config,
                ))
            } else {
                None
            };

            let slots: Vec<Mutex<JointWorkerSlot>> = (0..num_slots)
                .map(|_| {
                    let disc = disc_collector.as_ref().zip(disc_cfg_se.as_ref()).map(
                        |(col, dc)| (AlignScratch::new(dc), col.new_worker()),
                    );
                    Mutex::new(JointWorkerSlot {
                        ws: WorkerState::new(&align_cfg, tracked.num_fp_snps, num_microbial_taxa),
                        disc,
                    })
                })
                .collect();

            let run_wave = |wave: &[QualFastqChunk], pw_ref: Option<&[f64]>| -> Vec<QuantShard> {
                let qcfg_ref = active_quant.as_ref();
                let apa_ref = apa_idx.as_ref();
                let dopt_ref = active_disc.as_ref();
                let dcfg_ref = disc_cfg_se.as_ref();
                let dcol_ref = disc_collector.as_ref();
                let align_cfg_ref = &align_cfg;

                let chunk_shards: Vec<Option<QuantShard>> = wave
                    .par_iter()
                    .map(|ch| {
                        let slot_idx = if num_slots == 1 {
                            0
                        } else {
                            rayon::current_thread_index().unwrap_or(num_slots - 1) % num_slots
                        };
                        let mut guard = slots[slot_idx].lock().unwrap();
                        let JointWorkerSlot { ws, disc } = &mut *guard;

                        let mut qctx = qcfg_ref.map(|qc| JointQuantChunkCtx {
                            cfg: qc,
                            locked_primer: pw_ref,
                            apa_idx: apa_ref,
                            shard: QuantShard::with_chunk_hint(
                                pw_ref.is_some() || !qc.bias_correct,
                                ch.len(),
                            ),
                        });
                        let mut dctx = match (dopt_ref, dcfg_ref, disc.as_mut()) {
                            (Some(dopt), Some(dc), Some((dscratch, dworker))) => {
                                Some(JointDiscoverSingleCtx {
                                    cfg: &dopt.config,
                                    align_cfg: dc,
                                    scratch: dscratch,
                                    worker: dworker,
                                })
                            }
                            _ => None,
                        };

                        process_single_chunk_with_joint(
                            idx,
                            decoy_mask,
                            tracked,
                            &depths,
                            microbial,
                            align_cfg_ref,
                            cfg,
                            ch,
                            ws,
                            qctx.as_mut(),
                            dctx.as_mut(),
                        );

                        if let Some(sh) = sharded_ref {
                            sh.maybe_flush_worker(ws, slot_idx);
                        }
                        if let (Some(col), Some((_, dworker))) = (dcol_ref, disc.as_mut()) {
                            dworker.maybe_flush_into(col);
                        }
                        qctx.map(|q| q.shard)
                    })
                    .collect();
                chunk_shards.into_iter().flatten().collect()
            };

            if eof_reached {
                let w0_shards = run_wave(&wave0, None);
                if let (Some(sc), Some(qcfg)) = (sample_counts.as_mut(), active_quant.as_ref()) {
                    if let Some(wave_shard) = reduce_wave_shards(w0_shards) {
                        sc.merge_shard(wave_shard);
                    }
                    if qcfg.bias_correct && locked_primer.is_none() {
                        locked_primer = sc.lock_primer_weights();
                    }
                }
            } else {
                let chan_cap = chunks_per_wave + 2;
                let (filled_tx, filled_rx) = mpsc::sync_channel::<Result<QualFastqChunk>>(chan_cap);
                let (free_tx, free_rx) =
                    mpsc::sync_channel::<QualFastqChunk>(chan_cap + chunks_per_wave);
                for _ in 0..chan_cap {
                    let _ = free_tx.send(make_chunk());
                }

                let need_wave0_lock = active_quant
                    .as_ref()
                    .is_some_and(|qc| qc.bias_correct);

                let stream_res: Result<()> = std::thread::scope(|scope| {
                    let producer = scope.spawn(move || {
                        while let Ok(mut ch) = free_rx.recv() {
                            match reader.fill_chunk(&mut ch, chunk_size) {
                                Ok(()) => {
                                    if ch.is_empty() {
                                        break;
                                    }
                                    if filled_tx.send(Ok(ch)).is_err() {
                                        break;
                                    }
                                }
                                Err(e) => {
                                    let _ = filled_tx.send(Err(e));
                                    break;
                                }
                            }
                        }
                    });

                    let mut w0_shards = Some(run_wave(&wave0, None));
                    for ch in wave0.drain(..) {
                        let _ = free_tx.try_send(ch);
                    }
                    if need_wave0_lock {
                        if let Some(sc) = sample_counts.as_mut() {
                            if let Some(wave_shard) =
                                w0_shards.take().and_then(reduce_wave_shards)
                            {
                                sc.merge_shard(wave_shard);
                            }
                            locked_primer = sc.lock_primer_weights();
                        }
                    }

                    let (merge_tx, merger_handle) = if let Some(mut sc) = sample_counts.take() {
                        let (mtx, mrx) = mpsc::sync_channel::<Vec<QuantShard>>(1);
                        let handle = scope.spawn(move || {
                            while let Ok(shards) = mrx.recv() {
                                if let Some(wave_shard) = reduce_wave_shards(shards) {
                                    sc.merge_shard(wave_shard);
                                }
                            }
                            sc
                        });
                        if let Some(shards0) = w0_shards.take() {
                            if !shards0.is_empty() {
                                let _ = mtx.send(shards0);
                            }
                        }
                        (Some(mtx), Some(handle))
                    } else {
                        (None, None)
                    };

                    let pw_ref = locked_primer.as_deref().map(Vec::as_slice);
                    let mut wave_buf = Vec::with_capacity(chunks_per_wave);
                    let mut err_out: Option<LorisError> = None;
                    loop {
                        wave_buf.clear();
                        while wave_buf.len() < chunks_per_wave {
                            match filled_rx.recv() {
                                Ok(Ok(ch)) => wave_buf.push(ch),
                                Ok(Err(e)) => {
                                    err_out = Some(e);
                                    break;
                                }
                                Err(_) => break,
                            }
                        }
                        if err_out.is_some() || wave_buf.is_empty() {
                            break;
                        }
                        let shards = run_wave(&wave_buf, pw_ref);
                        for ch in wave_buf.drain(..) {
                            let _ = free_tx.try_send(ch);
                        }
                        if let Some(ref mtx) = merge_tx {
                            let _ = mtx.send(shards);
                        }
                    }

                    drop(merge_tx);
                    drop(free_tx);
                    drop(filled_rx);
                    if let Some(handle) = merger_handle {
                        match handle.join() {
                            Ok(sc) => sample_counts = Some(sc),
                            Err(payload) => std::panic::resume_unwind(payload),
                        }
                    }
                    if let Err(payload) = producer.join() {
                        std::panic::resume_unwind(payload);
                    }
                    if let Some(e) = err_out {
                        return Err(e);
                    }
                    Ok(())
                });
                stream_res?;
            }

            let mut accs = Vec::new();
            for (slot_idx, slot_m) in slots.into_iter().enumerate() {
                let mut slot = slot_m.into_inner().unwrap();
                if let (Some(col), Some((_, ref mut dworker))) =
                    (disc_collector.as_ref(), slot.disc.as_mut())
                {
                    dworker.flush_into(col);
                }
                if let Some(acc) = slot.ws.finish_into(sharded_ref, slot_idx) {
                    accs.push(acc);
                }
            }
            accs
        }
    };

    let align_secs = t_align0.elapsed().as_secs_f64();
    let (profile, pending_loris) = finalize_deferred_profile(
        sharded,
        worker_accs,
        depths,
        tracked.num_fp_snps,
        num_microbial_taxa,
        is_paired,
        align_cfg.strand_mode,
        &cfg.vbem,
        t0,
    );

    let pending_joint = PendingJointOutputs {
        quant: sample_counts.zip(active_quant).map(|(sc, active_cfg)| PendingQuantState {
            sample_counts: sc,
            locked_primer,
            apa_idx,
            active_cfg,
            is_paired,
            align_secs,
        }),
        discover: disc_collector.zip(active_disc).map(|(collector, dopt)| {
            PendingDiscoverState {
                collector,
                genome_fasta: dopt.genome_fasta,
                sj_out: dopt.sj_out,
                pas_out: dopt.pas_out,
                active_cfg: dopt.config,
            }
        }),
    };

    Ok((profile, pending_loris, pending_joint))
}
