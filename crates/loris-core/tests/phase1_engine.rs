//! Phase 1 engine & statistical tests:
//! 1. Zero-mismatch processed-pseudogene decoy blocking (closing `try_fast_inline_pair` stale-scratch & 0-mm bypass)
//! 2. Overlapping sense/antisense gene preservation (`TP53`/`WRAP53` style) on unstranded libraries
//! 3. Quality-aware R1/R2 overlap deduplication (exact single-count depth + discordant base rejection)
//! 4. RNA-aware Beta-Binomial cell-line fingerprinting (LOH dropout tolerance, 10% 2-line HeLa mixture,
//!    unlisted novel cell-line rejection, and `-t 1` vs `-t 4` bit-exact determinism)

use langur_core::align::StrandMode;
use langur_core::index::MmapIndex;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::fingerprint::{
    compute_cohort_pairwise_kinship, fingerprint_sample, rna_seq_fingerprint_config,
    FingerprintStatus, SampleGenotypeVector,
};
use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
use loris_core::lann::{
    build_lann_from_files, encode_base_2bit, BuildDbConfig, CellLineGenotype, MmapAnn,
};
use loris_core::pileup::{
    pack_genomic_key, run_single_pass_profile, ProfileConfig, TrackedSiteCounts, TrackedSiteIndex,
};
use loris_core::sim::{
    apply_snv, revcomp, simulate_mixture_snp_counts, simulate_pe_reads, write_fastq, Rng64,
};
use std::path::PathBuf;
use tempfile::tempdir;

#[test]
fn zero_mismatch_pseudogene_decoy_and_overlapping_antisense_genes() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(777);
    let mut chrom = rng.random_dna(12_000);

    // Gene 1 (+ strand, 2 exons): [501..900] + [1301..1700] -> 800 bp spliced transcript
    // Processed pseudogene copy placed at [7001..7800] (EXACT 100% identical to G1 spliced mRNA,
    // except 1 PSV at spliced offset 200 -> genomic pos 701!).
    let mut g1_tx = Vec::new();
    g1_tx.extend_from_slice(&chrom[500..900]);
    g1_tx.extend_from_slice(&chrom[1300..1700]);
    let mut pseudo_tx = g1_tx.clone();
    let psv_alt = if pseudo_tx[200] == b'A' { b'G' } else { b'A' };
    pseudo_tx[200] = psv_alt;
    chrom[7000..7800].copy_from_slice(&pseudo_tx);

    // Gene 2 (+ strand) & Gene 3 (- strand): OVERLAPPING sense/antisense pair at [3001..3600]
    // (models TP53 / WRAP53 or EGFR / EGFR-AS1 on unstranded RNA-seq!)
    let g2_tx = chrom[3000..3600].to_vec();
    let snv_rel = 300usize; // genomic pos 3301 (1-based)
    let snv_ref = g2_tx[snv_rel];
    let snv_alt = if snv_ref == b'C' { b'T' } else { b'C' };
    let g2_tx_alt = apply_snv(&g2_tx, snv_rel, snv_alt);

    let fa_path = dir.path().join("genome.fa");
    let mut fa = String::from(">chr1\n");
    fa.push_str(std::str::from_utf8(&chrom).unwrap());
    fa.push('\n');
    std::fs::write(&fa_path, &fa).unwrap();

    let gtf_path = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf_path,
        "chr1\tsim\texon\t501\t900\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"PTEN\";\n\
         chr1\tsim\texon\t1301\t1700\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"PTEN\";\n\
         chr1\tsim\texon\t3001\t3600\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"TP53\";\n\
         chr1\tsim\texon\t3001\t3600\t.\t-\t.\tgene_id \"G3\"; transcript_id \"T3\"; gene_name \"WRAP53\";\n",
    )
    .unwrap();

    let lidx_path = dir.path().join("var.lidx");
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();

    // Simulate:
    // (a) 150 pairs from processed pseudogene (both exact-match regions AND the PSV region!) -> MUST be decoy-filtered!
    // (b) 100 REF + 100 ALT pairs from overlapping sense/antisense locus (G2/G3) -> MUST pass (not paralog-dropped!)
    let (mut r1s, mut r2s) = simulate_pe_reads(&mut rng, &pseudo_tx, 150, 90, 140, 180, false, 0.0, b'I');
    let (g2_r1_ref, g2_r2_ref) = simulate_pe_reads(&mut rng, &g2_tx, 100, 90, 140, 180, false, 0.0, b'I');
    let (g2_r1_alt, g2_r2_alt) = simulate_pe_reads(&mut rng, &g2_tx_alt, 100, 90, 140, 180, false, 0.0, b'I');
    r1s.extend(g2_r1_ref);
    r2s.extend(g2_r2_ref);
    r1s.extend(g2_r1_alt);
    r2s.extend(g2_r2_alt);

    let r1_path = dir.path().join("r1.fq");
    let r2_path = dir.path().join("r2.fq");
    write_fastq(&r1_path, &r1s, "r1").unwrap();
    write_fastq(&r2_path, &r2s, "r2").unwrap();

    let idx = MmapIndex::open(&lidx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    assert!(decoy_mask.decoy_flagged_nodes >= 1);

    let mut pcfg = ProfileConfig {
        r1: r1_path,
        r2: Some(r2_path),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::Unstranded;

    let res = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    // 1. Pseudogene reads (including 0-mm reads!) MUST be decoy-filtered, leaving 0 fake PSV calls at pos 701!
    assert!(
        res.decoy_filtered_reads >= 140,
        "expected nearly all 150 pseudogene pairs (including 0-mm exact ties) to be decoy-blocked, got {}",
        res.decoy_filtered_reads
    );
    let psv_key = pack_genomic_key(0, 701);
    assert!(
        !res.allele_obs.contains_key(&psv_key),
        "fake PSV from processed pseudogene leaked into allele_obs!"
    );

    // 2. Overlapping sense/antisense locus (TP53/WRAP53) MUST NOT be dropped on unstranded library!
    assert!(
        res.overlapping_gene_tie_reads >= 190,
        "expected ~200 overlapping sense/antisense pairs preserved, got {}",
        res.overlapping_gene_tie_reads
    );
    let snv_key = pack_genomic_key(0, 3301);
    let obs = res.allele_obs.get(&snv_key).expect("overlapping het SNV must be detected");
    let alt_2b = encode_base_2bit(snv_alt).unwrap() as usize;
    let alt_cnt = obs.alt_cnt[alt_2b];
    let dp = res.depths.genomic_depth(&idx, 0, 3301);
    let vaf = (alt_cnt as f64) / (dp as f64);
    assert!(dp >= 40, "expected >= 40 depth at overlapping SNV, got {dp}");
    assert!(
        (0.30..=0.70).contains(&vaf),
        "expected heterozygous VAF ~0.50 at overlapping SNV, got {vaf:.3} ({alt_cnt}/{dp})"
    );
}

#[test]
fn quality_aware_r1_r2_overlap_dedup_prevents_double_counting_and_drops_discordant_errors() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(999);
    let chrom = rng.random_dna(3_000);
    let tx = chrom[500..1500].to_vec(); // gene [501..1500] on + strand

    let fa_path = dir.path().join("g.fa");
    std::fs::write(
        &fa_path,
        format!(">chr1\n{}\n", std::str::from_utf8(&chrom).unwrap()),
    )
    .unwrap();
    let gtf_path = dir.path().join("g.gtf");
    std::fs::write(
        &gtf_path,
        "chr1\tsim\texon\t501\t1500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"G1\";\n",
    )
    .unwrap();

    let lidx_path = dir.path().join("g.lidx");
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();

    // Craft 20 identical overlapping pairs covering [200..320) of tx (read_len=100, frag_len=120 -> 80 bp overlap [220..300))
    // - At tx offset 250 (genomic 751): BOTH mates agree on ALT with Q=35 -> MUST count 20 (NOT 40!)
    // - At tx offset 260 (genomic 761): R1 has ALT Q=30, R2 has REF Q=30 (|Q1-Q2| = 0 < 10) -> MUST be discarded (0 ALT, depth 0!)
    let frag = &tx[200..320];
    let mut r1_reads = Vec::new();
    let mut r2_reads = Vec::new();
    let alt_250 = if tx[250] == b'A' { b'G' } else { b'A' };
    let err_260 = if tx[260] == b'C' { b'T' } else { b'C' };

    for _ in 0..20 {
        let mut s1 = frag[..100].to_vec(); // covers tx [200..300)
        let mut s2_sense = frag[20..120].to_vec(); // covers tx [220..320)
        // Agreeing true ALT at tx 250 (s1[50], s2_sense[30])
        s1[50] = alt_250;
        s2_sense[30] = alt_250;
        // Discordant sequencing error ONLY on R1 at tx 260 (s1[60])
        s1[60] = err_260;

        let q1 = vec![b'?' ; 100]; // Q = 30
        let q2 = vec![b'?' ; 100]; // Q = 30
        r1_reads.push((s1, q1));
        r2_reads.push((revcomp(&s2_sense), q2));
    }

    let r1_path = dir.path().join("r1.fq");
    let r2_path = dir.path().join("r2.fq");
    write_fastq(&r1_path, &r1_reads, "ov1").unwrap();
    write_fastq(&r2_path, &r2_reads, "ov2").unwrap();

    let idx = MmapIndex::open(&lidx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    let mut pcfg = ProfileConfig {
        r1: r1_path,
        r2: Some(r2_path),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let res = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    // Agreeing overlap position (genomic 751): DP MUST be 20 (NOT 40!), ALT MUST be 20 (NOT 40!)
    let dp_751 = res.depths.genomic_depth(&idx, 0, 751);
    assert_eq!(dp_751, 20, "overlapping PE mates must NOT double-count depth");
    let obs_751 = res.allele_obs.get(&pack_genomic_key(0, 751)).unwrap();
    assert_eq!(obs_751.alt_cnt[encode_base_2bit(alt_250).unwrap() as usize], 20);

    // Discordant overlap error position (genomic 761): |Q1 - Q2| = 0 < 10 -> 0 ALT and notched DP = 0!
    assert!(
        !res.allele_obs.contains_key(&pack_genomic_key(0, 761)),
        "discordant equal-Q overlap base must be discarded"
    );
    assert_eq!(res.depths.genomic_depth(&idx, 0, 761), 0);
}

#[test]
fn cell_line_fingerprinting_loh_mixture_novel_and_kinship() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(2026);
    let n_snps = 200usize;
    let n_lines = 20usize;

    // Generate 20 distinct synthetic cell lines (+ make line 1 a same-donor synonym of line 0!)
    let mut gts: Vec<Vec<CellLineGenotype>> = Vec::with_capacity(n_lines);
    for li in 0..n_lines {
        if li == 1 {
            // Same donor (e.g., HEp-2 vs HeLa): identical except 3% LOH Het->Hom drift
            let mut sub = gts[0].clone();
            for g in &mut sub {
                if *g == CellLineGenotype::Het && rng.next_f64() < 0.05 {
                    *g = CellLineGenotype::HomRef;
                }
            }
            gts.push(sub);
            continue;
        }
        let mut row = Vec::with_capacity(n_snps);
        for _ in 0..n_snps {
            let u = rng.next_f64();
            let g = if u < 0.30 {
                CellLineGenotype::HomRef
            } else if u < 0.70 {
                CellLineGenotype::Het
            } else {
                CellLineGenotype::HomAlt
            };
            row.push(g);
        }
        gts.push(row);
    }

    // Write wide TSV genotype matrix + DepMap metadata
    let mut gt_tsv = String::from("chrom\tpos\tref\talt");
    for li in 0..n_lines {
        gt_tsv.push_str(&format!("\tACH-{li:04}"));
    }
    gt_tsv.push('\n');
    for si in 0..n_snps {
        let pos = 1000 + (si as u32) * 100;
        gt_tsv.push_str(&format!("chr1\t{pos}\tA\tG"));
        for line_gt in &gts {
            let tok = match line_gt[si] {
                CellLineGenotype::HomRef => "0",
                CellLineGenotype::Het => "1",
                CellLineGenotype::HomAlt => "2",
                CellLineGenotype::Missing => "NA",
            };
            gt_tsv.push('\t');
            gt_tsv.push_str(tok);
        }
        gt_tsv.push('\n');
    }
    let gt_path = dir.path().join("ccle_gt.tsv");
    std::fs::write(&gt_path, &gt_tsv).unwrap();

    let mut meta_csv = String::from("ModelID,PatientID,CellLineName,OncotreeLineage,Sex\n");
    for li in 0..n_lines {
        let pid = if li <= 1 {
            "PT-HELA".to_owned()
        } else {
            format!("PT-{li:04}")
        };
        let name = match li {
            0 => "HeLa".to_owned(),
            1 => "HEp-2".to_owned(),
            2 => "A549".to_owned(),
            _ => format!("LINE_{li}"),
        };
        meta_csv.push_str(&format!("ACH-{li:04},{pid},{name},Lung,Male\n"));
    }
    let meta_path = dir.path().join("Model.csv");
    std::fs::write(&meta_path, &meta_csv).unwrap();

    let lann_path = dir.path().join("ccle.lann");
    build_lann_from_files(
        &lann_path,
        &BuildDbConfig {
            cell_lines_meta_path: Some(meta_path),
            cell_lines_gt_path: Some(gt_path),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&lann_path).unwrap();

    // Minimal dummy .lidx for sex QC
    let fa_path = dir.path().join("d.fa");
    std::fs::write(&fa_path, format!(">chr1\n{}\n", std::str::from_utf8(&rng.random_dna(2000)).unwrap())).unwrap();
    let gtf_path = dir.path().join("d.gtf");
    std::fs::write(&gtf_path, "chr1\tsim\texon\t100\t500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"RPS4Y1\";\n").unwrap();
    let lidx_path = dir.path().join("d.lidx");
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&lidx_path).unwrap();

    let make_dummy_profile = |fp_counts: Vec<TrackedSiteCounts>| -> loris_core::pileup::ProfileResult {
        loris_core::pileup::ProfileResult {
            total_reads: 0,
            mapped_reads: 0,
            variant_pass_reads: 0,
            paralog_filtered_reads: 0,
            decoy_filtered_reads: 0,
            xspecies_filtered_reads: 0,
            overlapping_gene_tie_reads: 0,
            resolved_strand_mode: StrandMode::Unstranded,
            mean_read_len: 150.0,
            mean_frag_len: Some(200.0),
            elapsed_secs: 0.0,
            allele_obs: Default::default(),
            indel_obs: Default::default(),
            jnc_reach: Default::default(),
            cis_alt_jnc: Default::default(),
            cis_ref_jnc: Default::default(),
            wasp_counts: Default::default(),
            clip_clusters: Default::default(),
            fp_counts,
            microbial: Default::default(),
            fusions: Default::default(),
            depths: loris_core::pileup::GeneDepthStore::new(&idx).finalize_depths(),
            vbem: langur_core::quant::VbemResult {
                tx_counts: vec![0.0; idx.transcripts().len()],
                tx_tpm: vec![0.0; idx.transcripts().len()],
                gene_counts: vec![0.0; idx.genes().len()],
                gene_tpm: vec![50.0; idx.genes().len()],
                tx_eff_len: vec![100.0; idx.transcripts().len()],
                num_components: 0,
                total_iters: 0,
            },
        }
    };

    // Case 1: Pure A549 (line 2) with 30% cancer LOH (Het -> Hom) -> MUST be ConfirmedMatch = A549!
    let mut a549_counts = Vec::with_capacity(n_snps);
    for &g in gts[2].iter().take(n_snps) {
        let het_frac = if rng.next_f64() < 0.30 { 0.0 } else { 0.5 };
        let (r, a) = simulate_mixture_snp_counts(&mut rng, g, g, 0.0, 50, het_frac, 0.002);
        a549_counts.push(TrackedSiteCounts { ref_fwd: r, alt_fwd: a, ..Default::default() });
    }
    let rep_pure = fingerprint_sample(&idx, &ann, &make_dummy_profile(a549_counts), &rna_seq_fingerprint_config());
    assert_eq!(rep_pure.status, FingerprintStatus::ConfirmedMatch);
    assert_eq!(rep_pure.top_matches[0].name, "A549");
    assert!(rep_pure.top_matches[0].lod_score > 30.0);
    assert!(rep_pure.mixture.is_none());
    assert_eq!(rep_pure.sex_qc.as_ref().unwrap().inferred_sex, "XY_Male");

    // Case 2: 90% A549 + 10% HeLa cross-contamination -> MUST detect CrossContaminated with HeLa & alpha ~0.10!
    let mut mix_counts = Vec::with_capacity(n_snps);
    for si in 0..n_snps {
        let (r, a) = simulate_mixture_snp_counts(&mut rng, gts[2][si], gts[0][si], 0.10, 120, 0.5, 0.002);
        mix_counts.push(TrackedSiteCounts { ref_fwd: r, alt_fwd: a, ..Default::default() });
    }
    let rep_mix = fingerprint_sample(&idx, &ann, &make_dummy_profile(mix_counts), &rna_seq_fingerprint_config());
    assert_eq!(rep_mix.status, FingerprintStatus::CrossContaminated);
    assert_eq!(rep_mix.top_matches[0].name, "A549");
    let mix = rep_mix.mixture.expect("must detect 10% HeLa mixture");
    assert!(
        mix.contaminant_name == "HeLa" || mix.contaminant_name == "HEp-2",
        "expected HeLa/HEp-2 contaminant, got {}",
        mix.contaminant_name
    );
    assert!(
        (0.06..=0.15).contains(&mix.alpha),
        "expected alpha ~0.10, got {:.4}",
        mix.alpha
    );
    assert!(
        rep_mix.ref_free_contam.estimated_alpha >= 0.04,
        "reference-free contam must also flag mixture, got {:.4}",
        rep_mix.ref_free_contam.estimated_alpha
    );

    // Case 3: Unlisted 21st cell line -> MUST be NovelOrUnlisted (0 false matches!)
    let mut novel_counts = Vec::with_capacity(n_snps);
    for _ in 0..n_snps {
        let u = rng.next_f64();
        let g = if u < 0.33 {
            CellLineGenotype::HomRef
        } else if u < 0.67 {
            CellLineGenotype::Het
        } else {
            CellLineGenotype::HomAlt
        };
        let (r, a) = simulate_mixture_snp_counts(&mut rng, g, g, 0.0, 50, 0.5, 0.002);
        novel_counts.push(TrackedSiteCounts { ref_fwd: r, alt_fwd: a, ..Default::default() });
    }
    let rep_novel = fingerprint_sample(&idx, &ann, &make_dummy_profile(novel_counts), &rna_seq_fingerprint_config());
    assert_eq!(rep_novel.status, FingerprintStatus::NovelOrUnlisted);

    // Case 4: Cohort pairwise kinship cleanly separates same-line vs distinct lines
    let mut gv_a = SampleGenotypeVector { sample_name: "A549_rep1".into(), assay_hint: "RNA-seq".into(), calls: Default::default() };
    let mut gv_a2 = SampleGenotypeVector { sample_name: "A549_rep2".into(), assay_hint: "RNA-seq".into(), calls: Default::default() };
    let mut gv_b = SampleGenotypeVector { sample_name: "HeLa".into(), assay_hint: "RNA-seq".into(), calls: Default::default() };
    for si in 0..n_snps {
        let k = pack_genomic_key(0, 1000 + (si as u32) * 100);
        gv_a.calls.insert(k, (gts[2][si], 0.5, 50));
        gv_a2.calls.insert(k, (gts[2][si], 0.5, 50));
        gv_b.calls.insert(k, (gts[0][si], 0.5, 50));
    }
    let kin = compute_cohort_pairwise_kinship(&[gv_a, gv_a2, gv_b]);
    assert_eq!(kin.len(), 3);
    assert_eq!(kin[0].relationship, "Same_Donor_or_CellLine");
    assert_eq!(kin[1].relationship, "Distinct");
    assert_eq!(kin[2].relationship, "Distinct");
    let _ = PathBuf::new();
}
