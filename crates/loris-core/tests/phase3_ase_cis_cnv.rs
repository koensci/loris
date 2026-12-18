use langur_core::align::{
    align_single_read, AlignConfig, AlignScratch, SingleAlignOutcome, StrandMode,
};
use langur_core::index::MmapIndex;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::ase::{
    call_ase, wasp_verify_single_flip, write_ase_genes_tsv_gz, write_ase_snps_tsv_gz, AseConfig,
};
use loris_core::cis_splice::{
    call_cis_splice_variants, write_cis_splice_tsv_gz, CisSpliceConfig,
};
use loris_core::cnv::{
    call_cnv_and_amplicons, write_cnv_amplicons_tsv, write_cnv_arms_tsv, write_cnv_segments_tsv,
    BaselineMode, CnvBaseline, CnvConfig, CnvState,
};
use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
use loris_core::lann::format::encode_base_2bit;
use loris_core::lann::{bind_lann_to_lidx, build_lann_from_files, BuildDbConfig, MmapAnn};
use loris_core::pileup::{
    pack_genomic_key, run_single_pass_profile, AlleleObs, GeneDepthStore, ProfileConfig,
    ProfileResult, TrackedSiteIndex, UniqueStartTracker,
};
use loris_core::sim::{revcomp, write_fastq, Rng64};
use rustc_hash::FxHashMap;

fn build_test_lidx(dir: &std::path::Path, fasta_str: &str, gtf_str: &str) -> MmapIndex {
    let fa_path = dir.join("ref.fa");
    let gtf_path = dir.join("ref.gtf");
    let lidx_path = dir.join("ref.lidx");
    std::fs::write(&fa_path, fasta_str).unwrap();
    std::fs::write(&gtf_path, gtf_str).unwrap();
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();
    MmapIndex::open(&lidx_path).unwrap()
}

fn flip_base(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'C' => b'T',
        b'G' => b'A',
        _ => b'C',
    }
}

fn push_pe_frag(
    r1_out: &mut Vec<(Vec<u8>, Vec<u8>)>,
    r2_out: &mut Vec<(Vec<u8>, Vec<u8>)>,
    tx_seq: &[u8],
    frag_start: usize,
    frag_len: usize,
    read_len: usize,
) {
    let end = (frag_start + frag_len).min(tx_seq.len());
    if end < frag_start + read_len {
        return;
    }
    let frag = &tx_seq[frag_start..end];
    let s1 = frag[..read_len].to_vec();
    let s2 = revcomp(&frag[frag.len() - read_len..]);
    let q = vec![b'I'; read_len];
    r1_out.push((s1, q.clone()));
    r2_out.push((s2, q));
}

#[test]
fn phase3_smart_wasp_and_betabinom_ase() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0301);

    // Build chr1 with 3 distinct single-exon genes:
    // G_BAL (1001..2500): balanced 50:50 het SNPs -> NOT significant
    // G_ASE (4001..5500): strong 82.5:17.5 ASE het SNPs -> SIGNIFICANT
    // G_IMP (7001..8500): strong 90:10 imbalance inside a `.lann` Imprinted mask -> MASKED
    let chr1 = rng.random_dna(10_000);
    let fasta_str = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf_str = "\
chr1\tsim\texon\t1001\t2500\t.\t+\t.\tgene_id \"G_BAL\"; transcript_id \"T_BAL\"; gene_name \"BAL1\";\n\
chr1\tsim\texon\t4001\t5500\t.\t+\t.\tgene_id \"G_ASE\"; transcript_id \"T_ASE\"; gene_name \"ASE1\";\n\
chr1\tsim\texon\t7001\t8500\t.\t+\t.\tgene_id \"G_IMP\"; transcript_id \"T_IMP\"; gene_name \"IMP1\";\n";

    let idx = build_test_lidx(dir.path(), &fasta_str, gtf_str);
    let decoy_mask = DecoyNodeMask::build(&idx);

    // Build `.lann` with Imprinted masked region covering G_IMP (7001..8500)
    let mask_bed = dir.path().join("masks.tsv");
    std::fs::write(&mask_bed, "chr1\t7000\t8550\tIMPRINT_TEST\tImprinted\n").unwrap();
    let lann_path = dir.path().join("ase.lann");
    build_lann_from_files(
        &lann_path,
        &BuildDbConfig {
            masked_regions_path: Some(mask_bed),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&lann_path).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();

    // Prepare REF and ALT haplotypes for each gene (3 het SNPs in G_BAL, 2 in G_ASE, 1 in G_IMP)
    let bal_ref = chr1[1000..2500].to_vec();
    let mut bal_alt = bal_ref.clone();
    for off in [300usize, 700, 1100] {
        bal_alt[off] = flip_base(bal_alt[off]);
    }

    let ase_ref = chr1[4000..5500].to_vec();
    let mut ase_alt = ase_ref.clone();
    for off in [400usize, 950] {
        ase_alt[off] = flip_base(ase_alt[off]);
    }

    let imp_ref = chr1[7000..8500].to_vec();
    let mut imp_alt = imp_ref.clone();
    imp_alt[600] = flip_base(imp_alt[600]);

    // Verify Smart CSG-WASP directly on a read carrying the first G_ASE SNP
    {
        let read_seq = &ase_alt[350..470]; // 120 bp read with SNP at offset 50
        let acfg = AlignConfig::default();
        let mut scratch = AlignScratch::new(&acfg);
        if let SingleAlignOutcome::Mapped(alns) = align_single_read(&idx, read_seq, &acfg, &mut scratch)
        {
            let flipped_ref_base = ase_ref[400];
            assert!(
                wasp_verify_single_flip(
                    &idx,
                    &decoy_mask,
                    &alns[0],
                    read_seq,
                    50,
                    flipped_ref_base,
                    &acfg,
                    &mut scratch
                ),
                "unique exonic read must pass CSG-WASP flip check"
            );
        } else {
            panic!("expected read to align to G_ASE");
        }
    }

    // Simulate PE reads
    let mut r1_recs = Vec::new();
    let mut r2_recs = Vec::new();
    let read_len = 100usize;
    let frag_len = 220usize;

    // G_BAL: 400 REF + 400 ALT fragments (50:50 balanced)
    for i in 0..800usize {
        let start = rng.next_usize(bal_ref.len() - frag_len);
        let seq = if i % 2 == 0 { &bal_ref } else { &bal_alt };
        push_pe_frag(&mut r1_recs, &mut r2_recs, seq, start, frag_len, read_len);
    }
    // G_ASE: 140 REF + 660 ALT fragments (~82.5% ALT -> strong ASE!)
    for i in 0..800usize {
        let start = rng.next_usize(ase_ref.len() - frag_len);
        let seq = if i < 660 { &ase_alt } else { &ase_ref };
        push_pe_frag(&mut r1_recs, &mut r2_recs, seq, start, frag_len, read_len);
    }
    // G_IMP: 60 REF + 540 ALT fragments (~90% ALT inside Imprinted mask!)
    for i in 0..600usize {
        let start = rng.next_usize(imp_ref.len() - frag_len);
        let seq = if i < 540 { &imp_alt } else { &imp_ref };
        push_pe_frag(&mut r1_recs, &mut r2_recs, seq, start, frag_len, read_len);
    }

    let r1_path = dir.path().join("r1.fq");
    let r2_path = dir.path().join("r2.fq");
    write_fastq(&r1_path, &r1_recs, "ase").unwrap();
    write_fastq(&r2_path, &r2_recs, "ase").unwrap();

    let mut pcfg = ProfileConfig {
        r1: r1_path,
        r2: Some(r2_path),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let profile = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    let ase_res = call_ase(&idx, &profile, Some(&ann), Some(&binding), &AseConfig::default());
    assert!(
        ase_res.snps.len() >= 5,
        "expected >= 5 het SNPs across the 3 genes, got {}",
        ase_res.snps.len()
    );

    // G_IMP SNP must be flagged as masked and excluded from gene-level ASE calls
    let imp_snps: Vec<_> = ase_res.snps.iter().filter(|s| s.gene_id == "G_IMP").collect();
    assert!(!imp_snps.is_empty(), "expected G_IMP het SNP in SNP table");
    assert_eq!(imp_snps[0].masked_region.as_deref(), Some("IMPRINT_TEST"));
    assert!(
        !ase_res.genes.iter().any(|g| g.gene_id == "G_IMP"),
        "masked imprinted gene must be excluded from unmasked gene ASE calls"
    );

    // G_ASE must be strongly significant, G_BAL must NOT be significant
    let g_ase = ase_res.genes.iter().find(|g| g.gene_id == "G_ASE").expect("missing G_ASE");
    let g_bal = ase_res.genes.iter().find(|g| g.gene_id == "G_BAL").expect("missing G_BAL");
    assert!(
        g_ase.significant,
        "G_ASE should be significant ASE (fdr={}, dev={})",
        g_ase.fdr,
        g_ase.mean_abs_dev
    );
    assert!(
        g_ase.mean_abs_dev >= 0.20,
        "expected >=0.20 dev on G_ASE, got {}",
        g_ase.mean_abs_dev
    );
    assert!(
        !g_bal.significant,
        "balanced G_BAL should NOT be significant ASE (fdr={})",
        g_bal.fdr
    );

    let snp_out = dir.path().join("test.ase.snps.tsv.gz");
    let gene_out = dir.path().join("test.ase.genes.tsv.gz");
    write_ase_snps_tsv_gz(&snp_out, &ase_res).unwrap();
    write_ase_genes_tsv_gz(&gene_out, &ase_res).unwrap();
    assert!(snp_out.exists() && gene_out.exists());
}

#[test]
fn phase3_cis_linked_splice_altering_asts() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0302);

    // Build a 3-exon cassette-exon gene on chr1 (+ strand):
    // Exon1: 1001..1400 (400 bp)
    // Exon2: 2401..2700 (300 bp)  <-- cassette exon skipped by ALT allele!
    // Exon3: 3701..4100 (400 bp)
    let chr1 = rng.random_dna(5000);
    let fasta_str = format!(">chr1\n{}\n", std::str::from_utf8(&chr1).unwrap());
    let gtf_str = "\
chr1\tsim\texon\t1001\t1400\t.\t+\t.\tgene_id \"G_SPL\"; transcript_id \"T_INC\"; gene_name \"SPLICE1\";\n\
chr1\tsim\texon\t2401\t2700\t.\t+\t.\tgene_id \"G_SPL\"; transcript_id \"T_INC\"; gene_name \"SPLICE1\";\n\
chr1\tsim\texon\t3701\t4100\t.\t+\t.\tgene_id \"G_SPL\"; transcript_id \"T_INC\"; gene_name \"SPLICE1\";\n\
chr1\tsim\texon\t1001\t1400\t.\t+\t.\tgene_id \"G_SPL\"; transcript_id \"T_SKIP\"; gene_name \"SPLICE1\";\n\
chr1\tsim\texon\t3701\t4100\t.\t+\t.\tgene_id \"G_SPL\"; transcript_id \"T_SKIP\"; gene_name \"SPLICE1\";\n";

    let idx = build_test_lidx(dir.path(), &fasta_str, gtf_str);
    let decoy_mask = DecoyNodeMask::build(&idx);

    let e1 = &chr1[1000..1400];
    let e2 = &chr1[2400..2700];
    let e3 = &chr1[3700..4100];

    // Inclusion isoform: E1 + E2 + E3 (1100 bp)
    let mut inc_ref = Vec::new();
    inc_ref.extend_from_slice(e1);
    inc_ref.extend_from_slice(e2);
    inc_ref.extend_from_slice(e3);

    // Skipping isoform: E1 + E3 (800 bp)
    let mut skip_ref = Vec::new();
    skip_ref.extend_from_slice(e1);
    skip_ref.extend_from_slice(e3);

    // Cis-acting SNP at offset 375 inside E1 (25 bp upstream of E1 donor -> genomic pos 1376!)
    let snp_off = 375usize;
    let snp_genomic_pos = 1001u32 + (snp_off as u32);
    let mut inc_alt = inc_ref.clone();
    inc_alt[snp_off] = flip_base(inc_alt[snp_off]);
    let mut skip_alt = skip_ref.clone();
    skip_alt[snp_off] = inc_alt[snp_off];

    // Simulate 100 bp single-end reads spanning across E1 donor (starts in 310..370) so reads cover BOTH the SNP (375) AND the junction (400)!
    // REF allele: 90% Inclusion (E1->E2), 10% Skipping (E1->E3)
    // ALT allele: 10% Inclusion (E1->E2), 90% Skipping (E1->E3)
    let mut reads = Vec::new();
    let read_len = 100usize;
    for i in 0..300usize {
        let start = 310 + rng.next_usize(60);
        let is_alt = i % 2 == 1;
        let is_skip = if is_alt {
            (i / 2) % 10 != 0
        } else {
            (i / 2) % 10 == 0
        };
        let src = match (is_alt, is_skip) {
            (false, false) => &inc_ref,
            (false, true) => &skip_ref,
            (true, false) => &inc_alt,
            (true, true) => &skip_alt,
        };
        reads.push((src[start..start + read_len].to_vec(), vec![b'I'; read_len]));
    }

    let r1_path = dir.path().join("cis_r1.fq");
    write_fastq(&r1_path, &reads, "cis").unwrap();
    let mut pcfg = ProfileConfig {
        r1: r1_path,
        r2: None,
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ForwardFR;
    let profile = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    let hits = call_cis_splice_variants(&idx, &profile, &CisSpliceConfig::default());
    assert!(!hits.is_empty(), "expected cis-linked splice hit for simulated ASTS variant");
    let top = hits
        .iter()
        .find(|h| h.pos == snp_genomic_pos)
        .expect("expected hit at simulated cis SNP genomic coordinate");
    assert!(
        top.significant,
        "cis splice-altering SNP must be significant (dpsi={:.3}, p={:.2e}, fdr={:.2e})",
        top.delta_psi_cis,
        top.pvalue,
        top.fdr
    );
    assert!(
        top.delta_psi_cis.abs() >= 0.50,
        "expected |delta_psi_cis| >= 0.50, got {:.3} (psi_alt={:.3}, psi_ref={:.3})",
        top.delta_psi_cis,
        top.psi_alt,
        top.psi_ref
    );
    assert!(top.pvalue < 1e-6, "expected p < 1e-6, got {:.3e}", top.pvalue);

    let out_path = dir.path().join("cis.tsv.gz");
    write_cis_splice_tsv_gz(&out_path, &hits).unwrap();
    assert!(out_path.exists());
}

#[test]
fn phase3_joint_cnv_cnloh_hmm_and_focal_amplicon() {
    let dir = tempfile::tempdir().unwrap();
    let mut rng = Rng64::new(2026_0303);

    // Build a synthetic human-chromosome `.lidx` with 5 chromosomes:
    // - chr1 (1p, 20 genes): Neutral (log2R = 0.0, BAF = 0.50)
    // - chr2 (2p, 20 genes): cnLOH   (log2R = 0.0, BAF = 0.90/0.10) <-- ZERO expression shift!
    // - chr3 (3p, 20 genes): HemDel  (log2R = -0.75, BAF = 0.90/0.10)
    // - chr6 (6p, 20 genes): masked HLA biological region with extreme fake BAF -> MUST stay Neutral!
    // - chr7 (7p, 20 genes): Gain_2_1 (log2R = +0.45, BAF = 0.67/0.33) + 3-gene focal amplicon (EGFR, LANCL2, SEC61G)!
    let mut fasta_str = String::new();
    let mut gtf_str = String::new();
    let chrom_len = 120_000usize;
    let chroms = ["chr1", "chr2", "chr3", "chr6", "chr7"];
    for ch in chroms {
        let s = rng.random_dna(chrom_len);
        fasta_str.push_str(&format!(">{ch}\n{}\n", std::str::from_utf8(&s).unwrap()));
    }

    for &ch in &chroms {
        for gi in 0..20usize {
            let start = 2000 + (gi as u32) * 5000;
            let end = start + 500;
            let gid = format!("G_{ch}_{gi:02}");
            let gname = if ch == "chr7" && gi == 8 {
                "EGFR".to_owned()
            } else if ch == "chr7" && gi == 9 {
                "LANCL2".to_owned()
            } else if ch == "chr7" && gi == 10 {
                "SEC61G".to_owned()
            } else {
                format!("SYM_{ch}_{gi:02}")
            };
            gtf_str.push_str(&format!(
                "{ch}\tsim\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"{gid}\"; transcript_id \"T_{gid}\"; gene_name \"{gname}\";\n"
            ));
        }
    }

    let idx = build_test_lidx(dir.path(), &fasta_str, &gtf_str);

    // Build `.lann` masking chr6 genes as HLA biological masked region
    let mask_bed = dir.path().join("hla_mask.tsv");
    std::fs::write(&mask_bed, "chr6\t1\t120000\tHLA_TEST\tHLA\n").unwrap();
    let lann_path = dir.path().join("cnv.lann");
    build_lann_from_files(
        &lann_path,
        &BuildDbConfig {
            masked_regions_path: Some(mask_bed),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();
    let ann = MmapAnn::open(&lann_path).unwrap();
    let binding = bind_lann_to_lidx(&ann, &idx).unwrap();

    // Populate synthetic ProfileResult with exact gene TPMs, depths, and het SNPs
    let depth_store = GeneDepthStore::new(&idx);
    let mut allele_obs: FxHashMap<u64, AlleleObs> = FxHashMap::default();
    let mut gene_tpm = vec![20.0f64; idx.genes().len()];
    let mut base_map: FxHashMap<String, f64> = FxHashMap::default();

    for (gid_idx, g) in idx.genes().iter().enumerate() {
        let gid_str = idx.get_str(g.gene_id).to_owned();
        let gname = idx.get_str(g.gene_name);
        let cname = idx.get_str(idx.chroms()[g.chrom_id as usize].name);
        base_map.insert(gid_str, 20.0);

        let (tpm, baf_p) = match cname {
            "chr1" => (20.0, 0.50),
            "chr2" => (20.0, 0.90), // pure cnLOH: ZERO expression shift!
            "chr3" => (11.5, 0.90), // HemDel: ~ -0.75 log2R + LOH BAF
            "chr6" => (20.0, 0.94), // Masked HLA region: extreme BAF must be IGNORED!
            "chr7" => {
                if matches!(gname, "EGFR" | "LANCL2" | "SEC61G") {
                    let amp_tpm = if gname == "EGFR" { 900.0 } else { 420.0 };
                    (amp_tpm, 0.88)
                } else {
                    (28.0, 0.67) // Gain_2_1: ~ +0.46 log2R + 0.67 BAF
                }
            }
            _ => (20.0, 0.50),
        };
        gene_tpm[gid_idx] = tpm;

        // Place 2 het SNPs inside each gene with DP = 50
        let nodes = idx.gene_nodes(gid_idx as u32);
        let seq = idx.gene_seq(gid_idx as u32);
        let nd = &nodes[0];
        for (si, off) in [150u32, 320u32].iter().enumerate() {
            let pos = nd.genomic_coord + *off;
            let ref_b = seq[*off as usize];
            let alt_b = flip_base(ref_b);
            let alt_code = encode_base_2bit(alt_b).unwrap() as usize;
            let dp = 50u32;
            // Alternate major/minor phase across SNPs to verify exact 2-component symmetric BAF!
            let p_eff = if si % 2 == 0 { baf_p } else { 1.0 - baf_p };
            let alt_cnt = ((dp as f64) * p_eff).round() as u32;

            for _ in 0..dp {
                depth_store.add_csg_interval(gid_idx as u32, *off as usize, (*off as usize) + 1);
            }

            let mut obs = AlleleObs {
                ref_base: ref_b,
                ..Default::default()
            };
            obs.alt_cnt[alt_code] = alt_cnt;
            obs.alt_fwd[alt_code] = alt_cnt / 2;
            obs.alt_rev[alt_code] = alt_cnt - alt_cnt / 2;
            obs.alt_bq_sum[alt_code] = alt_cnt * 35;
            obs.alt_end_dist_sum[alt_code] = alt_cnt * 30;
            let mut st = UniqueStartTracker::default();
            for h in 0..alt_cnt.min(10) {
                st.record(h + 1);
            }
            obs.alt_starts[alt_code] = st;
            allele_obs.insert(pack_genomic_key(g.chrom_id, pos), obs);
        }
    }

    let profile = ProfileResult {
        total_reads: 100_000,
        mapped_reads: 95_000,
        variant_pass_reads: 90_000,
        paralog_filtered_reads: 0,
        decoy_filtered_reads: 0,
        xspecies_filtered_reads: 0,
        overlapping_gene_tie_reads: 0,
        resolved_strand_mode: StrandMode::ForwardFR,
        mean_read_len: 100.0,
        mean_frag_len: Some(200.0),
        elapsed_secs: 0.1,
        allele_obs,
        indel_obs: Default::default(),
        jnc_reach: Default::default(),
        cis_alt_jnc: Default::default(),
        cis_ref_jnc: Default::default(),
        wasp_counts: Default::default(),
        clip_clusters: Default::default(),
        fp_counts: Vec::new(),
        microbial: Default::default(),
        fusions: Default::default(),
        depths: depth_store.finalize_depths(),
        vbem: langur_core::quant::VbemResult {
            tx_counts: vec![100.0; idx.transcripts().len()],
            tx_tpm: vec![20.0; idx.transcripts().len()],
            gene_counts: vec![100.0; idx.genes().len()],
            gene_tpm,
            tx_eff_len: vec![500.0; idx.transcripts().len()],
            num_components: 0,
            total_iters: 0,
        },
    };

    let baseline = CnvBaseline {
        mode: BaselineMode::External,
        gene_tpm: base_map,
    };
    let cnv_cfg = CnvConfig {
        min_seg_genes: 5,
        min_seg_span_bp: 10_000,
        amplicon_merge_dist_bp: 50_000,
        ..CnvConfig::default()
    };

    let cnv_res = call_cnv_and_amplicons(
        &idx,
        &profile,
        None,
        Some(&ann),
        Some(&binding),
        Some(&baseline),
        &cnv_cfg,
    );

    let arm_state = |arm_name: &str| -> CnvState {
        cnv_res
            .arms
            .iter()
            .find(|a| a.arm == arm_name)
            .unwrap_or_else(|| panic!("missing arm {arm_name}"))
            .dominant_state
    };

    assert_eq!(arm_state("1p"), CnvState::Neutral, "chr1p must be Neutral");
    assert_eq!(arm_state("2p"), CnvState::CnLoh, "chr2p (zero log2R + 0.90/0.10 BAF) must be cnLOH");
    assert_eq!(arm_state("3p"), CnvState::HemDel, "chr3p (-0.75 log2R + 0.90/0.10 BAF) must be HemDel");
    assert_eq!(arm_state("6p"), CnvState::Neutral, "chr6p (HLA biological mask) must stay Neutral!");
    assert_eq!(arm_state("7p"), CnvState::Gain21, "chr7p (+0.45 log2R + 0.67/0.33 BAF) must be Gain_2_1");

    // Focal amplicon detector must recover the 3-gene chr7 EGFR/LANCL2/SEC61G amplicon!
    let egfr_amp = cnv_res
        .amplicons
        .iter()
        .find(|a| a.chrom == "chr7" && a.lead_gene == "EGFR")
        .expect("expected focal amplicon with lead_gene EGFR on chr7");
    assert_eq!(egfr_amp.num_genes, 3, "expected 3 co-amplified genes (EGFR, LANCL2, SEC61G)");
    assert!(egfr_amp.genes.contains(&"LANCL2".to_owned()));
    assert!(egfr_amp.genes.contains(&"SEC61G".to_owned()));

    let seg_out = dir.path().join("cnv.segments.tsv");
    let arm_out = dir.path().join("cnv.arms.tsv");
    let amp_out = dir.path().join("cnv.amplicons.tsv");
    write_cnv_segments_tsv(&seg_out, &cnv_res).unwrap();
    write_cnv_arms_tsv(&arm_out, &cnv_res).unwrap();
    write_cnv_amplicons_tsv(&amp_out, &cnv_res).unwrap();
    assert!(seg_out.exists() && arm_out.exists() && amp_out.exists());
}
