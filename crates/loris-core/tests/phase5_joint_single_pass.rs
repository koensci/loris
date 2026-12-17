//! End-to-end parity tests for single-pass joint Loris + Langur `quant` + novel-SJ/PAS discovery
//! across both paired-end (PE) and single-end (SE, including 50 bp SE) libraries.

use flate2::read::MultiGzDecoder;
use langur_core::align::StrandMode;
use langur_core::annotation::{load_gtf_reader, GtfOptions};
use langur_core::discover::{discover_novel_features, DiscoverConfig, DiscoverSample};
use langur_core::index::{build_index_from_memory, DecoyMode, IndexBuildConfig, MmapIndex};
use langur_core::io::{quantify_sample_with_apa, QuantConfig};
use langur_core::quant::{build_apa_index, ApaConfig};
use langur_core::seq::revcomp;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::joint::{
    run_single_pass_joint_compact_deferred, JointDiscoverOptions, JointOptions,
};
use loris_core::pileup::{run_single_pass_profile_compact, ProfileConfig, TrackedSiteIndex};
use std::io::{BufReader, Cursor, Read, Write};
use tempfile::tempdir;

fn pseudo_dna(seed: u64, len: usize) -> Vec<u8> {
    let mut s = seed;
    let bases = *b"ACGT";
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        s ^= s >> 12;
        s ^= s << 25;
        s ^= s >> 27;
        let idx = ((s.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 62) & 3) as usize;
        out.push(bases[idx]);
    }
    out
}

fn read_gz_bytes(path: &std::path::Path) -> Vec<u8> {
    let mut out = Vec::new();
    MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut out)
        .unwrap();
    out
}

fn mutate_base(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

#[test]
fn joint_pe_matches_standalone_quant_discover_and_loris() {
    let mut chr = pseudo_dna(31415, 8000);
    // Gene G1 (+): E1 201..400, E2 (CE) 801..920, E3 (long 3'UTR) 1401..2200
    // Unannotated intronic cryptic exon in intron 1: 541..620 (GT at 401..402, AG at 539..540,
    // GT at 621..622, AG at 799..800).
    chr[400..402].copy_from_slice(b"GT");
    chr[538..540].copy_from_slice(b"AG");
    chr[620..622].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    chr[920..922].copy_from_slice(b"GT");
    chr[1398..1400].copy_from_slice(b"AG");
    // Canonical AATAAA upstream of de novo cleavage site 1920 (0-based 1919)
    chr[1894..1900].copy_from_slice(b"AATAAA");
    chr[1920..1936].copy_from_slice(b"CGTGCGTGCGTGCGTG");

    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t801\t920\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_INC\";
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_EXC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();

    let fa_path = dir.path().join("genome.fa");
    {
        let mut f = std::fs::File::create(&fa_path).unwrap();
        writeln!(f, ">chr1").unwrap();
        for chunk in chr.chunks(60) {
            writeln!(f, "{}", std::str::from_utf8(chunk).unwrap()).unwrap();
        }
    }
    std::fs::write(
        dir.path().join("genome.fa.fai"),
        format!("chr1\t{}\t6\t60\t61\n", chr.len()),
    )
    .unwrap();

    let idx_path = dir.path().join("joint_pe.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let pas_bed = dir.path().join("pas.bed");
    std::fs::write(
        &pas_bed,
        "chr1\t1740\t1760\tPAS1\t10\t+\nchr1\t2170\t2190\tPAS2\t10\t+\n",
    )
    .unwrap();
    let apa_cfg = ApaConfig {
        enabled: true,
        pas_bed: Some(pas_bed.clone()),
        ..Default::default()
    };
    let apa_idx = build_apa_index(&idx, &apa_cfg).unwrap();

    // Build T_INC (with a planted SNV in E1 at offset 90 = genomic 291) & T_EXC transcripts
    let mut inc_seq: Vec<u8> = [&chr[200..400], &chr[800..920], &chr[1400..2200]].concat();
    let snv_alt = mutate_base(inc_seq[90]);
    inc_seq[90] = snv_alt;
    let exc_seq: Vec<u8> = [&chr[200..400], &chr[1400..2200]].concat();

    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for i in 0..110usize {
        let frag_start = (i * 7) % (inc_seq.len() - 220);
        let r1 = inc_seq[frag_start..frag_start + 85].to_vec();
        let r2 = revcomp(&inc_seq[frag_start + 135..frag_start + 220]);
        pairs.push((r1, r2));
    }
    for i in 0..70usize {
        let frag_start = (i * 9) % (exc_seq.len() - 220);
        let r1 = exc_seq[frag_start..frag_start + 85].to_vec();
        let r2 = revcomp(&exc_seq[frag_start + 135..frag_start + 220]);
        pairs.push((r1, r2));
    }
    // Add 6 cryptic donor + 6 cryptic acceptor + 6 de novo poly(A) pairs
    let mate_e2 = revcomp(&chr[820..910]);
    for i in 0..6usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr[335 - i..400]);
        r1.extend_from_slice(&chr[540..575 - i]);
        pairs.push((r1, mate_e2.clone()));
    }
    let mate_e1 = chr[220..310].to_vec();
    for i in 0..6usize {
        let mut r2_sense = Vec::new();
        r2_sense.extend_from_slice(&chr[585 + i..620]);
        r2_sense.extend_from_slice(&chr[800..865 + i]);
        pairs.push((mate_e1.clone(), revcomp(&r2_sense)));
    }
    for i in 0..6usize {
        let mut r1 = Vec::new();
        r1.extend_from_slice(&chr[1845 - i..1920]);
        r1.extend_from_slice(&[b'A'; 20]);
        pairs.push((r1, revcomp(&chr[1820..1910])));
    }

    let r1_fq = dir.path().join("pe_r1.fq");
    let r2_fq = dir.path().join("pe_r2.fq");
    {
        let mut f1 = std::fs::File::create(&r1_fq).unwrap();
        let mut f2 = std::fs::File::create(&r2_fq).unwrap();
        for (i, (s1, s2)) in pairs.iter().enumerate() {
            let q1 = "I".repeat(s1.len());
            let q2 = "I".repeat(s2.len());
            writeln!(f1, "@p_{i}\n{}\n+\n{q1}", std::str::from_utf8(s1).unwrap()).unwrap();
            writeln!(f2, "@p_{i}\n{}\n+\n{q2}", std::str::from_utf8(s2).unwrap()).unwrap();
        }
    }

    // 1. Standalone Langur quant (with --biascorrect + APA + Auto strand)
    let standalone_q_prefix = dir.path().join("standalone_q/sample");
    let mut qcfg_standalone = QuantConfig {
        r1: r1_fq.clone(),
        r2: Some(r2_fq.clone()),
        out_prefix: standalone_q_prefix.clone(),
        index_label: "joint_pe.lidx".to_owned(),
        bias_correct: true,
        apa: apa_cfg.clone(),
        chunk_size: 25,
        chunks_per_wave: 4,
        ..Default::default()
    };
    qcfg_standalone.align.strand_mode = StrandMode::Auto;
    let sum_q_standalone =
        quantify_sample_with_apa(&idx, &qcfg_standalone, Some(&apa_idx)).unwrap();

    // 2. Standalone Langur discover
    let dcfg = DiscoverConfig {
        strand_mode: StrandMode::ForwardFR,
        min_reads: 3,
        discover_pas: true,
        ..Default::default()
    };
    let (jncs_standalone, pas_standalone, _) = discover_novel_features(
        &idx,
        &fa_path,
        &[DiscoverSample {
            r1: r1_fq.clone(),
            r2: Some(r2_fq.clone()),
        }],
        &dcfg,
    )
    .unwrap();
    assert_eq!(jncs_standalone.len(), 2, "expected 2 cryptic junctions");
    assert_eq!(pas_standalone.len(), 1, "expected 1 de novo PAS site");

    // 3. Standalone Loris profile
    let decoy_mask = DecoyNodeMask::build(&idx);
    let tracked = TrackedSiteIndex::empty();
    let mut pcfg = ProfileConfig {
        r1: r1_fq.clone(),
        r2: Some(r2_fq.clone()),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::Auto;
    let prof_standalone =
        run_single_pass_profile_compact(&idx, &decoy_mask, &tracked, None, &pcfg).unwrap();

    // 4. Single-pass JOINT Loris + Langur quant + Langur discover
    let joint_q_prefix = dir.path().join("joint_q/sample");
    let mut qcfg_joint = qcfg_standalone.clone();
    qcfg_joint.out_prefix = joint_q_prefix.clone();
    let sj_out = dir.path().join("joint_disc/novel_sj.tsv");
    let pas_out = dir.path().join("joint_disc/novel_pas.bed");
    let joint_opts = JointOptions {
        quant: Some(qcfg_joint),
        discover: Some(JointDiscoverOptions {
            genome_fasta: fa_path.clone(),
            sj_out: Some(sj_out.clone()),
            pas_out: Some(pas_out.clone()),
            config: DiscoverConfig {
                strand_mode: StrandMode::Auto,
                min_reads: 3,
                discover_pas: true,
                ..Default::default()
            },
        }),
    };
    let (mut prof_joint, pending_loris, mut pending_joint) =
        run_single_pass_joint_compact_deferred(
            &idx,
            &decoy_mask,
            &tracked,
            None,
            &pcfg,
            &joint_opts,
        )
        .unwrap();
    pending_loris.finish_all(&idx, &mut prof_joint);

    // Verify Loris parity
    assert_eq!(prof_joint.total_reads, prof_standalone.total_reads);
    assert_eq!(prof_joint.mapped_reads, prof_standalone.mapped_reads);
    assert_eq!(
        prof_joint.variant_pass_reads,
        prof_standalone.variant_pass_reads
    );
    assert_eq!(
        prof_joint.resolved_strand_mode,
        StrandMode::ForwardFR
    );
    assert_eq!(
        prof_joint.allele_obs.len(),
        prof_standalone.allele_obs.len()
    );
    drop(prof_joint);

    // Finish Langur quant & discover AFTER dropping Loris state
    let sum_q_joint = pending_joint.finish_quant(&idx).unwrap().unwrap();
    assert_eq!(sum_q_joint.total_reads, sum_q_standalone.total_reads);
    assert_eq!(sum_q_joint.mapped_reads, sum_q_standalone.mapped_reads);
    assert_eq!(sum_q_joint.num_events, sum_q_standalone.num_events);
    assert_eq!(sum_q_joint.num_apa_genes, sum_q_standalone.num_apa_genes);

    for suf in [
        ".psi.gz",
        ".apa.gz",
        ".gene.tpm.gz",
        ".isoform.tpm.gz",
        ".jnc.gz",
        ".map.gz",
    ] {
        let p_base = std::path::PathBuf::from(format!("{}{suf}", standalone_q_prefix.display()));
        let p_joint = std::path::PathBuf::from(format!("{}{suf}", joint_q_prefix.display()));
        assert_eq!(
            read_gz_bytes(&p_base),
            read_gz_bytes(&p_joint),
            "PE joint {suf} must match standalone quantify_sample_with_apa byte-for-byte"
        );
    }

    let (jncs_joint, pas_joint, _) = pending_joint.finish_discover(&idx).unwrap().unwrap();
    let norm_jnc = |v: &[langur_core::discover::DiscoveredJunction]| {
        v.iter()
            .map(|j| (j.intron_start, j.intron_end, j.is_pos_strand, j.motif, j.reads))
            .collect::<Vec<_>>()
    };
    let norm_pas = |v: &[langur_core::discover::DiscoveredPasSite]| {
        v.iter()
            .map(|p| (p.peak, p.is_pos_strand, p.reads))
            .collect::<Vec<_>>()
    };
    assert_eq!(norm_jnc(&jncs_joint), norm_jnc(&jncs_standalone));
    assert_eq!(norm_pas(&pas_joint), norm_pas(&pas_standalone));
    assert!(sj_out.exists() && std::fs::metadata(&sj_out).unwrap().len() > 0);
    assert!(pas_out.exists() && std::fs::metadata(&pas_out).unwrap().len() > 0);
}

#[test]
fn joint_se_including_50bp_reads_matches_standalone_quant_and_loris() {
    let mut chr = pseudo_dna(27182, 6000);
    chr[400..402].copy_from_slice(b"GT");
    chr[798..800].copy_from_slice(b"AG");
    chr[920..922].copy_from_slice(b"GT");
    chr[1398..1400].copy_from_slice(b"AG");

    let gtf = "\
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G_SE\"; transcript_id \"T_INC\";
chr1\tT\texon\t801\t920\t.\t+\t.\tgene_id \"G_SE\"; transcript_id \"T_INC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G_SE\"; transcript_id \"T_INC\";
chr1\tT\texon\t201\t400\t.\t+\t.\tgene_id \"G_SE\"; transcript_id \"T_EXC\";
chr1\tT\texon\t1401\t2200\t.\t+\t.\tgene_id \"G_SE\"; transcript_id \"T_EXC\";
";
    let refset = load_gtf_reader(BufReader::new(Cursor::new(gtf)), &GtfOptions::default()).unwrap();
    let dir = tempdir().unwrap();
    let idx_path = dir.path().join("joint_se.lidx");
    let icfg = IndexBuildConfig {
        minimizer_k: 13,
        minimizer_w: 5,
        decoy_mode: DecoyMode::None,
        ..Default::default()
    };
    build_index_from_memory(&[("chr1", &chr)], &refset, &idx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&idx_path).unwrap();

    let pas_bed = dir.path().join("pas_se.bed");
    std::fs::write(
        &pas_bed,
        "chr1\t1740\t1760\tPAS1\t10\t+\nchr1\t2170\t2190\tPAS2\t10\t+\n",
    )
    .unwrap();
    let apa_cfg = ApaConfig {
        enabled: true,
        pas_bed: Some(pas_bed.clone()),
        ..Default::default()
    };
    let apa_idx = build_apa_index(&idx, &apa_cfg).unwrap();

    let inc_seq: Vec<u8> = [&chr[200..400], &chr[800..920], &chr[1400..2200]].concat();
    let exc_seq: Vec<u8> = [&chr[200..400], &chr[1400..2200]].concat();

    // Mix of 50 bp and 85 bp SE reads (FR sense)
    let mut reads: Vec<Vec<u8>> = Vec::new();
    for i in 0..100usize {
        let rlen = if i % 2 == 0 { 50 } else { 85 };
        let start = (i * 11) % (inc_seq.len() - rlen);
        reads.push(inc_seq[start..start + rlen].to_vec());
    }
    for i in 0..60usize {
        let rlen = if i % 2 == 0 { 50 } else { 85 };
        let start = (i * 13) % (exc_seq.len() - rlen);
        reads.push(exc_seq[start..start + rlen].to_vec());
    }

    let se_fq = dir.path().join("se.fq");
    {
        let mut f = std::fs::File::create(&se_fq).unwrap();
        for (i, s) in reads.iter().enumerate() {
            let q = "I".repeat(s.len());
            writeln!(f, "@s_{i}\n{}\n+\n{q}", std::str::from_utf8(s).unwrap()).unwrap();
        }
    }

    let standalone_q_prefix = dir.path().join("standalone_se_q/sample");
    let mut qcfg_standalone = QuantConfig {
        r1: se_fq.clone(),
        r2: None,
        out_prefix: standalone_q_prefix.clone(),
        index_label: "joint_se.lidx".to_owned(),
        bias_correct: true,
        apa: apa_cfg.clone(),
        chunk_size: 20,
        chunks_per_wave: 4,
        ..Default::default()
    };
    qcfg_standalone.align.strand_mode = StrandMode::Auto;
    let sum_q_standalone =
        quantify_sample_with_apa(&idx, &qcfg_standalone, Some(&apa_idx)).unwrap();

    let decoy_mask = DecoyNodeMask::build(&idx);
    let tracked = TrackedSiteIndex::empty();
    let mut pcfg = ProfileConfig {
        r1: se_fq.clone(),
        r2: None,
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::Auto;
    let prof_standalone =
        run_single_pass_profile_compact(&idx, &decoy_mask, &tracked, None, &pcfg).unwrap();

    let joint_q_prefix = dir.path().join("joint_se_q/sample");
    let mut qcfg_joint = qcfg_standalone.clone();
    qcfg_joint.out_prefix = joint_q_prefix.clone();
    let joint_opts = JointOptions {
        quant: Some(qcfg_joint),
        discover: None,
    };

    let (mut prof_joint, pending_loris, mut pending_joint) =
        run_single_pass_joint_compact_deferred(
            &idx,
            &decoy_mask,
            &tracked,
            None,
            &pcfg,
            &joint_opts,
        )
        .unwrap();
    pending_loris.finish_all(&idx, &mut prof_joint);

    assert_eq!(prof_joint.total_reads, prof_standalone.total_reads);
    assert_eq!(prof_joint.mapped_reads, prof_standalone.mapped_reads);
    assert_eq!(
        prof_joint.variant_pass_reads,
        prof_standalone.variant_pass_reads
    );
    assert_eq!(prof_joint.resolved_strand_mode, StrandMode::ForwardFR);

    let sum_q_joint = pending_joint.finish_quant(&idx).unwrap().unwrap();
    assert_eq!(sum_q_joint.total_reads, sum_q_standalone.total_reads);
    assert_eq!(sum_q_joint.mapped_reads, sum_q_standalone.mapped_reads);
    assert_eq!(sum_q_joint.num_events, sum_q_standalone.num_events);
    assert_eq!(sum_q_joint.num_apa_genes, sum_q_standalone.num_apa_genes);

    for suf in [
        ".psi.gz",
        ".apa.gz",
        ".gene.tpm.gz",
        ".isoform.tpm.gz",
        ".jnc.gz",
        ".map.gz",
    ] {
        let p_base = std::path::PathBuf::from(format!("{}{suf}", standalone_q_prefix.display()));
        let p_joint = std::path::PathBuf::from(format!("{}{suf}", joint_q_prefix.display()));
        assert_eq!(
            read_gz_bytes(&p_base),
            read_gz_bytes(&p_joint),
            "SE joint {suf} must match standalone quantify_sample_with_apa byte-for-byte"
        );
    }

    // Verify default GTF-derived APA (enabled: true, pas_bed: None) matches standalone Langur byte-for-byte
    let gtf_apa_cfg = ApaConfig {
        enabled: true,
        pas_bed: None,
        ..ApaConfig::default()
    };
    let gtf_apa_idx = build_apa_index(&idx, &gtf_apa_cfg).unwrap();
    let standalone_gtf_prefix = dir.path().join("standalone_gtf_apa/sample");
    let mut qcfg_gtf_base = qcfg_standalone.clone();
    qcfg_gtf_base.out_prefix = standalone_gtf_prefix.clone();
    qcfg_gtf_base.apa = gtf_apa_cfg.clone();
    quantify_sample_with_apa(&idx, &qcfg_gtf_base, Some(&gtf_apa_idx)).unwrap();

    let joint_gtf_prefix = dir.path().join("joint_gtf_apa/sample");
    let mut qcfg_gtf_joint = qcfg_gtf_base.clone();
    qcfg_gtf_joint.out_prefix = joint_gtf_prefix.clone();
    let (_, _, mut pending_gtf) = run_single_pass_joint_compact_deferred(
        &idx,
        &decoy_mask,
        &tracked,
        None,
        &pcfg,
        &JointOptions {
            quant: Some(qcfg_gtf_joint),
            discover: None,
        },
    )
    .unwrap();
    pending_gtf.finish_quant(&idx).unwrap().unwrap();
    assert_eq!(
        read_gz_bytes(&std::path::PathBuf::from(format!(
            "{}.apa.gz",
            standalone_gtf_prefix.display()
        ))),
        read_gz_bytes(&std::path::PathBuf::from(format!(
            "{}.apa.gz",
            joint_gtf_prefix.display()
        ))),
        "GTF-derived joint .apa.gz (pas_bed: None) must match standalone Langur byte-for-byte"
    );
}
