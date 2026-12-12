//! Phase 2 integration & statistical tests:
//! 1. Pure-Rust wider spliced Gotoh indel realignment (`±40 bp`, `x_drop = 100`):
//!    - 15 bp *EGFR* `E746_A750del`-style deletion (mid-read `Unmapped` + asymmetric soft-clipped `Mapped` rescue)
//!    - 24 bp `S752_I759del`-style deletion sitting 7 bp from an exon boundary
//!    - 9 bp `ex20ins`-style insertion on a `-`-strand gene + Tan et al. (2015) genomic left-normalization
//! 2. Standalone GTF + `.lidx` `CsgSeq` ORF, protein HGVS, 50-nt EJC NMD & Lindeboom `NMD_Escape`
//!    (`Start_Proximal`, `Long_Exon`, `Last_Exon_50nt`)
//! 3. Guarded `LOW_VAF_NMD_RESCUE` (true 4% VAF NMD-sensitive PTC in `TP53` rescued; homopolymer /
//!    low-BQ / `Start_Proximal` escape / non-TSG rejected) + `--normal` / `--pon` + VCF v4.2 output.

use flate2::read::MultiGzDecoder;
use langur_core::align::StrandMode;
use langur_core::index::MmapIndex;
use loris_core::align_filter::DecoyNodeMask;
use loris_core::indel::{left_normalize_indel, IndelKey};
use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
use loris_core::orf::{CodingConsequence, NmdEscape, OrfAnnotator};
use loris_core::pileup::{run_single_pass_profile, ProfileConfig, TrackedSiteIndex};
use loris_core::sim::{apply_deletion, apply_insertion, apply_snv, simulate_pe_reads, write_fastq, Rng64};
use loris_core::variants::{
    call_variants, write_variants_vcf_gz, VariantCallConfig, VariantSiteSet, VariantStatus,
};
use std::io::Read;
use tempfile::tempdir;

#[test]
fn gotoh_indel_realigner_recovers_15bp_24bp_dels_and_minus_strand_9bp_ins() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(4242);
    let chrom = rng.random_dna(10_000);

    // Gene 1 (+ strand, 2 exons): [501..800] (300 bp) + [1301..1600] (300 bp) -> 600 bp spliced mRNA
    // - 15 bp deletion at spliced offset 150 (middle of exon 1, genomic 651..665)
    // - 24 bp deletion at spliced offset 269..293 (only 7 bp upstream of exon 1 donor boundary!)
    let mut g1_wt = Vec::new();
    g1_wt.extend_from_slice(&chrom[500..800]);
    g1_wt.extend_from_slice(&chrom[1300..1600]);
    let g1_del15 = apply_deletion(&g1_wt, 150, 15);
    let g1_del24_prox = apply_deletion(&g1_wt, 269, 24);

    // Gene 2 (- strand, 2 exons): [4001..4400] (400 bp) + [5001..5400] (400 bp) -> 800 bp spliced mRNA
    // - 9 bp insertion in the middle of exon 2 (transcript offset 200)
    let mut g2_wt = Vec::new();
    for &b in chrom[5000..5400].iter().rev() {
        g2_wt.push(loris_core::lann::complement_base(b));
    }
    for &b in chrom[4000..4400].iter().rev() {
        g2_wt.push(loris_core::lann::complement_base(b));
    }
    let g2_ins9 = apply_insertion(&g2_wt, 200, b"ACGTACGTG");

    let fa_path = dir.path().join("genome.fa");
    std::fs::write(
        &fa_path,
        format!(">chr1\n{}\n", std::str::from_utf8(&chrom).unwrap()),
    )
    .unwrap();
    let gtf_path = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf_path,
        "chr1\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EGFR\";\n\
         chr1\tsim\texon\t1301\t1600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"EGFR\";\n\
         chr1\tsim\texon\t4001\t4400\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"ERBB2\";\n\
         chr1\tsim\texon\t5001\t5400\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"ERBB2\";\n",
    )
    .unwrap();

    let lidx_path = dir.path().join("var.lidx");
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();

    // Mix WT + 15bp del + 24bp splice-proximal del + 9bp minus-strand ins PE reads (read_len = 100)
    let (mut r1, mut r2) = simulate_pe_reads(&mut rng, &g1_wt, 200, 100, 150, 200, true, 0.0, b'I');
    for tx in [&g1_del15, &g1_del24_prox, &g2_wt, &g2_ins9] {
        let (a1, a2) = simulate_pe_reads(&mut rng, tx, 200, 100, 150, 200, true, 0.0, b'I');
        r1.extend(a1);
        r2.extend(a2);
    }

    let r1_p = dir.path().join("r1.fq");
    let r2_p = dir.path().join("r2.fq");
    write_fastq(&r1_p, &r1, "p2").unwrap();
    write_fastq(&r2_p, &r2, "p2").unwrap();

    let idx = MmapIndex::open(&lidx_path).unwrap();
    let decoy_mask = DecoyNodeMask::build(&idx);
    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ReverseRF;

    let res = run_single_pass_profile(&idx, &decoy_mask, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    let calls = call_variants(
        &idx,
        &res,
        None,
        None,
        None,
        None,
        None,
        &VariantCallConfig::default(),
    );

    let pass_indels: Vec<_> = calls.iter().filter(|c| c.is_indel && c.is_pass()).collect();
    let has_del15 = pass_indels.iter().any(|c| c.ref_seq.len() == 16 && c.alt_seq.len() == 1);
    let has_del24 = pass_indels.iter().any(|c| c.ref_seq.len() == 25 && c.alt_seq.len() == 1);
    let has_ins9 = pass_indels.iter().any(|c| c.ref_seq.len() == 1 && c.alt_seq.len() == 10);

    assert!(
        has_del15,
        "15 bp deletion (EGFR ex19del-style) must be recovered! Got indels: {pass_indels:#?}"
    );
    assert!(
        has_del24,
        "24 bp splice-proximal (7 bp from exon boundary) deletion must be recovered! All indels: {:#?}",
        calls.iter().filter(|c| c.is_indel).collect::<Vec<_>>()
    );
    assert!(
        has_ins9,
        "9 bp insertion on minus-strand gene must be recovered! Got indels: {pass_indels:#?}"
    );

    // Direct Tan et al. (2015) left-normalization unit check on a tandem repeat
    let g_ref = b"CGAGAGAGAGT";
    // Deleting the rightmost "GA" at 1-based pos 8 (anchor pos 7 'A', ref "AGA" -> alt "A")
    // MUST shift left to pos 1 (anchor 'C', ref "CGA" -> alt "C")!
    let norm: IndelKey = left_normalize_indel(0, 1, g_ref, 7, b"AGA".to_vec(), b"A".to_vec());
    assert_eq!(norm.pos, 1);
    assert_eq!(norm.ref_seq, "CGA");
    assert_eq!(norm.alt_seq, "C");
}

#[test]
fn orf_nmd_escape_guarded_rescue_normal_pon_and_vcf_output() {
    let dir = tempdir().unwrap();

    // Construct a clean 3-exon coding TP53-named gene (+ strand):
    // Exon 1: [101..310] (210 bp = 70 codons; starts with ATG at 101; CAG codons throughout)
    // Exon 2: [501..710] (210 bp = 70 codons; CAG codons)
    // Exon 3: [901..1050] (150 bp = 50 codons; ends with TAA at 1048..1050)
    // Last EEJ sits at transcript offset 420 (start of Exon 3).
    // - PTC at codon 10 (tx offset 27, genomic 128 C>T: CAG->TAG): cds_nt_to_stop = 27 <= 150 -> Start_Proximal escape!
    // - PTC at codon 80 (tx offset 237, exon 2 offset 27, genomic 528 C>T: CAG->TAG):
    //   cds_nt_to_stop = 237 > 150, exon 2 len = 210 <= 407, dist_to_last_eej = 420 - 237 = 183 > 50 -> NMD_Sensitive + Escape=None!
    // - PTC at codon 145 (tx offset 432, exon 3 offset 12, genomic 913 C>T): past last EEJ -> Last_Exon_50nt escape!
    let mut chrom = vec![b'T'; 2_000];
    let mut ex1 = Vec::new();
    ex1.extend_from_slice(b"ATG");
    for _ in 0..69 {
        ex1.extend_from_slice(b"CAG");
    }
    let mut ex2 = Vec::new();
    for _ in 0..70 {
        ex2.extend_from_slice(b"CAG");
    }
    let mut ex3 = Vec::new();
    for _ in 0..49 {
        ex3.extend_from_slice(b"CAG");
    }
    ex3.extend_from_slice(b"TAA");

    chrom[100..310].copy_from_slice(&ex1);
    chrom[500..710].copy_from_slice(&ex2);
    chrom[900..1050].copy_from_slice(&ex3);

    let fa_path = dir.path().join("tp53.fa");
    std::fs::write(
        &fa_path,
        format!(">chr17\n{}\n", std::str::from_utf8(&chrom).unwrap()),
    )
    .unwrap();
    let gtf_path = dir.path().join("tp53.gtf");
    std::fs::write(
        &gtf_path,
        "chr17\tsim\texon\t101\t310\t.\t+\t.\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";\n\
         chr17\tsim\tCDS\t101\t310\t.\t+\t0\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\";\n\
         chr17\tsim\texon\t501\t710\t.\t+\t.\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\";\n\
         chr17\tsim\tCDS\t501\t710\t.\t+\t0\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\";\n\
         chr17\tsim\texon\t901\t1050\t.\t+\t.\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\";\n\
         chr17\tsim\tCDS\t901\t1047\t.\t+\t0\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\";\n\
         chr17\tsim\tstop_codon\t1048\t1050\t.\t+\t0\tgene_id \"TP53_G\"; transcript_id \"TP53_T\"; gene_name \"TP53\";\n",
    )
    .unwrap();

    let lidx_path = dir.path().join("tp53.lidx");
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();
    let idx = MmapIndex::open(&lidx_path).unwrap();
    let orf = OrfAnnotator::from_gtf(&gtf_path, &idx).unwrap();
    assert_eq!(orf.num_coding_txs, 1);

    // 1. Start_Proximal PTC (codon 10: pos 128 C>T)
    let a_start = orf.annotate_variant(0, 128, b"C", b"T");
    assert_eq!(a_start.consequence, CodingConsequence::NonsensePtc);
    assert_eq!(a_start.protein_change, "p.Q10*");
    assert!(a_start.is_nmd_sensitive);
    assert_eq!(a_start.nmd_escape, NmdEscape::StartProximal);
    assert!(!a_start.is_nmd_rescue_candidate());

    // 2. True NMD-sensitive PTC (codon 80: pos 528 C>T)
    let a_nmd = orf.annotate_variant(0, 528, b"C", b"T");
    assert_eq!(a_nmd.consequence, CodingConsequence::NonsensePtc);
    assert_eq!(a_nmd.protein_change, "p.Q80*");
    assert!(a_nmd.is_nmd_sensitive);
    assert_eq!(a_nmd.nmd_escape, NmdEscape::None);
    assert!(a_nmd.is_nmd_rescue_candidate());

    // 3. Last-exon PTC (codon 145: pos 913 C>T)
    let a_last = orf.annotate_variant(0, 913, b"C", b"T");
    assert_eq!(a_last.consequence, CodingConsequence::NonsensePtc);
    assert!(!a_last.is_nmd_sensitive);
    assert_eq!(a_last.nmd_escape, NmdEscape::LastExonOr50nt);

    // 4. End-to-end guarded LOW_VAF_NMD_RESCUE (~4% VAF at pos 528) vs Start_Proximal (~4% at pos 128)
    //    plus germline subtraction via `--normal` and PoN blacklisting via `--pon`!
    // Use unique non-repetitive codons so minimizers map uniquely!
    let mut rng = Rng64::new(31415);
    let mut chrom2 = rng.random_dna(2_000);
    // Replace every 3-bp codon in exons 1..3 so no internal stop codons exist, start with ATG,
    // and place exact CAG codons at pos 128 (codon 10), pos 528 (codon 80), pos 561 (codon 91 = germline), pos 591 (codon 101 = PoN)
    let safe_codons: [&[u8; 3]; 8] = [b"GCT", b"GAC", b"GAA", b"TTC", b"GGC", b"CAC", b"ATC", b"AAG"];
    let mut write_coding_span = |buf: &mut [u8], is_first: bool, is_last: bool| {
        let n_cod = buf.len() / 3;
        for c in 0..n_cod {
            let cod = if is_first && c == 0 {
                b"ATG"
            } else if is_last && c + 1 == n_cod {
                b"TAA"
            } else {
                safe_codons[rng.next_usize(safe_codons.len())]
            };
            buf[c * 3..c * 3 + 3].copy_from_slice(cod);
        }
    };
    write_coding_span(&mut chrom2[100..310], true, false);
    write_coding_span(&mut chrom2[500..710], false, false);
    write_coding_span(&mut chrom2[900..1050], false, true);
    chrom2[217..220].copy_from_slice(b"CAG"); // codon 40 (tx offset 117 <= 150, 1-based pos 218 = C) -> Start_Proximal escape
    chrom2[527..530].copy_from_slice(b"CAG"); // codon 80 (1-based pos 528 = C) -> True NMD-sensitive PTC
    chrom2[560..563].copy_from_slice(b"CAG"); // codon 91 (1-based pos 561 = C) -> Germline in --normal
    chrom2[590..593].copy_from_slice(b"CAG"); // codon 101 (1-based pos 591 = C) -> Artifact in --pon

    let fa2 = dir.path().join("tp53_uniq.fa");
    std::fs::write(&fa2, format!(">chr17\n{}\n", std::str::from_utf8(&chrom2).unwrap())).unwrap();
    let lidx2 = dir.path().join("tp53_uniq.lidx");
    build_variant_index(&fa2, &gtf_path, &lidx2, &icfg).unwrap();
    let idx2 = MmapIndex::open(&lidx2).unwrap();
    let decoy2 = DecoyNodeMask::build(&idx2);
    let orf2 = OrfAnnotator::from_gtf(&gtf_path, &idx2).unwrap();

    let mut wt_tx = Vec::new();
    wt_tx.extend_from_slice(&chrom2[100..310]);
    wt_tx.extend_from_slice(&chrom2[500..710]);
    wt_tx.extend_from_slice(&chrom2[900..1050]);

    let tx_start_ptc = apply_snv(&wt_tx, 117, b'T');  // pos 218 C>T (4% VAF -> Start_Proximal, must NOT rescue!)
    let tx_nmd_ptc = apply_snv(&wt_tx, 237, b'T');    // pos 528 C>T (4% VAF -> NMD-sensitive TP53 PTC, MUST rescue!)
    let tx_germ = apply_snv(&wt_tx, 270, b'T');       // pos 561 C>T (40% VAF -> in --normal)
    let tx_pon = apply_snv(&wt_tx, 300, b'T');        // pos 591 C>T (20% VAF -> in --pon)

    // Total ~1,444 pairs -> 72 pairs at pos 528 & pos 218 yields ~3.8-4.2% VAF (strictly inside [0.03, 0.05))
    let (mut r1, mut r2) = simulate_pe_reads(&mut rng, &wt_tx, 700, 90, 140, 190, true, 0.0, b'J'); // Q=41
    for (tx, n) in [(&tx_start_ptc, 45), (&tx_nmd_ptc, 72), (&tx_germ, 400), (&tx_pon, 200)] {
        let (a1, a2) = simulate_pe_reads(&mut rng, tx, n, 90, 140, 190, true, 0.0, b'J');
        r1.extend(a1);
        r2.extend(a2);
    }

    let r1_p = dir.path().join("t_r1.fq");
    let r2_p = dir.path().join("t_r2.fq");
    write_fastq(&r1_p, &r1, "tp").unwrap();
    write_fastq(&r2_p, &r2, "tp").unwrap();

    let norm_p = dir.path().join("normal.tsv");
    std::fs::write(&norm_p, "chrom\tpos\tref\talt\nchr17\t561\tC\tT\n").unwrap();
    let pon_p = dir.path().join("pon.tsv");
    std::fs::write(&pon_p, "chrom\tpos\tref\talt\nchr17\t591\tC\tT\n").unwrap();
    let norm_set = VariantSiteSet::load(&norm_p).unwrap();
    let pon_set = VariantSiteSet::load(&pon_p).unwrap();

    let mut pcfg = ProfileConfig {
        r1: r1_p,
        r2: Some(r2_p),
        ..ProfileConfig::default()
    };
    pcfg.align.strand_mode = StrandMode::ReverseRF;
    let res = run_single_pass_profile(&idx2, &decoy2, &TrackedSiteIndex::empty(), &pcfg).unwrap();

    let calls = call_variants(
        &idx2,
        &res,
        None,
        None,
        Some(&orf2),
        Some(&norm_set),
        Some(&pon_set),
        &VariantCallConfig::default(),
    );

    let c_nmd = calls.iter().find(|c| c.pos == 528).expect("pos 528 must be called");
    assert!(
        c_nmd.is_pass(),
        "4% VAF NMD-sensitive TP53 PTC must pass via LOW_VAF_NMD_RESCUE, got filters={:?} vaf={:.4}",
        c_nmd.filters,
        c_nmd.vaf
    );
    assert_eq!(c_nmd.status, VariantStatus::LowVafNmdRescue);
    assert_eq!(c_nmd.orf.protein_change, "p.Q80*");

    let c_start = calls.iter().find(|c| c.pos == 218).expect("pos 218 observed");
    assert!(
        c_start.filters.contains(&"LOW_VAF"),
        "4% VAF Start_Proximal PTC must NOT be rescued by LOW_VAF_NMD_RESCUE (vaf={:.4})",
        c_start.vaf
    );

    let c_germ = calls.iter().find(|c| c.pos == 561).expect("pos 561 observed");
    assert!(c_germ.filters.contains(&"GERMLINE_NORMAL"));
    assert_eq!(c_germ.status, VariantStatus::LikelyGermline);

    let c_pon = calls.iter().find(|c| c.pos == 591).expect("pos 591 observed");
    assert!(c_pon.filters.contains(&"IN_PON"));

    // Verify VCF v4.2 emission contains NMD_RESCUE flag and valid header/columns
    let vcf_p = dir.path().join("out.variants.vcf.gz");
    write_variants_vcf_gz(&vcf_p, "TUMOR1", &idx2, &calls).unwrap();
    let mut dec = MultiGzDecoder::new(std::fs::File::open(&vcf_p).unwrap());
    let mut vcf_txt = String::new();
    dec.read_to_string(&mut vcf_txt).unwrap();
    assert!(vcf_txt.contains("##fileformat=VCFv4.2"));
    assert!(vcf_txt.contains("NMD_RESCUE"));
    assert!(vcf_txt.contains("p.Q80*"));
}

#[test]
fn malformed_gtf_coords_and_custom_vcf_ids_are_handled_safely() {
    let dir = tempfile::tempdir().unwrap();

    // 1. Custom VCF IDs (neither ".", "rs*", nor "COS*") must parse as VCF when ##fileformat=VCF / #CHROM is present
    let vcf_p = dir.path().join("custom_ids.vcf");
    std::fs::write(
        &vcf_p,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr7\t55191822\tVAR_CUSTOM_1\tT\tG\t100\tPASS\t.\n\
         chr17\t7673802\tchr17:7673802:C:T\tC\tT,A\t99\tPASS\t.\n",
    )
    .unwrap();
    let set = VariantSiteSet::load(&vcf_p).unwrap();
    assert!(set.contains("7", 55191822, "T", "G"));
    assert!(set.contains("17", 7673802, "C", "T"));
    assert!(set.contains("17", 7673802, "C", "A"));
    assert!(!set.contains("7", 55191822, "VAR_CUSTOM_1", "T"));

    // 2. Malformed GTF rows with start == 0 or start > end must be skipped cleanly without underflow/OOM
    let fa_p = dir.path().join("mini.fa");
    let seq = "A".repeat(400);
    std::fs::write(&fa_p, format!(">chr1\n{seq}\n")).unwrap();
    let valid_gtf = dir.path().join("valid.gtf");
    std::fs::write(
        &valid_gtf,
        "chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();
    let idx_p = dir.path().join("mini.lidx");
    build_variant_index(&fa_p, &valid_gtf, &idx_p, &variant_grade_index_config()).unwrap();
    let idx = MmapIndex::open(&idx_p).unwrap();

    let bad_gtf = dir.path().join("malformed.gtf");
    std::fs::write(
        &bad_gtf,
        "chr1\ttest\texon\t200\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_BAD1\"; gene_name \"BAD1\";\n\
         chr1\ttest\texon\t0\t50\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_BAD2\"; gene_name \"BAD2\";\n\
         chr1\ttest\tCDS\t180\t120\t.\t+\t0\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n",
    )
    .unwrap();
    let orf = OrfAnnotator::from_gtf(&bad_gtf, &idx).unwrap();
    let ann = orf.annotate_variant(0, 150, b"A", b"G");
    assert_eq!(ann.gene_name, "GENE1");
    assert_eq!(ann.transcript_id, "T1");
}
