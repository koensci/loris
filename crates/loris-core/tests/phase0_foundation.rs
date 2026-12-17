//! Phase 0 integration & regression tests:
//! - `.lann` v1 mmap container round-trip, CRC32 corruption checks, and lookup queries
//! - Open-license `build-db` compiler (gnomAD, REDIportal, ClinVar, Hotspots, DepMap/CCLE + Cellosaurus)
//! - Variant-grade `.lidx v2` index preset & `.lann` <-> `.lidx` REF validation (`+`/`-` strands & mismatch guard)
//! - Decoupled `keep_qual`-only streaming FASTQ reader (plain, multi-gz, CRLF, 2 MB boundary, FIFO)
//! - Deterministic synthetic read/variant/indel/mixture simulator

use flate2::write::GzEncoder;
use flate2::Compression;
use langur_core::index::MmapIndex;
use loris_core::index_preset::{build_variant_index, variant_grade_index_config};
use loris_core::io::{
    recommended_pool_capacity, PairedQualFastqReader, QualFastqChunk, QualFastqReader,
    DEFAULT_CHUNK_SIZE,
};
use loris_core::lann::{
    bind_lann_to_lidx, bind_lann_to_lidx_with_force, build_gann_from_files, build_lann_from_files,
    canonical_chrom, write_lann, AnnChromRecord, AnnFormat, BuildDbConfig, CellLineGenotype,
    FpSnpRecord, LannBuffers, MmapAnn, LANN_MAGIC,
};
use loris_core::sim::{
    apply_deletion, apply_insertion, apply_snv, simulate_mixture_snp_counts, simulate_pe_reads,
    write_fastq, Rng64,
};
use loris_core::LorisError;
use std::io::Write;
use tempfile::tempdir;

#[test]
fn lann_build_open_lookup_and_crc32_corruption_guards() {
    let dir = tempdir().unwrap();

    let gnomad_vcf = dir.path().join("gnomad.vcf");
    std::fs::write(
        &gnomad_vcf,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG\t.\tPASS\tAF_popmax=0.25\n\
         chr1\t200\t.\tC\tT\t.\tPASS\tAF=0.00001\n\
         chr1\t300\t.\tG\tA\t.\tLowQual\tAF_popmax=0.40\n\
         chrX\t500\t.\tT\tC\t.\tPASS\tAF_grpmax=0.35\n",
    )
    .unwrap();

    let redi_tsv = dir.path().join("redi.tsv");
    std::fs::write(
        &redi_tsv,
        "Region\tPosition\tRef\tEd\tStrand\tRepeat\n\
         chr1\t150\tA\tG\t+\tAluSx\n\
         chr1\t400\tA\tG\t+\tNonRep\n",
    )
    .unwrap();

    let clinvar_vcf = dir.path().join("clinvar.vcf");
    std::fs::write(
        &clinvar_vcf,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr7\t55174772\t.\tGGAATTAAGAGAAGCAA\tG\t.\tPASS\tCLNSIG=Pathogenic;GENEINFO=EGFR:1956\n\
         chr7\t55191822\t.\tT\tG\t.\tPASS\tCLNSIG=Benign;GENEINFO=EGFR:1956\n",
    )
    .unwrap();

    let hotspots_tsv = dir.path().join("hotspots.tsv");
    std::fs::write(
        &hotspots_tsv,
        "chrom\tpos\tref\talt\tgene\tlabel\tflags\n\
         chr17\t7674220\tC\tT\tTP53\tR248Q\ttsg,civic\n",
    )
    .unwrap();

    let meta_csv = dir.path().join("Model.csv");
    std::fs::write(
        &meta_csv,
        "ModelID,PatientID,CellLineName,OncotreeLineage,Sex,MSIStatus\n\
         ACH-000681,PT-A549,A549,Lung,Male,MSS\n\
         ACH-000999,PT-HELA,HeLa,Cervix,Female,MSS\n\
         ACH-000971,PT-HCT116,HCT116,Bowel,Male,MSI-H\n",
    )
    .unwrap();

    let cellosaurus_tsv = dir.path().join("cellosaurus.tsv");
    std::fs::write(
        &cellosaurus_tsv,
        "cell_line_name\tpatient_id\tsynonyms\n\
         HeLa\tCVCL_0030_CLUSTER\tHEp-2;KB\n",
    )
    .unwrap();

    // Multi-sample VCF for cell-line genotypes (includes chr1:400 which collides with REDIportal and must be purged!)
    let gt_vcf = dir.path().join("cell_lines.vcf");
    std::fs::write(
        &gt_vcf,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tACH-000681\tACH-000999\tACH-000971\n\
         chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\n\
         chr1\t400\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\n\
         chrX\t500\t.\tT\tC\t.\tPASS\t.\tGT\t1/1\t0/1\t./.\n",
    )
    .unwrap();

    let out_gann = dir.path().join("test.gann");
    let cfg = BuildDbConfig {
        gnomad_path: Some(gnomad_vcf),
        rediportal_path: Some(redi_tsv),
        clinvar_path: Some(clinvar_vcf),
        hotspots_path: Some(hotspots_tsv),
        cell_lines_meta_path: Some(meta_csv),
        cellosaurus_synonyms_path: Some(cellosaurus_tsv),
        cell_lines_gt_path: Some(gt_vcf),
        include_builtin_grch38_masks: true,
        purge_editing_fp_snps: true,
        ..BuildDbConfig::default()
    };

    let stats = build_gann_from_files(&out_gann, &cfg).unwrap();
    assert_eq!(stats.num_gnomad_snps, 2); // chr1:200 below min_af, chr1:300 LowQual
    assert_eq!(stats.num_common_baf_snps, 2);
    assert_eq!(stats.num_redi_sites, 2);
    assert_eq!(stats.num_hotspots, 2); // EGFR ex19del Pathogenic + TP53 R248Q (Benign filtered)
    assert_eq!(stats.num_fp_snps_purged_editing, 1); // chr1:400 purged!
    assert_eq!(stats.num_fp_snps, 2); // chr1:100 and chrX:500
    assert_eq!(stats.num_cell_lines, 3);
    assert!(stats.num_masked_regions >= 10);

    let ann = MmapAnn::open(&out_gann).unwrap();
    assert_eq!(ann.format(), AnnFormat::GannV1);
    assert_eq!(ann.format().as_str(), "genomics-rs .gann v1");
    assert_eq!(ann.fp_snps().len(), 2);
    assert_eq!(ann.cell_lines().len(), 3);

    // Verify packed 2-bit genotypes across all 3 cell lines
    // Sorted chrom canonical order: "1" comes before "X"
    let chr1_id = ann
        .chrom_canonical_names()
        .iter()
        .position(|c| c == "1")
        .unwrap() as u32;
    let chrx_id = ann
        .chrom_canonical_names()
        .iter()
        .position(|c| c == "X")
        .unwrap() as u32;
    assert_eq!(ann.lookup_gnomad(chr1_id, 100, b'G').unwrap().af_popmax, 0.25);
    assert!(ann.lookup_redi(chr1_id, 150, b'G').unwrap().is_alu());
    assert!(ann.chrom_fp_snps(chrx_id)[0].is_chrx());

    // fp_idx 0 = chr1:100, fp_idx 1 = chrX:500
    assert_eq!(ann.cell_line_genotype(0, 0), CellLineGenotype::HomRef);
    assert_eq!(ann.cell_line_genotype(1, 0), CellLineGenotype::Het);
    assert_eq!(ann.cell_line_genotype(2, 0), CellLineGenotype::HomAlt);
    assert_eq!(ann.cell_line_genotype(0, 1), CellLineGenotype::HomAlt);
    assert_eq!(ann.cell_line_genotype(1, 1), CellLineGenotype::Het);
    assert_eq!(ann.cell_line_genotype(2, 1), CellLineGenotype::Missing);

    // Verify Cellosaurus synonym & PatientID cluster applied to HeLa
    let hela = &ann.cell_lines()[1];
    assert_eq!(ann.get_str(hela.name), "HeLa");
    assert_eq!(ann.get_str(hela.patient_id), "CVCL_0030_CLUSTER");
    assert_eq!(ann.get_str(hela.synonyms), "HEp-2;KB");

    // Verify built-in HLA mask works
    let chr6_id = ann
        .chrom_canonical_names()
        .iter()
        .position(|c| c == "6")
        .unwrap() as u32;
    let hla = ann.lookup_masked_region(chr6_id, 30_000_000).unwrap();
    assert_eq!(ann.get_str(hla.label), "HLA_6p21");

    // Corrupt a single byte in the middle of the file -> must fail CRC32 check!
    let mut raw = std::fs::read(&out_gann).unwrap();
    let mid = raw.len() / 2;
    raw[mid] ^= 0x01;
    let corrupt_path = dir.path().join("corrupt.gann");
    std::fs::write(&corrupt_path, &raw).unwrap();
    assert!(matches!(
        MmapAnn::open(&corrupt_path),
        Err(LorisError::InvalidAnn(_))
    ));

    // Legacy `.lann v1` (`LORISAN1`) & `.sann v1` (`SPURAN01`) backwards-compatibility roundtrip
    let mut pool = genomics_core::container::StringPoolBuilder::new();
    let c_raw = pool.push("chr1");
    let c_can = pool.push("1");
    let legacy_lann = dir.path().join("legacy.lann");
    write_lann(
        &legacy_lann,
        &LannBuffers {
            string_pool: pool.into_bytes(),
            chroms: vec![AnnChromRecord {
                name: c_raw,
                canonical_name: c_can,
                gnomad_offset: 0,
                gnomad_count: 0,
                redi_offset: 0,
                redi_count: 0,
                hotspot_offset: 0,
                hotspot_count: 0,
                fp_offset: 0,
                fp_count: 1,
                mask_offset: 0,
                mask_count: 0,
                flank_offset: 0,
                flank_count: 0,
            }],
            fp_snps: vec![FpSnpRecord::new(0, 100, 0.35, 0, 2, 0)],
            microbial_k: 25,
            microbial_stride_shift: 3,
            ..LannBuffers::default()
        },
    )
    .unwrap();
    assert_eq!(&std::fs::read(&legacy_lann).unwrap()[..8], &LANN_MAGIC);
    let opened_lann = MmapAnn::open(&legacy_lann).unwrap();
    assert_eq!(opened_lann.format(), AnnFormat::LannV1);
    assert_eq!(opened_lann.chrom_fp_snps(0).len(), 1);

    let mut spool = genomics_core::container::StringPoolBuilder::new();
    let sc_raw = spool.push("chr1");
    let legacy_sann = dir.path().join("legacy.sann");
    genomics_anno::ann::write_sann(
        &legacy_sann,
        &genomics_anno::ann::SannBuffers {
            string_pool: spool.into_bytes(),
            chroms: vec![genomics_anno::ann::SannChromRecord { name: sc_raw }],
            fp_snps: vec![FpSnpRecord::new(0, 100, 0.35, 0, 2, 0)],
            microbial_k: 25,
            microbial_stride_shift: 3,
            ..genomics_anno::ann::SannBuffers::default()
        },
    )
    .unwrap();
    let opened_sann = MmapAnn::open(&legacy_sann).unwrap();
    assert_eq!(opened_sann.format(), AnnFormat::SannV1);
    assert_eq!(opened_sann.chrom_fp_snps(0).len(), 1);
}

#[test]
fn variant_index_preset_and_lann_ref_validation_plus_minus_strands() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(42);
    let mut chrom = rng.random_dna(8_000);

    // Gene 1 (+ strand): 2 exons [501..800] and [1201..1500]
    // Gene 2 (- strand): 2 exons [2001..2300] and [2701..3000]
    // Processed pseudogene copy of Gene 1 spliced sequence placed at [5001..5600] with 1 PSV
    let mut pseudo = Vec::new();
    pseudo.extend_from_slice(&chrom[500..800]);
    pseudo.extend_from_slice(&chrom[1200..1500]);
    pseudo[150] = if pseudo[150] == b'A' { b'G' } else { b'A' };
    chrom[5000..5600].copy_from_slice(&pseudo);

    let fa_path = dir.path().join("genome.fa");
    let mut fa = String::from(">chr1\n");
    fa.push_str(std::str::from_utf8(&chrom).unwrap());
    fa.push('\n');
    std::fs::write(&fa_path, &fa).unwrap();

    let gtf_path = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf_path,
        "chr1\tsim\texon\t501\t800\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t1201\t1500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"GENE1\";\n\
         chr1\tsim\texon\t2001\t2300\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"GENE2\";\n\
         chr1\tsim\texon\t2701\t3000\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\"; gene_name \"GENE2\";\n",
    )
    .unwrap();

    let lidx_path = dir.path().join("var.lidx");
    let mut icfg = variant_grade_index_config();
    icfg.minimizer_k = 13;
    icfg.minimizer_w = 5;
    let istats = build_variant_index(&fa_path, &gtf_path, &lidx_path, &icfg).unwrap();
    assert_eq!(istats.num_genes, 2);
    assert!(
        istats.num_decoys >= 1,
        "variant-grade preset must capture processed pseudogene decoy"
    );

    // Build a matching .lann using "1" (no chr prefix) with 10 true REF bases spanning BOTH + and - strand genes
    let mut good_fp = String::from("chrom\tpos\tref\talt\tmaf\n");
    let mut bad_fp = String::from("chrom\tpos\tref\talt\tmaf\n");
    let test_positions: [u32; 10] = [520, 600, 750, 1250, 1450, 2050, 2150, 2250, 2750, 2950];
    for &p in &test_positions {
        let r = chrom[(p - 1) as usize] as char;
        let alt = if r == 'A' { 'G' } else { 'A' };
        let wrong_r = if r == 'A' { 'C' } else { 'A' };
        let wrong_alt = if wrong_r == 'A' { 'G' } else { 'T' };
        good_fp.push_str(&format!("1\t{p}\t{r}\t{alt}\t0.40\n"));
        bad_fp.push_str(&format!("1\t{p}\t{wrong_r}\t{wrong_alt}\t0.40\n"));
    }

    let good_fp_path = dir.path().join("good_fp.tsv");
    let bad_fp_path = dir.path().join("bad_fp.tsv");
    std::fs::write(&good_fp_path, &good_fp).unwrap();
    std::fs::write(&bad_fp_path, &bad_fp).unwrap();

    let good_lann = dir.path().join("good.lann");
    build_lann_from_files(
        &good_lann,
        &BuildDbConfig {
            fp_snps_path: Some(good_fp_path),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();

    let bad_lann = dir.path().join("bad.lann");
    build_lann_from_files(
        &bad_lann,
        &BuildDbConfig {
            fp_snps_path: Some(bad_fp_path),
            include_builtin_grch38_masks: false,
            ..BuildDbConfig::default()
        },
    )
    .unwrap();

    let idx = MmapIndex::open(&lidx_path).unwrap();
    let ann_good = MmapAnn::open(&good_lann).unwrap();
    let binding = bind_lann_to_lidx(&ann_good, &idx).unwrap();
    assert_eq!(binding.ref_sites_checked, 10);
    assert_eq!(binding.ref_sites_mismatched, 0);
    assert_eq!(canonical_chrom("chrM"), "MT");

    let ann_bad = MmapAnn::open(&bad_lann).unwrap();
    assert!(matches!(
        bind_lann_to_lidx(&ann_bad, &idx),
        Err(LorisError::RefMismatch(_))
    ));
    let forced = bind_lann_to_lidx_with_force(&ann_bad, &idx, true).unwrap();
    assert_eq!(forced.ref_sites_checked, 10);
    assert_eq!(forced.ref_sites_mismatched, 10);
}

#[test]
fn qual_only_fastq_reader_edge_cases_boundary_and_multigz() {
    let dir = tempdir().unwrap();

    // 1. Plain FASTQ with CRLF, trailing blank lines, and missing trailing newline
    let edge_fq = dir.path().join("edge.fastq");
    std::fs::write(
        &edge_fq,
        b"@r1 comment\nACGTACGT\n+\nIIIIIIII\n\
          @r2\tmore\r\nTGCATGCA\r\n+\r\nJJJJJJJJ\r\n\
          @r3\nGGGGCCCC\n+\nKKKKKKKK",
    )
    .unwrap();

    let mut rdr = QualFastqReader::open(&edge_fq, false).unwrap();
    let mut chunk = QualFastqChunk::with_capacity(2);
    rdr.fill_chunk(&mut chunk, 2).unwrap();
    assert_eq!(chunk.len(), 2);
    assert_eq!(chunk.seq(0), b"ACGTACGT");
    assert_eq!(chunk.qual(0), b"IIIIIIII");
    assert_eq!(chunk.seq(1), b"TGCATGCA");
    assert_eq!(chunk.qual(1), b"JJJJJJJJ");

    rdr.fill_chunk(&mut chunk, 2).unwrap();
    assert_eq!(chunk.len(), 1);
    assert_eq!(chunk.seq(0), b"GGGGCCCC");
    assert_eq!(chunk.qual(0), b"KKKKKKKK");

    rdr.fill_chunk(&mut chunk, 2).unwrap();
    assert!(chunk.is_empty());

    // 2. Large file (> 2.3 MB) crossing 2 MB BufReader boundary with '@' and '+' qualities
    let big_fq = dir.path().join("big.fastq");
    let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let qual_at = "@IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
    let qual_pl = "+JJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJJ";
    let n_recs = 14_000usize;
    let mut body = String::with_capacity(n_recs * 180);
    for i in 0..n_recs {
        let q = if i.is_multiple_of(2) { qual_at } else { qual_pl };
        body.push_str(&format!("@read_{i} extra\n{seq}\n+\n{q}\n"));
    }
    std::fs::write(&big_fq, body.as_bytes()).unwrap();

    let mut big_rdr = QualFastqReader::open(&big_fq, false).unwrap();
    let mut big_chunk = QualFastqChunk::with_capacity(DEFAULT_CHUNK_SIZE);
    let mut seen = 0usize;
    loop {
        big_rdr.fill_chunk(&mut big_chunk, DEFAULT_CHUNK_SIZE).unwrap();
        if big_chunk.is_empty() {
            break;
        }
        for i in 0..big_chunk.len() {
            assert_eq!(big_chunk.seq(i), seq.as_bytes());
            let exp_q = if seen.is_multiple_of(2) { qual_at } else { qual_pl };
            assert_eq!(big_chunk.qual(i), exp_q.as_bytes());
            seen += 1;
        }
    }
    assert_eq!(seen, n_recs);
    assert_eq!(recommended_pool_capacity(8), 14);

    // 3. Multi-member gzipped paired FASTQs
    let r1_gz = dir.path().join("r1.fastq.gz");
    let r2_gz = dir.path().join("r2.fastq.gz");
    for (p, s1, s2) in [
        (&r1_gz, b"@a\nAAAA\n+\nIIII\n", b"@b\nCCCC\n+\nJJJJ\n"),
        (&r2_gz, b"@a\nTTTT\n+\nIIII\n", b"@b\nGGGG\n+\nJJJJ\n"),
    ] {
        let mut raw = Vec::new();
        for rec in [s1.as_slice(), s2.as_slice()] {
            let mut enc = GzEncoder::new(&mut raw, Compression::fast());
            enc.write_all(rec).unwrap();
            enc.finish().unwrap();
        }
        std::fs::write(p, &raw).unwrap();
    }
    let mut pe = PairedQualFastqReader::open(&r1_gz, &r2_gz, false).unwrap();
    let mut c1 = QualFastqChunk::with_capacity(16);
    let mut c2 = QualFastqChunk::with_capacity(16);
    pe.fill_chunks(&mut c1, &mut c2, 16).unwrap();
    assert_eq!(c1.len(), 2);
    assert_eq!(c1.seq(0), b"AAAA");
    assert_eq!(c2.seq(0), b"TTTT");
    assert_eq!(c1.seq(1), b"CCCC");
    assert_eq!(c2.seq(1), b"GGGG");
}

#[test]
fn synthetic_variant_indel_and_mixture_simulator_smoke() {
    let dir = tempdir().unwrap();
    let mut rng = Rng64::new(12345);
    let tx = rng.random_dna(1_000);

    let tx_snv = apply_snv(&tx, 400, if tx[400] == b'A' { b'G' } else { b'A' });
    assert_ne!(tx_snv[400], tx[400]);

    let tx_del = apply_deletion(&tx, 300, 18); // EGFR ex19del-style 18 bp deletion
    assert_eq!(tx_del.len(), tx.len() - 18);

    let tx_ins = apply_insertion(&tx, 600, b"ACGTACGTA"); // 9 bp ex20ins-style insertion
    assert_eq!(tx_ins.len(), tx.len() + 9);

    let (r1, r2) = simulate_pe_reads(&mut rng, &tx_del, 200, 100, 180, 250, true, 0.001, b'I');
    assert_eq!(r1.len(), 200);
    assert_eq!(r2.len(), 200);
    let r1_p = dir.path().join("sim_r1.fq");
    write_fastq(&r1_p, &r1, "sim").unwrap();
    let mut qr = QualFastqReader::open(&r1_p, false).unwrap();
    let mut ch = QualFastqChunk::with_capacity(256);
    qr.fill_chunk(&mut ch, 256).unwrap();
    assert_eq!(ch.len(), 200);

    // 10% contamination of Line B (HomAlt) into Line A (HomRef) at depth 1000 -> ~100 ALT reads
    let (ref_c, alt_c) = simulate_mixture_snp_counts(
        &mut rng,
        CellLineGenotype::HomRef,
        CellLineGenotype::HomAlt,
        0.10,
        1_000,
        0.5,
        0.001,
    );
    assert_eq!(ref_c + alt_c, 1_000);
    assert!((70..=135).contains(&alt_c), "expected ~100 alt reads, got {alt_c}");
}
