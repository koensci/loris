//! `.lann` v1 companion binary annotation & cell-line fingerprint database.
//!
//! Stores canonical genomic-coordinate tracks (gnomAD exonic SNPs, REDIportal RNA editing sites,
//! ClinVar/CancerHotspots/CIViC hotspots, 3'-enriched cell-line & cohort SNP fingerprint panel
//! with packed 2-bit reference genotypes, monoallelic/problematic masked regions, and optional
//! `±20 bp` intronic splice flanks) in a 64-byte-aligned `bytemuck::Pod` mmap container.

pub mod build;
pub mod format;

pub use build::{build_lann_from_files, BuildDbConfig, BuildDbStats};
pub use format::{
    bind_lann_to_lidx, canonical_chrom, complement_base, decode_base_2bit, encode_base_2bit,
    pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon, write_lann,
    AnnChromRecord, AnnDbKind, AnnHeader, AnnSectionEntry, AnnSectionTag, AnnSummary,
    CellLineGenotype, CellLineRecord, FpSnpRecord, GnomadSnpRecord, HotspotRecord, LannBinding,
    LannBuffers, MaskedRegionKind, MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord,
    MmapAnn, RediSiteRecord, SpliceFlankRecord, StrRef, LANN_MAGIC, LANN_VERSION,
};
