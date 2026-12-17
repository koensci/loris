//! Streaming I/O primitives for Loris.

pub mod fastq;

pub(crate) use fastq::BoundedWorkQueue;
pub use fastq::{
    recommended_pool_capacity, PairedQualFastqReader, QualFastqChunk, QualFastqReader,
    DEFAULT_CHUNK_SIZE,
};
pub use genomics_core::io::bgzf::BgzfWriter;
