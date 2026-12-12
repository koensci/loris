//! Streaming I/O primitives for Loris.

pub mod fastq;

pub use fastq::{
    recommended_pool_capacity, PairedQualFastqReader, QualFastqChunk, QualFastqReader,
    DEFAULT_CHUNK_SIZE,
};
