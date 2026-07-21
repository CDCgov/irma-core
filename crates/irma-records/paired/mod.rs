pub mod zip_reads;

mod deinterleave;
mod header_error;
mod id_side;
mod interleave_or_continue;

pub use deinterleave::{DeinterleaveError, DeinterleavedPairedReads, DeinterleavedPairedReadsExt};
pub use header_error::PairedHeaderError;
pub use id_side::{ReadSide, check_paired_headers, get_molecular_id_side};
pub use interleave_or_continue::{InterleaveOrContinue, InterleaveOrContinueExt};
pub use zip_reads::{ZipPairedReadsError, ZipPairedReadsExt, ZipReadsError};

#[cfg(test)]
mod test;
