# IRMA-core Changelog

All notable changes to this project will be documented in this file. The format
is roughly based on [Keep a Changelog], and this project tries to adheres to
[Semantic Versioning]. For IRMA vs IRMA-core compatibility, please see the
[version matrix](VERSION_MATRIX.md).

## [0.13.0-dev] - TBD

### Added

- Added standalone `read-stats` subprocess for computing basic statistics about
  FASTQ reads
- Added `InterleaveOrContinue` iterator (similar to `Itertools::interleave`)
- Added `ReadFileZipStdin` as a reader, and allow it to be created with
  `InputOptions`
- Added `FastXReader::from_bufreader`
- Added implementations of `WriteRecord` for `SamData` and `SamDataView`
- Added `as_ref` and `as_mut` methods to `WithContext`, supporting `map_inner`
  on references rather than just owned inner types
- Added `get`, `get_mut`, and `into_inner` for accessing inner type of
  `WithContext`, and `context` for accessing the context
- `WithContext::run_with_context` now takes `self` rather than `&mut self` (use
  `as_mut` to get previous behavior)
- Exposed additional methods on `WithContext` for `BufReader`, `BufWriter`, and `SamReader`
- Added `WithContext::try_map_inner` for fallible transformations of the inner
  type
- Implemented `Finish` for `BamWriter`
- Added `WriteFileZip` for writing to a regular file or a zipped file
- Added warning in `sampler` for read targets above 100 million if reservoir
  sampling is occurring

### Changed

- `ReadFileZip` and `ReadFileZipInThread` have been combined into a single type
  with a generic controlling how zipped decoding occurs
- `preprocess` now automatically changes `--min-length 0` to `--min-length 1`
- `WriteRecord` now has a blanket implementation on `Result`
- Switch the `flate2` dependency to use the `sirocco` backend for better
  performance and compression

### Fixed

- Fixed the functionality of `InputOptions::new_stdin` by adding a missing
  `open` method
- The `ZipReads` iterator no longer offers an unchecked option. The generic
  controlling checking has been removed, `ZipPairedReadsError` is renamed to
  `ZipReadsError`, and `ZipPairedReadsExt` is renamed to `ZipReadsExt` and no
  longer has the unchecked method
- Improved the error message for `--min-length 0` in `trimmer`

### Removed

- Removed `ReaderType`, `InputType`, `OutputType`, `InputContext`,
  `OutputContext`, and `PairedErrors` from the library

## [0.12.1] - 2026-11-24

### Fixed

- Fixed the *Zoe* features enabled, including `multiversion`

## [0.12.0] - 2026-11-23

### Added

- Added `FastXReader::from_path`
- Added read lengths summary output to `trimmer` via `--pretrim-lengths-path`
  and `--posttrim-lengths-path` CLI arguments
- Added support for generic SAM record types in `InputOptions`

### Changed

- The `phase` process now calculates four distance matrices from
  variant-frequency and counted-pattern TSVs before assigning phases using
  thresholded EXPENRD connected components. For usage instructions and
  arguments, use `irma-core phase --help`
- `merge_pair_using_reference` now accepts a mutable reference to a
  `PairedMergeStats` to tally into, rather than returning the struct
- `PairedMergeStats` no longer implements `Add` or `AddAssign`
- Renamed `WithContext::map` to `WithContext::map_inner`
- Primer-processing methods in `ReadTransforms` now accept generic k-mer sets
- Methods of `ReadTransforms` no longer return `&mut Self` (and hence no longer
  support chaining in one line), and many instead return a boolean for whether
  the read was trimmed/masked

### Fixed

- Fixed indentation in `aligner` error messages
- `merge-sam` now supports passing `/dev/null` for the outputs
- Fixed pathological performance issue for one-pass COVID alignments as well as
  for certain multithreaded WSL set-ups
- Fixed a bug for the count of primer masking operations applied

## [0.11.0] - 2026-09-17

### Changed

- Combined `IterWithContext`, `ReaderWithContext`, and `WriterWithContext` into
  a single `WithContext` struct
- The default method for `aligner` is now the 3-pass algorithm which has a more
  stable runtime and memory performance for large sequences. This may result in
  different optimal alignments
- The profile for alignment is now built from the reference by default when the
  1-pass algorithm is enabled. This may result in different optimal alignments
- `sampler` now uses `IRMA_SEED` as a fallback if no `--rng-seed` is provided,
  allowing reproducibility in sampling runs

### Fixed

- Process `merge-sam` restores case normalization that regressed in v0.10.1

### Removed

- Removed the `--tally-diagnostics` flag from `aligner`
- Removed support for zipped output files from `aligner`

## [0.10.1] - 2026-07-24

### Added

- Added preliminary implementations for `FastX` views (within `irma-records`
  public API)
- A `ValidatePaths` trait is now available in the library portion for ensuring
  no path is passed as both an input and an output, and that all output paths
  are distinct
- `WriteRecord` is now compatible with `FastX`

### Changed

- Integrated `phase` process now labels variant phase clusters using thresholded
  connected components. Phase labels are now ordered deterministically by
  cluster size (descending), lowest variant position, then lowest minority
  allele byte value.
- The format of the tallies in `aligner` has been altered when
  `--tally-diagnostics` is used.
- Changes `trimmer` behavior when masking primers to mask multiple discontinuous
  matches, if present
- Passing the same input path twice is now allowed
- When searching for equal paths in input and output files, paths are now
  canonicalized and soft links are handled
- Added image signing to CI and updated default image to Trixie
- Renamed `GzipReaderPiped` to `GzipReaderInThread` and altered API for it
- Renamed `ReadFileZipPipe` to `ReadFileZipInThread`
- `use_file_or_zip_threaded` has been removed in favor of a separate
  `decode_in_thread` method
- Removed helper methods for adapter trimming from `ReadTransforms`, and added
  `process_adapter` (within `irma-records` public API)
- Improves `preprocess` error output via new `PrintWarning` trait
- `preprocess`, `merge-sam`, `xflate`, and `aligner` now include checks for the
  input and output paths
- Introduces a `Finish` trait for closing writers, and modifies the
  `WriteRecords` trait to use this

### Fixes

- Fixed bug with masking primers in `trimmer` where overlapping ranges of
  matched primer k-mers could cause no masking to occur
- Fixes sequence count estimation in `sampler` to account for multiline FASTA
  files
- `merge_sam` no longer panics on SRA qnames that are parseable but lack an
  explicit read side
- Fixes `trimmer` bug with 2-in-1-out reads with widow filtering disabled where
  extra read(s) in either file would not get handled
- `phase` no longer truncates variants table file on malformed or corrupted
  variants matrix files
- Errors while writing the footer for zipped outputs are now properly propagated
- DPKG metadata is no longer incorrectly deleted for container images (bug
  exposed in v0.9.1)
- Fixed incorrect `size_hint` and `try_fold` impls for `ZipReads` iterator
- An error for a non-ascii byte is no longer encountered in
  `ReadTransforms::fix_header` (within `irma-records` public API)
- An erroneous `unreachable!` has been replaced with a descriptive panic in
  `process_barcode` (within `irma-records` public API)

## [0.10.0] - 2026-06-05

### Added

- IRMA-core has been refactored into a workspace and now allows git-based
  consumption of some functionality via an initial `irma-records` crate

### Changed

- Bare metal releases for macOS + Intel compile with x86-64-v3 (avx2) explicitly

### Fixes

- Fixes error message when an ID for paired read headers fail to be parsed
- Fixes a bug in `xflate` and `preprocess` where tab characters corrupt
  deduplication formatting

## [0.9.1] - 2026-04-15

### Fixes

- Fixes error in `aligner` tally diagnostics when reverse complement is not
  enabled
- Fixes error in `phase` when trying to read matrix file when no variants are
  present

### Changed

- Adds more context to paired read errors in `trimmer`, `xleave`, `preprocess`,
  and `sampler` processes
- Hardens Dockerfile using dhi.io (requires login)

## [0.9.0] - 2026-03-06

### Added

- Adds `verbose` flag to `sampler` for printing total number of reads in
  original input and number of downsampled records to `stderr`
- Adds `verbose` flag to `trimmer` for printing diagnostic output on number of
  reads trimmed to `stderr`
- Adds `phase` process for phase clustering assignment and labeling of single
  nucleotide variants of genes
- Adds more detailed error messages with more context, including file paths for
  many IO errors

### Fixes

- Adds requirement in `sampler` arguments to provide either a
  `--subsample-target` or a `--percent-target`, fixing `unreachable` error when
  neither is provided
- Fixes a bug where leading whitespace in a record file can cause the program to
  stall (in `sampler` and `aligner`)
- Allows repeated input/output files from processes if they are device files
  (e.g., `/dev/null`)
- `merge-sam` now respects the seed set in the environmental variable
  `IRMA_SEED`
- Fixes a bug where not all paired headers were being checked in `preprocess`,
  `sampler`, `trimmer`, and `xleave`

## [0.8.1] - 2025-12-02

### Fixes

- `aligner` with `--rev-comp` and `--best-match` now produces the correct
  positions and CIGAR strings

## [0.8.0] - 2025-11-21

### Added

- Adds standalone `aligner` process for performing pairwise local sequence
  alignment with the Striped Smith Waterman algorithm

### Changed

- The `trimmer` process now can perform deinterleaving, as well as widow
  filtering with interleaved inputs and outputs

## [0.7.0] - 2025-09-17

### Added

- Adds standalone `xleave` process for interleaving and de-interleaving
  paired-end FastQ and FASTA files

## [0.6.2] - 2025-09-25

### Fixes

- `xflate` recently produced invalid FASTQ during inflation. This has been
  fixed. This bug was not surfaced in IRMA.

## [0.6.1] - 2025-09-09

### Changed

- The `fastq-converter` process has been removed.
- More context is added for IO errors in `sampler`

### Fixes

- Fixes bug where SRA paired-end headers could be could be incorrectly flagged
  as unmated when `--filter-widows` was selected in `trimmer`, or with paired
  reads in `sampler`
- Fixes a reproducibility issue in `sampler` where the seed wasn't being used in
  one case

## [0.6.0] - 2025-08-29

### Added

- Adds a new standalone process called `sampler` that provides support for
randomly downsampling FastQ or FASTA files. Deinterleaving is also supported.

### Changed

- Use threads and anonymous pipes (in Rust) when decompressing zipped inputs
- Improve error messages to include file names in `trimmer` and `preprocess`
- Other dependencies updated, such as a faster foldhash.

### Fixes

- `mergeSAMpairs`: updated Zoe dependency (in v0.0.19, using v0.0.20) fixes hard
  clipping in merged reads. Reader error messages are also improved generally.

## [0.5.1] - 2025-06-03

### Fixes

- Fixes a bug where `--polyg-trim` would trim the sequence but not the quality
  scores.

## [0.5.0] - 2025-05-30

### Added

- `preprocess` (formerly `qc-trim-deflate`) now supports zipped inputs
  (`fastq.gz` files).

### Changed

- Re-factor and specify dependencies.
- The process `qc-trim-deflate` is now called `preprocess`, and it includes most
  of the same functionality as `trimmer` (note that its arguments have been
  conformed to match `trimmer` rather than the legacy `fastq_converter`
  process).
- The deprecated `fastq_converter` will be removed in the next version.
- For `trimmer`/`preprocess`, `--filter-widows` can no longer be specified when
  there is only a single input file.
- For `fastq_converter`/`preprocess`, `--keep-header` has been removed since
  IRMA has made this an unmodifiable default since v1.1.2.

## [0.4.3] - 2025-05-01

### Fixes

- Fixed bug in `trimmer` to allow handling of multi-member `fastq.gz` files

## [0.4.2] - 2025-04-30

### Changed

- The `Dockerfile` has been updated for nextflow compatibility (it currently
  needed: awk, grep, ps, sed)
- The `num-procs` process now allows `LOCAL_PROCS_OVERRIDE` to be greater than
  the available cores. Use `IFX_LOCAL_PROCS` if you would like it capped at the
  available cores.

## [0.4.1] - 2025-04-28

### Added

- The `trimmer` process now supports compressed `fastq.gz` files for both input
  and output.
- Adds `flate2` crate as a dependency for handling `.gz` files

### Changed

- The release process has been improved to produce better and more artifacts.

## [0.4.0] - 2025-04-16

### Added

- `trimmer` now supports `-f, --filter-widows` for filtering widowed/orphaned
  reads in a paired-end context, with support for two input and two output
  `fastq` files.
- Github actions added to generate downloadable releases

### Changed

- Updates dependencies, particularly with `foldhash` and `zoe` improvements
- For `trimmer`, long argument `--fastq-output-file` is now `--fastq-output`

### Fixes

- For `num-procs`, the environemntal var `LOCAL_PROCS_OVERRIDE` now caps at the
  max available cores, consistent with the warning message.

## [0.3.1] - 2025-03-21

- **Added**: The `num-procs` process now has the option `--cap-cores-using-env`
  so environmental variables like `NSLOTS` and `IFX_LOCAL_PROCS` can further cap
  resources. The var `LOCAL_PROCS_OVERRIDE` trumps other settings up to the
  available cores.

## [0.3.0] - 2025-03-18

### Added

- Adds `trimmer` standalone process. Read the [docs](docs/TRIMMER.md).
- Adds integrated `num-procs` process for portable core counts.
- Adds documents for open-sourcing.

### Changed

- Refactors into integrated / standalone processes.
- Updates dependencies.

### Fixes

- Incorporates fix for Zoe that affected IUPAC base recoding.

## [0.2.0] - 2024-10-30

- **Added**: Updates the new `qc-trim-deflate` (name subject to change) process
  with various fixes and improvements.
- **Changed**: Slims down and corrects raw read counts in the the
  fastq-converter process.

## [0.1.6] - 2024-10-11

- **Added**: xflate and qc-trim-deflate processes (initial sketch) and rewritten
  the flow for the fastq-converter process.

## [0.1.5] - 2024-09-04

- **Added**: custom inexact matching algorithm from [Zoe]

<!-- Versions -->
[0.13.0-dev]: https://github.com/CDCgov/irma-core/compare/v0.12.1...main
[0.12.1]: https://github.com/CDCgov/irma-core/compare/v0.12.0...v0.12.1
[0.12.0]: https://github.com/CDCgov/irma-core/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/CDCgov/irma-core/compare/v0.10.1...v0.11.0
[0.10.1]: https://github.com/CDCgov/irma-core/compare/v0.10.0...v0.10.1
[0.10.0]: https://github.com/CDCgov/irma-core/compare/v0.9.1...v0.10.0
[0.9.1]: https://github.com/CDCgov/irma-core/compare/v0.9.0...v0.9.1
[0.9.0]: https://github.com/CDCgov/irma-core/compare/v0.8.1...v0.9.0
[0.8.1]: https://github.com/CDCgov/irma-core/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/CDCgov/irma-core/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/CDCgov/irma-core/compare/v0.6.1...v0.7.0
[0.6.2]: https://github.com/CDCgov/irma-core/compare/v0.6.1...v0.6.2
[0.6.1]: https://github.com/CDCgov/irma-core/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/CDCgov/irma-core/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/CDCgov/irma-core/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/CDCgov/irma-core/compare/v0.4.3...v0.5.0
[0.4.3]: https://github.com/CDCgov/irma-core/compare/v0.4.2...v0.4.3
[0.4.2]: https://github.com/CDCgov/irma-core/compare/v0.4.1...v0.4.2
[0.4.1]: https://github.com/CDCgov/irma-core/compare/v0.4.0...v0.4.1
[0.4.0]: https://github.com/CDCgov/irma-core/compare/v0.3.1...v0.4.0
[0.3.1]: https://github.com/CDCgov/irma-core/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/CDCgov/irma-core/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/CDCgov/irma-core/compare/v0.1.6...v0.2.0
[0.1.6]: https://github.com/CDCgov/irma-core/compare/v0.1.5...v0.1.6
[0.1.5]: https://github.com/CDCgov/irma-core/compare/IRMA@v1.1.5...v0.1.5

<!-- Links -->
[keep a changelog]: https://keepachangelog.com/en/1.0.0/
[semantic versioning]: https://semver.org/spec/v2.0.0.html
[Zoe]: https://github.com/CDCgov/zoe
