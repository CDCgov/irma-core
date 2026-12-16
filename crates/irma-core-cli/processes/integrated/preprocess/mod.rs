//! Reads FastQ files, applies QC filtering (quality and length),
//! adapter/primer/barcode trimming, and deflates into a custom XFL format +
//! FASTA format.

use crate::{
    args::clipping::{ClippingArgs, ParsedClippingArgs, parse_clipping_args},
    shared::{
        PrintWarning,
        trimming::{TrimmedCounts, trim_read},
    },
};
use clap::{Args, ValueHint};
use foldhash::fast::SeedableRandomState;
use irma_records::{
    fastq::ReadTransforms,
    hashing::get_hasher,
    io::{Finish, GzipReaderInThread, InputOptions, OutputOptions, ReadFileZip, RecordReaders, ValidatePaths, WithContext},
    paired::{ReadSide, ZipReadsError, ZipReadsExt},
};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufWriter, prelude::*},
    num::{IntErrorKind, NonZeroUsize},
    path::PathBuf,
};
use zoe::prelude::*;

mod stats;
pub(crate) use stats::FastQMetadata;

/// A type alias for the [`HashMap`] used to store the deflated sequences and
/// the associated headers and quality scores.
type DeflatedSequences = HashMap<Nucleotides, Vec<(String, QualityScores)>, SeedableRandomState>;

#[derive(Args, Debug)]
pub struct PreprocessArgs {
    /// Location to store the XFL file.
    table_file: PathBuf,

    /// Single-ended FASTQ or the R1 file.
    fastq_input: PathBuf,

    /// The R2 paired-end FASTQ file.
    fastq_input2: Option<PathBuf>,

    #[arg(short = 'L', long, value_hint = ValueHint::FilePath)]
    /// Quality control log path and filename.
    log_file: Option<PathBuf>,

    #[arg(short = 'T', long, default_value_t = 0)]
    /// Specify the read quality threshold (geometric mean, median).
    min_read_quality: u8,

    #[arg(short = 'M', long)]
    /// Interprets the threshold (-T) as the median, not the geometric mean.
    use_median: bool,

    #[arg(short = 'n', long, default_value = "1", value_parser = parse_min_length)]
    /// Minimum length of sequence read data, filtered otherwise.
    min_length: NonZeroUsize,

    #[arg(short = 'E', long, requires = "min_length")]
    /// The minimum length threshold (-n) is enforced after all trimming.
    enforce_clipped_length: bool,

    #[arg(short = 'f', long, requires = "fastq_input2")]
    /// Filter widowed reads
    filter_widows: bool,

    #[command(flatten)]
    clipping_args: ClippingArgs,
}

impl ValidatePaths for PreprocessArgs {
    fn inputs(&self) -> impl IntoIterator<Item = &PathBuf> {
        let input1 = std::iter::once(&self.fastq_input);
        let input2 = self.fastq_input2.iter();

        input1.chain(input2)
    }

    fn outputs(&self) -> impl IntoIterator<Item = &PathBuf> {
        let table_file = std::iter::once(&self.table_file);
        let log_file = self.log_file.iter();

        table_file.chain(log_file)
    }
}

const CLUSTER_PREFIX: &str = "C";
static MODULE: &str = "IRMA-CORE PREPROCESS";

/// # Panics
///
/// Sub-program for processing FASTQ data.
pub fn preprocess_process(args: PreprocessArgs) -> Result<(), std::io::Error> {
    args.validate_paths()?;

    let ParsedPreprocessArgs { mut io_args, options } = parse_preprocess_args(args)?;

    let paired_reads = io_args.reader2.is_some();

    let (metadata_by_sequence, metadata) = trim_and_deflate(&options, &mut io_args)?;

    let read_pattern_count_passing = if metadata.passed_qc_count == 0 {
        diagnose_none_passing(&metadata, paired_reads, &options);
        0
    } else {
        output_deflated_sequences(metadata_by_sequence, io_args.table_writer)?
    };

    if let Some(log_writer) = io_args.log_writer
        && let Some(log_file) = io_args.log_file
    {
        write_log(
            log_writer,
            &metadata,
            paired_reads,
            read_pattern_count_passing,
            &options,
            log_file,
        )?;
    }

    Ok(())
}

/// The type preprocess uses for input, along with the input path for error
/// context.
struct Reader {
    path: PathBuf,
    iter: WithContext<FastQReader<ReadFileZip<GzipReaderInThread>>>,
}

type TableWriter = BufWriter<WithContext<File>>;
type LogWriter = BufWriter<WithContext<File>>;

struct ParsedPreprocessIoArgs {
    table_writer: TableWriter,
    reader1:      Reader,
    reader2:      Option<Reader>,
    log_writer:   Option<LogWriter>,
    log_file:     Option<PathBuf>,
}

#[derive(Debug)]
struct ParsedPreprocessOptions {
    min_read_quality:       u8,
    use_median:             bool,
    min_length:             usize,
    enforce_clipped_length: bool,
    filter_widows:          bool,
    clipping_args:          ParsedClippingArgs,
}

struct ParsedPreprocessArgs {
    io_args: ParsedPreprocessIoArgs,
    options: ParsedPreprocessOptions,
}

fn parse_preprocess_args(args: PreprocessArgs) -> std::io::Result<ParsedPreprocessArgs> {
    let PreprocessArgs {
        table_file,
        fastq_input,
        fastq_input2,
        log_file,
        min_read_quality,
        use_median,
        min_length,
        enforce_clipped_length,
        filter_widows,
        clipping_args,
    } = args;

    let readers = InputOptions::new_from_paths(&fastq_input, fastq_input2.as_ref())
        .use_file_or_zip()
        .decode_in_thread()
        .parse_fastq()
        .open()?;

    let RecordReaders { reader1, reader2 } = readers;

    let reader1 = Reader {
        path: fastq_input,
        iter: reader1,
    };
    let reader2 = fastq_input2.zip(reader2).map(|(path, iter)| Reader { path, iter });

    let log_writer = match log_file {
        Some(ref file_path) => Some(OutputOptions::new_from_path(file_path).use_file().open()?),
        None => None,
    };

    let table_writer = OutputOptions::new_from_path(&table_file).use_file().open()?;

    let min_length = min_length.get();

    let clipping_args = parse_clipping_args(clipping_args)?;

    let parsed = ParsedPreprocessArgs {
        io_args: ParsedPreprocessIoArgs {
            table_writer,
            reader1,
            reader2,
            log_writer,
            log_file,
        },
        options: ParsedPreprocessOptions {
            min_read_quality,
            use_median,
            min_length,
            enforce_clipped_length,
            filter_widows,
            clipping_args,
        },
    };

    Ok(parsed)
}

/// Trims all sequences, applies quality filtering, and deflates the sequences.
/// Returns the deflated sequences and the log file metadata.
#[allow(clippy::result_large_err)]
fn trim_and_deflate(
    options: &ParsedPreprocessOptions, io_args: &mut ParsedPreprocessIoArgs,
) -> std::io::Result<(DeflatedSequences, FastQMetadata)> {
    let Reader {
        path: input_path1,
        iter: reader1,
    } = &mut io_args.reader1;

    let mut deflated = DeflatedSequences::with_hasher(get_hasher());
    let mut metadata = FastQMetadata::default();

    if let Some(reader2) = &mut io_args.reader2 {
        let Reader {
            path: input_path2,
            iter: reader2,
        } = reader2;

        if options.filter_widows {
            let result = reader1.by_ref().zip_paired_reads(reader2.by_ref()).try_for_each(|pair| {
                preprocess_pair(pair?, &mut metadata, &mut deflated, options);
                Ok(())
            });

            match result {
                Ok(()) => {}
                Err(ZipReadsError::IoError(e)) => return Err(e),
                Err(ZipReadsError::BadHeaders {
                    records: [r1, r2],
                    source,
                }) => {
                    let err = ZipReadsError::BadHeaders {
                        records: [r1.as_view(), r2.as_view()],
                        source,
                    }
                    .add_path_context(input_path1, input_path2);

                    err.warn(MODULE, "`--filter-widows` or `-f` is being disabled for the remainder of the processing. Consider rerunning with corrected inputs.", true);

                    std::iter::once(Ok(r1)).chain(reader1).try_for_each(|read| {
                        preprocess_seq(&mut read?, ReadSide::R1, &mut metadata, &mut deflated, options);
                        std::io::Result::Ok(())
                    })?;

                    std::iter::once(Ok(r2)).chain(reader2).try_for_each(|read| {
                        preprocess_seq(&mut read?, ReadSide::R2, &mut metadata, &mut deflated, options);
                        std::io::Result::Ok(())
                    })?;
                }
                Err(ZipReadsError::ExtraFirstRead(r1)) => {
                    let err = ZipReadsError::ExtraFirstRead(r1.as_view()).add_path_context(input_path1, input_path2);

                    err.warn(MODULE, "`--filter-widows` or `-f` is being disabled for the remainder of the processing. Consider rerunning with corrected inputs.", true);

                    std::iter::once(Ok(r1)).chain(reader1).try_for_each(|read| {
                        preprocess_seq(&mut read?, ReadSide::R1, &mut metadata, &mut deflated, options);
                        std::io::Result::Ok(())
                    })?;
                }
                Err(ZipReadsError::ExtraSecondRead(r2)) => {
                    let err = ZipReadsError::ExtraSecondRead(r2.as_view()).add_path_context(input_path1, input_path2);

                    err.warn(MODULE, "`--filter-widows` or `-f` is being disabled for the remainder of the processing. Consider rerunning with corrected inputs.", true);

                    std::iter::once(Ok(r2)).chain(reader2).try_for_each(|read| {
                        preprocess_seq(&mut read?, ReadSide::R2, &mut metadata, &mut deflated, options);
                        std::io::Result::Ok(())
                    })?;
                }
            }
        } else {
            reader1.try_for_each(|read| {
                preprocess_seq(&mut read?, ReadSide::R1, &mut metadata, &mut deflated, options);
                std::io::Result::Ok(())
            })?;

            reader2.try_for_each(|read| {
                preprocess_seq(&mut read?, ReadSide::R2, &mut metadata, &mut deflated, options);
                std::io::Result::Ok(())
            })?;
        }
    } else {
        reader1.try_for_each(|read| {
            preprocess_seq(&mut read?, ReadSide::None, &mut metadata, &mut deflated, options);
            std::io::Result::Ok(())
        })?;
    };

    Ok((deflated, metadata))
}

/// Writes the table file to `table_writer` and the XFL file to STDOUT. The
/// number of read patterns is returned.
fn output_deflated_sequences(
    metadata_by_sequence: DeflatedSequences, mut table_writer: TableWriter,
) -> std::io::Result<usize> {
    let mut stdout_writer = OutputOptions::new_stdout().open()?;

    let mut read_pattern_number = 0;
    for (sequence, metadata) in metadata_by_sequence {
        let cluster_size = metadata.len();

        writeln!(
            stdout_writer,
            ">{CLUSTER_PREFIX}{read_pattern_number}%{cluster_size}\n{sequence}"
        )?;

        write!(table_writer, "{CLUSTER_PREFIX}{read_pattern_number}%{cluster_size}")?;
        for (mut header, quality_scores) in metadata {
            crate::shared::replace_tabs_with_spaces(&mut header);

            // Validity: both `header` and `quality_scores` are tab free, the
            // header by sanitization and quality scores by construction
            // (graphic ASCII)
            write!(table_writer, "\t{header}\t{quality_scores}")?;
        }
        writeln!(table_writer)?;
        read_pattern_number += 1;
    }

    table_writer.finish()?;
    stdout_writer.finish()?;

    Ok(read_pattern_number)
}

/// Writes the log file.
fn write_log(
    mut log_writer: LogWriter, metadata: &FastQMetadata, paired_reads: bool, read_pattern_count_passing: usize,
    options: &ParsedPreprocessOptions, log_file: PathBuf,
) -> Result<(), std::io::Error> {
    let FastQMetadata {
        passed_qc_count,
        passed_len_count,
        observed_q_max,
        observed_raw_reads,
        observed_max_read_len,
        observed_max_clipped_read_len,
    } = metadata;

    writeln!(
        log_writer,
        "\
        NUMBER_INPUT_FILES\t{num_files}\n\
        OBSERVED_RAW_READS_OR_R1\t{r1_raw_reads}\n\
        OBSERVED_R2_READS\t{r2_raw_reads}\n\
        OBSERVED_MAX_READ_LEN\t{observed_max_read_len}\n\
        OBSERVED_MAX_CLIPPED_READ_LENGTH\t{observed_max_clipped_read_len}\n\
        OBSERVED_MAX_QUALITY\t{observed_q_max}\n\
        READ_COUNT_PASSING_ONLY_LENGTH_FILTER\t{passed_len_count}\n\
        READ_COUNT_PASSING_ALL_QUALITY_CONTROL_FILTERS\t{passed_qc_count}\n\
        READ_PATTERN_COUNT_PASSING\t{read_pattern_count_passing}\n\
        MIN_PHRED_QUALITY_THRESHOLD\t{min_read_quality}\n\
        MIN_READ_LENGTH_THRESHOLD\t{min_length}\n\
        QUALITY_MEASURE\t{center_type}\
        ",
        num_files = if paired_reads { 2 } else { 1 },
        r1_raw_reads = observed_raw_reads[0],
        r2_raw_reads = observed_raw_reads[1],
        observed_q_max = observed_q_max.map(|q| q.to_string()).unwrap_or_else(|| "NONE".to_string()),
        min_read_quality = options.min_read_quality,
        min_length = options.min_length,
        center_type = if options.use_median { "median" } else { "average" },
    )
    .unwrap_or_else(|e| {
        eprintln!("{MODULE} WARNING! Cannot write to {}. See: {e}", log_file.display());
    });

    Ok(())
}

/// Attempt to diagnose the problem when no reads pass all quality filters.
/// Warnings are printed to STDERR.
fn diagnose_none_passing(metadata: &FastQMetadata, paired_reads: bool, options: &ParsedPreprocessOptions) {
    match (metadata.observed_raw_reads[0], metadata.observed_raw_reads[1], paired_reads) {
        (0, _, false) => {
            eprintln!("{MODULE} WARNING! No reads were found in the input file.");
            return;
        }
        (0, 0, true) => {
            eprintln!("{MODULE} WARNING! No reads were found in either input file.");
            return;
        }
        (0, _, true) => {
            eprintln!("{MODULE} WARNING! No reads were found in the first input file.");
            return;
        }
        (_, 0, true) => {
            eprintln!("{MODULE} WARNING! No reads were found in the second input file.");
            return;
        }
        _ => {}
    }

    if let Some(obs_max) = metadata.observed_q_max
        && obs_max < f32::from(options.min_read_quality)
    {
        eprintln!(
            "{MODULE} WARNING! The observed max phred quality score ({obs_max}) is below the user specified threshold (QUAL_THRESHOLD = {}).",
            options.min_read_quality
        );
    }

    if metadata.observed_max_read_len < options.min_length {
        eprintln!(
            "{MODULE} WARNING! The observed max read length ({}) is below the user specified threshold (MIN_LEN = {}).",
            metadata.observed_max_read_len, options.min_length
        );
    }
}

/// Trims a read and tallies its metadata. `Some` is returned if it passes all
/// quality filters.
fn trim_filter_tally<'a>(
    read: &'a mut FastQ, side: ReadSide, metadata: &mut FastQMetadata, options: &ParsedPreprocessOptions,
) -> Option<FastQViewMut<'a>> {
    metadata.observed_raw_reads += side.to_simd();
    metadata.observed_max_read_len = metadata.observed_max_read_len.max(read.sequence.len());
    if read.sequence.len() < options.min_length {
        return None;
    }

    let mut _counts = TrimmedCounts::default();
    let clipped = trim_read(read.as_view_mut(), false, &options.clipping_args, &mut _counts, false);

    metadata.observed_max_clipped_read_len = metadata.observed_max_clipped_read_len.max(clipped.sequence.len());
    if (options.enforce_clipped_length && clipped.sequence.len() < options.min_length) || clipped.sequence.is_empty() {
        return None;
    }
    metadata.passed_len_count += 1;

    let read_q_center = clipped.get_q_center(options.use_median);
    metadata.observed_q_max = if read_q_center > metadata.observed_q_max {
        read_q_center
    } else {
        metadata.observed_q_max
    };
    if read_q_center < Some(f32::from(options.min_read_quality)) {
        return None;
    }

    metadata.passed_qc_count += 1;

    Some(clipped)
}

/// Fixes the header on a read and stores it to `deflated`.
fn fix_and_store<'a>(mut trimmed: FastQViewMut<'a>, side: ReadSide, deflated: &mut DeflatedSequences) {
    trimmed.fix_header(side.to_char());

    let header = std::mem::take(trimmed.header);
    let sequence = trimmed.sequence.to_owned_data();
    let quality = trimmed.quality.to_owned_data();

    deflated.entry(sequence).or_default().push((header, quality));
}

/// Preprocesses a single sequence.
///
/// This involves the following steps:
/// 1. Trimming the read
/// 2. Tallying the metadata
/// 3. Filtering the read if it does not meet thresholds
/// 4. Fixing the header
/// 5. Adding to the deflated sequences hashmap
fn preprocess_seq(
    read: &mut FastQ, side: ReadSide, metadata: &mut FastQMetadata, deflated: &mut DeflatedSequences,
    options: &ParsedPreprocessOptions,
) {
    if let Some(trimmed) = trim_filter_tally(read, side, metadata, options) {
        fix_and_store(trimmed, side, deflated);
    }
}

/// Preprocesses a pair of reads, discarding any widows.
///
/// This involves the following steps:
/// 1. Trimming the reads
/// 2. Tallying the metadata
/// 3. Filtering the reads if either does not meet thresholds
/// 4. Fixing the headers
/// 5. Adding to the deflated sequences hashmap
fn preprocess_pair(
    pair: [FastQ; 2], metadata: &mut FastQMetadata, deflated: &mut DeflatedSequences, options: &ParsedPreprocessOptions,
) {
    let [mut read1, mut read2] = pair;
    let Some(r1_trimmed) = trim_filter_tally(&mut read1, ReadSide::R1, metadata, options) else {
        return;
    };
    let Some(r2_trimmed) = trim_filter_tally(&mut read2, ReadSide::R2, metadata, options) else {
        return;
    };
    fix_and_store(r1_trimmed, ReadSide::R1, deflated);
    fix_and_store(r2_trimmed, ReadSide::R2, deflated);
}

/// Parses the `--min-length` argument for preprocess, automatically changing 0
/// to 1.
fn parse_min_length(val: &str) -> Result<NonZeroUsize, String> {
    match val.parse() {
        Ok(val) => Ok(val),
        Err(err) => match err.kind() {
            IntErrorKind::Zero => Ok(NonZeroUsize::MIN),
            _ => Err(err.to_string()),
        },
    }
}
