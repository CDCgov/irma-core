//! Reads FASTQ files and reports basic sequence statistics.

use crate::shared::trimming::LengthCounts;
use clap::Args;
use irma_records::io::{Finish, InputOptions, OutputOptions, ValidatePaths};
use std::{fmt, io::Write, ops::Add, path::PathBuf};
use zoe::{composition::ByteIndexCounts, data::ByteIndexMap, prelude::*};

const BASE_MAP: ByteIndexMap<15> =
    ByteIndexMap::new_ignoring_case(*b"ACGTRYSWKMBDHVN", b'N').add_synonym_ignore_case(b'U', b'T');

#[derive(Args, Debug)]
pub struct ReadStatArgs {
    /// Path to a FASTQ or FASTQ.gz file to analyze.
    fastq_input: PathBuf,

    /// Path to an optional second FASTQ or FASTQ.gz file to analyze.
    fastq_input2: Option<PathBuf>,

    #[arg(long)]
    /// Output path for a CSV file containing read-length counts across all
    /// input files.
    lengths_path: Option<PathBuf>,

    #[arg(long)]
    /// Output path for a text file containing basic statistics. Statistics are
    /// printed to standard output when this is omitted.
    stats_path: Option<PathBuf>,
}

impl ValidatePaths for ReadStatArgs {
    fn inputs(&self) -> impl IntoIterator<Item = &PathBuf> {
        std::iter::once(&self.fastq_input).chain(self.fastq_input2.iter())
    }

    fn outputs(&self) -> impl IntoIterator<Item = &PathBuf> {
        self.lengths_path.iter().chain(self.stats_path.iter())
    }
}

/// Statistics for one FASTQ input.
#[derive(Debug)]
struct BasicStats {
    /// Number of FASTQ records observed.
    sequence_count: u64,
    /// Number of bases observed.
    total_bases:    u64,
    /// Counts indexed by observed read length.
    lengths:        LengthCounts,
    /// Counts for each DNA IUPAC code (ACGTRYSWKMBDHVN), with U counted as T
    /// and N as a catch-all.
    base_counts:    ByteIndexCounts<u64, 15>,
}

impl BasicStats {
    /// Creates an empty set of statistics.
    #[must_use]
    fn new() -> Self {
        Self {
            sequence_count: 0,
            total_bases:    0,
            lengths:        LengthCounts::default(),
            base_counts:    ByteIndexCounts::new(&BASE_MAP),
        }
    }

    /// Tallies the statistics for a FASTQ read.
    fn add_read(&mut self, read: &FastQ) {
        let sequence = &read.sequence;
        let length = sequence.len();

        self.sequence_count += 1;
        self.total_bases += length as u64;
        self.lengths[length] += 1;
        self.base_counts.tally_from_seq(sequence);
    }

    /// Returns the smallest observed read length. Returns `None` if there are
    /// no reads.
    fn min_length(&self) -> Option<usize> {
        self.lengths.iter().position(|&count| count != 0)
    }

    /// Returns the largest observed read length. Returns `None` if there are no
    /// reads.
    fn max_length(&self) -> Option<usize> {
        self.lengths.iter().rposition(|&count| count != 0)
    }

    /// Returns the median read length, averaging the two middle lengths if
    /// there is an even amount of reads.
    fn median_length(&self) -> Option<f64> {
        let lower_middle = self.sequence_count.checked_sub(1)? / 2;
        let upper_middle = self.sequence_count / 2;
        let mut cumulative_count = 0;
        let mut lower_length = None;

        for (length, &count) in self.lengths.iter().enumerate() {
            cumulative_count += u64::from(count);

            if lower_length.is_none() && cumulative_count > lower_middle {
                lower_length = Some(length);
            }

            if cumulative_count > upper_middle {
                return Some(f64::midpoint(lower_length.unwrap_or(length) as f64, length as f64));
            }
        }

        None
    }

    /// Returns the average observed read length.
    fn mean_length(&self) -> Option<f64> {
        if self.sequence_count == 0 {
            None
        } else {
            Some(self.total_bases as f64 / self.sequence_count as f64)
        }
    }

    /// Returns the number of G, C, and IUPAC S (G+C) bases.
    fn gc_bases(&self) -> u64 {
        self.base_counts.get_count(b'G') + self.base_counts.get_count(b'C') + self.base_counts.get_count(b'S')
    }

    /// Returns the GC percentage over all observed sequence characters.
    fn gc_percent(&self) -> f64 {
        if self.total_bases == 0 {
            0.0
        } else {
            100.0 * self.gc_bases() as f64 / self.total_bases as f64
        }
    }
}

impl Add<&BasicStats> for BasicStats {
    type Output = Self;

    /// Combines two independent statistic sets.
    fn add(self, other: &BasicStats) -> Self {
        let total_bases = self.total_bases + other.total_bases;
        let mut base_counts = self.base_counts.into_inner();
        for (count, other_count) in base_counts.iter_mut().zip(other.base_counts.into_inner()) {
            *count += other_count;
        }
        Self {
            sequence_count: self.sequence_count + other.sequence_count,
            total_bases,
            lengths: self.lengths + &other.lengths,
            base_counts: ByteIndexCounts::from_parts(&BASE_MAP, base_counts),
        }
    }
}

impl fmt::Display for BasicStats {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Sequences: {}", self.sequence_count)?;
        writeln!(f, "Total bases: {}", self.total_bases)?;

        match self.min_length() {
            Some(length) => writeln!(f, "Minimum length: {length}")?,
            None => writeln!(f, "Minimum length: N/A")?,
        }
        match self.max_length() {
            Some(length) => writeln!(f, "Maximum length: {length}")?,
            None => writeln!(f, "Maximum length: N/A")?,
        }
        match self.median_length() {
            Some(length) => writeln!(f, "Median length: {length:.2}")?,
            None => writeln!(f, "Median length: N/A")?,
        }
        match self.mean_length() {
            Some(length) => writeln!(f, "Mean length: {length:.2}")?,
            None => writeln!(f, "Mean length: N/A")?,
        }

        writeln!(f, "GC bases: {}", self.gc_bases())?;
        writeln!(f, "GC content: {:.2}%", self.gc_percent())?;

        for &base in BASE_MAP.byte_keys() {
            writeln!(f, "  {}: {}", char::from(base), self.base_counts.get_count(base))?;
        }

        Ok(())
    }
}

/// Statistics across one or more FASTQ inputs.
#[derive(Debug)]
struct ReadStats {
    /// Statistics for each source FASTQ, in command-line order.
    inputs: Vec<(PathBuf, BasicStats)>,
    /// Statistics combined across all source FASTQs.
    total:  BasicStats,
}

impl Default for ReadStats {
    fn default() -> Self {
        Self {
            inputs: Vec::new(),
            total:  BasicStats::new(),
        }
    }
}

impl fmt::Display for ReadStats {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (index, (path, stats)) in self.inputs.iter().enumerate() {
            if index != 0 {
                writeln!(f)?;
            }
            writeln!(f, "File: {}", path.display())?;
            write!(f, "{stats}")?;
        }

        if self.inputs.len() > 1 {
            writeln!(f, "\nCombined statistics:")?;
            write!(f, "{}", self.total)?;
        }

        Ok(())
    }
}

/// Reads a FASTQ input into a per-input summary.
fn read_stats_for_file<I>(reader: I) -> std::io::Result<BasicStats>
where
    I: IntoIterator<Item = std::io::Result<FastQ>>, {
    let mut stats = BasicStats::new();

    for read in reader {
        let read = read?;
        stats.add_read(&read);
    }

    Ok(stats)
}

/// Sub-program for reporting statistics for FASTQ data.
pub fn read_stat_process(args: ReadStatArgs) -> std::io::Result<()> {
    args.validate_paths()?;

    let ReadStatArgs {
        fastq_input,
        fastq_input2,
        lengths_path,
        stats_path,
    } = args;

    let readers = InputOptions::new_from_paths(&fastq_input, fastq_input2.as_ref())
        .use_file_or_zip()
        .decode_in_thread()
        .parse_fastq()
        .open()?;

    let mut stats = ReadStats::default();
    stats.inputs.push((fastq_input, read_stats_for_file(readers.reader1)?));

    if let Some((reader2, path2)) = readers.reader2.zip(fastq_input2.as_deref()) {
        stats.inputs.push((path2.to_owned(), read_stats_for_file(reader2)?));
    }

    stats.total = stats.inputs.iter().fold(BasicStats::new(), |total, (_, input)| total + input);

    if let Some(path) = &lengths_path {
        let mut writer = OutputOptions::new_from_path(path).use_file().open()?;

        writeln!(writer, "length,count")?;
        for (length, count) in stats.total.lengths.iter().enumerate() {
            if *count != 0 {
                writeln!(writer, "{length},{count}")?;
            }
        }

        writer.finish()?;
    }

    let mut writer = OutputOptions::new_from_opt_path(stats_path.as_ref())
        .use_file_or_stdout()
        .open()?;
    write!(writer, "{stats}")?;
    writer.finish()
}
