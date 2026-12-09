use std::{
    fmt::{Display, Write},
    fs::File,
    io::{BufRead, BufReader, ErrorKind, Read},
    path::Path,
};
use zoe::{
    data::{
        CheckSequence,
        err::{ResultWithErrorContext, WithErrorContext},
        fasta::Fasta,
        fastq::{FastQView, FastQViewMut},
        phred::{QualityScoresView, QualityScoresViewMut},
        records::{HeaderReadable, SequenceReadable},
        views::Len,
    },
    define_whichever,
    prelude::{FastQ, FastQReader, FastaReader, QualityScores},
};

/// An enum holding the type of a [`FastX`] or [`FastXReader`], without holding
/// any data.
#[derive(Copy, Clone, Eq, PartialEq, Hash, Debug)]
pub enum FastXType {
    Fastq,
    Fasta,
}

define_whichever! {
    /// A reader over either FASTA or FASTQ data, determined automatically based
    /// on the first non-whitespace character.
    ///
    /// This can be used as an [`Iterator`] directly, in which case it yields
    /// [`FastX`] records and performs a match statement on every [`next`] call.
    /// Using [`for_each`] or other iterator methods can eliminate extra match
    /// statements.
    ///
    /// Or, this can be matched, with each type of reader handled manually.
    ///
    /// [`next`]: Iterator::next
    /// [`for_each`]: Iterator::for_each
    pub enum FastXReader<R: Read> {
        /// A FASTQ reader (records include quality scores).
        Fastq(FastQReader<R>),
        /// A FASTA reader (records do not include quality scores).
        Fasta(FastaReader<R>),
    }

    #[map(FastX::map_result)]
    impl<R: Read> Iterator for FastXReader<R> {
        type Item = std::io::Result<FastX>;

        // The rest of the methods are added by define_whichever
    }
}

impl<R: std::io::Read> FastXReader<R> {
    /// Creates an iterator over either FASTA or FASTQ data from a type
    /// implementing [`Read`], automatically wrapping it with a buffered reader.
    ///
    /// ## Errors
    ///
    /// Will return `Err` if an IO error occurs, or if the file does not contain
    /// `@` or `>` as its first non-whitespace character.
    pub fn from_readable(read: R) -> std::io::Result<Self> {
        FastXReader::from_bufreader(BufReader::new(read))
    }

    /// Creates an iterator over FASTA or FASTQ data from a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// Will return `Err` if the input data is empty, an IO error occurs, or the
    /// first non-whitespace character is invalid.
    pub fn from_bufreader(mut reader: BufReader<R>) -> std::io::Result<Self> {
        let start = loop {
            let start_buffer = reader.fill_buf()?;
            if start_buffer.is_empty() {
                break None;
            }
            let start = start_buffer.iter().find(|x| !x.is_ascii_whitespace());
            if start.is_some() {
                break start;
            }
            let length = start_buffer.len();
            reader.consume(length);
        };

        match start {
            Some(b'>') => Ok(FastXReader::Fasta(FastaReader::from_bufreader(reader)?)),
            Some(b'@') => Ok(FastXReader::Fastq(FastQReader::from_bufreader(reader)?)),
            Some(other) => Err(std::io::Error::new(
                ErrorKind::InvalidData,
                format!("File started with invalid character: {}", *other as char),
            )
            .with_context("Unable to determine whether the file is FASTA or FASTQ!"))?,
            None => Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "No FASTQ or FASTA data was found!",
            )),
        }
    }

    /// Returns the type of record that the [`FastXReader`] is parsing.
    pub fn record_type(&self) -> FastXType {
        match self {
            FastXReader::Fastq(_) => FastXType::Fastq,
            FastXReader::Fasta(_) => FastXType::Fasta,
        }
    }
}

impl FastXReader<File> {
    /// Creates an iterator over either FASTA or FASTQ data contained in a path,
    /// using a buffered reader.
    ///
    /// ## Errors
    ///
    /// Will return `Err` if an IO error occurs, or if the file does not contain
    /// `@` or `>` as its first non-whitespace character. The path is included
    /// in the error message.
    pub fn from_path<P>(path: P) -> std::io::Result<FastXReader<File>>
    where
        P: AsRef<Path>, {
        let path = path.as_ref();
        let file = File::open(path).with_path_context("Failed to open path", path)?;
        Ok(Self::from_readable(file).with_path_context("Failed to read data at path", path)?)
    }
}

/// A record type for either FASTQ or FASTA data.
#[derive(Clone, Eq, PartialEq, Hash, Debug)]
pub struct FastX {
    pub header:   String,
    pub sequence: Vec<u8>,
    pub quality:  Option<QualityScores>,
}

/// The corresponding immutable view type for [`FastX`].
///
/// If mutating the `sequence` or `quality` fields, the user must ensure they
/// remain the same length.
#[derive(Clone, Eq, PartialEq, Hash, Debug)]
pub struct FastXView<'a> {
    pub header:   &'a str,
    pub sequence: &'a [u8],
    pub quality:  Option<QualityScoresView<'a>>,
}

/// The corresponding mutable view type for [`FastX`].
///
/// If mutating the `sequence` or `quality` fields, the user must ensure they
/// remain the same length.
#[derive(Eq, PartialEq, Hash, Debug)]
pub struct FastXViewMut<'a> {
    pub header:   &'a mut String,
    pub sequence: &'a mut [u8],
    pub quality:  Option<QualityScoresViewMut<'a>>,
}

impl FastX {
    /// A helper function for mapping a result of [`FastQ`] or [`Fasta`] to a
    /// result of [`FastX`].
    #[inline]
    fn map_result<T, E>(result: Result<T, E>) -> std::io::Result<Self>
    where
        T: Into<FastX>,
        E: Into<std::io::Error>, {
        match result {
            Ok(record) => Ok(record.into()),
            Err(err) => Err(err.into()),
        }
    }

    /// Returns the type of record that the [`FastX`] is holding.
    pub fn record_type(&self) -> FastXType {
        if self.quality.is_some() {
            FastXType::Fastq
        } else {
            FastXType::Fasta
        }
    }
}

impl FastXView<'_> {
    /// Returns the type of record that the [`FastXView`] is holding.
    pub fn record_type(&self) -> FastXType {
        if self.quality.is_some() {
            FastXType::Fastq
        } else {
            FastXType::Fasta
        }
    }
}

impl FastXViewMut<'_> {
    /// Returns the type of record that the [`FastXViewMut`] is holding.
    pub fn record_type(&self) -> FastXType {
        if self.quality.is_some() {
            FastXType::Fastq
        } else {
            FastXType::Fasta
        }
    }
}

impl From<FastQ> for FastX {
    #[inline]
    fn from(value: FastQ) -> Self {
        Self {
            header:   value.header,
            sequence: value.sequence.into(),
            quality:  Some(value.quality),
        }
    }
}

impl<'a> From<FastQView<'a>> for FastXView<'a> {
    #[inline]
    fn from(value: FastQView<'a>) -> Self {
        Self {
            header:   value.header,
            sequence: value.sequence.into(),
            quality:  Some(value.quality),
        }
    }
}

impl<'a> From<FastQViewMut<'a>> for FastXViewMut<'a> {
    #[inline]
    fn from(value: FastQViewMut<'a>) -> Self {
        Self {
            header:   value.header,
            sequence: value.sequence.into(),
            quality:  Some(value.quality),
        }
    }
}

impl From<Fasta> for FastX {
    #[inline]
    fn from(value: Fasta) -> Self {
        Self {
            header:   value.header,
            sequence: value.sequence,
            quality:  None,
        }
    }
}

impl Display for FastX {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(quality) = &self.quality {
            writeln!(f, "@{}", self.header)?;

            if self.sequence.is_ascii_simd::<16>() {
                // SAFETY: we just checked it is ASCII using our fast SIMD function.
                // ASCII is valid UTF8.
                f.write_str(unsafe { std::str::from_utf8_unchecked(&self.sequence) })?;
            } else {
                f.write_str(&String::from_utf8_lossy(&self.sequence))?;
            }

            writeln!(f, "\n+\n{quality}")
        } else {
            writeln!(f, ">{}", self.header)?;

            if self.sequence.is_ascii_simd::<16>() {
                // SAFETY: we just checked it is ASCII using our fast SIMD function.
                // ASCII is valid UTF8.
                f.write_str(unsafe { std::str::from_utf8_unchecked(&self.sequence) })?;
            } else {
                f.write_str(&String::from_utf8_lossy(&self.sequence))?;
            }

            f.write_char('\n')
        }
    }
}

impl Display for FastXView<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(quality) = &self.quality {
            writeln!(f, "@{}", self.header)?;

            if self.sequence.is_ascii_simd::<16>() {
                // SAFETY: we just checked it is ASCII using our fast SIMD function.
                // ASCII is valid UTF8.
                f.write_str(unsafe { std::str::from_utf8_unchecked(self.sequence) })?;
            } else {
                f.write_str(&String::from_utf8_lossy(self.sequence))?;
            }

            writeln!(f, "\n+\n{quality}")
        } else {
            writeln!(f, ">{}", self.header)?;

            if self.sequence.is_ascii_simd::<16>() {
                // SAFETY: we just checked it is ASCII using our fast SIMD function.
                // ASCII is valid UTF8.
                f.write_str(unsafe { std::str::from_utf8_unchecked(self.sequence) })?;
            } else {
                f.write_str(&String::from_utf8_lossy(self.sequence))?;
            }

            f.write_char('\n')
        }
    }
}

impl Display for FastXViewMut<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(quality) = &self.quality {
            writeln!(f, "@{}", self.header)?;

            if self.sequence.is_ascii_simd::<16>() {
                // SAFETY: we just checked it is ASCII using our fast SIMD function.
                // ASCII is valid UTF8.
                f.write_str(unsafe { std::str::from_utf8_unchecked(self.sequence) })?;
            } else {
                f.write_str(&String::from_utf8_lossy(self.sequence))?;
            }

            writeln!(f, "\n+\n{quality}")
        } else {
            writeln!(f, ">{}", self.header)?;

            if self.sequence.is_ascii_simd::<16>() {
                // SAFETY: we just checked it is ASCII using our fast SIMD function.
                // ASCII is valid UTF8.
                f.write_str(unsafe { std::str::from_utf8_unchecked(self.sequence) })?;
            } else {
                f.write_str(&String::from_utf8_lossy(self.sequence))?;
            }

            f.write_char('\n')
        }
    }
}

impl HeaderReadable for FastX {
    #[inline]
    fn header(&self) -> &str {
        &self.header
    }
}

impl SequenceReadable for FastX {
    #[inline]
    fn sequence_bytes(&self) -> &[u8] {
        &self.sequence
    }
}

impl HeaderReadable for FastXView<'_> {
    #[inline]
    fn header(&self) -> &str {
        self.header
    }
}

impl SequenceReadable for FastXView<'_> {
    #[inline]
    fn sequence_bytes(&self) -> &[u8] {
        self.sequence
    }
}

impl HeaderReadable for FastXViewMut<'_> {
    #[inline]
    fn header(&self) -> &str {
        self.header
    }
}

impl SequenceReadable for FastXViewMut<'_> {
    #[inline]
    fn sequence_bytes(&self) -> &[u8] {
        self.sequence
    }
}

impl Len for FastX {
    fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    fn len(&self) -> usize {
        self.sequence.len()
    }
}

impl Len for FastXView<'_> {
    fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    fn len(&self) -> usize {
        self.sequence.len()
    }
}

impl Len for FastXViewMut<'_> {
    fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    fn len(&self) -> usize {
        self.sequence.len()
    }
}
