use crate::io::{
    FastXReader, GzipReaderInThread, IterWithContext, OptionalPaths, ReadFileStdin, ReadFileZip, ReadFileZipStdin,
    RecordReaders, WithContext,
    context::{InputContext, PairedErrors, ReaderType},
    open_options::PairedStruct,
};
use std::{
    fs::File,
    io::{BufReader, Read, Stdin, stdin},
    path::Path,
};
use zoe::{
    data::sam::{ParseSamFields, SamReader},
    prelude::{FastQReader, FastaReader},
};

/// A builder pattern for opening input files in IRMA-core.
///
/// This supports many features, such as:
///
/// - Handling unpaired or paired inputs
/// - Interpreting the paths in multiple ways, such as [`File`],
///   [`ReadFileZip`], and [`ReadFileStdin`]
/// - Parsing the inputs into [`FastQReader`], [`FastaReader`], [`FastXReader`],
///   or [`SamReader`]
/// - Automatically adding context including the path and record type (if
///   applicable) to any errors while opening the file or reading from the file
/// - Automatically adding context including the path and record type to each
///   item of the fallible iterator (for [`FastQReader`], [`FastaReader`], etc.)
///
/// To use this, use the following steps:
///
/// 1. Select the appropriate constructor:
///    - [`InputOptions::new_from_path`]: This is used when a single input file
///      is being opened from a path, compatible with [`File`] and
///      [`ReadFileZip`].
///    - [`InputOptions::new_from_opt_path`]: This is used when a single input
///      file is being opened from an optional path, compatible with
///      [`ReadFileStdin`] and [`ReadFileZipStdin`]. If the path is not
///      provided, stdin is used.
///    - [`InputOptions::new_from_paths`]: This is used when potentially paired
///      input files are being opened. This is compatible with [`File`] and
///      [`ReadFileZip`].
///    - [`InputOptions::new_from_opt_paths`]: This is used when potentially
///      paired input files are being opened, and the first path is optional.
///      This is compatible with [`ReadFileStdin`] and [`ReadFileZipStdin`].
/// 2. Call a method to interpret the path as something readable. The options
///    may differ depending on the constructor used.
///    - `use_file`: Interpret the path as a regular file ([`File`])
///    - `use_file_or_zip`: Interpret the path as a regular or zipped file
///      ([`ReadFileZip`])
///    - `use_file_or_stdin`: Interprets the optional path as a regular file or
///      stdin if no path is provided ([`ReadFileStdin`])
///    - `use_file_zip_or_stdin`: Interprets the optional path as a regular
///      file, a zipped file, or stdin if no path is provided
///      ([`ReadFileZipStdin`])
/// 3. If using `use_file_or_zip` or `use_file_zip_or_stdin`, optionally specify
///    that the decoding should happen eagerly on a separate thread with
///    `decode_in_thread`. This is useful when the contents are processed in a
///    streamed manner (i.e., not collected).
/// 4. Optionally parse the input as a particular record format:
///    - `parse_fastq`: Parses the input as a FASTQ file ([`FastQReader`])
///    - `parse_fasta`: Parses the input as a FASTA file ([`FastaReader`])
///    - `parse_fastx`: Parses the input as either a FASTQ or FASTA file
///      ([`FastXReader`])
///    - `parse_sam`: Parses the input as a SAM file ([`SamReader`]). To parse
///      into a custom struct, call `with_record_type` after that.
/// 5. Call the `open` method to retrieve the inputs, with context automatically
///    added to any errors.
///
/// See the uses of this in IRMA-core for examples.
///
/// Some tips for using this effectively:
///
/// - When using [`FastXReader`], this builder will return an
///   `IterWithContext<FastXReader<...>>`, which works as an iterator but does
///   not facilitate matching on the FASTQ and FASTA variants. To dispatch based
///   on these variants, call [`dispatch`].
/// - The final reader or iterator returned has context fully added, for errors
///   when opening, iterating, or reading. Hence, it is good to avoid adding
///   redundant context. For example, when using this to open a file and then
///   perform some type of custom parsing on it, it is best to encapsulate the
///   parsing logic in a separate function (e.g., with traits [`FromStr`] or
///   [`TryFrom`]). The errors within the parsing function should include
///   descriptions of the parsing error, and path context can be added when the
///   parsing function is called.
///
/// [`FromStr`]: std::str::FromStr
/// [`dispatch`]: crate::io::WithContext::dispatch
pub struct InputOptions<'a, R> {
    /// Any context needed to properly display error context.
    context: InputContext<'a>,

    /// The input constructed so far, as a result. This can be a [`Path`],
    /// `Option<Path>`, [`File`], an enum such as [`ReadFileZip`], an iterator
    /// such as [`FastQReader`], or a pair of these with [`RecordReaders`] or
    /// [`OptionalPaths`].
    ///
    /// The [`Result`] is sometimes guaranteed to be [`Ok`], such as when `R` is
    /// [`Path`] or [`OptionalPaths`]. Similarly, the [`PairedErrors`] is
    /// guaranteed to be [`PairedErrors::Err1`] except when [`RecordReaders`] is
    /// used.
    ///
    /// By having a simpler user-facing type for `R` (that hides the underlying
    /// [`Result`]), we lose these type-state guarantees. However, this was
    /// deemed worthwhile.
    input: Result<R, PairedErrors>,
}

impl<'a> InputOptions<'a, &'a Path> {
    /// Creates a new [`InputOptions`] from a specified path.
    ///
    /// This can then be interpreted as [`File`], [`ReadFileZip`], or
    /// [`ReadFileZipStdin`].
    pub fn new_from_path<P>(path: &'a P) -> Self
    where
        P: AsRef<Path> + ?Sized, {
        let path = path.as_ref();
        Self {
            context: InputContext::new(Some(path), None),
            input:   Ok(path),
        }
    }

    /// Interprets the path using [`File`] for reading.
    pub fn use_file(self) -> InputOptions<'a, File> {
        InputOptions {
            context: self.context,
            input:   self.input.and_then(|path| File::open(path).map_err(PairedErrors::Err1)),
        }
    }

    /// Interprets the path using [`ReadFileZip`], which supports regular files
    /// and [gzip files](https://www.rfc-editor.org/rfc/rfc1952#page-5).
    ///
    /// The file is determined to be zipped if the path ends in `.gz`.
    pub fn use_file_or_zip(self) -> InputOptions<'a, ReadFileZip> {
        InputOptions {
            context: self.context,
            input:   self
                .input
                .and_then(|path| ReadFileZip::open(path).map_err(PairedErrors::Err1)),
        }
    }
}

impl<'a> InputOptions<'a, Stdin> {
    /// Creates a new [`InputOptions`] for reading from [`Stdin`].
    pub fn new_stdin() -> Self {
        Self {
            context: InputContext::default(),
            input:   Ok(stdin()),
        }
    }
}

impl<'a> InputOptions<'a, Option<&'a Path>> {
    /// Creates a new [`InputOptions`] from an optional path.
    ///
    /// This can then be interpreted as a [`ReadFileStdin`].
    pub fn new_from_opt_path<P>(path: Option<&'a P>) -> Self
    where
        P: AsRef<Path> + ?Sized, {
        let path = path.map(AsRef::as_ref);
        Self {
            context: InputContext::new(path, None),
            input:   Ok(path),
        }
    }

    /// Interprets the optional path using [`ReadFileStdin`], which supports
    /// regular files and stdin (in the case that no path was provided).
    pub fn use_file_or_stdin(self) -> InputOptions<'a, ReadFileStdin> {
        InputOptions {
            context: self.context,
            input:   self
                .input
                .and_then(|path| ReadFileStdin::open(path).map_err(PairedErrors::Err1)),
        }
    }

    /// Interprets the optional path using [`ReadFileZipStdin`], which supports
    /// regular files, compressed files, and stdin (in the case that no path was
    /// provided).
    pub fn use_file_zip_or_stdin(self) -> InputOptions<'a, ReadFileZipStdin> {
        InputOptions {
            context: self.context,
            input:   self
                .input
                .and_then(|path| ReadFileZipStdin::open(path).map_err(PairedErrors::Err1)),
        }
    }
}

impl<'a> InputOptions<'a, RecordReaders<&'a Path>> {
    /// Creates a new [`InputOptions`] from potentially paired paths.
    ///
    /// This is designed to dynamically support both unpaired and paired
    /// behavior, with the decision made at runtime. For paired inputs, `path2`
    /// should be `Some`, and for an unpaired input, `path2` should be `None`.
    ///
    /// The paths can then be interpreted as [`File`], [`ReadFileZip`], or
    /// [`ReadFileZipStdin`].
    pub fn new_from_paths<P>(path1: &'a P, path2: Option<&'a P>) -> Self
    where
        P: AsRef<Path> + ?Sized, {
        let path1 = path1.as_ref();
        let path2 = path2.map(AsRef::as_ref);
        Self {
            context: InputContext::new(Some(path1), path2),
            input:   Ok(RecordReaders {
                reader1: path1,
                reader2: path2,
            }),
        }
    }

    /// Interprets the path(s) using [`File`] for reading.
    pub fn use_file(self) -> InputOptions<'a, RecordReaders<File>> {
        InputOptions {
            context: self.context,
            input:   self.input.and_then(|readers| readers.try_map(File::open)),
        }
    }

    /// Interprets the path(s) using [`ReadFileZip`], which supports regular
    /// files and [gzip files](https://www.rfc-editor.org/rfc/rfc1952#page-5).
    ///
    /// Each file is determined to be zipped if the path end in `.gz`.
    pub fn use_file_or_zip(self) -> InputOptions<'a, RecordReaders<ReadFileZip>> {
        InputOptions {
            context: self.context,
            input:   self.input.and_then(|readers| readers.try_map(ReadFileZip::open)),
        }
    }
}

impl<'a> InputOptions<'a, OptionalPaths<'a>> {
    /// Creates a new [`InputOptions`] from two optional, potentially paired
    /// paths.
    ///
    /// This is designed to dynamically support both unpaired and paired
    /// behavior, with the decision made at runtime. For paired inputs, `path2`
    /// should be `Some`, and for an unpaired input, `path2` should be `None`.
    ///
    /// The paths can then be interpreted as [`ReadFileStdin`]. Only `path1` has
    /// the potential of being [`ReadFileStdin::Stdin`], since if `path2` is
    /// `None`, this corresponds to unpaired input.
    pub fn new_from_opt_paths<P1, P2>(path1: Option<&'a P1>, path2: Option<&'a P2>) -> Self
    where
        P1: AsRef<Path> + ?Sized,
        P2: AsRef<Path> + ?Sized, {
        let path1 = path1.map(AsRef::as_ref);
        let path2 = path2.map(AsRef::as_ref);
        Self {
            context: InputContext::new(path1, path2),
            input:   Ok(OptionalPaths { path1, path2 }),
        }
    }

    /// Interprets the optional path(s) using [`ReadFileStdin`].
    ///
    /// Only `path1` has the potential of being [`ReadFileStdin::Stdin`], since
    /// if `path2` is `None`, this corresponds to unpaired input.
    pub fn use_file_or_stdin(self) -> InputOptions<'a, RecordReaders<ReadFileStdin>> {
        InputOptions {
            context: self.context,
            input:   self.input.and_then(|paths| paths.try_map_readers(ReadFileStdin::open)),
        }
    }

    /// Interprets the optional path(s) using [`ReadFileZipStdin`].
    ///
    /// Only `path1` has the potential of being [`ReadFileZipStdin::Stdin`],
    /// since if `path2` is `None`, this corresponds to unpaired input.
    pub fn use_file_zip_or_stdin(self) -> InputOptions<'a, RecordReaders<ReadFileZipStdin>> {
        InputOptions {
            context: self.context,
            input:   self.input.and_then(|paths| paths.try_map_readers(ReadFileZipStdin::open)),
        }
    }
}

impl<'a> InputOptions<'a, ReadFileZip> {
    /// Performs decoding of a GZIP file in a separate thread and sends them
    /// back using an anonymous pipe, which can speed up streamed processing of
    /// the contents.
    ///
    /// If the contents are collected before the program continues, this is
    /// unlikely to add benefit.
    pub fn decode_in_thread(self) -> InputOptions<'a, ReadFileZip<GzipReaderInThread>> {
        InputOptions {
            context: self.context,
            input:   self
                .input
                .and_then(|input| input.decode_in_thread().map_err(PairedErrors::Err1)),
        }
    }
}

impl<'a> InputOptions<'a, ReadFileZipStdin> {
    /// Performs decoding of a GZIP file in a separate thread and sends them
    /// back using an anonymous pipe, which can speed up streamed processing of
    /// the contents.
    ///
    /// If the contents are collected before the program continues, this is
    /// unlikely to add benefit.
    pub fn decode_in_thread(self) -> InputOptions<'a, ReadFileZipStdin<GzipReaderInThread>> {
        InputOptions {
            context: self.context,
            input:   self
                .input
                .and_then(|input| input.decode_in_thread().map_err(PairedErrors::Err1)),
        }
    }
}

impl<'a> InputOptions<'a, RecordReaders<ReadFileZip>> {
    /// Performs decoding of a GZIP file in a separate thread and sends them
    /// back using an anonymous pipe, which can speed up streamed processing of
    /// the contents.
    ///
    /// If the contents are collected before the program continues, this is
    /// unlikely to add benefit.
    pub fn decode_in_thread(self) -> InputOptions<'a, RecordReaders<ReadFileZip<GzipReaderInThread>>> {
        let srcs = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let input = srcs.try_map(|input| input.decode_in_thread());

        InputOptions {
            context: self.context,
            input,
        }
    }
}

impl<'a> InputOptions<'a, RecordReaders<ReadFileZipStdin>> {
    /// Performs decoding of a GZIP file in a separate thread and sends them
    /// back using an anonymous pipe, which can speed up streamed processing of
    /// the contents.
    ///
    /// If the contents are collected before the program continues, this is
    /// unlikely to add benefit.
    pub fn decode_in_thread(self) -> InputOptions<'a, RecordReaders<ReadFileZipStdin<GzipReaderInThread>>> {
        let srcs = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let input = srcs.try_map(|input| input.decode_in_thread());

        InputOptions {
            context: self.context,
            input,
        }
    }
}

impl<'a, R> InputOptions<'a, R>
where
    R: Read,
{
    /// Parses the input as a FASTQ file, via the iterator [`FastQReader`].
    pub fn parse_fastq(self) -> InputOptions<'a, FastQReader<R>> {
        let src = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        InputOptions {
            context: self.context.with_reader1(ReaderType::FastQ),
            input:   FastQReader::from_readable(src).map_err(|err| PairedErrors::Err1(err.into())),
        }
    }

    /// Parses the input as a FASTA file, via the iterator [`FastaReader`].
    pub fn parse_fasta(self) -> InputOptions<'a, FastaReader<R>> {
        let src = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        InputOptions {
            context: self.context.with_reader1(ReaderType::Fasta),
            input:   FastaReader::from_readable(src).map_err(|err| PairedErrors::Err1(err.into())),
        }
    }

    /// Parses the input as either a FASTQ file or a FASTA file, via the
    /// iterator [`FastXReader`].
    pub fn parse_fastx(mut self) -> InputOptions<'a, FastXReader<R>> {
        let src = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let src = FastXReader::from_readable(src);

        if let Ok(reader) = &src {
            match reader {
                FastXReader::Fastq(_) => self.context = self.context.with_reader1(ReaderType::FastQ),
                FastXReader::Fasta(_) => self.context = self.context.with_reader1(ReaderType::Fasta),
            }
        } else {
            self.context = self.context.with_reader1(ReaderType::FastX);
        }

        InputOptions {
            context: self.context,
            input:   src.map_err(PairedErrors::Err1),
        }
    }

    /// Parses the input as a SAM file, via the iterator [`SamReader`].
    pub fn parse_sam(self) -> InputOptions<'a, SamReader<R>> {
        let src = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        InputOptions {
            context: self.context.with_reader1(ReaderType::Sam),
            input:   SamReader::from_readable(src).map_err(|err| PairedErrors::Err1(err.into())),
        }
    }
}

impl<'a, R> InputOptions<'a, RecordReaders<R>>
where
    R: Read,
{
    /// Parses the input(s) as FASTQ files, via the iterator [`FastQReader`].
    pub fn parse_fastq(self) -> InputOptions<'a, RecordReaders<FastQReader<R>>> {
        let srcs = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let input = srcs.try_map(FastQReader::from_readable);

        InputOptions {
            context: self.context.with_reader1(ReaderType::FastQ).with_reader2(ReaderType::FastQ),
            input,
        }
    }

    /// Parses the input(s) as FASTA file(s), via the iterator [`FastaReader`].
    pub fn parse_fasta(self) -> InputOptions<'a, RecordReaders<FastaReader<R>>> {
        let srcs = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let input = srcs.try_map(FastaReader::from_readable);

        InputOptions {
            context: self.context.with_reader1(ReaderType::Fasta).with_reader2(ReaderType::Fasta),
            input,
        }
    }

    /// Parses the input(s) as either FASTQ files or FASTA files, via the
    /// iterator [`FastXReader`].
    pub fn parse_fastx(mut self) -> InputOptions<'a, RecordReaders<FastXReader<R>>> {
        let srcs = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let input = srcs.try_map(FastXReader::from_readable);

        if let Ok(readers) = &input {
            match readers.reader1 {
                FastXReader::Fastq(_) => self.context = self.context.with_reader1(ReaderType::FastQ),
                FastXReader::Fasta(_) => self.context = self.context.with_reader1(ReaderType::Fasta),
            }

            if let Some(reader2) = &readers.reader2 {
                match reader2 {
                    FastXReader::Fastq(_) => self.context = self.context.with_reader2(ReaderType::FastQ),
                    FastXReader::Fasta(_) => self.context = self.context.with_reader2(ReaderType::Fasta),
                }
            }
        } else {
            self.context = self.context.with_reader1(ReaderType::FastX).with_reader2(ReaderType::FastX);
        }

        InputOptions {
            context: self.context,
            input,
        }
    }

    /// Parses the input(s) as SAM files, via the iterator [`SamReader`].
    pub fn parse_sam(self) -> InputOptions<'a, RecordReaders<SamReader<R>>> {
        let srcs = match self.input {
            Ok(src) => src,
            Err(e) => {
                return InputOptions {
                    context: self.context,
                    input:   Err(e),
                };
            }
        };

        let input = srcs.try_map(SamReader::from_readable);

        InputOptions {
            context: self.context.with_reader1(ReaderType::Sam).with_reader2(ReaderType::Sam),
            input,
        }
    }
}

impl<'a, R: Read> InputOptions<'a, SamReader<R>> {
    /// Customizes the [`SamReader`] to parse into a custom data structure `T`
    /// implementing [`ParseSamFields`].
    pub fn with_record_type<T>(self) -> InputOptions<'a, SamReader<R, T>>
    where
        T: ParseSamFields, {
        InputOptions {
            context: self.context,
            input:   self.input.map(|input| input.with_record_type()),
        }
    }
}

impl<'a, R: Read> InputOptions<'a, RecordReaders<SamReader<R>>> {
    /// Customizes the [`SamReader`] to parse into a custom data structure `T`
    /// implementing [`ParseSamFields`].
    pub fn with_record_type<T>(self) -> InputOptions<'a, RecordReaders<SamReader<R, T>>>
    where
        T: ParseSamFields, {
        InputOptions {
            context: self.context,
            input:   self.input.map(|input| input.map(|reader| reader.with_record_type())),
        }
    }
}

impl<'a, R> InputOptions<'a, R>
where
    R: Read,
{
    /// A helper function for opening something implementing [`Read`].
    ///
    /// For opening an iterator ([`FastQReader`], [`FastaReader`], etc.), use
    /// `open_iter`.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type if a `parse` method was
    /// called and the error originated during parsing. Any failed reads from
    /// the reader will also have similar context due to the [`WithContext`]
    /// wrapper.
    fn open_readable(self) -> std::io::Result<WithContext<BufReader<R>>> {
        match self.input {
            Ok(reader) => Ok(InputContext::add_reader_context(BufReader::new(reader), self.context.input1)),
            Err(e) => Err(self.context.add_context(e).into()),
        }
    }
}

impl<'a, R> InputOptions<'a, RecordReaders<R>>
where
    R: Read,
{
    /// A helper function for opening [`RecordReaders`] of something
    /// implementing [`Read`].
    ///
    /// For opening an iterator ([`FastQReader`], [`FastaReader`], etc.), use
    /// `open_iter`.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type if a `parse` method was
    /// called and the error originated during parsing. Any failed reads from
    /// the readers will also have similar context due to the [`WithContext`]
    /// wrapper.
    fn open_readable(self) -> std::io::Result<RecordReaders<WithContext<R>>> {
        match self.input {
            Ok(readers) => Ok(self.context.add_paired_reader_context(readers)),
            Err(e) => Err(self.context.add_context(e).into()),
        }
    }
}

impl<'a, I> InputOptions<'a, I>
where
    I: IterWithContext,
{
    /// A helper function for opening an iterator ([`FastQReader`],
    /// [`FastaReader`], [`FastXReader`], or [`SamReader`]).
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available and the record type if the error originated during
    /// parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    fn open_iter(self) -> std::io::Result<WithContext<I>> {
        match self.input {
            Ok(reader) => Ok(InputContext::add_iter_context(
                reader,
                self.context.reader1,
                self.context.input1,
            )),
            Err(e) => Err(self.context.add_context(e).into()),
        }
    }
}

impl<'a, I> InputOptions<'a, RecordReaders<I>>
where
    I: IterWithContext,
{
    /// A helper function for opening a [`RecordReaders`] of iterators
    /// ([`FastQReader`], [`FastaReader`], [`FastXReader`], or [`SamReader`]).
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available and the record type if the error originated during
    /// parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    fn open_iter(self) -> std::io::Result<RecordReaders<WithContext<I>>> {
        match self.input {
            Ok(readers) => Ok(self.context.add_paired_iter_context(readers)),
            Err(e) => Err(self.context.add_context(e).into()),
        }
    }
}

impl InputOptions<'_, File> {
    /// Opens the [`File`] for reading, wrapping it in a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// IO errors when opening the file are propagated. Context is added that
    /// includes the path. Any failed reads from the reader will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<BufReader<File>>> {
        self.open_readable()
    }
}

impl InputOptions<'_, Stdin> {
    /// Opens [`Stdin`] for reading, wrapping it in a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// This method is infallible. Any failed reads from the reader will also
    /// have context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<BufReader<Stdin>>> {
        self.open_readable()
    }
}

impl<Z: Read> InputOptions<'_, ReadFileZip<Z>> {
    /// Opens the [`ReadFileZip`], wrapping it in a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// IO errors when opening the file are propagated. Context is added that
    /// includes the path. Any failed reads from the reader will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<BufReader<ReadFileZip<Z>>>> {
        self.open_readable()
    }
}

impl<Z: Read> InputOptions<'_, ReadFileZipStdin<Z>> {
    /// Opens the [`ReadFileZipStdin`], wrapping it in a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// IO errors when opening the file are propagated. Context is added that
    /// includes the path. Any failed reads from the reader will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<BufReader<ReadFileZipStdin<Z>>>> {
        self.open_readable()
    }
}

impl InputOptions<'_, ReadFileStdin> {
    /// Opens the [`ReadFileStdin`], wrapping it in a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// If a path was provided, IO errors when opening the file are propagated.
    /// Context is added that includes the path. Any failed reads from the
    /// reader will also have similar context due to the [`WithContext`]
    /// wrapper.
    pub fn open(self) -> std::io::Result<WithContext<BufReader<ReadFileStdin>>> {
        self.open_readable()
    }
}

impl<R> InputOptions<'_, FastQReader<R>>
where
    R: Read,
{
    /// Opens the [`FastQReader`].
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type FASTQ if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<FastQReader<R>>> {
        self.open_iter()
    }
}

impl<R> InputOptions<'_, FastaReader<R>>
where
    R: Read,
{
    /// Opens the [`FastaReader`].
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type FASTA if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<FastaReader<R>>> {
        self.open_iter()
    }
}

impl<R> InputOptions<'_, FastXReader<R>>
where
    R: Read,
{
    /// Opens the [`FastXReader`].
    ///
    /// The output (after handling the error case) can be directly used as an
    /// iterator, and context will be added since it is wrapped in
    /// [`WithContext`]. To instead match on whether the reader is a
    /// [`FastaReader`] or a [`FastQReader`], call [`WithContext::dispatch`]
    /// first to move the [`WithContext`] wrapper separately into each variant.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<FastXReader<R>>> {
        self.open_iter()
    }
}

impl<R, T> InputOptions<'_, SamReader<R, T>>
where
    R: Read,
    T: ParseSamFields,
{
    /// Opens the [`SamReader`].
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type SAM if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<WithContext<SamReader<R, T>>> {
        self.open_iter()
    }
}

impl InputOptions<'_, RecordReaders<File>> {
    /// Opens the potentially paired [`File`] inputs, wrapping each in a
    /// [`BufReader`].
    ///
    /// ## Errors
    ///
    /// IO errors when opening the files are propagated. Context is added that
    /// includes the path. Any failed reads from the readers will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<BufReader<WithContext<File>>>> {
        self.open_readable().map(|readers| readers.map(BufReader::new))
    }
}

impl<Z: Read> InputOptions<'_, RecordReaders<ReadFileZip<Z>>> {
    /// Opens the potentially paired [`ReadFileZip`] inputs, wrapping each in a
    /// [`BufReader`].
    ///
    /// ## Errors
    ///
    /// IO errors when opening the files are propagated. Context is added that
    /// includes the path. Any failed reads from the readers will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<BufReader<WithContext<ReadFileZip<Z>>>>> {
        self.open_readable().map(|readers| readers.map(BufReader::new))
    }
}

impl<Z: Read> InputOptions<'_, RecordReaders<ReadFileZipStdin<Z>>> {
    /// Opens the potentially paired [`ReadFileZipStdin`] inputs, wrapping each
    /// in a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// IO errors when opening the files are propagated. Context is added that
    /// includes the path. Any failed reads from the readers will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<BufReader<WithContext<ReadFileZipStdin<Z>>>>> {
        self.open_readable().map(|readers| readers.map(BufReader::new))
    }
}

impl InputOptions<'_, RecordReaders<ReadFileStdin>> {
    /// Opens the potentially paired [`ReadFileStdin`] inputs, wrapping each in
    /// a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// If a path was provided for the first input, IO errors when opening the
    /// file are propagated. Context is added that includes the path. Any failed
    /// reads from the readers will also have similar context due to the
    /// [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<BufReader<WithContext<ReadFileStdin>>>> {
        self.open_readable().map(|readers| readers.map(BufReader::new))
    }
}

impl<R> InputOptions<'_, RecordReaders<FastQReader<R>>>
where
    R: Read,
{
    /// Opens the potentially paired [`FastQReader`] inputs.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type FASTQ if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<WithContext<FastQReader<R>>>> {
        self.open_iter()
    }
}

impl<R> InputOptions<'_, RecordReaders<FastaReader<R>>>
where
    R: Read,
{
    /// Opens the potentially paired [`FastaReader`] inputs.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type FASTA if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<WithContext<FastaReader<R>>>> {
        self.open_iter()
    }
}

impl<R> InputOptions<'_, RecordReaders<FastXReader<R>>>
where
    R: Read,
{
    /// Opens the potentially paired [`FastXReader`] inputs.
    ///
    /// The output readers (after handling the error case) can be directly used
    /// as iterators, and context will be added since they are wrapped in
    /// [`WithContext`]. To instead match on whether each reader is a
    /// [`FastaReader`] or a [`FastQReader`], call [`WithContext::dispatch`]
    /// first on each reader to move the [`WithContext`] wrapper separately into
    /// each variant.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<WithContext<FastXReader<R>>>> {
        self.open_iter()
    }
}

impl<R, T> InputOptions<'_, RecordReaders<SamReader<R, T>>>
where
    R: Read,
    T: ParseSamFields,
{
    /// Opens the potentially paired [`SamReader`] inputs.
    ///
    /// ## Errors
    ///
    /// Any IO or parsing error is propagated. Context is added that includes
    /// the path if available, and the record type SAM if the error originated
    /// during parsing. Any items that are errors in the iterator will also have
    /// similar context due to the [`WithContext`] wrapper.
    pub fn open(self) -> std::io::Result<RecordReaders<WithContext<SamReader<R, T>>>> {
        self.open_iter()
    }
}

#[cfg(test)]
mod test {
    use crate::io::InputOptions;
    use std::path::PathBuf;

    #[test]
    #[rustfmt::skip]
    fn input_options() {
        let path = PathBuf::new();

        // These would cause the test to block
        // let _ = InputOptions::new_stdin().open();
        // let _ = InputOptions::new_stdin().parse_fasta().open();
        // let _ = InputOptions::new_stdin().parse_fastq().open();
        // let _ = InputOptions::new_stdin().parse_fastx().open();
        // let _ = InputOptions::new_stdin().parse_sam().open();

        let _ = InputOptions::new_from_path(&path).use_file().open();
        let _ = InputOptions::new_from_path(&path).use_file().parse_fasta().open();
        let _ = InputOptions::new_from_path(&path).use_file().parse_fastq().open();
        let _ = InputOptions::new_from_path(&path).use_file().parse_fastx().open();
        let _ = InputOptions::new_from_path(&path).use_file().parse_sam().open();

        let _ = InputOptions::new_from_path(&path).use_file_or_zip().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().parse_fasta().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().parse_fastq().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().parse_fastx().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().parse_sam().open();

        let _ = InputOptions::new_from_path(&path).use_file_or_zip().decode_in_thread().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().decode_in_thread().parse_fasta().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().decode_in_thread().parse_fastq().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().decode_in_thread().parse_fastx().open();
        let _ = InputOptions::new_from_path(&path).use_file_or_zip().decode_in_thread().parse_sam().open();

        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_or_stdin().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_or_stdin().parse_fasta().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_or_stdin().parse_fastq().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_or_stdin().parse_fastx().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_or_stdin().parse_sam().open();

        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().parse_fasta().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().parse_fastq().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().parse_fastx().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().parse_sam().open();

        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().decode_in_thread().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_fasta().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_fastq().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_fastx().open();
        let _ = InputOptions::new_from_opt_path(Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_sam().open();

        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file().parse_fasta().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file().parse_fastq().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file().parse_fastx().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file().parse_sam().open();

        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().parse_fasta().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().parse_fastq().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().parse_fastx().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().parse_sam().open();

        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().decode_in_thread().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().decode_in_thread().parse_fasta().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().decode_in_thread().parse_fastq().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().decode_in_thread().parse_fastx().open();
        let _ = InputOptions::new_from_paths(&path, Some(&path)).use_file_or_zip().decode_in_thread().parse_sam().open();

        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_or_stdin().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_or_stdin().parse_fasta().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_or_stdin().parse_fastq().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_or_stdin().parse_fastx().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_or_stdin().parse_sam().open();

        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().parse_fasta().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().parse_fastq().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().parse_fastx().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().parse_sam().open();

        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().decode_in_thread().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_fasta().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_fastq().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_fastx().open();
        let _ = InputOptions::new_from_opt_paths(Some(&path), Some(&path)).use_file_zip_or_stdin().decode_in_thread().parse_sam().open();
    }
}
