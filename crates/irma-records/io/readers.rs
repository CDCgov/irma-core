use crate::io::is_gz;
use flate2::read::MultiGzDecoder;
use std::{
    fs::File,
    io::{PipeReader, Read, Stdin, stdin},
    path::Path,
    thread::{self, JoinHandle},
};
use zoe::{data::err::ResultWithErrorContext, define_whichever};

/// A reader for a [gzip file](https://www.rfc-editor.org/rfc/rfc1952#page-5)
/// that may have multiple members, spawning a separate thread for the unzipping
/// process.
///
/// This uses a separate thread for unzipping to minimize IO overhead, and it
/// uses an anonymous pipe to communicate the unzipped data.
///
/// ## Limitations
///
/// This is designed for scenarios where the file is read in its entirety. Any
/// pipe failures are yielded only when EOF is reached (otherwise they may be
/// ignored). Furthermore, dropping this reader may not necessarily terminate
/// the thread.
pub struct GzipReaderInThread {
    reader: PipeReader,
    thread: Option<JoinHandle<std::io::Result<()>>>,
}

impl GzipReaderInThread {
    /// Creates a new [`GzipReaderInThread`] from an existing
    /// [`MultiGzDecoder`].
    ///
    /// ## Errors
    ///
    /// Any IO errors occurring when forming the pipe are propagated with
    /// context. Errors occurring during decoding appear when reading from the
    /// [`GzipReaderInThread`].
    pub fn from_decoder<R>(mut decoder: MultiGzDecoder<R>) -> std::io::Result<Self>
    where
        R: Read + Send + 'static, {
        let (reader, mut writer) =
            std::io::pipe().with_context("Failed to intiailize the pipe for decoding the gzip data")?;

        let thread = thread::spawn(move || -> std::io::Result<_> {
            // This thread may throw a broken pipe error if the reader is
            // dropped early, but in that case, the thread will never be joined
            // either
            std::io::copy(&mut decoder, &mut writer)?;
            Ok(())
        });

        Ok(Self {
            reader,
            thread: Some(thread),
        })
    }

    /// Creates a new [`GzipReaderInThread`] from a type implementing [`Read`].
    ///
    /// `readable` should contain
    /// [gzip](https://www.rfc-editor.org/rfc/rfc1952#page-5) encoded data.
    ///
    /// ## Errors
    ///
    /// Any IO errors occurring when forming the pipe are propagated with
    /// context. Errors occurring during decoding appear when reading from the
    /// [`GzipReaderInThread`].
    pub fn from_readable<R>(readable: R) -> std::io::Result<Self>
    where
        R: Read + Send + 'static, {
        Self::from_decoder(MultiGzDecoder::new(readable))
    }

    /// Creates a new [`GzipReaderInThread`] from a path.
    ///
    /// The path should contain
    /// [gzip](https://www.rfc-editor.org/rfc/rfc1952#page-5) encoded data.
    ///
    /// ## Errors
    ///
    /// Any IO errors occurring when opening the file or forming the pipe are
    /// propagated.
    #[inline]
    pub fn from_path<P>(path: P) -> std::io::Result<Self>
    where
        P: AsRef<Path>, {
        File::open(&path).and_then(Self::from_readable)
    }
}

impl Read for GzipReaderInThread {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let bytes_read = self.reader.read(buf)?;

        // Check for EOF
        if bytes_read == 0
            && !buf.is_empty()
            && let Some(thread) = std::mem::take(&mut self.thread)
        {
            thread.join().unwrap()?;
        }

        Ok(bytes_read)
    }
}

define_whichever! {
    // TODO: Implement reading from stdin for select processes
    /// An enum allowing reading from either a [`File`] or [`Stdin`].
    ///
    /// To construct this, use [`open`] or [`InputOptions`].
    ///
    /// [`open`]: ReadFileStdin::open
    /// [`InputOptions`]: super::InputOptions
    pub enum ReadFileStdin {
        /// A regular uncompressed file.
        File(File),
        /// The standard input stream.
        Stdin(Stdin),
    }

    impl Read for ReadFileStdin {}
}

impl ReadFileStdin {
    /// Opens a [`ReadFileStdin`] from an optional path. If a path is not
    /// provided, [`ReadFileStdin::Stdin`] is used.
    ///
    /// ## Errors
    ///
    /// If a path is provided, any IO errors when opening the file are
    /// propagated. If no path is provided, this method is infallible.
    pub fn open(path: Option<impl AsRef<Path>>) -> std::io::Result<Self> {
        match path {
            Some(path) => File::open(&path).map(Self::File),
            None => Ok(ReadFileStdin::Stdin(stdin())),
        }
    }
}

define_whichever! {
   /// An enum allowing reading from either an uncompressed [`File`] or a
   /// gzip-compressed file.
   ///
   /// For the [`Zipped`] variant, this will perform all unzipping lazily via an
   /// iterator if `MultiGzDecoder<File>` is used for the generic. To instead
   /// perform unzipping eagerly on a separate thread, call
   /// [`ReadFileZip::decode_in_thread`], which uses [`GzipReaderInThread`].
   ///
   /// To construct this, use [`open`] or [`InputOptions`]. The [`Zipped`]
   /// variant is chosen if the file has extension `gz`.
   ///
   /// [`open`]: ReadFileZip::open
   /// [`Zipped`]: ReadFileZip::Zipped
   /// [`InputOptions`]: super::InputOptions
    pub enum ReadFileZip<Z = MultiGzDecoder<File>> {
        /// A regular uncompressed file.
        File(File),
        /// A gzip-compressed file, using a generic decoder which is either
        /// `MultiGzDecoder<File>` (lazy decoding) or [`GzipReaderInThread`]
        /// (eager decoding).
        Zipped(Z),
    }

    impl<Z: Read> Read for ReadFileZip<Z> {}
}

impl ReadFileZip {
    /// Opens a [`ReadFileZip`] from a path.
    ///
    /// The file is determined to be zipped if it ends with a `.gz` extension.
    ///
    /// ## Errors
    ///
    /// Any IO errors when opening the file are propagated.
    pub fn open(path: impl AsRef<Path>) -> std::io::Result<Self> {
        let file = File::open(&path)?;

        if is_gz(path) {
            Ok(Self::Zipped(MultiGzDecoder::new(file)))
        } else {
            Ok(Self::File(file))
        }
    }

    /// Spawns a thread to eagerly decode the zipped file and send results via a
    /// channel (using [`GzipReaderInThread`]).
    ///
    /// ## Errors
    ///
    /// Any IO errors occurring when forming the pipe for the [`Zipped`] variant
    /// are propagated with context.
    ///
    /// [`Zipped`]: ReadFileZip::Zipped
    pub fn decode_in_thread(self) -> std::io::Result<ReadFileZip<GzipReaderInThread>> {
        let reader = match self {
            ReadFileZip::File(file) => ReadFileZip::File(file),
            ReadFileZip::Zipped(decoder) => ReadFileZip::Zipped(GzipReaderInThread::from_decoder(decoder)?),
        };

        Ok(reader)
    }
}

define_whichever! {
   /// An enum allowing reading from an uncompressed [`File`], a gzip-compressed
   /// file, or [`Stdin`].
   ///
   /// For the [`Zipped`] variant, this will perform all unzipping lazily via an
   /// iterator if `MultiGzDecoder<File>` is used for the generic. To instead
   /// perform unzipping eagerly on a separate thread, call
   /// [`ReadFileZipStdin::decode_in_thread`], which uses
   /// [`GzipReaderInThread`].
   ///
   /// To construct this, use [`open`] or [`InputOptions`]. The [`Zipped`]
   /// variant is chosen if the file has extension `gz`.
   ///
   /// [`open`]: ReadFileZipStdin::open
   /// [`Zipped`]: ReadFileZipStdin::Zipped
   /// [`InputOptions`]: super::InputOptions
    pub enum ReadFileZipStdin<Z = MultiGzDecoder<File>> {
        /// A regular uncompressed file.
        File(File),
        /// A gzip-compressed file, using a generic decoder which is either
        /// `MultiGzDecoder<File>` (lazy decoding) or [`GzipReaderInThread`]
        /// (eager decoding).
        Zipped(Z),
        /// The standard input stream.
        Stdin(Stdin),
    }

    impl<Z: Read> Read for ReadFileZipStdin<Z> {}
}

impl ReadFileZipStdin {
    /// Opens a [`ReadFileZipStdin`] from an optional path.
    ///
    /// The file is determined to be zipped if it ends with a `.gz` extension.
    ///
    /// ## Errors
    ///
    /// Any IO errors when opening the file are propagated.
    pub fn open(path: Option<impl AsRef<Path>>) -> std::io::Result<Self> {
        let Some(path) = path else { return Ok(Self::Stdin(stdin())) };

        let file = File::open(&path)?;

        if is_gz(path) {
            Ok(Self::Zipped(MultiGzDecoder::new(file)))
        } else {
            Ok(Self::File(file))
        }
    }

    /// Spawns a thread to eagerly decode the zipped file and send results via a
    /// channel (using [`GzipReaderInThread`]).
    ///
    /// ## Errors
    ///
    /// Any IO errors occurring when forming the pipe for the [`Zipped`] variant
    /// are propagated with context.
    ///
    /// [`Zipped`]: ReadFileZipStdin::Zipped
    pub fn decode_in_thread(self) -> std::io::Result<ReadFileZipStdin<GzipReaderInThread>> {
        let reader = match self {
            ReadFileZipStdin::File(file) => ReadFileZipStdin::File(file),
            ReadFileZipStdin::Zipped(decoder) => ReadFileZipStdin::Zipped(GzipReaderInThread::from_decoder(decoder)?),
            ReadFileZipStdin::Stdin(stdin) => ReadFileZipStdin::Stdin(stdin),
        };

        Ok(reader)
    }
}

/// Readers for a set of possibly-paired records.
///
/// This stores a single reader, and an optional second reader for paired reads.
pub struct RecordReaders<R> {
    /// The reader for the first input file.
    pub reader1: R,
    /// The optional reader for the second input file (for paired reads).
    pub reader2: Option<R>,
}
