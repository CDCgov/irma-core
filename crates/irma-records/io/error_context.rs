use crate::io::{FastXReader, FastXType, Finish};
use std::{
    fmt::Display,
    io::{BufRead, BufReader, BufWriter, Read, Seek, Write},
    path::Path,
};
use zoe::data::{
    err::{ResultWithErrorContext, WithErrorContext},
    fasta::FastaReader,
    fastq::FastQReader,
    sam::{ParseSamFields, SamDataReader, SamHeaderReader, SamReader},
};

/// A wrapper around a struct with fallible methods/traits, which adds context
/// to those errors. For example, this could wrap a fallible iterator, writer,
/// or reader.
///
/// ## Parameters
///
/// - `T`: The wrapped type, typically an iterator, writer, or reader.
/// - `C`: The type for the context held, by default a [`String`] except in
///   [`WithContext::as_ref`] and [`WithContext::as_mut`] which hold a `&str` to
///   avoid cloning.
#[derive(Clone, Eq, PartialEq, Hash, Debug)]
pub struct WithContext<T, C = String> {
    /// The inner type with fallible operations.
    inner:       T,
    /// The context to add for any errors.
    description: C,
}

impl<T> WithContext<T> {
    /// Manually constructs a new [`WithContext`].
    ///
    /// For support with [`Write`], [`Read`], or fallible iterators, consider
    /// using the `with_context` extension methods (from the
    /// [`WriterWithContext`], [`ReaderWithContext`], and [`IterWithContext`]
    /// extension traits).
    pub fn new(inner: T, description: impl Into<String>) -> Self {
        Self {
            inner,
            description: description.into(),
        }
    }
}

impl<T, C> WithContext<T, C> {
    /// Maps the inner struct while retaining the same error context.
    ///
    /// If a reference or mutable reference should be mapped, first call
    /// [`as_ref`] or [`as_mut`].
    ///
    /// [`as_ref`]: WithContext::as_ref
    /// [`as_mut`]: WithContext::as_mut
    pub fn map_inner<U, F>(self, f: F) -> WithContext<U, C>
    where
        F: FnOnce(T) -> U, {
        WithContext {
            inner:       f(self.inner),
            description: self.description,
        }
    }

    /// Maps the inner struct via a fallible closure while retaining the same
    /// error context. Error context is not added to the error if it occurs.
    ///
    /// If a reference or mutable reference should be mapped, first call
    /// [`as_ref`] or [`as_mut`].
    ///
    /// [`as_ref`]: WithContext::as_ref
    /// [`as_mut`]: WithContext::as_mut
    pub fn try_map_inner<U, F, E>(self, f: F) -> Result<WithContext<U, C>, E>
    where
        F: FnOnce(T) -> Result<U, E>, {
        Ok(WithContext {
            inner:       f(self.inner)?,
            description: self.description,
        })
    }

    /// Returns a reference to the inner type.
    ///
    /// If being used to run fallible logic, consider using
    /// [`WithContext::run_with_context`] instead to preserve context.
    pub fn get(&self) -> &T {
        &self.inner
    }

    /// Returns a mutable reference to the inner type.
    ///
    /// If being used to run fallible logic, consider using
    /// [`WithContext::run_with_context`] instead to preserve context.
    pub fn get_mut(&mut self) -> &mut T {
        &mut self.inner
    }

    /// Returns the inner type, discarding the attached context.
    pub fn into_inner(self) -> T {
        self.inner
    }

    /// Returns a reference to the context.
    ///
    /// Typically context is automatically added via [`run_with_context`] or the
    /// trait implementations for [`Read`], [`Write`], or [`Iterator`].
    ///
    /// [`run_with_context`]: WithContext::run_with_context
    pub fn context(&self) -> &C {
        &self.description
    }
}

impl<T, C: AsRef<str>> WithContext<T, C> {
    /// Runs a custom fallible function on the inner struct, with context added
    /// if it fails.
    ///
    /// Many traits such as [`Iterator`], [`Write`], and [`Read`] are exposed on
    /// [`WithContext`], but for custom methods, this can be used. To take
    /// `self` by reference, first call [`as_ref`] or [`as_mut`].
    ///
    /// [`as_ref`]: WithContext::as_ref
    /// [`as_mut`]: WithContext::as_mut
    pub fn run_with_context<F, R>(self, f: F) -> std::io::Result<R>
    where
        F: FnOnce(T) -> std::io::Result<R>, {
        Ok(f(self.inner).with_context(self.description.as_ref())?)
    }

    /// Returns a [`WithContext`] containing an immutable reference to the inner
    /// type.
    ///
    /// See [`WithContext::as_mut`] for an example with a mutable reference.
    pub fn as_ref(&self) -> WithContext<&T, &str> {
        WithContext {
            inner:       &self.inner,
            description: self.description.as_ref(),
        }
    }

    /// Returns a [`WithContext`] containing a mutable reference to the inner
    /// type.
    ///
    /// This is useful when [`map_inner`] must be called, but only a mutable
    /// reference should be mapped, not the owned type.
    ///
    /// ## Example
    ///
    /// ```
    /// # use irma_records::io::WithContext;
    /// let iterator = [
    ///     Ok("Header 1"),
    ///     Ok("Header 2"),
    ///     Ok("Body 1"),
    ///     Ok("Body 2"),
    ///     Err(std::io::Error::other("Invalid record")),
    /// ]
    /// .into_iter();
    ///
    /// let mut iter_with_context = WithContext::new(iterator, "Failed to parse file");
    ///
    /// let header_lines = iter_with_context.as_mut().map_inner(|iter| iter.take(2));
    ///
    /// for header in header_lines {
    ///     // Do logic
    /// }
    ///
    /// for body in iter_with_context {
    ///     // Do logic
    /// }
    /// ```
    ///
    /// [`map_inner`]: WithContext::map_inner
    pub fn as_mut(&mut self) -> WithContext<&mut T, &str> {
        WithContext {
            inner:       &mut self.inner,
            description: self.description.as_ref(),
        }
    }
}

impl<I, C, V, E> Iterator for WithContext<I, C>
where
    I: Iterator<Item = Result<V, E>>,
    C: AsRef<str>,
    E: WithErrorContext,
{
    type Item = std::io::Result<V>;

    fn next(&mut self) -> Option<Self::Item> {
        self.inner.next().map(|val| Ok(val.with_context(self.description.as_ref())?))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.inner.size_hint()
    }

    fn count(self) -> usize
    where
        Self: Sized, {
        self.inner.count()
    }

    fn last(self) -> Option<Self::Item>
    where
        Self: Sized, {
        self.inner.last().map(|val| Ok(val.with_context(self.description.as_ref())?))
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.inner.nth(n).map(|val| Ok(val.with_context(self.description.as_ref())?))
    }

    fn try_fold<B, F, R>(&mut self, init: B, mut f: F) -> R
    where
        Self: Sized,
        F: FnMut(B, Self::Item) -> R,
        R: std::ops::Try<Output = B>, {
        self.inner.try_fold(init, |accum, val| {
            f(accum, val.with_context(self.description.as_ref()).map_err(Into::into))
        })
    }

    fn fold<B, F>(self, init: B, mut f: F) -> B
    where
        Self: Sized,
        F: FnMut(B, Self::Item) -> B, {
        self.inner.fold(init, |accum, val| {
            f(accum, val.with_context(self.description.as_ref()).map_err(Into::into))
        })
    }
}

impl<W: Write, C: AsRef<str>> Write for WithContext<W, C> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|writer| writer.write(buf))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.as_mut().run_with_context(|writer| writer.flush())
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|writer| writer.write_vectored(bufs))
    }

    fn write_all(&mut self, buf: &[u8]) -> std::io::Result<()> {
        self.as_mut().run_with_context(|writer| writer.write_all(buf))
    }

    fn write_fmt(&mut self, args: std::fmt::Arguments<'_>) -> std::io::Result<()> {
        self.as_mut().run_with_context(|writer| writer.write_fmt(args))
    }
}

impl<W: Finish, C: AsRef<str>> Finish for WithContext<W, C> {
    fn finish(self) -> std::io::Result<()> {
        self.run_with_context(|inner| inner.finish())
    }
}

impl<R: Read, C: AsRef<str>> Read for WithContext<R, C> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.read(buf))
    }

    fn read_vectored(&mut self, bufs: &mut [std::io::IoSliceMut<'_>]) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.read_vectored(bufs))
    }

    fn read_to_end(&mut self, buf: &mut Vec<u8>) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.read_to_end(buf))
    }

    fn read_to_string(&mut self, buf: &mut String) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.read_to_string(buf))
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> std::io::Result<()> {
        self.as_mut().run_with_context(|inner| inner.read_exact(buf))
    }
}

impl<R: BufRead, C: AsRef<str>> BufRead for WithContext<R, C> {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        self.as_mut().run_with_context(|inner| inner.fill_buf())
    }

    fn consume(&mut self, amount: usize) {
        self.inner.consume(amount);
    }

    fn read_until(&mut self, byte: u8, buf: &mut Vec<u8>) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.read_until(byte, buf))
    }

    fn skip_until(&mut self, byte: u8) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.skip_until(byte))
    }

    fn read_line(&mut self, buf: &mut String) -> std::io::Result<usize> {
        self.as_mut().run_with_context(|inner| inner.read_line(buf))
    }
}

/// An extension trait for fallible iterators allowing additional context to be
/// added to each [`Err`] variant that gets yielded (via [`WithContext`]).
pub trait IterWithContext: Sized {
    /// Wraps any errors that get yielded in an [`ErrorWithContext`] with the
    /// given description.
    ///
    /// The `description` field may be anything implementing `Into<String>`.
    /// Passing an owned `String` avoids an extra allocation.
    ///
    /// [`ErrorWithContext`]: zoe::data::err::ErrorWithContext
    fn with_context(self, description: impl Into<String>) -> WithContext<Self>;

    /// Convenience function for adding path context to any yielded errors.
    ///
    /// The context will be formatted as `msg: path`. The `msg` field may be
    /// anything implementing [`Display`].
    fn with_path_context(self, msg: impl Display, file: impl AsRef<Path>) -> WithContext<Self>;
}

impl<I, V, E> IterWithContext for I
where
    I: Iterator<Item = Result<V, E>>,
    E: WithErrorContext,
{
    fn with_context(self, description: impl Into<String>) -> WithContext<Self> {
        WithContext {
            inner:       self,
            description: description.into(),
        }
    }

    fn with_path_context(self, msg: impl Display, file: impl AsRef<Path>) -> WithContext<Self> {
        Self::with_context(self, format!("{msg}: '{path}'", path = file.as_ref().display()))
    }
}

/// An extension trait for [`Write`] allowing additional context to be added to
/// each failed write (via [`WithContext`]).
pub trait WriterWithContext: Sized {
    /// Wraps any errors that get produced during writing in an
    /// [`ErrorWithContext`] with the given description.
    ///
    /// The `description` field may be anything implementing `Into<String>`.
    /// Passing an owned `String` avoids an extra allocation.
    ///
    /// [`ErrorWithContext`]: zoe::data::err::ErrorWithContext
    fn with_context(self, description: impl Into<String>) -> WithContext<Self>;

    /// Convenience function for adding path context to any produced errors.
    ///
    /// The context will be formatted as `msg: path`. The `msg` field may be
    /// anything implementing [`Display`].
    fn with_path_context(self, msg: impl Display, file: impl AsRef<Path>) -> WithContext<Self>;
}

impl<W> WriterWithContext for W
where
    W: Write,
{
    fn with_context(self, description: impl Into<String>) -> WithContext<Self> {
        WithContext {
            inner:       self,
            description: description.into(),
        }
    }

    fn with_path_context(self, msg: impl Display, file: impl AsRef<Path>) -> WithContext<Self> {
        Self::with_context(self, format!("{msg}: '{path}'", path = file.as_ref().display()))
    }
}

/// An extension trait for [`Read`] allowing additional context to be added to
/// each failed read (via [`WithContext`]).
pub trait ReaderWithContext: Sized {
    /// Wraps any errors that get produced during reading in an
    /// [`ErrorWithContext`] with the given description.
    ///
    /// The `description` field may be anything implementing `Into<String>`.
    /// Passing an owned `String` avoids an extra allocation.
    ///
    /// [`ErrorWithContext`]: zoe::data::err::ErrorWithContext
    fn with_context(self, description: impl Into<String>) -> WithContext<Self>;

    /// Convenience function for adding path context to any produced errors.
    ///
    /// The context will be formatted as `msg: path`. The `msg` field may be
    /// anything implementing [`Display`].
    fn with_path_context(self, msg: impl Display, file: impl AsRef<Path>) -> WithContext<Self>;
}

impl<R> ReaderWithContext for R
where
    R: Read,
{
    fn with_context(self, description: impl Into<String>) -> WithContext<Self> {
        WithContext {
            inner:       self,
            description: description.into(),
        }
    }

    fn with_path_context(self, msg: impl Display, file: impl AsRef<Path>) -> WithContext<Self> {
        Self::with_context(self, format!("{msg}: '{path}'", path = file.as_ref().display()))
    }
}

/// A dispatch-ready version [`FastXReader`] where each variant is wrapped with
/// context.
///
/// This is a transposed version of `IterWithContext<FastXReader<...>>`, where
/// each variant contains the [`IterWithContext`] so that the value can be
/// matched on.
pub enum DispatchFastX<R>
where
    R: Read, {
    Fastq(WithContext<FastQReader<R>>),
    Fasta(WithContext<FastaReader<R>>),
}

impl<R: Read, C> WithContext<FastXReader<R>, C> {
    /// Returns the type of record that the [`FastXReader`] is parsing.
    pub fn record_type(&self) -> FastXType {
        self.inner.record_type()
    }
}

impl<R: Read, C: Into<String>> WithContext<FastXReader<R>, C> {
    /// Moves the context inside each variant so that the reader type can be
    /// matched on.
    pub fn dispatch(self) -> DispatchFastX<R> {
        let WithContext { inner, description } = self;

        match inner {
            FastXReader::Fastq(inner) => DispatchFastX::Fastq(inner.with_context(description)),
            FastXReader::Fasta(inner) => DispatchFastX::Fasta(inner.with_context(description)),
        }
    }
}

impl<R, C> WithContext<BufReader<R>, C> {
    /// Calls [`BufReader::buffer`] on the inner reader.
    pub fn buffer(&self) -> &[u8] {
        self.inner.buffer()
    }

    /// Calls [`BufReader::capacity`] on the inner reader.
    pub fn capacity(&self) -> usize {
        self.inner.capacity()
    }
}

impl<R: Seek, C: AsRef<str>> WithContext<BufReader<R>, C> {
    /// Calls [`BufReader::seek_relative`] on the inner reader.
    pub fn seek_relative(&mut self, offset: i64) -> std::io::Result<()> {
        self.as_mut().run_with_context(|inner| inner.seek_relative(offset))
    }
}

impl<W: Write, C> WithContext<BufWriter<W>, C> {
    /// Calls [`BufWriter::buffer`] on the inner writer.
    pub fn buffer(&self) -> &[u8] {
        self.inner.buffer()
    }

    /// Calls [`BufWriter::capacity`] on the inner writer.
    pub fn capacity(&self) -> usize {
        self.inner.capacity()
    }
}

impl<R: Read, T: ParseSamFields> WithContext<SamReader<R, T>> {
    /// Returns a [`SamHeaderReader`] wrapped in the same context.
    ///
    /// See [`SamReader::read_header`] for more details.
    pub fn read_header(&mut self) -> WithContext<SamHeaderReader<'_, R>, &str> {
        self.as_mut().map_inner(|reader| reader.read_header())
    }

    /// Skips the header of the SAM file.
    ///
    /// See [`SamReader::skip_header`] for more details.
    pub fn skip_header(&mut self) -> std::io::Result<()> {
        self.as_mut().run_with_context(|reader| reader.skip_header())
    }

    /// Transforms the iterator into [`SamDataReader`], which parses all
    /// remaining lines as non-header data lines.
    ///
    /// See [`SamReader::read_data`] for more details.
    pub fn read_data(self) -> WithContext<SamDataReader<R, T>> {
        self.map_inner(|reader| reader.read_data())
    }
}
