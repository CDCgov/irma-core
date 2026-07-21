use std::{
    iter::{Fuse, FusedIterator},
    ops::ControlFlow,
};

/// An iterator for interleaving reads from two iterators, continuing either
/// iterator if it has extra reads.
pub struct InterleaveOrContinue<I, J>
where
    I: Iterator,
    J: Iterator<Item = I::Item>, {
    /// The iterator of left reads.
    reads1:        Fuse<I>,
    /// The iterator of right reads.
    reads2:        Fuse<J>,
    /// Whether to yield from `reads2` next.
    yield_from_r2: bool,
}

impl<I, J> Iterator for InterleaveOrContinue<I, J>
where
    I: Iterator,
    J: Iterator<Item = I::Item>,
{
    type Item = I::Item;

    fn next(&mut self) -> Option<Self::Item> {
        let out = if self.yield_from_r2 {
            self.reads2.next().or_else(|| self.reads1.next())
        } else {
            self.reads1.next().or_else(|| self.reads2.next())
        };

        self.yield_from_r2 = !self.yield_from_r2;

        out
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let (i_lower, i_upper) = self.reads1.size_hint();
        let (j_lower, j_upper) = self.reads2.size_hint();

        let lower = i_lower.saturating_add(j_lower);
        let upper = i_upper
            .zip(j_upper)
            .and_then(|(i_upper, j_upper)| i_upper.checked_add(j_upper));

        (lower, upper)
    }

    fn fold<B, F>(mut self, mut init: B, mut f: F) -> B
    where
        Self: Sized,
        F: FnMut(B, Self::Item) -> B, {
        if self.yield_from_r2 {
            match self.reads2.next() {
                Some(r2) => init = f(init, r2),
                None => return self.reads1.fold(init, f),
            }
        }

        let control = self.reads1.try_fold(init, |mut acc, r1| {
            acc = f(acc, r1);
            match self.reads2.next() {
                Some(r2) => ControlFlow::Continue(f(acc, r2)),
                None => ControlFlow::Break(acc),
            }
        });

        match control {
            ControlFlow::Continue(acc) => self.reads2.fold(acc, f),
            ControlFlow::Break(acc) => self.reads1.fold(acc, f),
        }
    }

    fn try_fold<B, F, R>(&mut self, mut init: B, mut f: F) -> R
    where
        Self: Sized,
        F: FnMut(B, Self::Item) -> R,
        R: std::ops::Try<Output = B>, {
        if self.yield_from_r2 {
            self.yield_from_r2 = false;

            match self.reads2.next() {
                Some(r2) => init = f(init, r2)?,
                None => return self.reads1.try_fold(init, f),
            }
        }

        let control = self.reads1.try_fold(init, |mut acc, r1| {
            acc = match f(acc, r1).branch() {
                ControlFlow::Continue(acc) => acc,
                ControlFlow::Break(err) => {
                    self.yield_from_r2 = true;
                    return ControlFlow::Break(Err(err));
                }
            };

            match self.reads2.next() {
                Some(r2) => {
                    acc = f(acc, r2).branch().map_break(Err)?;
                    ControlFlow::Continue(acc)
                }
                None => ControlFlow::Break(Ok(acc)),
            }
        });

        match control {
            // reads1 ran out first
            ControlFlow::Continue(acc) => {
                self.yield_from_r2 = true;
                self.reads2.try_fold(acc, f)
            }
            // reads2 ran out first
            ControlFlow::Break(Ok(acc)) => self.reads1.try_fold(acc, f),
            // f gave an error
            ControlFlow::Break(Err(err)) => R::from_residual(err),
        }
    }
}

impl<I, J> FusedIterator for InterleaveOrContinue<I, J>
where
    I: Iterator,
    J: Iterator<Item = I::Item>,
{
}

/// An extension trait for forming an [`InterleaveOrContinue`] iterator.
pub trait InterleaveOrContinueExt: Sized + Iterator {
    /// Interleaves the reads in the iterator with those in another. If either
    /// iterator runs out before the other, the longer iterator's items are
    /// still yielded.
    #[inline]
    #[must_use]
    fn interleave_or_continue<J>(self, other: J) -> InterleaveOrContinue<Self, J::IntoIter>
    where
        J: IntoIterator<Item = Self::Item>, {
        InterleaveOrContinue {
            reads1:        self.fuse(),
            reads2:        other.into_iter().fuse(),
            yield_from_r2: false,
        }
    }
}

impl<I> InterleaveOrContinueExt for I where I: Iterator {}
