//! The integer types of the sequence coordinates in the A* nodes of the classic aligner.
//!
//! The classic aligner only handles short sequences, so its node identifiers store narrow coordinates
//! to keep the nodes small. The widths are defined here, so that they can be changed in one place.
//! Outside of the A* nodes, e.g. in [`AlignmentCoordinates`](crate::alignment_geometry::AlignmentCoordinates)
//! and in [`AlignmentType`](crate::alignment_result::AlignmentType), coordinates are `usize` and offsets are `isize`.

use crate::error::{AlignerError, SequenceRole};

/// A position in the reference or the query, as stored in the A* nodes of the classic aligner.
///
/// Positions range from `0` to the length of the sequence (inclusive),
/// so the classic aligner supports sequences of at most [`MAX_SEQUENCE_LENGTH`] characters.
pub type Coordinate = u16;

/// A signed difference of [`Coordinate`]s, as stored in the A* nodes of the classic aligner.
///
/// This is the type of the template switch offsets and of the anti-descendant gaps.
/// It is wider than [`Coordinate`], such that it can hold the difference of any two coordinates
/// without a further check of the inputs. Since the larger fields of the identifiers are [`Coordinate`]s,
/// this does not make the A* nodes larger than with a signed 16-bit offset (see the `node_sizes` test).
pub type CoordinateOffset = i32;

/// The maximum length of the reference and of the query supported by the classic aligner.
///
/// The length is measured after removing the gap or skip characters.
/// The alignment range does not change this limit,
/// because the coordinates in the A* nodes refer to the whole sequences
/// (template switches may jump outside of the alignment range).
pub const MAX_SEQUENCE_LENGTH: usize = Coordinate::MAX as usize;

// The difference of two coordinates, and a coordinate plus such a difference, must fit into an offset.
const _: () = assert!(CoordinateOffset::MAX as i128 >= 2 * Coordinate::MAX as i128);
const _: () = assert!(CoordinateOffset::MIN as i128 <= -2 * (Coordinate::MAX as i128));
// Coordinates and offsets must fit into `usize` and `isize`.
const _: () = assert!(Coordinate::MAX as u128 <= usize::MAX as u128);
const _: () = assert!(CoordinateOffset::MAX as i128 <= isize::MAX as i128);
const _: () = assert!(CoordinateOffset::MIN as i128 >= isize::MIN as i128);

/// Checks that the sequences fit into the coordinates of the classic aligner.
///
/// # Errors
///
/// Returns [`AlignerError::SequenceTooLong`] if the reference or the query is longer than [`MAX_SEQUENCE_LENGTH`].
pub fn check_sequence_lengths(
    reference_length: usize,
    query_length: usize,
) -> Result<(), AlignerError> {
    for (sequence, length) in [
        (SequenceRole::Reference, reference_length),
        (SequenceRole::Query, query_length),
    ] {
        if length > MAX_SEQUENCE_LENGTH {
            return Err(AlignerError::SequenceTooLong {
                sequence,
                length,
                max_length: MAX_SEQUENCE_LENGTH,
            });
        }
    }

    Ok(())
}

/// Converts a sequence index into a [`Coordinate`].
///
/// The sequence lengths are checked with [`check_sequence_lengths`] before aligning,
/// so all indices in `0..=length` fit.
///
/// # Panics
///
/// Panics if the index does not fit, which means that the sequence lengths were not checked.
#[inline]
pub fn coordinate(index: usize) -> Coordinate {
    Coordinate::try_from(index).unwrap_or_else(|_| {
        panic!(
            "sequence index {index} does not fit into the coordinates of the classic aligner (at most {MAX_SEQUENCE_LENGTH})"
        )
    })
}

/// Converts a signed difference of sequence indices into a [`CoordinateOffset`].
///
/// # Panics
///
/// Panics if the offset does not fit, which means that the sequence lengths were not checked.
#[inline]
pub fn coordinate_offset(offset: isize) -> CoordinateOffset {
    CoordinateOffset::try_from(offset).unwrap_or_else(|_| {
        panic!("offset {offset} does not fit into the coordinate offsets of the classic aligner")
    })
}

/// Converts a [`Coordinate`] into a sequence index.
#[inline]
pub const fn index(coordinate: Coordinate) -> usize {
    // Lossless, see the assertions above.
    coordinate as usize
}

/// Converts a [`CoordinateOffset`] into an `isize`.
#[inline]
pub const fn offset(offset: CoordinateOffset) -> isize {
    // Lossless, see the assertions above.
    offset as isize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequence_length_limit() {
        assert_eq!(MAX_SEQUENCE_LENGTH, 65535);
        assert_eq!(check_sequence_lengths(0, 0), Ok(()));
        assert_eq!(
            check_sequence_lengths(MAX_SEQUENCE_LENGTH, MAX_SEQUENCE_LENGTH),
            Ok(())
        );
        assert_eq!(
            check_sequence_lengths(MAX_SEQUENCE_LENGTH + 1, 10),
            Err(AlignerError::SequenceTooLong {
                sequence: SequenceRole::Reference,
                length: MAX_SEQUENCE_LENGTH + 1,
                max_length: MAX_SEQUENCE_LENGTH,
            })
        );
        assert_eq!(
            check_sequence_lengths(10, MAX_SEQUENCE_LENGTH + 1),
            Err(AlignerError::SequenceTooLong {
                sequence: SequenceRole::Query,
                length: MAX_SEQUENCE_LENGTH + 1,
                max_length: MAX_SEQUENCE_LENGTH,
            })
        );
        assert_eq!(
            check_sequence_lengths(usize::MAX, usize::MAX),
            Err(AlignerError::SequenceTooLong {
                sequence: SequenceRole::Reference,
                length: usize::MAX,
                max_length: MAX_SEQUENCE_LENGTH,
            })
        );
    }

    #[test]
    fn conversions_at_the_bounds() {
        assert_eq!(coordinate(0), 0);
        assert_eq!(coordinate(MAX_SEQUENCE_LENGTH), Coordinate::MAX);
        assert_eq!(index(Coordinate::MAX), MAX_SEQUENCE_LENGTH);

        // The extreme offsets are the differences of the extreme coordinates.
        let max = isize::try_from(MAX_SEQUENCE_LENGTH).unwrap();
        for value in [-2 * max, -max, -1, 0, 1, max, 2 * max] {
            assert_eq!(offset(coordinate_offset(value)), value);
        }
        // The bounds of a signed 16-bit offset are not limits.
        for value in [
            isize::from(i16::MIN) - 1,
            isize::from(i16::MIN),
            isize::from(i16::MAX),
            isize::from(i16::MAX) + 1,
        ] {
            assert_eq!(offset(coordinate_offset(value)), value);
        }
    }

    #[test]
    #[should_panic(expected = "does not fit into the coordinates")]
    fn coordinate_too_large() {
        coordinate(MAX_SEQUENCE_LENGTH + 1);
    }
}
