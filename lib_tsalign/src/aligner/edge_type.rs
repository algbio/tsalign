//! The compact edge type stored in the A* nodes of the classic aligner.

use super::{
    Identifier, TemplateSwitchAncestor, TemplateSwitchDescendant, TemplateSwitchDirection,
    coordinates::{Coordinate, CoordinateOffset, coordinate, coordinate_offset, index, offset},
};
use crate::alignment_result::AlignmentType;

/// The [`AlignmentType`] of the edge from the predecessor to a node, stored with [narrow coordinates](super::coordinates).
///
/// It is converted from and to [`AlignmentType`] at the boundary of the A* search:
/// successors are generated with an [`AlignmentType`], and the backtracking returns [`AlignmentType`]s.
///
/// The deltas of [`AlignmentType::PrimaryShortcut`] are not stored, but recomputed from the identifiers of the node
/// and its predecessor, because two [`CoordinateOffset`]s would make the node larger.
/// The uncertainty range of [`AlignmentType::TemplateSwitchEntrance`] is not stored either,
/// because it is computed only after the search.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EdgeType {
    PrimaryInsertion,
    PrimaryDeletion,
    PrimarySubstitution,
    PrimaryMatch,
    SecondaryInsertion,
    SecondaryDeletion,
    SecondarySubstitution,
    SecondaryMatch,
    TemplateSwitchEntrance {
        first_offset: CoordinateOffset,
        descendant: TemplateSwitchDescendant,
        ancestor: TemplateSwitchAncestor,
        direction: TemplateSwitchDirection,
    },
    TemplateSwitchExit {
        anti_descendant_gap: CoordinateOffset,
    },
    Root,
    AlternativeStart {
        reference_index: Coordinate,
        query_index: Coordinate,
    },
    SecondaryRoot,
    PrimaryReentry {
        reference_index: Coordinate,
        query_index: Coordinate,
    },
    /// The deltas are the differences of the coordinates of the node and its predecessor.
    PrimaryShortcut,
}

impl EdgeType {
    /// Converts an [`AlignmentType`] created during the search.
    ///
    /// # Panics
    ///
    /// Panics if a coordinate or offset does not fit, which cannot happen if the sequence lengths were checked
    /// with [`check_sequence_lengths`](super::coordinates::check_sequence_lengths).
    #[inline]
    pub fn from_alignment_type(alignment_type: AlignmentType) -> Self {
        match alignment_type {
            AlignmentType::PrimaryInsertion => Self::PrimaryInsertion,
            AlignmentType::PrimaryDeletion => Self::PrimaryDeletion,
            AlignmentType::PrimarySubstitution => Self::PrimarySubstitution,
            AlignmentType::PrimaryMatch => Self::PrimaryMatch,
            AlignmentType::SecondaryInsertion => Self::SecondaryInsertion,
            AlignmentType::SecondaryDeletion => Self::SecondaryDeletion,
            AlignmentType::SecondarySubstitution => Self::SecondarySubstitution,
            AlignmentType::SecondaryMatch => Self::SecondaryMatch,
            AlignmentType::TemplateSwitchEntrance {
                first_offset,
                uncertainty_range,
                descendant,
                ancestor,
                direction,
            } => {
                debug_assert!(
                    uncertainty_range.is_none(),
                    "uncertainty ranges are computed after the search"
                );
                Self::TemplateSwitchEntrance {
                    first_offset: coordinate_offset(first_offset),
                    descendant,
                    ancestor,
                    direction,
                }
            }
            AlignmentType::TemplateSwitchExit {
                anti_descendant_gap,
            } => Self::TemplateSwitchExit {
                anti_descendant_gap: coordinate_offset(anti_descendant_gap),
            },
            AlignmentType::Root => Self::Root,
            AlignmentType::AlternativeStart {
                reference_index,
                query_index,
            } => Self::AlternativeStart {
                reference_index: coordinate(reference_index),
                query_index: coordinate(query_index),
            },
            AlignmentType::SecondaryRoot => Self::SecondaryRoot,
            AlignmentType::PrimaryReentry {
                reference_index,
                query_index,
            } => Self::PrimaryReentry {
                reference_index: coordinate(reference_index),
                query_index: coordinate(query_index),
            },
            AlignmentType::PrimaryShortcut { .. } => Self::PrimaryShortcut,
        }
    }

    /// Converts back into an [`AlignmentType`].
    ///
    /// The `identifier` and the `predecessor` are those of the node that stores this edge type.
    ///
    /// # Panics
    ///
    /// Panics for a [`PrimaryShortcut`](Self::PrimaryShortcut) if the node and its predecessor are not primary nodes.
    #[inline]
    pub fn to_alignment_type<PrimaryExtraData>(
        self,
        identifier: &Identifier<PrimaryExtraData>,
        predecessor: Option<&Identifier<PrimaryExtraData>>,
    ) -> AlignmentType {
        match self {
            Self::PrimaryInsertion => AlignmentType::PrimaryInsertion,
            Self::PrimaryDeletion => AlignmentType::PrimaryDeletion,
            Self::PrimarySubstitution => AlignmentType::PrimarySubstitution,
            Self::PrimaryMatch => AlignmentType::PrimaryMatch,
            Self::SecondaryInsertion => AlignmentType::SecondaryInsertion,
            Self::SecondaryDeletion => AlignmentType::SecondaryDeletion,
            Self::SecondarySubstitution => AlignmentType::SecondarySubstitution,
            Self::SecondaryMatch => AlignmentType::SecondaryMatch,
            Self::TemplateSwitchEntrance {
                first_offset,
                descendant,
                ancestor,
                direction,
            } => AlignmentType::TemplateSwitchEntrance {
                first_offset: offset(first_offset),
                uncertainty_range: None,
                descendant,
                ancestor,
                direction,
            },
            Self::TemplateSwitchExit {
                anti_descendant_gap,
            } => AlignmentType::TemplateSwitchExit {
                anti_descendant_gap: offset(anti_descendant_gap),
            },
            Self::Root => AlignmentType::Root,
            Self::AlternativeStart {
                reference_index,
                query_index,
            } => AlignmentType::AlternativeStart {
                reference_index: index(reference_index),
                query_index: index(query_index),
            },
            Self::SecondaryRoot => AlignmentType::SecondaryRoot,
            Self::PrimaryReentry {
                reference_index,
                query_index,
            } => AlignmentType::PrimaryReentry {
                reference_index: index(reference_index),
                query_index: index(query_index),
            },
            Self::PrimaryShortcut => {
                let (reference_index, query_index) = identifier
                    .primary_coordinates()
                    .expect("a primary shortcut ends in a primary node");
                let (predecessor_reference_index, predecessor_query_index) = predecessor
                    .and_then(Identifier::primary_coordinates)
                    .expect("a primary shortcut starts in a primary node");
                AlignmentType::PrimaryShortcut {
                    delta_reference: index(reference_index) as isize
                        - index(predecessor_reference_index) as isize,
                    delta_query: index(query_index) as isize
                        - index(predecessor_query_index) as isize,
                }
            }
        }
    }
}
