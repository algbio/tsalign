use std::{
    cmp::Reverse,
    collections::{BinaryHeap, HashMap},
};

use generic_a_star::cost::{AStarCost, U32Cost};
use num_traits::{Zero, bounds::UpperBounded};

use crate::alignment::coordinates::{
    AlignmentCoordinates, PrimaryAlignmentCoordinates, SpecificSecondaryAlignmentCoordinates,
};
use crate::alignment::ts_kind::TsKind;
use crate::alignment::{AlignmentType, GapType};
use crate::alignment_history::{
    history_alignment_operations::AlignmentHistoryOperation,
    profile::{HistoryProfile, HistoryProfileParameters},
};
use crate::gap_fill::windowed_min_mutations::gap_affine::GapAffineAligner;
use crate::panic_on_extend::PanicOnExtend;
use crate::{alignment::sequences::AlignmentSequences, costs::GapAffineCosts};

fn rc_fn(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        c => unimplemented!("Unsupported character {c}"),
    }
}

#[test]
fn start_end() {
    let seq1 = b"ACGT".to_vec();
    let seq2 = b"ACGTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(0, 0);
    let end = AlignmentCoordinates::new_primary(4, 5);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![(4, AlignmentType::Match), (1, AlignmentType::GapA)]
    );
    assert_eq!(cost, U32Cost::from(3u8));
}

#[test]
fn partial_alignment() {
    let seq1 = b"ACCGT".to_vec();
    let seq2 = b"ACGGTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(4, 4);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (1, AlignmentType::Match)
        ]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn gap_directions() {
    let seq1 = b"ACGCCGTGTTCT".to_vec();
    let seq2 = b"ACGGTGTTAACT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(11, 11);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (2, AlignmentType::Match),
            (2, AlignmentType::GapB),
            (5, AlignmentType::Match),
            (2, AlignmentType::GapA),
            (1, AlignmentType::Match)
        ]
    );
    assert_eq!(cost, U32Cost::from(8u8));
}

#[test]
fn extremity_gaps() {
    let seq1 = b"ACGCCGTGTTCT".to_vec();
    let seq2 = b"ACGGTGTTAACT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(3, 3);
    let end = AlignmentCoordinates::new_primary(10, 10);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (2, AlignmentType::GapB),
            (5, AlignmentType::Match),
            (2, AlignmentType::GapA),
        ]
    );
    assert_eq!(cost, U32Cost::from(8u8));
}

#[test]
fn extremity_substitutions() {
    let seq1 = b"AGGGA".to_vec();
    let seq2 = b"TGGGT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(0, 0);
    let end = AlignmentCoordinates::new_primary(5, 5);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Substitution),
            (3, AlignmentType::Match),
            (1, AlignmentType::Substitution),
        ]
    );
    assert_eq!(cost, U32Cost::from(4u8));
}

#[test]
fn substitutions_as_gaps() {
    let seq1 = b"AAAAA".to_vec();
    let seq2 = b"TTTTT".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(3u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(0, 0);
    let end = AlignmentCoordinates::new_primary(5, 5);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert!(
        alignment.alignment == vec![(5, AlignmentType::GapA), (5, AlignmentType::GapB),]
            || alignment.alignment == vec![(5, AlignmentType::GapB), (5, AlignmentType::GapA),]
    );
    assert_eq!(cost, U32Cost::from(14u8));
}

#[test]
fn max_match_run_0() {
    let seq1 = b"AAAAAAAAAA".to_vec();
    let seq2 = b"AACAACCAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(9, 9);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 1, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert!(
        alignment.alignment == vec![(8, AlignmentType::GapA), (8, AlignmentType::GapB),]
            || alignment.alignment == vec![(8, AlignmentType::GapB), (8, AlignmentType::GapA),]
    );
    assert_eq!(cost, U32Cost::from(20u8));
}

#[test]
fn max_match_run_1() {
    let seq1 = b"AAAAAAAAAA".to_vec();
    let seq2 = b"AACAACCAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(9, 9);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 2, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    // The final match and gap can be in either order at the same cost.
    let prefix = [
        (1, AlignmentType::Match),
        (1, AlignmentType::Substitution),
        (1, AlignmentType::Match),
        (1, AlignmentType::GapB),
        (1, AlignmentType::Match),
        (2, AlignmentType::Substitution),
    ];
    let expected_alternatives = [
        [(1, AlignmentType::Match), (1, AlignmentType::GapA)],
        [(1, AlignmentType::GapA), (1, AlignmentType::Match)],
    ]
    .map(|suffix| prefix.iter().copied().chain(suffix).collect::<Vec<_>>());
    assert!(
        expected_alternatives.contains(&alignment.alignment),
        "{:?}",
        alignment.alignment
    );
    assert_eq!(cost, U32Cost::from(12u8));
}

#[test]
fn max_match_run_2() {
    let seq1 = b"AAAAAAAAAA".to_vec();
    let seq2 = b"AACAACCAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_primary(1, 1);
    let end = AlignmentCoordinates::new_primary(9, 9);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(
        alignment.alignment,
        vec![
            (1, AlignmentType::Match),
            (1, AlignmentType::Substitution),
            (2, AlignmentType::Match),
            (2, AlignmentType::Substitution),
            (2, AlignmentType::Match),
        ]
    );
    assert_eq!(cost, U32Cost::from(6u8));
}

#[test]
fn secondary_12() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_secondary(9, 1, TsKind::TS12);
    let end = AlignmentCoordinates::new_secondary(1, 9, TsKind::TS12);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(1, AlignmentType::Substitution), (7, AlignmentType::Match)]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn secondary_21() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let start = AlignmentCoordinates::new_secondary(9, 1, TsKind::TS21);
    let end = AlignmentCoordinates::new_secondary(1, 9, TsKind::TS21);
    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert_eq!(
        alignment.alignment,
        vec![(7, AlignmentType::Match), (1, AlignmentType::Substitution)]
    );
    assert_eq!(cost, U32Cost::from(2u8));
}

#[test]
fn start_end_direct() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(5, 5),
        PrimaryAlignmentCoordinates::new(5, 5),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 5, 0);
    let (cost, alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 5, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_start() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn start_anchor_direct() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(5, 5),
        PrimaryAlignmentCoordinates::new(6, 6),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 5, 0);
    let (cost, alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_start(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 5, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_start() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn anchor_end_direct() {
    let seq1 = b"GAAAAAAATG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(5, 5),
        PrimaryAlignmentCoordinates::new(6, 6),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 5, 0);
    let (cost, alignment) = aligner.align(
        sequences.primary_end(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 5, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_end(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn start_end_indirect_lt_k() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 9, 0);
    let (cost, alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert_eq!(alignment.alignment, vec![(8, AlignmentType::Match)]);
    assert_eq!(cost, 0u8.into());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 9, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert_eq!(min_cost, 0u8.into());
}

#[test]
fn start_end_indirect_geq_k() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 8, 0);
    let (cost, _alignment) = aligner.align(
        sequences.primary_start(),
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert!(!cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 8, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert!(!min_cost.is_zero());
}

#[test]
fn start_anchor_indirect() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let end = PrimaryAlignmentCoordinates::new(2, 2);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, _alignment) = aligner.align(
        sequences.primary_start(),
        end,
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert!(cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        sequences.primary_start(),
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap();
    assert!(min_cost.is_zero());
}

#[test]
fn anchor_end_indirect() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = PrimaryAlignmentCoordinates::new(8, 8);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, _alignment) = aligner.align(
        start,
        sequences.primary_end(),
        &mut Vec::new(),
        &mut PanicOnExtend,
    );

    assert!(cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == sequences.primary_end() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert!(min_cost.is_zero());
}

#[test]
fn anchor_anchor_direct_primary() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = PrimaryAlignmentCoordinates::new(5, 5);
    let end = PrimaryAlignmentCoordinates::new(5, 5);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, U32Cost::zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap_or_else(U32Cost::max_value);
    assert_eq!(min_cost, U32Cost::zero());
}

#[test]
fn anchor_anchor_indirect_primary() {
    let seq1 = b"ATTTTTTTTA".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = PrimaryAlignmentCoordinates::new(5, 5);
    let end = PrimaryAlignmentCoordinates::new(6, 6);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, _alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert!(cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap();
    assert!(min_cost.is_zero());
}

#[test]
fn anchor_anchor_direct_secondary() {
    let seq1 = b"GAAAAAAAAG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = SpecificSecondaryAlignmentCoordinates::new(5, 5, TsKind::TS12);
    let end = SpecificSecondaryAlignmentCoordinates::new(5, 5, TsKind::TS12);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert_eq!(alignment.alignment, vec![]);
    assert_eq!(cost, U32Cost::zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let mut additional_secondary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut PanicOnExtend,
        &mut additional_secondary_targets,
    );

    let min_cost = additional_secondary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == end.into() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap_or_else(U32Cost::max_value);
    assert_eq!(min_cost, U32Cost::zero());
}

#[test]
fn anchor_anchor_indirect_secondary() {
    let seq1 = b"GAAAAAAAAG".to_vec();
    let seq2 = b"GTTTTTTTTG".to_vec();
    let sequences = AlignmentSequences::new(
        seq1,
        seq2,
        PrimaryAlignmentCoordinates::new(1, 1),
        PrimaryAlignmentCoordinates::new(9, 9),
    );
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = SpecificSecondaryAlignmentCoordinates::new(6, 4, TsKind::TS12);
    let end = SpecificSecondaryAlignmentCoordinates::new(5, 5, TsKind::TS12);

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let (cost, _alignment) = aligner.align(start, end, &mut PanicOnExtend, &mut Vec::new());

    assert!(cost.is_zero());

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 100, 0);
    let mut additional_secondary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut PanicOnExtend,
        &mut additional_secondary_targets,
    );

    let min_cost = additional_secondary_targets
        .into_iter()
        .filter_map(|(target, cost)| {
            if target == end.into() {
                Some(cost)
            } else {
                None
            }
        })
        .min()
        .unwrap();
    assert!(min_cost.is_zero());
}

#[test]
fn start_end_3_0() {
    let seq1 = b"AAAAAAAA".to_vec();
    let seq2 = b"AAAAAAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = sequences.primary_start();
    let end = sequences.primary_end();

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let (cost, _alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(cost, U32Cost::from_primitive(8));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 3, 0);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap();
    assert_eq!(min_cost, U32Cost::from_primitive(8));
}

#[test]
fn start_end_3_1() {
    let seq1 = b"AAAAAAAA".to_vec();
    let seq2 = b"AAAAAAAA".to_vec();
    let sequences = AlignmentSequences::new_complete(seq1, seq2);
    let cost_table =
        GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8));
    let start = sequences.primary_start();
    let end = sequences.primary_end();

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 3, 1);
    let (cost, _alignment) = aligner.align(start, end, &mut Vec::new(), &mut PanicOnExtend);

    assert_eq!(cost, U32Cost::from_primitive(14));

    let mut aligner = GapAffineAligner::new(&sequences, &cost_table, &rc_fn, 3, 1);
    let mut additional_primary_targets = Vec::new();
    aligner.align_until_cost_limit(
        start,
        U32Cost::max_value(),
        &mut additional_primary_targets,
        &mut PanicOnExtend,
    );

    let min_cost = additional_primary_targets
        .into_iter()
        .filter_map(
            |(target, cost)| {
                if target == end { Some(cost) } else { None }
            },
        )
        .min()
        .unwrap();
    assert_eq!(min_cost, U32Cost::from_primitive(14));
}

/// A small deterministic pseudo-random number generator (splitmix64).
struct Rng(u64);

impl Rng {
    fn below(&mut self, bound: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (z ^ (z >> 31)) % bound
    }

    fn sequence(&mut self, len: usize) -> Vec<u8> {
        (0..len).map(|_| b"ACGT"[self.below(4) as usize]).collect()
    }
}

/// The cost of a gap operation of type `operation` after an operation with gap type `previous`.
fn gap_cost(costs: &GapAffineCosts<U32Cost>, previous: GapType, operation: GapType) -> u32 {
    if previous == operation {
        costs.gap_extend
    } else {
        costs.gap_open
    }
    .as_primitive()
}

/// Computes the minimum cost of an anchor-free alignment from `start` to all primary coordinates up to `end`
/// with a plain Dijkstra over the states `(coordinates, gap type, profile)`, without domination.
///
/// This is how the gaps were filled before the Pareto prune list.
fn reference_costs(
    sequences: &AlignmentSequences,
    start: PrimaryAlignmentCoordinates,
    end: PrimaryAlignmentCoordinates,
    anchor_k: u8,
    max_anchor_mutations: u8,
    costs: &GapAffineCosts<U32Cost>,
) -> HashMap<PrimaryAlignmentCoordinates, u32> {
    let parameters = HistoryProfileParameters::new(anchor_k, max_anchor_mutations);
    let mut min_costs = HashMap::new();
    let mut distances = HashMap::new();
    let mut heap = BinaryHeap::new();
    let root = (
        (start.a(), start.b()),
        GapType::None,
        HistoryProfile::empty(),
    );
    distances.insert(root, 0u32);
    heap.push(Reverse((0u32, root)));

    while let Some(Reverse((cost, state))) = heap.pop() {
        if distances[&state] < cost {
            continue;
        }
        let ((a, b), gap_type, profile) = state;
        let min_cost = min_costs
            .entry(PrimaryAlignmentCoordinates::new(a, b))
            .or_insert(u32::MAX);
        *min_cost = (*min_cost).min(cost);

        let mut successors = Vec::new();
        if a < end.a() && b < end.b() {
            let (ca, cb) = sequences.primary_characters(PrimaryAlignmentCoordinates::new(a, b));
            if ca == cb {
                successors.push((
                    (a + 1, b + 1),
                    GapType::None,
                    AlignmentHistoryOperation::Match,
                    0,
                ));
            } else {
                successors.push((
                    (a + 1, b + 1),
                    GapType::None,
                    AlignmentHistoryOperation::Substitution,
                    costs.substitution.as_primitive(),
                ));
            }
        }
        if a < end.a() {
            successors.push((
                (a + 1, b),
                GapType::InB,
                AlignmentHistoryOperation::GapInB,
                gap_cost(costs, gap_type, GapType::InB),
            ));
        }
        if b < end.b() {
            successors.push((
                (a, b + 1),
                GapType::InA,
                AlignmentHistoryOperation::GapInA,
                gap_cost(costs, gap_type, GapType::InA),
            ));
        }

        for (coordinates, gap_type, operation, operation_cost) in successors {
            if let Some(profile) = profile.try_extend(operation, parameters) {
                let successor = (coordinates, gap_type, profile);
                let cost = cost + operation_cost;
                if distances
                    .get(&successor)
                    .is_none_or(|&distance| cost < distance)
                {
                    distances.insert(successor, cost);
                    heap.push(Reverse((cost, successor)));
                }
            }
        }
    }

    min_costs
}

/// Checks that the alignment is a valid anchor-free alignment from `start` to `end` with the given cost.
#[expect(clippy::too_many_arguments)]
fn check_alignment(
    sequences: &AlignmentSequences,
    start: PrimaryAlignmentCoordinates,
    end: PrimaryAlignmentCoordinates,
    anchor_k: u8,
    max_anchor_mutations: u8,
    costs: &GapAffineCosts<U32Cost>,
    alignment: &[(usize, AlignmentType)],
    expected_cost: u32,
) {
    let parameters = HistoryProfileParameters::new(anchor_k, max_anchor_mutations);
    let mut coordinates = start;
    let mut gap_type = GapType::None;
    let mut profile = HistoryProfile::empty();
    let mut cost = 0;

    for (multiplicity, alignment_type) in alignment {
        for _ in 0..*multiplicity {
            let (operation, next_gap_type, operation_cost, next) = match alignment_type {
                AlignmentType::Match | AlignmentType::Substitution => {
                    let (ca, cb) = sequences.primary_characters(coordinates);
                    assert_eq!(
                        ca == cb,
                        *alignment_type == AlignmentType::Match,
                        "{alignment:?}"
                    );
                    if ca == cb {
                        (AlignmentHistoryOperation::Match, GapType::None, 0, (1, 1))
                    } else {
                        (
                            AlignmentHistoryOperation::Substitution,
                            GapType::None,
                            costs.substitution.as_primitive(),
                            (1, 1),
                        )
                    }
                }
                AlignmentType::GapA => (
                    AlignmentHistoryOperation::GapInA,
                    GapType::InA,
                    gap_cost(costs, gap_type, GapType::InA),
                    (0, 1),
                ),
                AlignmentType::GapB => (
                    AlignmentHistoryOperation::GapInB,
                    GapType::InB,
                    gap_cost(costs, gap_type, GapType::InB),
                    (1, 0),
                ),
                other => panic!("Unexpected alignment type {other:?}"),
            };
            profile = profile
                .try_extend(operation, parameters)
                .unwrap_or_else(|| panic!("Alignment contains an anchor: {alignment:?}"));
            gap_type = next_gap_type;
            cost += operation_cost;
            coordinates = PrimaryAlignmentCoordinates::new(
                coordinates.a() + next.0,
                coordinates.b() + next.1,
            );
            assert!(coordinates.a() <= end.a() && coordinates.b() <= end.b());
        }
    }

    assert_eq!(coordinates, end, "{alignment:?}");
    assert_eq!(cost, expected_cost, "{alignment:?}");
}

/// Checks that the additional targets contain exactly the reference minimum cost of every coordinate within the cost limit.
fn check_additional_targets(
    additional_targets: &[(PrimaryAlignmentCoordinates, U32Cost)],
    reference: &HashMap<PrimaryAlignmentCoordinates, u32>,
    cost_limit: u32,
) {
    let mut min_costs = HashMap::new();
    for (coordinates, cost) in additional_targets {
        let min_cost = min_costs.entry(*coordinates).or_insert(u32::MAX);
        *min_cost = (*min_cost).min(cost.as_primitive());
    }
    let expected: HashMap<_, _> = reference
        .iter()
        .filter(|(_, cost)| **cost <= cost_limit)
        .map(|(coordinates, cost)| (*coordinates, *cost))
        .collect();
    assert_eq!(min_costs, expected);
}

/// The aligner finds the same costs as a search without domination, and returns valid optimal alignments,
/// for random sequences and random costs, including zero costs and gap extend costs larger than gap open costs.
#[test]
fn costs_match_search_without_domination() {
    let mut rng = Rng(0x0224_9a9f);
    for case in 0..1000 {
        let anchor_k = 1 + rng.below(6) as u8;
        let max_anchor_mutations = rng.below(4).min(u64::from(anchor_k) - 1) as u8;
        let len1 = rng.below(13) as usize;
        let len2 = rng.below(13) as usize;
        // Similar sequences have long anchor-like subalignments, which the aligner must avoid.
        let seq1 = rng.sequence(len1);
        let seq2 = if case % 2 == 0 {
            let mut seq2 = seq1.clone();
            seq2.truncate(len2);
            for _ in 0..rng.below(3) {
                if !seq2.is_empty() {
                    let index = rng.below(seq2.len() as u64) as usize;
                    seq2[index] = b"ACGT"[rng.below(4) as usize];
                }
            }
            seq2
        } else {
            rng.sequence(len2)
        };
        let costs = if case % 3 == 0 {
            GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8))
        } else {
            GapAffineCosts::new(
                U32Cost::from_primitive(rng.below(5) as u32),
                U32Cost::from_primitive(rng.below(5) as u32),
                U32Cost::from_primitive(rng.below(5) as u32),
            )
        };
        let sequences = AlignmentSequences::new_complete(seq1, seq2);
        let full_end = sequences.primary_end();
        let start = PrimaryAlignmentCoordinates::new(
            rng.below(full_end.a() as u64 + 1) as usize,
            rng.below(full_end.b() as u64 + 1) as usize,
        );
        let end = PrimaryAlignmentCoordinates::new(
            start.a() + rng.below((full_end.a() - start.a()) as u64 + 1) as usize,
            start.b() + rng.below((full_end.b() - start.b()) as u64 + 1) as usize,
        );
        let mut aligner =
            GapAffineAligner::new(&sequences, &costs, &rc_fn, anchor_k, max_anchor_mutations);

        // Align from start to end.
        let reference = reference_costs(
            &sequences,
            start,
            end,
            anchor_k,
            max_anchor_mutations,
            &costs,
        );
        let mut additional_targets = Vec::new();
        let (cost, alignment) =
            aligner.align(start, end, &mut additional_targets, &mut PanicOnExtend);
        if let Some(&expected_cost) = reference.get(&end) {
            assert_eq!(cost.as_primitive(), expected_cost, "case {case}");
            check_alignment(
                &sequences,
                start,
                end,
                anchor_k,
                max_anchor_mutations,
                &costs,
                &alignment.alignment,
                expected_cost,
            );
            check_additional_targets(&additional_targets, &reference, expected_cost);
        } else {
            assert_eq!(cost, U32Cost::max_value(), "case {case}");
            assert!(alignment.alignment.is_empty());
        }

        // Align from start until a cost limit, reusing the aligner.
        let reference = reference_costs(
            &sequences,
            start,
            full_end,
            anchor_k,
            max_anchor_mutations,
            &costs,
        );
        let cost_limit = rng.below(12) as u32;
        let mut additional_targets = Vec::new();
        aligner.align_until_cost_limit(
            start,
            U32Cost::from_primitive(cost_limit),
            &mut additional_targets,
            &mut PanicOnExtend,
        );
        check_additional_targets(&additional_targets, &reference, cost_limit);
    }
}

/// Storing the cost table in the node cost does not make the nodes larger.
#[test]
fn node_size() {
    use generic_a_star::cost::U64Cost;

    assert_eq!(size_of::<super::algo::Node<U32Cost>>(), 56);
    assert_eq!(size_of::<super::algo::Node<U64Cost>>(), 64);
}
