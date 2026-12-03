use generic_a_star::cost::{AStarCost, U32Cost};
use ndarray::Array2;

use crate::{
    chaining_lower_bounds::gap_affine::GapAffineLowerBounds,
    config::{ChainingLowerBoundConfig, InexactLowerBoundKind},
    costs::GapAffineCosts,
};

#[test]
fn exact_max_match_run_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 2;
    let lower_bounds = GapAffineLowerBounds::new_exact_anchors(max_n, 0, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            u32::MAX, 3, 4,
                   3, 2, 5,
                   4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_1() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds = GapAffineLowerBounds::new_exact_anchors(max_n, 1, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            u32::MAX, 3, 4, 5, 6,
                   3, 2, 5, 6, 7,
                   4, 5, 4, 5, 6,
                   5, 6, 5, 4, 7,
                   6, 7, 6, 7, 6,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_2() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds = GapAffineLowerBounds::new_exact_anchors(max_n, 2, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            u32::MAX, 3, 4, 5, 6, 7, 8,
                   3, 2, 5, 6, 7, 8, 9,
                   4, 5, 4, 5, 6, 7, 8,
                   5, 6, 5, 4, 5, 6, 7,
                   6, 7, 6, 5, 4, 7, 8,
                   7, 8, 7, 6, 7, 6, 7,
                   8, 9, 8, 7, 8, 7, 6,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_0_allow_start_match() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 2;
    let lower_bounds =
        GapAffineLowerBounds::new_exact_anchors_allow_start_match(max_n, 0, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4,
               3, 2, 5,
               4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_1_allow_start_match() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds =
        GapAffineLowerBounds::new_exact_anchors_allow_start_match(max_n, 1, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6,
               3, 2, 3, 4, 5,
               4, 3, 2, 5, 6,
               5, 4, 5, 4, 5,
               6, 5, 6, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_2_allow_start_match() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds =
        GapAffineLowerBounds::new_exact_anchors_allow_start_match(max_n, 2, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6, 7, 8,
               3, 2, 3, 4, 5, 6, 7,
               4, 3, 2, 3, 4, 5, 6,
               5, 4, 3, 2, 5, 6, 7,
               6, 5, 4, 5, 4, 5, 6,
               7, 6, 5, 6, 5, 4, 5,
               8, 7, 6, 7, 6, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_0_allow_end_match() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 2;
    let lower_bounds =
        GapAffineLowerBounds::new_exact_anchors_allow_end_match(max_n, 0, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4,
               3, 2, 5,
               4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_1_allow_end_match() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds =
        GapAffineLowerBounds::new_exact_anchors_allow_end_match(max_n, 1, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6,
               3, 2, 3, 4, 5,
               4, 3, 2, 5, 6,
               5, 4, 5, 4, 5,
               6, 5, 6, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn exact_max_match_run_2_allow_end_match() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds =
        GapAffineLowerBounds::new_exact_anchors_allow_end_match(max_n, 2, &cost_table);

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6, 7, 8,
               3, 2, 3, 4, 5, 6, 7,
               4, 3, 2, 3, 4, 5, 6,
               5, 4, 3, 2, 5, 6, 7,
               6, 5, 4, 5, 4, 5, 6,
               7, 6, 5, 6, 5, 4, 5,
               8, 7, 6, 7, 6, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_max_match_run_1_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 2;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 1,
            max_anchor_mutations: 0,
            inexact_lower_bound: InexactLowerBoundKind::MaxMatchRun,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4,
               3, 0, 3,
               4, 3, 2,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_max_match_run_2_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 2,
            max_anchor_mutations: 0,
            inexact_lower_bound: InexactLowerBoundKind::MaxMatchRun,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6,
               3, 0, 3, 4, 5,
               4, 3, 0, 3, 4,
               5, 4, 3, 2, 3,
               6, 5, 4, 3, 2,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_max_match_run_3_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 3,
            max_anchor_mutations: 0,
            inexact_lower_bound: InexactLowerBoundKind::MaxMatchRun,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6, 7, 8,
               3, 0, 3, 4, 5, 6, 7,
               4, 3, 0, 3, 4, 5, 6,
               5, 4, 3, 0, 3, 4, 5,
               6, 5, 4, 3, 2, 3, 4,
               7, 6, 5, 4, 3, 2, 3,
               8, 7, 6, 5, 4, 3, 2,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_max_match_run_2_1() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 2,
            max_anchor_mutations: 1,
            inexact_lower_bound: InexactLowerBoundKind::MaxMatchRun,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6,
               3, 0, 3, 4, 5,
               4, 3, 0, 3, 4,
               5, 4, 3, 2, 5,
               6, 5, 4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_max_match_run_3_1() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 3,
            max_anchor_mutations: 1,
            inexact_lower_bound: InexactLowerBoundKind::MaxMatchRun,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0u32, 3, 4, 5, 6, 7, 8,
               3, 0, 3, 4, 5, 6, 7,
               4, 3, 0, 3, 4, 5, 6,
               5, 4, 3, 0, 3, 4, 5,
               6, 5, 4, 3, 2, 3, 4,
               7, 6, 5, 4, 3, 2, 5,
               8, 7, 6, 5, 4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_windowed_min_mutations_1_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 2;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 1,
            max_anchor_mutations: 0,
            inexact_lower_bound: InexactLowerBoundKind::WindowedMinMutations,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0, 3, 4,
            3, 2, 5,
            4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_windowed_min_mutations_2_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 2,
            max_anchor_mutations: 0,
            inexact_lower_bound: InexactLowerBoundKind::WindowedMinMutations,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0, 3, 4, 5, 6,
            3, 0, 3, 4, 5,
            4, 3, 2, 3, 4,
            5, 4, 3, 2, 5,
            6, 5, 4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_windowed_min_mutations_3_0() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 3,
            max_anchor_mutations: 0,
            inexact_lower_bound: InexactLowerBoundKind::WindowedMinMutations,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0, 3, 4, 5, 6, 7, 8,
            3, 0, 3, 4, 5, 6, 7,
            4, 3, 0, 3, 4, 5, 6,
            5, 4, 3, 2, 3, 4, 5,
            6, 5, 4, 3, 2, 3, 4,
            7, 6, 5, 4, 3, 2, 5,
            8, 7, 6, 5, 4, 5, 4,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_windowed_min_mutations_2_1() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 4;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 2,
            max_anchor_mutations: 1,
            inexact_lower_bound: InexactLowerBoundKind::WindowedMinMutations,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0, 3, 4, 5, 6,
            3, 0, 5, 6, 7,
            4, 5, 4, 7, 8,
            5, 6, 7, 6, 9,
            6, 7, 8, 9, 8,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

#[test]
fn inexact_windowed_min_mutations_3_1() {
    let cost_table = GapAffineCosts {
        substitution: U32Cost::from(2u8),
        gap_open: U32Cost::from(3u8),
        gap_extend: U32Cost::from(1u8),
    };
    let max_n = 6;
    let lower_bounds = GapAffineLowerBounds::new_inexact_anchors(
        max_n,
        &ChainingLowerBoundConfig {
            anchor_k: 3,
            max_anchor_mutations: 1,
            inexact_lower_bound: InexactLowerBoundKind::WindowedMinMutations,
        },
        &cost_table,
    );

    #[rustfmt::skip]
    let exepcted_lower_bounds = Array2::from_shape_vec(
        (max_n+1, max_n+1),
        vec![
            0, 3, 4, 5, 6, 7, 8,
            3, 0, 3, 4, 5, 6, 7,
            4, 3, 0, 5, 4, 5, 6,
            5, 4, 5, 4, 5, 6, 7,
            6, 5, 4, 5, 4, 7, 8,
            7, 6, 5, 6, 7, 6, 9,
            8, 7, 6, 7, 8, 9, 8,
        ],
    )
    .unwrap();

    for a in 0..=max_n {
        for b in 0..=max_n {
            assert_eq!(
                lower_bounds.lower_bound(a, b).as_primitive(),
                exepcted_lower_bounds[[a, b]],
                "lower bound({}, {})",
                a,
                b
            );
        }
    }
}

/// The max-match-run lower bounds are the same as with a search without domination,
/// for random costs (including zero costs), maximum match runs, enforcement offsets and boundary conditions.
#[test]
fn max_match_run_matches_search_without_domination() {
    use crate::{
        alignment::coordinates::PrimaryAlignmentCoordinates,
        chaining_lower_bounds::gap_affine::{BoundaryCondition, max_match_run_algo::Context},
        gap_fill::{
            max_match_run::alignment_search::reference::reference_min_nodes,
            windowed_min_mutations::pareto_search::reference::Rng,
        },
    };
    use num_traits::{Zero, bounds::UpperBounded};

    let mut rng = Rng(0x0224_1b0d);
    for case in 0..400 {
        let costs = if case % 3 == 0 {
            GapAffineCosts::new(U32Cost::from(2u8), U32Cost::from(3u8), U32Cost::from(1u8))
        } else {
            GapAffineCosts::new(
                U32Cost::from_primitive(rng.below(5) as u32),
                U32Cost::from_primitive(rng.below(5) as u32),
                U32Cost::from_primitive(rng.below(5) as u32),
            )
        };
        let max_n = rng.below(11) as usize;
        let max_match_run = rng.below(5) as u32;
        let boundary_condition = [
            BoundaryCondition::BothNonMatchAndNoDirectChaining,
            BoundaryCondition::StartNonMatchAndDirectChaining,
            BoundaryCondition::EndNonMatchAndDirectChaining,
            BoundaryCondition::NoNonMatchAndDirectChaining,
        ][rng.below(4) as usize];
        // A non-zero enforcement offset is only supported if the alignment may start with a match.
        let enforcement_offset = if boundary_condition.allow_start_match() {
            rng.below(4) as u8
        } else {
            0
        };
        let parameters = format!(
            "case {case}: max_n = {max_n}, max_match_run = {max_match_run}, \
             enforcement_offset = {enforcement_offset}, {boundary_condition:?}"
        );

        let lower_bounds = GapAffineLowerBounds::compute_max_match_run(
            max_n,
            max_match_run,
            enforcement_offset,
            &costs,
            boundary_condition,
        );

        let context = Context::new(
            &costs,
            max_match_run,
            enforcement_offset,
            max_n,
            boundary_condition.allow_start_match(),
        );
        let mut expected = Array2::from_elem((max_n + 1, max_n + 1), U32Cost::max_value());
        if boundary_condition.allow_direct_chaining() {
            expected[[0, 0]] = U32Cost::zero();
        }
        for node in reference_min_nodes(&context).values() {
            let coordinates = node.identifier.coordinates;
            if node.cost.match_run == 0
                || (boundary_condition.allow_end_match()
                    && coordinates != PrimaryAlignmentCoordinates::new(0, 0))
            {
                let lower_bound = &mut expected[[coordinates.a(), coordinates.b()]];
                *lower_bound = (*lower_bound).min(node.cost.cost);
            }
        }

        for gap1 in 0..=max_n {
            for gap2 in 0..=max_n {
                assert_eq!(
                    lower_bounds.lower_bound(gap1, gap2),
                    expected[[gap1, gap2]],
                    "{parameters}: gap1 = {gap1}, gap2 = {gap2}"
                );
            }
            assert_eq!(
                lower_bounds.variable_gap2_lower_bound(gap1),
                expected.row(gap1).iter().copied().min().unwrap(),
                "{parameters}: gap1 = {gap1}"
            );
        }
    }
}
