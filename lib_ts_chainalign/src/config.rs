use std::fmt::Display;

use serde::{Deserialize, Serialize};

use crate::alignment_history::profile::{HistoryProfile, MAX_PROFILE_ANCHOR_K, MAX_PROFILE_INDEX};

/// Holds the parameters for the chaining algorithm.
///
/// Not every combination of parameters is supported, see [`Self::validate`].
#[derive(Clone, Serialize, Deserialize)]
pub struct ChainingLowerBoundConfig {
    pub anchor_k: u32,
    pub max_anchor_mutations: u8,
    pub inexact_lower_bound: InexactLowerBoundKind,
}

/// Chooses the kind of lower bound to use for chaining with inexact anchors.
///
/// If the user does not choose one, then [`InexactLowerBoundKind::default_for`] chooses it from the anchor parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum InexactLowerBoundKind {
    /// Compute a lower bound assuming that in every window of size `anchor_k` there have to be at least `max_anchor_mutations + 1` mutations.
    WindowedMinMutations,
    /// Compute a lower bound assuming that there is no match run longer than `anchor_k - 1 - max_anchor_mutations`,
    /// except for alignments that are shorter than `anchor_k` on both sequences.
    MaxMatchRun,
}

/// A reason why a [`ChainingLowerBoundConfig`] is not supported.
#[derive(Debug, Clone, Copy, PartialEq, Eq, thiserror::Error)]
pub enum InvalidChainingLowerBoundConfig {
    /// `max_anchor_mutations` is at least `anchor_k`.
    /// This also covers `anchor_k = 0`.
    #[error(
        "max_anchor_mutations = {max_anchor_mutations} must be less than k = {anchor_k}; \
         use a larger k or fewer anchor mutations"
    )]
    TooManyAnchorMutations {
        anchor_k: u32,
        max_anchor_mutations: u8,
    },
    /// `anchor_k` is too large for the k-mer stores of exact anchors.
    #[error(
        "k = {anchor_k} is too large for exact anchors (max_anchor_mutations = 0); \
         the supported range is 1 <= k <= {max}",
        max = ChainingLowerBoundConfig::MAX_EXACT_ANCHOR_K
    )]
    ExactAnchorKTooLarge { anchor_k: u32 },
    /// `anchor_k` is too large for inexact anchors.
    #[error(
        "k = {anchor_k} is too large for inexact anchors (max_anchor_mutations = {max_anchor_mutations}); \
         the supported range is max_anchor_mutations < k <= {max}",
        max = ChainingLowerBoundConfig::MAX_INEXACT_ANCHOR_K
    )]
    InexactAnchorKTooLarge {
        anchor_k: u32,
        max_anchor_mutations: u8,
    },
    /// The alignment history profiles of [`InexactLowerBoundKind::WindowedMinMutations`] cannot store anchors of this size
    /// (they need `anchor_k <= 127` and `max_anchor_mutations <= 3`).
    #[error(
        "k = {anchor_k} with max_anchor_mutations = {max_anchor_mutations} is not supported by the \
         windowed-min-mutations lower bound, which needs k <= {MAX_PROFILE_ANCHOR_K} and \
         max_anchor_mutations <= {MAX_PROFILE_INDEX}; use a smaller k, fewer anchor mutations \
         or the max-match-run lower bound"
    )]
    WindowedMinMutationsCapacityExceeded {
        anchor_k: u32,
        max_anchor_mutations: u8,
    },
}

impl InexactLowerBoundKind {
    /// The smallest `max_anchor_mutations` for which [`Self::WindowedMinMutations`] is the default,
    /// see [`Self::default_for`].
    pub const WINDOWED_MIN_MUTATIONS_DEFAULT_FROM_ANCHOR_MUTATIONS: u8 = 2;

    /// The default lower bound for the given anchor parameters, if the user does not choose one.
    ///
    /// This is [`Self::WindowedMinMutations`] for `max_anchor_mutations >= 2`
    /// (see [`Self::WINDOWED_MIN_MUTATIONS_DEFAULT_FROM_ANCHOR_MUTATIONS`]),
    /// and [`Self::MaxMatchRun`] for `max_anchor_mutations <= 1`.
    /// If the windowed-min-mutations lower bound does not support the parameters
    /// (it needs `anchor_k <= 127` and `max_anchor_mutations <= 3`, see [`ChainingLowerBoundConfig::validate`]),
    /// then the default falls back to [`Self::MaxMatchRun`], which supports all valid parameters.
    ///
    /// All front ends (library, CLI, Python bindings) choose the default through this function,
    /// usually via [`ChainingLowerBoundConfig::new`] or [`Self::resolve`].
    pub fn default_for(anchor_k: u32, max_anchor_mutations: u8) -> Self {
        if max_anchor_mutations >= Self::WINDOWED_MIN_MUTATIONS_DEFAULT_FROM_ANCHOR_MUTATIONS
            && u8::try_from(anchor_k)
                .is_ok_and(|anchor_k| HistoryProfile::is_supported(anchor_k, max_anchor_mutations))
        {
            Self::WindowedMinMutations
        } else {
            Self::MaxMatchRun
        }
    }

    /// Returns the `explicit` lower bound if the user chose one, and otherwise the default, see [`Self::default_for`].
    pub fn resolve(explicit: Option<Self>, anchor_k: u32, max_anchor_mutations: u8) -> Self {
        explicit.unwrap_or_else(|| Self::default_for(anchor_k, max_anchor_mutations))
    }

    /// The name of this lower bound as used by the CLI (`--inexact-chaining-lower-bound`) and the Python bindings.
    pub fn name(&self) -> &'static str {
        match self {
            Self::WindowedMinMutations => "windowed-min-mutations",
            Self::MaxMatchRun => "max-match-run",
        }
    }
}

impl Display for InexactLowerBoundKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

impl ChainingLowerBoundConfig {
    /// Creates a config with the `inexact_lower_bound` chosen by the user,
    /// or the default for `anchor_k` and `max_anchor_mutations` if it is `None` (see [`InexactLowerBoundKind::default_for`]).
    ///
    /// The config is not validated, see [`Self::validate`].
    pub fn new(
        anchor_k: u32,
        max_anchor_mutations: u8,
        inexact_lower_bound: Option<InexactLowerBoundKind>,
    ) -> Self {
        Self {
            anchor_k,
            max_anchor_mutations,
            inexact_lower_bound: InexactLowerBoundKind::resolve(
                inexact_lower_bound,
                anchor_k,
                max_anchor_mutations,
            ),
        }
    }

    /// The largest supported `anchor_k` for exact anchors (`max_anchor_mutations = 0`).
    pub const MAX_EXACT_ANCHOR_K: u32 = 64;

    /// The largest supported `anchor_k` for inexact anchors (`max_anchor_mutations > 0`).
    pub const MAX_INEXACT_ANCHOR_K: u32 = u8::MAX as u32;

    /// Checks if this combination of parameters is supported by preprocessing and alignment.
    ///
    /// The supported parameters are:
    ///
    /// * `max_anchor_mutations < anchor_k` (so `anchor_k >= 1`);
    /// * `anchor_k <= 64` (see [`Self::MAX_EXACT_ANCHOR_K`]) for exact anchors (`max_anchor_mutations = 0`);
    /// * `anchor_k <= 255` (see [`Self::MAX_INEXACT_ANCHOR_K`]) for inexact anchors (`max_anchor_mutations > 0`);
    /// * for [`InexactLowerBoundKind::WindowedMinMutations`] with inexact anchors,
    ///   `anchor_k <= 127` and `max_anchor_mutations <= 3` must hold,
    ///   so that the alignment history profiles fit into one byte per entry and four entries per sequence.
    pub fn validate(&self) -> Result<(), InvalidChainingLowerBoundConfig> {
        let anchor_k = self.anchor_k;
        let max_anchor_mutations = self.max_anchor_mutations;

        if anchor_k <= u32::from(max_anchor_mutations) {
            return Err(InvalidChainingLowerBoundConfig::TooManyAnchorMutations {
                anchor_k,
                max_anchor_mutations,
            });
        }

        if max_anchor_mutations == 0 {
            if anchor_k > Self::MAX_EXACT_ANCHOR_K {
                return Err(InvalidChainingLowerBoundConfig::ExactAnchorKTooLarge { anchor_k });
            }
        } else {
            let Ok(small_anchor_k) = u8::try_from(anchor_k) else {
                return Err(InvalidChainingLowerBoundConfig::InexactAnchorKTooLarge {
                    anchor_k,
                    max_anchor_mutations,
                });
            };

            if matches!(
                self.inexact_lower_bound,
                InexactLowerBoundKind::WindowedMinMutations
            ) && !HistoryProfile::is_supported(small_anchor_k, max_anchor_mutations)
            {
                return Err(
                    InvalidChainingLowerBoundConfig::WindowedMinMutationsCapacityExceeded {
                        anchor_k,
                        max_anchor_mutations,
                    },
                );
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{ChainingLowerBoundConfig, InexactLowerBoundKind, InvalidChainingLowerBoundConfig};

    fn config(
        anchor_k: u32,
        max_anchor_mutations: u8,
        inexact_lower_bound: InexactLowerBoundKind,
    ) -> ChainingLowerBoundConfig {
        ChainingLowerBoundConfig {
            anchor_k,
            max_anchor_mutations,
            inexact_lower_bound,
        }
    }

    fn validate(
        anchor_k: u32,
        max_anchor_mutations: u8,
    ) -> Result<(), InvalidChainingLowerBoundConfig> {
        config(
            anchor_k,
            max_anchor_mutations,
            InexactLowerBoundKind::MaxMatchRun,
        )
        .validate()
    }

    #[test]
    fn accepts_supported_parameters() {
        for (anchor_k, max_anchor_mutations) in [
            (1, 0),
            (9, 0),
            (64, 0),
            (2, 1),
            (6, 5),
            (9, 1),
            (255, 1),
            (255, 254),
        ] {
            assert_eq!(
                validate(anchor_k, max_anchor_mutations),
                Ok(()),
                "k = {anchor_k}, max_anchor_mutations = {max_anchor_mutations}"
            );
        }
    }

    #[test]
    fn rejects_too_many_anchor_mutations() {
        for (anchor_k, max_anchor_mutations) in [(0, 0), (1, 1), (6, 6), (6, 7), (255, 255)] {
            assert_eq!(
                validate(anchor_k, max_anchor_mutations),
                Err(InvalidChainingLowerBoundConfig::TooManyAnchorMutations {
                    anchor_k,
                    max_anchor_mutations
                }),
            );
        }
    }

    #[test]
    fn rejects_too_large_k() {
        assert_eq!(
            validate(65, 0),
            Err(InvalidChainingLowerBoundConfig::ExactAnchorKTooLarge { anchor_k: 65 })
        );
        assert_eq!(
            validate(256, 1),
            Err(InvalidChainingLowerBoundConfig::InexactAnchorKTooLarge {
                anchor_k: 256,
                max_anchor_mutations: 1
            })
        );
        assert_eq!(
            validate(u32::MAX, 200),
            Err(InvalidChainingLowerBoundConfig::InexactAnchorKTooLarge {
                anchor_k: u32::MAX,
                max_anchor_mutations: 200
            })
        );
    }

    #[test]
    fn windowed_min_mutations_checks_alignment_history_capacity() {
        let windowed = |anchor_k, max_anchor_mutations| {
            config(
                anchor_k,
                max_anchor_mutations,
                InexactLowerBoundKind::WindowedMinMutations,
            )
            .validate()
        };
        // The alignment history profiles need `anchor_k <= 127` and `max_anchor_mutations <= 3`.
        for (anchor_k, max_anchor_mutations) in [(2, 1), (4, 3), (30, 3), (127, 1), (127, 3)] {
            assert_eq!(
                windowed(anchor_k, max_anchor_mutations),
                Ok(()),
                "k = {anchor_k}, max_anchor_mutations = {max_anchor_mutations}"
            );
        }
        for (anchor_k, max_anchor_mutations) in
            [(128, 1), (255, 1), (5, 4), (30, 4), (64, 63), (255, 254)]
        {
            assert_eq!(
                windowed(anchor_k, max_anchor_mutations),
                Err(
                    InvalidChainingLowerBoundConfig::WindowedMinMutationsCapacityExceeded {
                        anchor_k,
                        max_anchor_mutations
                    }
                )
            );
        }
        let message = windowed(30, 4).unwrap_err().to_string();
        assert!(
            message.contains("needs k <= 127 and max_anchor_mutations <= 3"),
            "{message}"
        );
        // Exact anchors do not use alignment histories.
        assert_eq!(windowed(64, 0), Ok(()));
    }

    #[test]
    fn default_inexact_lower_bound_depends_on_max_anchor_mutations() {
        use InexactLowerBoundKind::{MaxMatchRun, WindowedMinMutations};

        for (anchor_k, max_anchor_mutations, expected) in [
            (9, 0, MaxMatchRun),
            (9, 1, MaxMatchRun),
            (9, 2, WindowedMinMutations),
            (9, 3, WindowedMinMutations),
            (127, 2, WindowedMinMutations),
            // Not supported by the windowed-min-mutations lower bound, so the default falls back to max-match-run.
            (128, 2, MaxMatchRun),
            (255, 3, MaxMatchRun),
            (u32::MAX, 2, MaxMatchRun),
            (9, 4, MaxMatchRun),
            (30, 5, MaxMatchRun),
        ] {
            let params = format!("k = {anchor_k}, max_anchor_mutations = {max_anchor_mutations}");
            assert_eq!(
                InexactLowerBoundKind::default_for(anchor_k, max_anchor_mutations),
                expected,
                "{params}"
            );
            assert_eq!(
                InexactLowerBoundKind::resolve(None, anchor_k, max_anchor_mutations),
                expected,
                "{params}"
            );
            let config = ChainingLowerBoundConfig::new(anchor_k, max_anchor_mutations, None);
            assert_eq!(config.inexact_lower_bound, expected, "{params}");
            assert_eq!(config.anchor_k, anchor_k);
            assert_eq!(config.max_anchor_mutations, max_anchor_mutations);
            // The default is always supported if the anchor parameters are.
            if anchor_k <= ChainingLowerBoundConfig::MAX_INEXACT_ANCHOR_K {
                assert_eq!(config.validate(), Ok(()), "{params}");
            }
        }
    }

    #[test]
    fn explicit_inexact_lower_bound_overrides_default() {
        use InexactLowerBoundKind::{MaxMatchRun, WindowedMinMutations};

        for max_anchor_mutations in 0..=3 {
            for explicit in [MaxMatchRun, WindowedMinMutations] {
                assert_eq!(
                    InexactLowerBoundKind::resolve(Some(explicit), 9, max_anchor_mutations),
                    explicit,
                    "max_anchor_mutations = {max_anchor_mutations}"
                );
                assert_eq!(
                    ChainingLowerBoundConfig::new(9, max_anchor_mutations, Some(explicit))
                        .inexact_lower_bound,
                    explicit,
                    "max_anchor_mutations = {max_anchor_mutations}"
                );
            }
        }
        // An explicit choice is kept even if it is not supported, such that validation reports it.
        let config = ChainingLowerBoundConfig::new(9, 4, Some(WindowedMinMutations));
        assert_eq!(config.inexact_lower_bound, WindowedMinMutations);
        assert!(config.validate().is_err());
    }

    #[test]
    fn error_messages() {
        use InvalidChainingLowerBoundConfig::*;

        for (error, message) in [
            (
                TooManyAnchorMutations {
                    anchor_k: 3,
                    max_anchor_mutations: 3,
                },
                "max_anchor_mutations = 3 must be less than k = 3; use a larger k or fewer anchor mutations",
            ),
            (
                ExactAnchorKTooLarge { anchor_k: 65 },
                "k = 65 is too large for exact anchors (max_anchor_mutations = 0); \
                 the supported range is 1 <= k <= 64",
            ),
            (
                InexactAnchorKTooLarge {
                    anchor_k: 256,
                    max_anchor_mutations: 1,
                },
                "k = 256 is too large for inexact anchors (max_anchor_mutations = 1); \
                 the supported range is max_anchor_mutations < k <= 255",
            ),
            (
                WindowedMinMutationsCapacityExceeded {
                    anchor_k: 128,
                    max_anchor_mutations: 1,
                },
                "k = 128 with max_anchor_mutations = 1 is not supported by the windowed-min-mutations lower bound, \
                 which needs k <= 127 and max_anchor_mutations <= 3; \
                 use a smaller k, fewer anchor mutations or the max-match-run lower bound",
            ),
        ] {
            assert_eq!(error.to_string(), message);
            // The error is a `std::error::Error`, so it can be wrapped into other errors.
            let _: &dyn std::error::Error = &error;
        }
    }

    #[test]
    fn inexact_lower_bound_names() {
        assert_eq!(
            InexactLowerBoundKind::MaxMatchRun.to_string(),
            "max-match-run"
        );
        assert_eq!(
            InexactLowerBoundKind::WindowedMinMutations.to_string(),
            "windowed-min-mutations"
        );
    }
}
