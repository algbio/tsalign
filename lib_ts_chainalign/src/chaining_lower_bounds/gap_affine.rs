use std::io::{Read, Write};

use generic_a_star::cost::AStarCost;
use log::{Level, debug, log_enabled};
use multicriteria_dijkstra::{MulticriteriaDijkstra, pareto_prune_list::ParetoPruneList};

use crate::{
    alignment::coordinates::PrimaryAlignmentCoordinates,
    chaining_lower_bounds::{
        cost_array::LowerBoundCostArray, gap_affine::max_match_run_algo::Context,
    },
    config::{ChainingLowerBoundConfig, InexactLowerBoundKind},
    costs::GapAffineCosts,
    gap_fill::max_match_run::multicriteria_dijkstra::PruneList,
};

mod max_match_run_algo;
#[cfg(test)]
mod tests;
mod windowed_min_mutations_algo;

pub struct GapAffineLowerBounds<Cost> {
    lower_bounds: LowerBoundCostArray<2, Cost>,
    variable_gap2_lower_bounds: LowerBoundCostArray<1, Cost>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[expect(clippy::enum_variant_names)]
enum BoundaryCondition {
    BothNonMatchAndNoDirectChaining,
    StartNonMatchAndDirectChaining,
    EndNonMatchAndDirectChaining,
    NoNonMatchAndDirectChaining,
}

impl<Cost: AStarCost> GapAffineLowerBounds<Cost> {
    /// Compute the lower bounds for the case that the anchors are exact matches.
    ///
    /// Disallow direct chaining between anchors and enforce that the alignment starts and ends with non-matches.
    ///
    /// # Parameters
    ///
    /// * `max_n` is the maximum sequence length that the lower bounds should support.
    /// * `max_match_run` is the maximum consecutive sequence of matches that is allowed.
    ///   Set this to `k-1`, if the anchors are `k`-mers.
    /// * `cost_table` is the cost function for the alignment.
    pub fn new_exact_anchors(
        max_n: usize,
        max_match_run: u32,
        cost_table: &GapAffineCosts<Cost>,
    ) -> Self {
        Self::compute_max_match_run(
            max_n,
            max_match_run,
            0,
            cost_table,
            BoundaryCondition::BothNonMatchAndNoDirectChaining,
        )
    }

    /// Compute the lower bounds for the case that the anchors are exact matches.
    ///
    /// Allow direct chaining between anchors and enforce that the alignment starts with a non-match.
    ///
    /// This is useful for computing the jump lower bounds before the jump, as the jump itself is a non-match operation,
    /// so there is no need to enforce non-matches right before the jump.
    ///
    /// # Parameters
    ///
    /// * `max_n` is the maximum sequence length that the lower bounds should support.
    /// * `max_match_run` is the maximum consecutive sequence of matches that is allowed.
    ///   Set this to `k-1`, if the anchors are `k`-mers.
    /// * `cost_table` is the cost function for the alignment.
    pub(super) fn new_exact_anchors_allow_end_match(
        max_n: usize,
        max_match_run: u32,
        cost_table: &GapAffineCosts<Cost>,
    ) -> Self {
        Self::compute_max_match_run(
            max_n,
            max_match_run,
            0,
            cost_table,
            BoundaryCondition::StartNonMatchAndDirectChaining,
        )
    }

    /// Compute the lower bounds for the case that the anchors are exact matches.
    ///
    /// Allow direct chaining between anchors and enforce that the alignment ends with a non-match.
    ///
    /// This is useful for computing the jump lower bounds after the jump, as the jump itself is a non-match operation,
    /// so there is no need to enforce non-matches right after the jump.
    ///
    /// # Parameters
    ///
    /// * `max_n` is the maximum sequence length that the lower bounds should support.
    /// * `max_match_run` is the maximum consecutive sequence of matches that is allowed.
    ///   Set this to `k-1`, if the anchors are `k`-mers.
    /// * `cost_table` is the cost function for the alignment.
    pub(super) fn new_exact_anchors_allow_start_match(
        max_n: usize,
        max_match_run: u32,
        cost_table: &GapAffineCosts<Cost>,
    ) -> Self {
        Self::compute_max_match_run(
            max_n,
            max_match_run,
            0,
            cost_table,
            BoundaryCondition::EndNonMatchAndDirectChaining,
        )
    }

    /// Compute the lower bounds for the case that the anchors are inexact matches.
    ///
    /// Inexact anchors don't have any nice overlap-extension property where a match right after or right before an anchor `A` means that there is another anchor `B` that can be chained with `A`.
    /// Therefore, we cannot assume that a gap starts or ends with a non-match, or even contains a non-match at all if the gap is at most `max_match_run` long.
    /// Hence, the lower bound is computed only with the condition that no subalignment of the alignment can be an anchor,
    /// so every subalignment where one of the sequences has length `k` must have at least `max_anchor_mutations + 1` mutations.
    ///
    /// # Parameters
    ///
    /// * `max_n` is the maximum sequence length that the lower bounds should support.
    /// * `anchor_k` is the length of the anchors.
    /// * `max_anchor_mutations` is the maximum number of mutations that an anchor can have.
    /// * `cost_table` is the cost function for the alignment.
    pub fn new_inexact_anchors(
        max_n: usize,
        config: &ChainingLowerBoundConfig,
        cost_table: &GapAffineCosts<Cost>,
    ) -> Self {
        let anchor_k = u8::try_from(config.anchor_k).expect("anchor_k must be <= 255.");

        match config.inexact_lower_bound {
            InexactLowerBoundKind::WindowedMinMutations => {
                let max_anchor_mutations = config.max_anchor_mutations;
                Self::compute_windowed_min_mutation(
                    max_n,
                    anchor_k,
                    max_anchor_mutations,
                    cost_table,
                )
            }

            InexactLowerBoundKind::MaxMatchRun => Self::compute_max_match_run(
                max_n,
                (anchor_k - 1 - config.max_anchor_mutations).into(),
                anchor_k,
                cost_table,
                BoundaryCondition::NoNonMatchAndDirectChaining,
            ),
        }
    }

    fn compute_windowed_min_mutation(
        max_n: usize,
        anchor_k: u8,
        max_anchor_mutations: u8,
        cost_table: &GapAffineCosts<Cost>,
    ) -> Self {
        debug!(
            "Computing gap-affine inexact anchor lower bounds with max_n = {max_n}, anchor_k = {anchor_k}, max_anchor_mutations = {max_anchor_mutations}",
        );

        let mut lower_bounds =
            LowerBoundCostArray::new_from_cost([max_n + 1, max_n + 1], Cost::max_value());
        let mut reached_lower_bounds = 0;
        let total_lower_bounds = (max_n + 1) * (max_n + 1);
        let mut closed_nodes = 0usize;

        let context = windowed_min_mutations_algo::Context::new(
            cost_table,
            anchor_k,
            max_anchor_mutations,
            max_n,
        );
        let prune_list = ParetoPruneList::with_domination(context.domination());
        let mut dijkstra = MulticriteriaDijkstra::with_prune_list(context, prune_list);
        // Nodes are closed in increasing order of cost, so the first closed node at some coordinates has the lowest cost
        // of all alignments ending there.
        // Since every coordinate is reachable, we can stop as soon as all lower bounds are set.
        dijkstra.search_until(|_, node| {
            closed_nodes += 1;
            let lower_bound = &mut lower_bounds[[
                node.identifier.coordinates.a(),
                node.identifier.coordinates.b(),
            ]];

            if *lower_bound == Cost::max_value() {
                reached_lower_bounds += 1;
                *lower_bound = node.cost.cost;
            }
            debug_assert!(*lower_bound <= node.cost.cost);

            reached_lower_bounds >= total_lower_bounds
        });

        if log_enabled!(Level::Debug) {
            let prune_list = dijkstra.prune_list();
            let mut front_sizes: Vec<_> = prune_list.iter_front_sizes().collect();
            front_sizes.sort_unstable();
            let identifiers = front_sizes.len().max(1);
            debug!(
                "Windowed-min-mutations lower bounds: closed nodes {closed_nodes}, inserted nodes {}, identifiers {}, \
                 front size mean {:.2} p99 {} max {}",
                prune_list.len(),
                front_sizes.len(),
                front_sizes.iter().sum::<usize>() as f64 / identifiers as f64,
                front_sizes
                    .get(front_sizes.len() * 99 / 100)
                    .copied()
                    .unwrap_or(0),
                front_sizes.last().copied().unwrap_or(0),
            );
        }

        let variable_gap2_lower_bounds = LowerBoundCostArray::from_iter((0..=max_n).map(|gap1| {
            (0..=max_n)
                .map(|gap2| lower_bounds[[gap1, gap2]])
                .min()
                .unwrap()
        }));

        debug_assert!({
            for gap1 in 0..=max_n {
                for gap2 in 0..=max_n {
                    let lower_bound = lower_bounds[[gap1, gap2]];
                    debug_assert!(lower_bound < Cost::max_value());
                }
            }
            true
        });

        Self {
            lower_bounds,
            variable_gap2_lower_bounds,
        }
    }

    /// Compute the lower bounds while limiting the maximum length of match runs in the alignment.
    ///
    /// # Parameters
    ///
    /// * `max_n` is the maximum sequence length that the lower bounds should support.
    /// * `max_match_run` is the maximum consecutive sequence of matches that is allowed.
    ///   Set this to `k-1`, if the anchors are exact `k`-mer matches.
    /// * `enforcement_offset` allows match runs longer than `max_match_run` as long as both alignment coordinates are below this offset.
    /// * `cost_table` is the cost function for the alignment.
    /// * `boundary_condition` determines if there must be non-matches at the start or end of the alignment, and if direct chaining (i.e. a length-zero alignment) between anchors is allowed.
    fn compute_max_match_run(
        max_n: usize,
        max_match_run: u32,
        enforcement_offset: u8,
        cost_table: &GapAffineCosts<Cost>,
        boundary_condition: BoundaryCondition,
    ) -> Self {
        let mut lower_bounds =
            LowerBoundCostArray::new_from_cost([max_n + 1, max_n + 1], Cost::max_value());
        if boundary_condition.allow_direct_chaining() {
            lower_bounds[[0, 0]] = Cost::zero();
        }

        let context = Context::new(
            cost_table,
            max_match_run,
            enforcement_offset,
            max_n,
            boundary_condition.allow_start_match(),
        );
        let mut dijkstra =
            MulticriteriaDijkstra::<PruneList<max_match_run_algo::Node<Cost>>, _>::new(context);
        // Record the lower bounds from all generated nodes, without pruning any.
        // Each generated node represents an alignment, and each node that gets pruned by the prune list
        // is dominated by a node with at most the same cost and match run.
        // Hence, this results in the same lower bounds as recording only the nodes that are not pruned.
        dijkstra.search_with_prune_condition(|_, node| {
            if node.cost.match_run == 0
                || (boundary_condition.allow_end_match()
                    && node.identifier.coordinates != PrimaryAlignmentCoordinates::new(0, 0))
            {
                let lower_bound = &mut lower_bounds[[
                    node.identifier.coordinates.a(),
                    node.identifier.coordinates.b(),
                ]];
                *lower_bound = (*lower_bound).min(node.cost.cost);
            }
            false
        });
        let variable_gap2_lower_bounds = LowerBoundCostArray::from_iter((0..=max_n).map(|gap1| {
            (0..=max_n)
                .map(|gap2| lower_bounds[[gap1, gap2]])
                .min()
                .unwrap()
        }));

        Self {
            lower_bounds,
            variable_gap2_lower_bounds,
        }
    }

    pub fn write(&self, mut write: impl Write) -> std::io::Result<()>
    where
        Cost: Copy,
    {
        self.lower_bounds.write(&mut write)?;
        self.variable_gap2_lower_bounds.write(write)
    }

    pub fn read(mut read: impl Read) -> std::io::Result<Self>
    where
        Cost: Copy,
    {
        let lower_bounds = LowerBoundCostArray::read(&mut read)?;
        let variable_gap2_lower_bounds = LowerBoundCostArray::read(read)?;
        Ok(Self {
            lower_bounds,
            variable_gap2_lower_bounds,
        })
    }
}

impl<Cost: Copy> GapAffineLowerBounds<Cost> {
    /// A lower bound of the cost for chaining two anchors with the given gaps.
    /// The lower bound is symmetric, so the order of the gaps does not matter.
    pub fn lower_bound(&self, gap1: usize, gap2: usize) -> Cost {
        self.lower_bounds[[gap1, gap2]]
    }

    /// A lower bound of the cost for chaining two anchors with only one specified gap length.
    pub fn variable_gap2_lower_bound(&self, gap: usize) -> Cost {
        self.variable_gap2_lower_bounds[[gap]]
    }
}

impl<Cost> GapAffineLowerBounds<Cost> {
    /// The maximum gap length supported by these lower bounds.
    pub fn max_n(&self) -> usize {
        self.lower_bounds.dim()[0].saturating_sub(1)
    }
}

impl BoundaryCondition {
    fn allow_direct_chaining(&self) -> bool {
        match self {
            BoundaryCondition::BothNonMatchAndNoDirectChaining => false,
            BoundaryCondition::StartNonMatchAndDirectChaining => true,
            BoundaryCondition::EndNonMatchAndDirectChaining => true,
            BoundaryCondition::NoNonMatchAndDirectChaining => true,
        }
    }

    fn allow_start_match(&self) -> bool {
        match self {
            BoundaryCondition::BothNonMatchAndNoDirectChaining => false,
            BoundaryCondition::StartNonMatchAndDirectChaining => false,
            BoundaryCondition::EndNonMatchAndDirectChaining => true,
            BoundaryCondition::NoNonMatchAndDirectChaining => true,
        }
    }

    fn allow_end_match(&self) -> bool {
        match self {
            BoundaryCondition::BothNonMatchAndNoDirectChaining => false,
            BoundaryCondition::StartNonMatchAndDirectChaining => true,
            BoundaryCondition::EndNonMatchAndDirectChaining => false,
            BoundaryCondition::NoNonMatchAndDirectChaining => true,
        }
    }
}
