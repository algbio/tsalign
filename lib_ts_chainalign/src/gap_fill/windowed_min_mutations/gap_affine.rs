use generic_a_star::cost::AStarCost;

use crate::{
    alignment::{
        Alignment,
        coordinates::{
            AlignmentCoordinates, AnySecondaryAlignmentCoordinates, PrimaryAlignmentCoordinates,
        },
        sequences::AlignmentSequences,
    },
    costs::GapAffineCosts,
    gap_fill::windowed_min_mutations::{
        gap_affine::algo::{Context, Node},
        pareto_search::{
            Datastructures, Dijkstra, iter_min_cost_nodes, new_datastructures, new_dijkstra,
            search_best_target, search_until_cost_limit,
        },
    },
};

mod algo;
#[cfg(test)]
mod tests;

/// Aligns with a multicriteria Dijkstra, see [`pareto_search`](crate::gap_fill::windowed_min_mutations::pareto_search).
pub struct GapAffineAligner<'sequences, 'cost_table, 'rc_fn, Cost: AStarCost> {
    datastructures: Option<Datastructures<Node<Cost>>>,
    sequences: &'sequences AlignmentSequences,
    cost_table: &'cost_table GapAffineCosts<Cost>,
    rc_fn: &'rc_fn dyn Fn(u8) -> u8,
    anchor_k: u8,
    max_anchor_mutations: u8,
}

impl<'sequences, 'cost_table, 'rc_fn, Cost: AStarCost>
    GapAffineAligner<'sequences, 'cost_table, 'rc_fn, Cost>
{
    pub fn new(
        sequences: &'sequences AlignmentSequences,
        cost_table: &'cost_table GapAffineCosts<Cost>,
        rc_fn: &'rc_fn dyn Fn(u8) -> u8,
        anchor_k: u8,
        max_anchor_mutations: u8,
    ) -> Self {
        Self {
            datastructures: Some(new_datastructures(Context::domination(cost_table))),
            sequences,
            cost_table,
            rc_fn,
            anchor_k,
            max_anchor_mutations,
        }
    }

    /// Align from start to end.
    ///
    /// Additionally continue the alignment to all nodes with the same cost as the alignment cost from start to end.
    ///
    /// Output the minimum cost of all reached coordinates into the given output lists.
    /// Note that the output lists may contain duplicate coordinates with different cost.
    pub fn align(
        &mut self,
        start: impl Into<AlignmentCoordinates>,
        end: impl Into<AlignmentCoordinates>,
        additional_primary_targets_output: &mut impl Extend<(PrimaryAlignmentCoordinates, Cost)>,
        additional_secondary_targets_output: &mut impl Extend<(AnySecondaryAlignmentCoordinates, Cost)>,
    ) -> (Cost, Alignment) {
        let start = start.into();
        let end = end.into();

        assert!(
            start.is_primary() && end.is_primary() || start.is_secondary() && end.is_secondary()
        );

        let context = Context::new(
            self.cost_table,
            self.sequences,
            self.rc_fn,
            start,
            end,
            self.anchor_k,
            self.max_anchor_mutations,
        );
        let mut dijkstra = new_dijkstra(&mut self.datastructures, context);
        let (cost, alignment) = search_best_target(&mut dijkstra);

        Self::fill_additional_targets(
            &dijkstra,
            cost,
            additional_primary_targets_output,
            additional_secondary_targets_output,
        );
        self.datastructures = Some(dijkstra.into_datastructures());

        (cost, alignment)
    }

    /// Align from start until the cost limit is reached.
    ///
    /// Output the minimum cost of all reached coordinates into the given output lists.
    /// Note that the output lists may contain duplicate coordinates with different cost.
    pub fn align_until_cost_limit(
        &mut self,
        start: impl Into<AlignmentCoordinates>,
        cost_limit: Cost,
        additional_primary_targets_output: &mut impl Extend<(PrimaryAlignmentCoordinates, Cost)>,
        additional_secondary_targets_output: &mut impl Extend<(AnySecondaryAlignmentCoordinates, Cost)>,
    ) {
        let start = start.into();
        let end = self.sequences.end(start.ts_kind());
        debug_assert!(
            start.is_primary() && end.is_primary() || start.is_secondary() && end.is_secondary()
        );

        let context = Context::new(
            self.cost_table,
            self.sequences,
            self.rc_fn,
            start,
            end,
            self.anchor_k,
            self.max_anchor_mutations,
        );
        let mut dijkstra = new_dijkstra(&mut self.datastructures, context);
        search_until_cost_limit(&mut dijkstra, cost_limit);

        Self::fill_additional_targets(
            &dijkstra,
            cost_limit,
            additional_primary_targets_output,
            additional_secondary_targets_output,
        );
        self.datastructures = Some(dijkstra.into_datastructures());
    }

    /// Output the minimum cost of each reached coordinates that is within the cost limit.
    fn fill_additional_targets(
        dijkstra: &Dijkstra<Context<'_, '_, '_, Cost>>,
        cost_limit: Cost,
        additional_primary_targets_output: &mut impl Extend<(PrimaryAlignmentCoordinates, Cost)>,
        additional_secondary_targets_output: &mut impl Extend<(AnySecondaryAlignmentCoordinates, Cost)>,
    ) {
        for node in iter_min_cost_nodes(dijkstra.prune_list(), cost_limit) {
            let coordinates = node.identifier.coordinates;
            let cost = node.cost.cost;

            if let Some(primary) = coordinates.into_primary() {
                additional_primary_targets_output.extend(std::iter::once((primary, cost)));
            } else {
                additional_secondary_targets_output.extend(std::iter::once((
                    coordinates.into_secondary().unwrap().into_any(),
                    cost,
                )));
            }
        }
    }
}
