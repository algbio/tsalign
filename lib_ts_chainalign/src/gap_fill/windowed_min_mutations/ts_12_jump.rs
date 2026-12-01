use generic_a_star::cost::AStarCost;

use crate::{
    alignment::{
        Alignment,
        coordinates::{
            AlignmentCoordinates, AnySecondaryAlignmentCoordinates, PrimaryAlignmentCoordinates,
            SpecificSecondaryAlignmentCoordinates,
        },
        sequences::AlignmentSequences,
    },
    costs::AlignmentCosts,
    gap_fill::windowed_min_mutations::{
        pareto_search::{
            Datastructures, Dijkstra, iter_min_cost_nodes, new_datastructures, new_dijkstra,
            search_best_target, search_until_cost_limit,
        },
        ts_12_jump::algo::{Context, Node},
    },
};

mod algo;
#[cfg(test)]
mod tests;

/// Aligns with a multicriteria Dijkstra, see [`pareto_search`](crate::gap_fill::windowed_min_mutations::pareto_search).
pub struct Ts12JumpAligner<'sequences, 'alignment_costs, 'rc_fn, Cost: AStarCost> {
    datastructures: Option<Datastructures<Node<Cost>>>,
    sequences: &'sequences AlignmentSequences,
    alignment_costs: &'alignment_costs AlignmentCosts<Cost>,
    rc_fn: &'rc_fn dyn Fn(u8) -> u8,
    anchor_k: u8,
    max_anchor_mutations: u8,
}

impl<'sequences, 'alignment_costs, 'rc_fn, Cost: AStarCost>
    Ts12JumpAligner<'sequences, 'alignment_costs, 'rc_fn, Cost>
{
    pub fn new(
        sequences: &'sequences AlignmentSequences,
        alignment_costs: &'alignment_costs AlignmentCosts<Cost>,
        rc_fn: &'rc_fn dyn Fn(u8) -> u8,
        anchor_k: u8,
        max_anchor_mutations: u8,
    ) -> Self {
        Self {
            datastructures: Some(new_datastructures(Context::domination(alignment_costs))),
            sequences,
            alignment_costs,
            rc_fn,
            anchor_k,
            max_anchor_mutations,
        }
    }

    /// Align from start to end.
    ///
    /// Additionally continue the alignment to all nodes with the same cost as the alignment cost from start to end.
    ///
    /// Output the minimum cost of all reached secondary coordinates into the given output list.
    /// Note that the output list may contain duplicate coordinates with different cost.
    pub fn align(
        &mut self,
        start: PrimaryAlignmentCoordinates,
        end: SpecificSecondaryAlignmentCoordinates,
        additional_secondary_targets_output: &mut impl Extend<(AnySecondaryAlignmentCoordinates, Cost)>,
    ) -> (Cost, Alignment) {
        let context = Context::new(
            self.alignment_costs,
            self.sequences,
            self.rc_fn,
            start,
            end,
            self.anchor_k,
            self.max_anchor_mutations,
        );
        let mut dijkstra = new_dijkstra(&mut self.datastructures, context);
        let (cost, alignment) = search_best_target(&mut dijkstra);

        Self::fill_additional_targets(&dijkstra, cost, additional_secondary_targets_output);
        self.datastructures = Some(dijkstra.into_datastructures());

        (cost, alignment)
    }

    /// Align from start until the cost limit is reached.
    ///
    /// Output the minimum cost of all reached secondary coordinates into the given output list.
    /// Note that the output list may contain duplicate coordinates with different cost.
    ///
    /// Returns the number of nodes that were inserted into the search.
    pub fn align_until_cost_limit(
        &mut self,
        start: PrimaryAlignmentCoordinates,
        end: SpecificSecondaryAlignmentCoordinates,
        cost_limit: Cost,
        additional_secondary_targets_output: &mut impl Extend<(AnySecondaryAlignmentCoordinates, Cost)>,
    ) -> usize {
        let context = Context::new(
            self.alignment_costs,
            self.sequences,
            self.rc_fn,
            start,
            end,
            self.anchor_k,
            self.max_anchor_mutations,
        );
        let mut dijkstra = new_dijkstra(&mut self.datastructures, context);
        search_until_cost_limit(&mut dijkstra, cost_limit);

        Self::fill_additional_targets(&dijkstra, cost_limit, additional_secondary_targets_output);

        let inserted_node_amount = dijkstra.prune_list().len();
        self.datastructures = Some(dijkstra.into_datastructures());
        inserted_node_amount
    }

    /// Output the minimum cost of each reached secondary coordinates that is within the cost limit.
    fn fill_additional_targets(
        dijkstra: &Dijkstra<Context<'_, '_, '_, Cost>>,
        cost_limit: Cost,
        additional_secondary_targets_output: &mut impl Extend<(AnySecondaryAlignmentCoordinates, Cost)>,
    ) {
        let ts_kind = dijkstra.context().ts_kind();
        additional_secondary_targets_output.extend(
            iter_min_cost_nodes(dijkstra.prune_list(), cost_limit).filter_map(|node| {
                if let AlignmentCoordinates::Secondary(secondary) =
                    node.identifier.coordinates(ts_kind)
                {
                    Some((secondary.into(), node.cost.cost))
                } else {
                    None
                }
            }),
        );
    }
}
