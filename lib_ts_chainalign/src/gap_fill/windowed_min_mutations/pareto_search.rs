//! Shared parts of the windowed-min-mutations aligners.
//!
//! The aligners are multicriteria Dijkstras with a [`ParetoPruneList`] over anchor-free alignments,
//! with the same node costs and domination relation as the windowed-min-mutations chaining lower bound
//! (see the [`profile_cost`](crate::alignment_history::profile_cost) module).
//!
//! Target nodes are not reported to the prune list, since target pruning would also prune nodes at other coordinates
//! with the same alignment cost as a target, but a larger profile.
//! Instead, nodes whose alignment cost exceeds the best target cost (or the cost limit) are not inserted.

use std::hash::Hash;

use generic_a_star::cost::AStarCost;
use multicriteria_dijkstra::{
    MulticriteriaDijkstra, MulticriteriaDijkstraContext, MulticriteriaDijkstraDatastructures,
    node::MulticriteriaDijkstraNode,
    pareto_prune_list::ParetoPruneList,
    prune_list::{MulticriteriaDijkstraPruneList, NodeWithOptionalPredecessor},
};
use num_traits::bounds::UpperBounded;

use crate::{
    alignment::{Alignment, AlignmentType},
    alignment_history::profile_cost::{NodeCost, NodeDomination},
};

#[cfg(test)]
pub mod reference;

/// A node of an aligner.
pub trait AlignmentNode:
    MulticriteriaDijkstraNode<Cost = NodeCost<Self::AlignmentCost>, Identifier: Hash + Clone>
{
    type AlignmentCost: AStarCost;

    /// The alignment operation from the predecessor to this node.
    ///
    /// This is `None` for root nodes.
    fn predecessor_alignment_type(&self) -> Option<AlignmentType>;

    fn alignment_cost(&self) -> Self::AlignmentCost {
        self.cost().cost
    }
}

/// The context of an aligner.
pub trait AlignmentContext: MulticriteriaDijkstraContext<Node: AlignmentNode> {
    /// Returns all identifiers that are targets.
    fn target_identifiers(
        &self,
    ) -> impl Iterator<Item = <Self::Node as MulticriteriaDijkstraNode>::Identifier>;
}

pub type PruneList<Node> =
    ParetoPruneList<Node, NodeDomination<<Node as AlignmentNode>::AlignmentCost>>;
pub type Datastructures<Node> = MulticriteriaDijkstraDatastructures<PruneList<Node>>;
pub type Dijkstra<Context> =
    MulticriteriaDijkstra<PruneList<<Context as MulticriteriaDijkstraContext>::Node>, Context>;
type AlignmentCostOf<Context> =
    <<Context as MulticriteriaDijkstraContext>::Node as AlignmentNode>::AlignmentCost;

/// Creates the datastructures of an aligner with the given domination relation.
pub fn new_datastructures<Node: AlignmentNode>(
    domination: NodeDomination<Node::AlignmentCost>,
) -> Datastructures<Node> {
    MulticriteriaDijkstraDatastructures::from_prune_list(ParetoPruneList::with_domination(
        domination,
    ))
}

/// Creates a Dijkstra that reuses the given datastructures.
///
/// The datastructures must be returned with [`MulticriteriaDijkstra::into_datastructures`].
pub fn new_dijkstra<Context: AlignmentContext>(
    datastructures: &mut Option<Datastructures<Context::Node>>,
    context: Context,
) -> Dijkstra<Context> {
    let mut dijkstra = MulticriteriaDijkstra::from_datastructures(
        datastructures
            .take()
            .expect("Datastructures were not returned"),
        context,
    );
    dijkstra.reset(|_| {});
    dijkstra
}

/// Search all nodes with an alignment cost of at most the given cost limit.
pub fn search_until_cost_limit<Context: AlignmentContext>(
    dijkstra: &mut Dijkstra<Context>,
    cost_limit: AlignmentCostOf<Context>,
) {
    dijkstra.search_with_prune_condition(|_, node| node.alignment_cost() > cost_limit);
}

/// Search all nodes with an alignment cost of at most the cost of the best target.
///
/// Returns the cost of the best target and its alignment,
/// or `Cost::max_value()` and an empty alignment if no target was found.
///
/// Some nodes exceeding the cost of the best target may be inserted before the best target is found,
/// so the cost of nodes needs to be checked when iterating them after the search.
pub fn search_best_target<Context: AlignmentContext>(
    dijkstra: &mut Dijkstra<Context>,
) -> (AlignmentCostOf<Context>, Alignment) {
    // Nodes with a cost exceeding the best target cost found so far are not inserted.
    let mut best_target_cost = AlignmentCostOf::<Context>::max_value();
    dijkstra.search_with_prune_condition(|context, node| {
        if context.is_target(node) {
            best_target_cost = best_target_cost.min(node.alignment_cost());
        }
        node.alignment_cost() > best_target_cost
    });

    let prune_list = dijkstra.prune_list();
    let context = dijkstra.context();
    // The nodes of a front are in insertion order, so `min_by_key` picks the first inserted node among the cheapest.
    let Some(best_target) = context
        .target_identifiers()
        .flat_map(|identifier| {
            prune_list
                .iter_nodes_with_predecessor_at_identifier(&identifier)
                .collect::<Vec<_>>()
        })
        .min_by_key(|node| node.node.alignment_cost())
    else {
        return (AlignmentCostOf::<Context>::max_value(), Vec::new().into());
    };
    let cost = best_target.node.alignment_cost();

    // Backtrack the alignment.
    let mut alignment = Vec::new();
    let mut current = best_target;
    loop {
        let NodeWithOptionalPredecessor {
            node,
            predecessor_index,
        } = current;
        alignment.extend(node.predecessor_alignment_type());
        let Some(predecessor_index) = predecessor_index else {
            break;
        };
        current = prune_list.get(predecessor_index).unwrap();
    }
    alignment.reverse();

    (cost, alignment.into())
}

/// Iterate over the node with minimum alignment cost of each identifier, if that cost is at most the cost limit.
pub fn iter_min_cost_nodes<Node: AlignmentNode>(
    prune_list: &PruneList<Node>,
    cost_limit: Node::AlignmentCost,
) -> impl Iterator<Item = &Node> {
    prune_list
        .iter_fronts()
        .filter_map(|(_, front)| front.min_by_key(|node| node.alignment_cost()))
        .filter(move |node| node.alignment_cost() <= cost_limit)
}
