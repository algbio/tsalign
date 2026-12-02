use std::fmt::Display;

use generic_a_star::cost::AStarCost;
use multicriteria_dijkstra::{
    MulticriteriaDijkstraContext,
    node::{MulticriteriaDijkstraIdentifier, MulticriteriaDijkstraNode},
    prune_list::{IndexedNode, NodeWithIsTarget, NodeWithOptionalPredecessorAndIsTarget},
};

use crate::{
    alignment::{
        AlignmentType, GapType, coordinates::AlignmentCoordinates, sequences::AlignmentSequences,
    },
    alignment_history::{
        history_alignment_operations::AlignmentHistoryOperation,
        profile::{HistoryProfile, HistoryProfileParameters},
        profile_cost::{CostTable, NodeCost, NodeDomination},
    },
    costs::GapAffineCosts,
    gap_fill::{
        max_match_run::alignment_search::SuccessorOutput,
        windowed_min_mutations::pareto_search::{AlignmentContext, AlignmentNode},
    },
};

pub struct Context<'costs, 'sequences, 'rc_fn, Cost> {
    costs: &'costs GapAffineCosts<Cost>,
    sequences: &'sequences AlignmentSequences,
    rc_fn: &'rc_fn dyn Fn(u8) -> u8,
    start: AlignmentCoordinates,
    end: AlignmentCoordinates,
    history_parameters: HistoryProfileParameters,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Node<Cost> {
    pub identifier: Identifier,
    pub predecessor_alignment_type: Option<AlignmentType>,
    pub cost: NodeCost<Cost>,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
pub struct Identifier {
    pub coordinates: AlignmentCoordinates,
}

impl<'costs, 'sequences, 'rc_fn, Cost: AStarCost> Context<'costs, 'sequences, 'rc_fn, Cost> {
    pub fn new(
        costs: &'costs GapAffineCosts<Cost>,
        sequences: &'sequences AlignmentSequences,
        rc_fn: &'rc_fn dyn Fn(u8) -> u8,
        start: AlignmentCoordinates,
        end: AlignmentCoordinates,
        anchor_k: u8,
        max_anchor_mutations: u8,
    ) -> Self {
        Self {
            costs,
            sequences,
            rc_fn,
            start,
            end,
            history_parameters: HistoryProfileParameters::new(anchor_k, max_anchor_mutations),
        }
    }

    /// The domination relation of the nodes for the given costs.
    pub fn domination(costs: &GapAffineCosts<Cost>) -> NodeDomination<Cost> {
        NodeDomination::new_single(costs)
    }

    #[inline]
    fn node(
        coordinates: AlignmentCoordinates,
        alignment_type: AlignmentType,
        cost: Cost,
        profile: HistoryProfile,
        gap_type: GapType,
    ) -> Node<Cost> {
        Node {
            identifier: Identifier { coordinates },
            predecessor_alignment_type: Some(alignment_type),
            cost: NodeCost::new(cost, profile, gap_type, CostTable::Primary),
        }
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraContext for Context<'_, '_, '_, Cost> {
    type Node = Node<Cost>;

    fn generate_root_nodes(&self, output: &mut impl Extend<NodeWithIsTarget<Self::Node>>) {
        output.extend(std::iter::once(NodeWithIsTarget {
            node: Node {
                identifier: Identifier {
                    coordinates: self.start,
                },
                predecessor_alignment_type: None,
                cost: NodeCost::new(
                    Cost::zero(),
                    HistoryProfile::empty(),
                    GapType::None,
                    CostTable::Primary,
                ),
            },
            // Targets are not reported to the prune list, see the `pareto_search` module.
            is_target: false,
        }));
    }

    #[inline]
    fn generate_successors<Index: Copy>(
        &self,
        IndexedNode { node, index }: IndexedNode<Self::Node, Index>,
        output: &mut impl Extend<NodeWithOptionalPredecessorAndIsTarget<Self::Node, Index>>,
    ) {
        let output = &mut SuccessorOutput {
            output,
            predecessor_index: index,
        };
        let Node {
            identifier: Identifier { coordinates },
            cost:
                NodeCost {
                    cost,
                    profile,
                    gap_type,
                    ..
                },
            ..
        } = node;
        let history_parameters = self.history_parameters;

        if coordinates.can_increment_both(self.end, Some(self.sequences)) {
            let (ca, cb) = self.sequences.characters(coordinates, self.rc_fn);

            if ca == cb {
                if let Some(profile) =
                    profile.try_extend(AlignmentHistoryOperation::Match, history_parameters)
                {
                    output.extend(std::iter::once(Self::node(
                        coordinates.increment_both(),
                        AlignmentType::Match,
                        cost,
                        profile,
                        GapType::None,
                    )));
                }
            } else if let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::Substitution, history_parameters)
            {
                output.extend(std::iter::once(Self::node(
                    coordinates.increment_both(),
                    AlignmentType::Substitution,
                    cost + self.costs.substitution,
                    profile,
                    GapType::None,
                )));
            }
        }

        if coordinates.can_increment_a_or_ancestor(self.end, Some(self.sequences))
            && let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::GapInB, history_parameters)
        {
            output.extend(std::iter::once(Self::node(
                coordinates.increment_a(),
                AlignmentType::GapB,
                cost + match gap_type {
                    GapType::InB => self.costs.gap_extend,
                    _ => self.costs.gap_open,
                },
                profile,
                GapType::InB,
            )));
        }

        if coordinates.can_increment_b_or_descendant(self.end, Some(self.sequences))
            && let Some(profile) =
                profile.try_extend(AlignmentHistoryOperation::GapInA, history_parameters)
        {
            output.extend(std::iter::once(Self::node(
                coordinates.increment_b(),
                AlignmentType::GapA,
                cost + match gap_type {
                    GapType::InA => self.costs.gap_extend,
                    _ => self.costs.gap_open,
                },
                profile,
                GapType::InA,
            )));
        }
    }

    fn is_target(&self, node: &Self::Node) -> bool {
        node.identifier.coordinates == self.end
    }
}

impl<Cost: AStarCost> AlignmentContext for Context<'_, '_, '_, Cost> {
    fn target_identifiers(&self) -> impl Iterator<Item = Identifier> {
        std::iter::once(Identifier {
            coordinates: self.end,
        })
    }
}

impl<Cost: AStarCost> MulticriteriaDijkstraNode for Node<Cost> {
    type Identifier = Identifier;

    type Cost = NodeCost<Cost>;

    fn identifier(&self) -> &Self::Identifier {
        &self.identifier
    }

    fn cost(&self) -> &Self::Cost {
        &self.cost
    }
}

impl<Cost: AStarCost> AlignmentNode for Node<Cost> {
    type AlignmentCost = Cost;

    fn predecessor_alignment_type(&self) -> Option<AlignmentType> {
        self.predecessor_alignment_type
    }
}

impl MulticriteriaDijkstraIdentifier for Identifier {}

impl<Cost: Display> Display for Node<Cost> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}: {}", self.identifier, self.cost)
    }
}

impl Display for Identifier {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "({})", self.coordinates)
    }
}
