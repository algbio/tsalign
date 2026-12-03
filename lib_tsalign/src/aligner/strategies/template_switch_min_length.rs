use std::sync::atomic::AtomicBool;
use std::{marker::PhantomData, mem};

use compact_genome::interface::alphabet::Alphabet;
use compact_genome::interface::sequence::GenomeSequence;
use generic_a_star::cost::AStarCost;
use generic_a_star::reset::Reset;
use generic_a_star::{AStar, AStarContext, AStarError, AStarNode, AStarResult};
use log::{info, warn};
use rustc_hash::{FxHashMapSeed, FxSeededState};
use template_switch_error_free_inners::MatchTable;

use crate::aligner::{
    Context, Identifier, Node,
    coordinates::{Coordinate, index},
    identifier::{GapType, TemplateSwitchAncestor, TemplateSwitchDescendant},
};
use crate::config::TemplateSwitchConfig;
use crate::{aligner::TemplateSwitchDirection, alignment_result::AlignmentType};

use super::primary_match::PrimaryMatchStrategy;
use super::{AlignmentStrategy, AlignmentStrategySelector};

pub trait TemplateSwitchMinLengthStrategy<Cost>: AlignmentStrategy {
    /// The type used to memorise lookahead results.
    type Memory: Reset;

    fn initialise_memory<
        AlphabetType: Alphabet,
        SubsequenceType: GenomeSequence<AlphabetType, SubsequenceType> + ?Sized,
    >(
        reference: &SubsequenceType,
        query: &SubsequenceType,
        config: &TemplateSwitchConfig<AlphabetType, Cost>,
    ) -> Self::Memory;

    /// Takes the template switch entrance node and provides a lower bound for its costs depending on the minimum length of a template switch.
    /// The modified entrance node is returned in the iterator along with further nodes that were created while computing the lower bound.
    fn template_switch_min_length_lookahead<
        Strategies: AlignmentStrategySelector<Cost = Cost, TemplateSwitchMinLength = Self>,
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    >(
        &self,
        secondary_root_node: Node<Strategies>,
        context: &mut Context<SubsequenceType, Strategies>,
    ) -> impl IntoIterator<Item = Node<Strategies>>;
}

/// Do not compute any lower bounds based on the minimum length of a template switch.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct NoTemplateSwitchMinLengthStrategy<Cost> {
    phantom_data: PhantomData<Cost>,
}

/// Cache the minimum cost of a template switch for each secondary coordinates, and use them as lower bound.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct LookaheadTemplateSwitchMinLengthStrategy<Cost> {
    phantom_data: PhantomData<Cost>,
}

/// Check for perfect matches of minimum length and compute a lower bound for imperfect matches, or filter out imperfect matches.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct PreprocessedTemplateSwitchMinLengthStrategy<const FILTER_MISMATCHING_ENTRIES: bool, Cost>
{
    phantom_data: PhantomData<Cost>,
}

/// Check for perfect matches of minimum length and cache the costs of imperfect matches.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct PreprocessedLookaheadTemplateSwitchMinLengthStrategy<Cost> {
    phantom_data: PhantomData<Cost>,
}

struct TemplateSwitchMinLengthContext<
    'reference,
    'query,
    'context,
    SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    Strategies: AlignmentStrategySelector,
> {
    context: &'context mut Context<'reference, 'query, SubsequenceType, Strategies>,
    root_node: Node<Strategies>,
    phantom_data: PhantomData<Strategies>,
}

impl<Cost: AStarCost> TemplateSwitchMinLengthStrategy<Cost>
    for NoTemplateSwitchMinLengthStrategy<Cost>
{
    type Memory = ();

    fn initialise_memory<
        AlphabetType: Alphabet,
        SubsequenceType: GenomeSequence<AlphabetType, SubsequenceType> + ?Sized,
    >(
        _reference: &SubsequenceType,
        _query: &SubsequenceType,
        _config: &TemplateSwitchConfig<AlphabetType, Cost>,
    ) -> Self::Memory {
    }

    fn template_switch_min_length_lookahead<
        Strategies: AlignmentStrategySelector<Cost = Cost, TemplateSwitchMinLength = Self>,
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    >(
        &self,
        secondary_root_node: Node<Strategies>,
        _context: &mut Context<SubsequenceType, Strategies>,
    ) -> impl IntoIterator<Item = Node<Strategies>> {
        Some(secondary_root_node)
    }
}

/// Returns `true` if a reverse template switch inner starting at `descendant_index` and `ancestor_index`
/// cannot start with an exact match of minimum length, because the descendant or the ancestor sequence
/// does not have enough characters left.
///
/// The descendant sequence may be shorter than the minimum length (which is `usize::MAX` if template switches are disabled),
/// so the last possible start of a match in the descendant is computed with checked arithmetic.
fn too_few_characters_for_min_length_match(
    descendant_len: usize,
    descendant_index: usize,
    ancestor_index: usize,
    template_switch_min_length: usize,
) -> bool {
    ancestor_index < template_switch_min_length
        || descendant_len
            .checked_sub(template_switch_min_length)
            .is_none_or(|last_start| descendant_index > last_start)
}

/// Handles a failed lookahead search, i.e. one whose node arena became full.
///
/// The lookahead only raises the lower bound of the secondary root node (or drops it),
/// and the minimum length is enforced by the length costs when the template switch ends.
/// So the node is kept with its previous lower bound, which is still admissible, and the alignment stays optimal.
/// The lookahead searches are small, so this should never happen.
#[cold]
fn lookahead_failed<Node>(secondary_root_node: Node, error: AStarError) -> Node {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if !WARNED.swap(true, std::sync::atomic::Ordering::Relaxed) {
        warn!(
            "A template switch min length lookahead search failed, ignoring its lower bound: {error}"
        );
    }
    secondary_root_node
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
pub struct LookaheadMemoryKey {
    template_switch_descendant: TemplateSwitchDescendant,
    template_switch_ancestor: TemplateSwitchAncestor,
    template_switch_direction: TemplateSwitchDirection,
    descendant_index: Coordinate,
    ancestor_index: Coordinate,
}

impl<Cost: AStarCost> TemplateSwitchMinLengthStrategy<Cost>
    for LookaheadTemplateSwitchMinLengthStrategy<Cost>
{
    type Memory = FxHashMapSeed<LookaheadMemoryKey, Cost>;

    fn initialise_memory<
        AlphabetType: Alphabet,
        SubsequenceType: GenomeSequence<AlphabetType, SubsequenceType> + ?Sized,
    >(
        _reference: &SubsequenceType,
        _query: &SubsequenceType,
        _config: &TemplateSwitchConfig<AlphabetType, Cost>,
    ) -> Self::Memory {
        FxHashMapSeed::with_hasher(FxSeededState::with_seed(0))
    }

    fn template_switch_min_length_lookahead<
        Strategies: AlignmentStrategySelector<Cost = Cost, TemplateSwitchMinLength = Self>,
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    >(
        &self,
        mut secondary_root_node: Node<Strategies>,
        context: &mut Context<SubsequenceType, Strategies>,
    ) -> impl IntoIterator<Item = Node<Strategies>> {
        let Identifier::Secondary {
            template_switch_descendant,
            template_switch_ancestor,
            template_switch_direction,
            length: 0,
            descendant_index,
            ancestor_index,
            gap_type: GapType::None,
            ..
        } = secondary_root_node.node_data.identifier
        else {
            unreachable!("Only called with a secondary root node.")
        };

        let output = false;

        let memory_key = LookaheadMemoryKey {
            template_switch_descendant,
            template_switch_ancestor,
            template_switch_direction,
            descendant_index,
            ancestor_index,
        };

        if output {
            println!(
                "Lookahead {}{}{} at {}/{} with cost {}",
                template_switch_descendant,
                template_switch_ancestor,
                template_switch_direction,
                descendant_index,
                ancestor_index,
                secondary_root_node.cost(),
            );
        }

        let secondary_root_node = if let Some(a_star_lower_bound) =
            context.memory.template_switch_min_length.get(&memory_key)
        {
            if output {
                println!("Found cached lower bound {a_star_lower_bound}");
            }

            secondary_root_node.node_data.a_star_lower_bound = secondary_root_node
                .node_data
                .a_star_lower_bound
                .max(*a_star_lower_bound);
            secondary_root_node
        } else {
            let buffers = mem::take(&mut context.a_star_buffers);
            let initial_cost = secondary_root_node.cost();
            let mut a_star = AStar::new_with_buffers(
                TemplateSwitchMinLengthContext::new(secondary_root_node.clone(), context),
                buffers,
            );
            a_star.initialise();

            let alignment_result = a_star.search();

            if let Err(error) = alignment_result {
                context.a_star_buffers = a_star.into_buffers();
                return Some(lookahead_failed(secondary_root_node, error));
            }

            if let Ok(AStarResult::FoundTarget { identifier, .. }) = alignment_result {
                let target_cost = a_star.closed_node(&identifier).unwrap().cost();
                context.a_star_buffers = a_star.into_buffers();
                let lower_bound = target_cost - initial_cost;
                if output {
                    println!("Computed lower bound {lower_bound}");
                }

                context
                    .memory
                    .template_switch_min_length
                    .insert(memory_key, lower_bound);
                secondary_root_node.node_data.a_star_lower_bound = secondary_root_node
                    .node_data
                    .a_star_lower_bound
                    .max(lower_bound);

                secondary_root_node
            } else {
                if output {
                    println!("No target found");
                }

                context.a_star_buffers = a_star.into_buffers();
                // If there is no template switch with minimum length, then we can ignore this path.
                return None;
            }
        };

        Some(secondary_root_node)
    }
}

impl<const FILTER_MISMATCHING_ENTRIES: bool, Cost: AStarCost> TemplateSwitchMinLengthStrategy<Cost>
    for PreprocessedTemplateSwitchMinLengthStrategy<FILTER_MISMATCHING_ENTRIES, Cost>
{
    type Memory = Option<MatchTable>;

    fn initialise_memory<
        AlphabetType: Alphabet,
        SubsequenceType: GenomeSequence<AlphabetType, SubsequenceType> + ?Sized,
    >(
        reference: &SubsequenceType,
        query: &SubsequenceType,
        config: &TemplateSwitchConfig<AlphabetType, Cost>,
    ) -> Self::Memory {
        info!("Collecting template switch matching candidates");
        Some(MatchTable::new(
            reference,
            query,
            config.template_switch_min_length,
        ))
    }

    fn template_switch_min_length_lookahead<
        Strategies: AlignmentStrategySelector<Cost = Cost, TemplateSwitchMinLength = Self>,
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    >(
        &self,
        mut secondary_root_node: Node<Strategies>,
        context: &mut Context<SubsequenceType, Strategies>,
    ) -> impl IntoIterator<Item = Node<Strategies>> {
        let Identifier::Secondary {
            template_switch_descendant,
            template_switch_ancestor,
            template_switch_direction,
            length: 0,
            descendant_index,
            ancestor_index,
            gap_type: GapType::None,
            ..
        } = *secondary_root_node.identifier()
        else {
            unreachable!("Only called with a secondary root node.");
        };

        let is_min_length_match = if template_switch_direction == TemplateSwitchDirection::Forward {
            // TODO implement also forward direction filter.
            static NOT_YET_WARNED: AtomicBool = AtomicBool::new(true);
            if NOT_YET_WARNED.load(std::sync::atomic::Ordering::Relaxed) {
                NOT_YET_WARNED.store(false, std::sync::atomic::Ordering::Relaxed);
                warn!(
                    "Forward direction not yet supported in PreprocessedTemplateSwitchMinLengthStrategy"
                );
            }
            return Some(secondary_root_node);
        } else if too_few_characters_for_min_length_match(
            match template_switch_descendant {
                TemplateSwitchDescendant::Reference => context.reference.len(),
                TemplateSwitchDescendant::Query => context.query.len(),
            },
            index(descendant_index),
            index(ancestor_index),
            context.config.template_switch_min_length,
        ) {
            // There are not enough characters in the descendant or ancestor sequence for a match of minimum length.
            false
        } else {
            let ancestor_rc_index = match template_switch_ancestor {
                TemplateSwitchAncestor::Reference => context
                    .reference
                    .len()
                    .checked_sub(index(ancestor_index))
                    .unwrap(),
                TemplateSwitchAncestor::Query => context
                    .query
                    .len()
                    .checked_sub(index(ancestor_index))
                    .unwrap(),
            };
            let match_table = context.memory.template_switch_min_length.as_ref().unwrap();

            match (template_switch_descendant, template_switch_ancestor) {
                (TemplateSwitchDescendant::Reference, TemplateSwitchAncestor::Reference) => {
                    match_table
                        .has_reference_reference_match(index(descendant_index), ancestor_rc_index)
                }
                (TemplateSwitchDescendant::Reference, TemplateSwitchAncestor::Query) => match_table
                    .has_reference_query_match(index(descendant_index), ancestor_rc_index),
                (TemplateSwitchDescendant::Query, TemplateSwitchAncestor::Reference) => match_table
                    .has_query_reference_match(index(descendant_index), ancestor_rc_index),
                (TemplateSwitchDescendant::Query, TemplateSwitchAncestor::Query) => {
                    match_table.has_query_query_match(index(descendant_index), ancestor_rc_index)
                }
            }
        };

        if is_min_length_match {
            Some(secondary_root_node)
        } else if FILTER_MISMATCHING_ENTRIES {
            None
        } else {
            secondary_root_node.node_data.a_star_lower_bound =
                secondary_root_node.node_data.a_star_lower_bound.max(
                    context
                        .config
                        .secondary_edit_costs(template_switch_direction)
                        .min_non_match_cost(),
                );
            Some(secondary_root_node)
        }
    }
}

impl<Cost: AStarCost> TemplateSwitchMinLengthStrategy<Cost>
    for PreprocessedLookaheadTemplateSwitchMinLengthStrategy<Cost>
{
    type Memory = (Option<MatchTable>, FxHashMapSeed<LookaheadMemoryKey, Cost>);

    fn initialise_memory<
        AlphabetType: Alphabet,
        SubsequenceType: GenomeSequence<AlphabetType, SubsequenceType> + ?Sized,
    >(
        reference: &SubsequenceType,
        query: &SubsequenceType,
        config: &TemplateSwitchConfig<AlphabetType, Cost>,
    ) -> Self::Memory {
        info!("Collecting template switch matching candidates");
        (
            Some(MatchTable::new(
                reference,
                query,
                config.template_switch_min_length,
            )),
            FxHashMapSeed::with_hasher(FxSeededState::with_seed(0)),
        )
    }

    fn template_switch_min_length_lookahead<
        Strategies: AlignmentStrategySelector<Cost = Cost, TemplateSwitchMinLength = Self>,
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    >(
        &self,
        mut secondary_root_node: Node<Strategies>,
        context: &mut Context<SubsequenceType, Strategies>,
    ) -> impl IntoIterator<Item = Node<Strategies>> {
        let Identifier::Secondary {
            template_switch_descendant,
            template_switch_ancestor,
            template_switch_direction,
            length: 0,
            descendant_index,
            ancestor_index,
            gap_type: GapType::None,
            ..
        } = *secondary_root_node.identifier()
        else {
            unreachable!("Only called with a secondary root node.");
        };

        let is_min_length_match = if template_switch_direction == TemplateSwitchDirection::Forward {
            // TODO implement also forward direction filter.
            static NOT_YET_WARNED: AtomicBool = AtomicBool::new(true);
            if NOT_YET_WARNED.load(std::sync::atomic::Ordering::Relaxed) {
                NOT_YET_WARNED.store(false, std::sync::atomic::Ordering::Relaxed);
                warn!(
                    "Forward direction not yet supported in PreprocessedTemplateSwitchMinLengthStrategy"
                );
            }
            return Some(secondary_root_node);
        } else if too_few_characters_for_min_length_match(
            match template_switch_descendant {
                TemplateSwitchDescendant::Reference => context.reference.len(),
                TemplateSwitchDescendant::Query => context.query.len(),
            },
            index(descendant_index),
            index(ancestor_index),
            context.config.template_switch_min_length,
        ) {
            // There are not enough characters in the descendant or ancestor sequence for a match of minimum length.
            false
        } else {
            let ancestor_rc_index = match template_switch_ancestor {
                TemplateSwitchAncestor::Reference => context
                    .reference
                    .len()
                    .checked_sub(index(ancestor_index))
                    .unwrap(),
                TemplateSwitchAncestor::Query => context
                    .query
                    .len()
                    .checked_sub(index(ancestor_index))
                    .unwrap(),
            };
            let match_table = context
                .memory
                .template_switch_min_length
                .0
                .as_ref()
                .unwrap();

            match (template_switch_descendant, template_switch_ancestor) {
                (TemplateSwitchDescendant::Reference, TemplateSwitchAncestor::Reference) => {
                    match_table
                        .has_reference_reference_match(index(descendant_index), ancestor_rc_index)
                }
                (TemplateSwitchDescendant::Reference, TemplateSwitchAncestor::Query) => match_table
                    .has_reference_query_match(index(descendant_index), ancestor_rc_index),
                (TemplateSwitchDescendant::Query, TemplateSwitchAncestor::Reference) => match_table
                    .has_query_reference_match(index(descendant_index), ancestor_rc_index),
                (TemplateSwitchDescendant::Query, TemplateSwitchAncestor::Query) => {
                    match_table.has_query_query_match(index(descendant_index), ancestor_rc_index)
                }
            }
        };

        if is_min_length_match {
            Some(secondary_root_node)
        } else {
            // Use lookahead strategy as a fallback.
            let memory_key = LookaheadMemoryKey {
                template_switch_descendant,
                template_switch_ancestor,
                template_switch_direction,
                descendant_index,
                ancestor_index,
            };

            let secondary_root_node = if let Some(a_star_lower_bound) =
                context.memory.template_switch_min_length.1.get(&memory_key)
            {
                secondary_root_node.node_data.a_star_lower_bound = secondary_root_node
                    .node_data
                    .a_star_lower_bound
                    .max(*a_star_lower_bound);
                secondary_root_node
            } else {
                let buffers = mem::take(&mut context.a_star_buffers);
                let initial_cost = secondary_root_node.cost();
                let mut a_star = AStar::new_with_buffers(
                    TemplateSwitchMinLengthContext::new(secondary_root_node.clone(), context),
                    buffers,
                );
                a_star.initialise();

                let alignment_result = a_star.search();

                if let Err(error) = alignment_result {
                    context.a_star_buffers = a_star.into_buffers();
                    return Some(lookahead_failed(secondary_root_node, error));
                }

                if let Ok(AStarResult::FoundTarget { identifier, .. }) = alignment_result {
                    let target_cost = a_star.closed_node(&identifier).unwrap().cost();
                    context.a_star_buffers = a_star.into_buffers();
                    let lower_bound = target_cost - initial_cost;

                    context
                        .memory
                        .template_switch_min_length
                        .1
                        .insert(memory_key, lower_bound);
                    secondary_root_node.node_data.a_star_lower_bound = secondary_root_node
                        .node_data
                        .a_star_lower_bound
                        .max(lower_bound);

                    secondary_root_node
                } else {
                    context.a_star_buffers = a_star.into_buffers();
                    // If there is no template switch with minimum length, then we can ignore this path.
                    return None;
                }
            };

            Some(secondary_root_node)
        }
    }
}

impl<Cost: AStarCost> AlignmentStrategy for NoTemplateSwitchMinLengthStrategy<Cost> {
    fn create_root<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        Self {
            phantom_data: PhantomData,
        }
    }

    fn generate_successor<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        &self,
        _identifier: Identifier<
            <<Strategies as AlignmentStrategySelector>::PrimaryMatch as PrimaryMatchStrategy<
                <Strategies as AlignmentStrategySelector>::Cost,
            >>::IdentifierPrimaryExtraData,
        >,
        _alignment_type: AlignmentType,
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        *self
    }
}

impl<Cost: AStarCost> AlignmentStrategy for LookaheadTemplateSwitchMinLengthStrategy<Cost> {
    fn create_root<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        Self {
            phantom_data: PhantomData,
        }
    }

    fn generate_successor<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        &self,
        _identifier: Identifier<
            <<Strategies as AlignmentStrategySelector>::PrimaryMatch as PrimaryMatchStrategy<
                <Strategies as AlignmentStrategySelector>::Cost,
            >>::IdentifierPrimaryExtraData,
        >,
        _alignment_type: AlignmentType,
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        *self
    }
}

impl<const FILTER_MISMATCHING_ENTRIES: bool, Cost: AStarCost> AlignmentStrategy
    for PreprocessedTemplateSwitchMinLengthStrategy<FILTER_MISMATCHING_ENTRIES, Cost>
{
    fn create_root<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        Self {
            phantom_data: PhantomData,
        }
    }

    fn generate_successor<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        &self,
        _identifier: Identifier<
            <<Strategies as AlignmentStrategySelector>::PrimaryMatch as PrimaryMatchStrategy<
                <Strategies as AlignmentStrategySelector>::Cost,
            >>::IdentifierPrimaryExtraData,
        >,
        _alignment_type: AlignmentType,
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        *self
    }
}

impl<Cost: AStarCost> AlignmentStrategy
    for PreprocessedLookaheadTemplateSwitchMinLengthStrategy<Cost>
{
    fn create_root<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        Self {
            phantom_data: PhantomData,
        }
    }

    fn generate_successor<
        SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
        Strategies: AlignmentStrategySelector,
    >(
        &self,
        _identifier: Identifier<
            <<Strategies as AlignmentStrategySelector>::PrimaryMatch as PrimaryMatchStrategy<
                <Strategies as AlignmentStrategySelector>::Cost,
            >>::IdentifierPrimaryExtraData,
        >,
        _alignment_type: AlignmentType,
        _context: &Context<'_, '_, SubsequenceType, Strategies>,
    ) -> Self {
        *self
    }
}

impl<
    'reference,
    'query,
    'context,
    SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    Strategies: AlignmentStrategySelector,
> TemplateSwitchMinLengthContext<'reference, 'query, 'context, SubsequenceType, Strategies>
{
    fn new(
        root_node: Node<Strategies>,
        context: &'context mut Context<'reference, 'query, SubsequenceType, Strategies>,
    ) -> Self {
        Self {
            context,
            root_node,
            phantom_data: PhantomData,
        }
    }
}

impl<
    SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    Strategies: AlignmentStrategySelector,
> AStarContext for TemplateSwitchMinLengthContext<'_, '_, '_, SubsequenceType, Strategies>
{
    type Node = Node<Strategies>;

    fn create_root(&self) -> Self::Node {
        self.root_node.clone()
    }

    fn generate_successors(&mut self, node: &Self::Node, output: &mut impl Extend<Self::Node>) {
        self.context.is_toplevel_search = false;
        self.context.generate_successors(node, output);
        self.context.is_toplevel_search = true;
    }

    fn is_target(&self, node: &Self::Node) -> bool {
        let Identifier::Secondary { length, .. } = node.node_data.identifier else {
            unreachable!("A non-secondary node was closed before a target was closed.")
        };
        debug_assert!(index(length) <= self.context.config.template_switch_min_length);

        index(length) == self.context.config.template_switch_min_length
    }

    fn cost_limit(&self) -> Option<Strategies::Cost> {
        self.context.cost_limit()
    }

    fn memory_limit(&self) -> Option<usize> {
        self.context.memory_limit()
    }
}

impl<
    SubsequenceType: GenomeSequence<Strategies::Alphabet, SubsequenceType> + ?Sized,
    Strategies: AlignmentStrategySelector,
> Reset for TemplateSwitchMinLengthContext<'_, '_, '_, SubsequenceType, Strategies>
{
    fn reset(&mut self) {
        unimplemented!("Designed to be used only once.")
    }
}
