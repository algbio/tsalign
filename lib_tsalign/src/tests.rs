use std::fs::File;

use compact_genome::{
    implementation::{alphabets::dna_alphabet::DnaAlphabet, vec_sequence::VectorGenome},
    interface::sequence::{GenomeSequence, OwnedGenomeSequence},
};
use generic_a_star::cost::U64Cost;
use noisy_float::types::r64;

use crate::{
    aligner::{
        context::DynamicStrategies,
        strategies::{
            AlignmentStrategySelection,
            chaining::NoChainingStrategy,
            descendant::AnyTemplateSwitchDescendantStrategy,
            node_ord::AntiDiagonalNodeOrdStrategy,
            primary_match::AllowPrimaryMatchStrategy,
            primary_range::NoPrunePrimaryRangeStrategy,
            secondary_deletion::AllowSecondaryDeletionStrategy,
            shortcut::NoShortcutStrategy,
            template_switch_count::NoTemplateSwitchCountStrategy,
            template_switch_min_length::{
                LookaheadTemplateSwitchMinLengthStrategy, NoTemplateSwitchMinLengthStrategy,
                PreprocessedLookaheadTemplateSwitchMinLengthStrategy,
                PreprocessedTemplateSwitchMinLengthStrategy,
            },
            template_switch_total_length::NoTemplateSwitchTotalLengthStrategy,
        },
        template_switch_distance_a_star_align,
        ts_14_out_of_range::Ts14OutOfRangeStrategy,
    },
    alignment_geometry::{AlignmentCoordinates, AlignmentRange},
    alignment_result::TSMUncertaintyRangeExtensionMode,
    config::TemplateSwitchConfig,
};

#[test]
fn tsnax_disc1_473() {
    let config = TemplateSwitchConfig::<DnaAlphabet, U64Cost>::read_plain(
        File::open("../test_files/config/bench/config.tsa").unwrap(),
    )
    .unwrap();

    let reference = VectorGenome::<DnaAlphabet>::from_slice_u8( b"TATTTGTTGTTAGCAGATTAAAGATTAGCTAGACGAAATTCTCTGGGAGGTACAGAAAGGAATATAGAATAAAAAGAGTAGAAACACAGTAGAATATCCTTTACCTCATGTGTTTTATGTATTGTATTATGGTGATTGAGACAAAAATTTTAATGTCATCTGATACTTAAGACAATAGTATTTTATTTTATTTTATTTTATTTTTGAGACAGAGTCTCACTCTGTCACCCAGGCTGGAGTGCAGTGGCGTGATCTTGGTTCACCGCAACCTCCAATTCCCAGGTTCAAGTGATTCTCCTGTCTCAGCCTCCTGAGTAGCTGGAACTACAAGCATGTGCCACTGTGTCCAGCTAATTTTTGCATTTTTAGTAGAGACGGGGTTTCACCATATTGGTCAGGCTGGTCTCCAACTCCTG").unwrap();
    let query = VectorGenome::from_slice_u8( b"TATTTGTTGTTAGCAGATTAAAGATTAGCTAGATGAAATTCTCTGGGAGGTACAGAAAGGAATATAGAATAAAAAGAGTAGAAACACAGTAGAATATCCTTTACCTCATGTGTTTTATGTATTGTATTATGGTGATTGAGACAAAAATTTTAATGTCATCTGATACTTAAGACAATAGTATTTTATTTTATTTTATTTTTGAGATAGAGTCTCACTCTCACCCAGGCTGGAGTGCAGTGGCGTGATCTTGGTTCACCGCAACCTCCAATTCCCAGGTTCAAGTGATTCCCCTGTCTCAGCCTCCTGAGTAGCTGGAACTACAAGCATGTGCCACTGTGTCCAGCTAATTTTTGCATTTTTAGTAGAGATGGGGTTTCACCATATTGGTCAGGCTGGTCTCCAACTCCTG").unwrap();
    // R196..219Q196..212
    let range = AlignmentRange::new_offset_limit(
        AlignmentCoordinates::new(196, 196),
        AlignmentCoordinates::new(219, 212),
    );

    let result = template_switch_distance_a_star_align::<
        AlignmentStrategySelection<
            DnaAlphabet,
            U64Cost,
            AntiDiagonalNodeOrdStrategy,
            NoTemplateSwitchMinLengthStrategy<U64Cost>,
            NoChainingStrategy<U64Cost>,
            NoTemplateSwitchCountStrategy,
            AllowSecondaryDeletionStrategy,
            NoShortcutStrategy<U64Cost>,
            AllowPrimaryMatchStrategy,
            NoPrunePrimaryRangeStrategy,
            NoTemplateSwitchTotalLengthStrategy,
            AnyTemplateSwitchDescendantStrategy,
        >,
        _,
        u32,
    >(
        reference.as_genome_subsequence(),
        query.as_genome_subsequence(),
        "ref",
        "qry",
        range.clone(),
        Default::default(),
        &config,
        DynamicStrategies {
            ts_14_out_of_range: Ts14OutOfRangeStrategy::Disallow,
        },
        None,
        None,
        false,
        true,
        TSMUncertaintyRangeExtensionMode::None,
        (),
    )
    .unwrap();
    assert_eq!(
        result.statistics().reference_offset,
        result.statistics().query_offset
    );
    // Sample alignment with offset 34: 165M[TSQQR:[0,0]:[0,0]:21:5M1D1M1I3M:17]2M1S1M
    let sample_alignment = format!(
        "Sample alignment with offset {}: {}",
        result.statistics().reference_offset,
        result.cigar()
    );
    println!("{sample_alignment}");
    assert_eq!(result.statistics().cost, r64(8.0));

    let result = template_switch_distance_a_star_align::<
        AlignmentStrategySelection<
            DnaAlphabet,
            U64Cost,
            AntiDiagonalNodeOrdStrategy,
            LookaheadTemplateSwitchMinLengthStrategy<U64Cost>,
            NoChainingStrategy<U64Cost>,
            NoTemplateSwitchCountStrategy,
            AllowSecondaryDeletionStrategy,
            NoShortcutStrategy<U64Cost>,
            AllowPrimaryMatchStrategy,
            NoPrunePrimaryRangeStrategy,
            NoTemplateSwitchTotalLengthStrategy,
            AnyTemplateSwitchDescendantStrategy,
        >,
        _,
        u32,
    >(
        reference.as_genome_subsequence(),
        query.as_genome_subsequence(),
        "ref",
        "qry",
        range.clone(),
        Default::default(),
        &config,
        DynamicStrategies {
            ts_14_out_of_range: Ts14OutOfRangeStrategy::Disallow,
        },
        None,
        None,
        false,
        true,
        TSMUncertaintyRangeExtensionMode::None,
        (),
    )
    .unwrap();
    println!("{sample_alignment}");
    assert_eq!(result.statistics().cost, r64(8.0));

    let result = template_switch_distance_a_star_align::<
        AlignmentStrategySelection<
            DnaAlphabet,
            U64Cost,
            AntiDiagonalNodeOrdStrategy,
            PreprocessedTemplateSwitchMinLengthStrategy<false, U64Cost>,
            NoChainingStrategy<U64Cost>,
            NoTemplateSwitchCountStrategy,
            AllowSecondaryDeletionStrategy,
            NoShortcutStrategy<U64Cost>,
            AllowPrimaryMatchStrategy,
            NoPrunePrimaryRangeStrategy,
            NoTemplateSwitchTotalLengthStrategy,
            AnyTemplateSwitchDescendantStrategy,
        >,
        _,
        u32,
    >(
        reference.as_genome_subsequence(),
        query.as_genome_subsequence(),
        "ref",
        "qry",
        range.clone(),
        Default::default(),
        &config,
        DynamicStrategies {
            ts_14_out_of_range: Ts14OutOfRangeStrategy::Disallow,
        },
        None,
        None,
        false,
        true,
        TSMUncertaintyRangeExtensionMode::None,
        (),
    )
    .unwrap();
    println!("{sample_alignment}");
    assert_eq!(result.statistics().cost, r64(8.0));

    let result = template_switch_distance_a_star_align::<
        AlignmentStrategySelection<
            DnaAlphabet,
            U64Cost,
            AntiDiagonalNodeOrdStrategy,
            PreprocessedLookaheadTemplateSwitchMinLengthStrategy<U64Cost>,
            NoChainingStrategy<U64Cost>,
            NoTemplateSwitchCountStrategy,
            AllowSecondaryDeletionStrategy,
            NoShortcutStrategy<U64Cost>,
            AllowPrimaryMatchStrategy,
            NoPrunePrimaryRangeStrategy,
            NoTemplateSwitchTotalLengthStrategy,
            AnyTemplateSwitchDescendantStrategy,
        >,
        _,
        u32,
    >(
        reference.as_genome_subsequence(),
        query.as_genome_subsequence(),
        "ref",
        "qry",
        range.clone(),
        Default::default(),
        &config,
        DynamicStrategies {
            ts_14_out_of_range: Ts14OutOfRangeStrategy::Disallow,
        },
        None,
        None,
        false,
        true,
        TSMUncertaintyRangeExtensionMode::None,
        (),
    )
    .unwrap();
    println!("{sample_alignment}");
    assert_eq!(result.statistics().cost, r64(8.0));
}

/// The node type of the classic aligner with the strategies of the CLI defaults
/// (`--ts-min-length-strategy lookahead`, `--ts-total-length-strategy maximise`).
type DefaultCliStrategies = AlignmentStrategySelection<
    DnaAlphabet,
    U64Cost,
    AntiDiagonalNodeOrdStrategy,
    LookaheadTemplateSwitchMinLengthStrategy<U64Cost>,
    NoChainingStrategy<U64Cost>,
    NoTemplateSwitchCountStrategy,
    AllowSecondaryDeletionStrategy,
    NoShortcutStrategy<U64Cost>,
    AllowPrimaryMatchStrategy,
    crate::aligner::strategies::primary_range::RangePrunePrimaryRangeStrategy,
    crate::aligner::strategies::template_switch_total_length::MaxTemplateSwitchTotalLengthStrategy,
    AnyTemplateSwitchDescendantStrategy,
>;

/// The sizes of the A* nodes of the classic aligner, see issue #296.
///
/// Before the narrow [coordinates](crate::aligner::coordinates), a node had 144 bytes
/// (identifier 48, predecessor 48, edge type 24).
/// The coordinate offsets are 32 bits wide, because 16 bits would not make the node smaller.
#[test]
fn node_sizes() {
    use crate::aligner::{
        Identifier, Node, NodeData, edge_type::EdgeType, strategies::AlignmentStrategiesNodeMemory,
    };
    use std::mem::size_of;

    assert_eq!(size_of::<Identifier<()>>(), 16);
    assert_eq!(size_of::<Option<Identifier<()>>>(), 16);
    assert_eq!(size_of::<EdgeType>(), 8);
    assert_eq!(size_of::<NodeData<(), U64Cost>>(), 56);
    assert_eq!(
        size_of::<AlignmentStrategiesNodeMemory<DefaultCliStrategies>>(),
        8
    );
    assert_eq!(size_of::<Node<DefaultCliStrategies>>(), 64);
}
