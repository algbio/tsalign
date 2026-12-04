"""End-to-end tests of the pure-Python wrapper in ``tsalign/__init__.py``.

These go through ``tsalign.align`` and ``tsalign.Aligner.align`` (not the compiled
extension directly), so they catch mismatches between the wrapper and the Rust
signature of ``_tsalign.Aligner.align``.
"""

import pathlib

import pytest

import tsalign
from tsalign import Aligner, AlignmentRange

# Not a reverse complement palindrome like ACGTACGT, for which a template switch would cost the same as the deletion.
REFERENCE = "AAGTCCAG"
QUERY = "AAGCCAG"
# The alignment of REFERENCE and QUERY with default settings.
EXPECTED_CIGAR = "3=1D4="
EXPECTED_COST = 3


def test_align_defaults():
    result = tsalign.align(REFERENCE, QUERY)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    assert result.stats()["cost"] == EXPECTED_COST


def test_aligner_align_defaults():
    result = Aligner().align(REFERENCE, QUERY)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    assert result.alignments()


def test_aligner_default_costs():
    # The built-in default costs equal sample_tsa_config/config.tsa, like the CLI's default.
    sample_config = pathlib.Path(__file__).resolve().parents[2] / "sample_tsa_config" / "config.tsa"
    # test_files/twin_10_ts_only.fa: a template switch, so that the template switch costs matter.
    reference = "GGAGGAGGTT"
    query = "AACCTCCTCC"
    default = Aligner().align(reference, query)
    explicit = Aligner(costs_file=sample_config).align(reference, query)
    assert default is not None and explicit is not None
    assert default.cigar() == explicit.cigar()
    assert default.stats()["cost"] == explicit.stats()["cost"]


def test_names():
    result = Aligner().align(REFERENCE, QUERY, reference_name="ref1", query_name="qry1")
    assert result is not None
    assert result.stats()["sequences"]["reference_name"] == "ref1"
    assert result.stats()["sequences"]["query_name"] == "qry1"


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_cost_limit(align):
    # A cost limit above the alignment cost still finds the alignment ...
    result = align(REFERENCE, QUERY, cost_limit=EXPECTED_COST + 1)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    # ... but one below it does not.
    assert align(REFERENCE, QUERY, cost_limit=EXPECTED_COST - 1) is None


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_cost_limit_is_inclusive(align):
    # Issue #250: an alignment whose cost equals the cost limit is returned.
    result = align(REFERENCE, QUERY, cost_limit=EXPECTED_COST)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    assert result.stats()["cost"] == EXPECTED_COST


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_memory_limit(align):
    # A generous memory limit does not change the result.
    result = align(REFERENCE, QUERY, memory_limit=1_000_000_000)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    # A tiny memory limit makes the search give up.
    assert align(REFERENCE, QUERY, memory_limit=1) is None


def test_range():
    reference = "NNN" + REFERENCE + "NNN"
    with_range = Aligner().align(
        reference,
        QUERY,
        range=AlignmentRange(reference_start=3, reference_end=3 + len(REFERENCE)),
    )
    with_limits = tsalign.align(
        reference,
        QUERY,
        reference_start=3,
        reference_limit=3 + len(REFERENCE),
    )
    assert with_range is not None and with_limits is not None
    assert with_range.cigar() == with_limits.cigar()
    assert with_range.stats()["cost"] == EXPECTED_COST


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_gap_characters(align):
    # Gap characters are removed from both sequences before aligning.
    result = align("AAG-TCCAG", "AA-GCCAG-", gap_characters="-")
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    assert result.stats()["cost"] == EXPECTED_COST


def test_gap_characters_with_range():
    # Coordinates refer to the sequences after removing the gap characters.
    result = Aligner().align(
        "NN-NAAGT-CCAGNNN",
        "AAGCCAG",
        gap_characters="-",
        range=AlignmentRange(reference_start=3, reference_end=3 + len(REFERENCE)),
    )
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    assert result.stats()["cost"] == EXPECTED_COST


def test_gap_characters_combined_with_limits():
    # gap_characters, cost_limit and memory_limit must each reach the right parameter.
    aligner = Aligner()

    def run(cost_limit, memory_limit):
        return aligner.align(
            "AAG-TCCAG",
            "AAGCCAG",
            gap_characters="-",
            cost_limit=cost_limit,
            memory_limit=memory_limit,
        )

    result = run(cost_limit=EXPECTED_COST + 1, memory_limit=1_000_000_000)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR
    assert run(cost_limit=EXPECTED_COST - 1, memory_limit=1_000_000_000) is None
    assert run(cost_limit=1_000, memory_limit=1) is None


def test_lower_bound_chaining_strategy_is_rejected():
    # Issue #248: the lower bound chaining strategy is disabled.
    with pytest.raises(ValueError, match="lower_bound"):
        Aligner(chaining_strategy="lower_bound")
    with pytest.raises(ValueError, match="lower_bound"):
        tsalign.align(REFERENCE, QUERY, chaining_strategy="lower_bound")


def test_none_chaining_strategy_is_accepted():
    result = Aligner(chaining_strategy="none").align(REFERENCE, QUERY)
    assert result is not None
    assert result.cigar() == EXPECTED_CIGAR


# Issue #249: invalid inputs raise ValueError instead of a Rust panic (pyo3_runtime.PanicException).
@pytest.mark.parametrize(
    "kwargs",
    [
        {"reference_limit": len(REFERENCE) + 1},
        {"query_start": len(QUERY) + 1},
        {"reference_start": 5, "reference_limit": 4},
        {"range": AlignmentRange(0, len(REFERENCE), 0, len(QUERY) + 1)},
        # The range refers to the sequences without gap characters.
        {"gap_characters": "T", "reference_limit": len(REFERENCE)},
    ],
)
@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_invalid_range_raises_value_error(align, kwargs):
    with pytest.raises(ValueError, match="range"):
        align(REFERENCE, QUERY, **kwargs)


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_non_alphabet_character_raises_value_error(align):
    with pytest.raises(ValueError, match="Reference contains non-alphabet character"):
        align("AAGTXCAG", QUERY)
    with pytest.raises(ValueError, match="Query contains non-alphabet character"):
        align(REFERENCE, "AAG-CCAG")
    # Gap characters are removed before checking the alphabet.
    assert align(REFERENCE, "AAG-CCAG", gap_characters="-") is not None


# The arena index type only limits how many nodes the search can store, so it does not change the alignment.
@pytest.mark.parametrize(
    "align",
    [
        lambda reference, query: Aligner(arena_index="u64").align(reference, query),
        lambda reference, query: tsalign.align(reference, query, arena_index="u64"),
    ],
)
def test_arena_index_u64_gives_same_alignment(align):
    # test_files/twin_10_ts_only.fa: a template switch, so that the lookahead searches run as well.
    for reference, query in [(REFERENCE, QUERY), ("GGAGGAGGTT", "AACCTCCTCC")]:
        default = Aligner().align(reference, query)
        u32 = Aligner(arena_index="u32").align(reference, query)
        u64 = align(reference, query)
        assert default is not None and u32 is not None and u64 is not None
        assert default.cigar() == u32.cigar() == u64.cigar()
        assert default.stats()["cost"] == u32.stats()["cost"] == u64.stats()["cost"]
        assert default.alignments() == u64.alignments()


@pytest.mark.parametrize("arena_index", ["u16", "U64", "", "64"])
def test_invalid_arena_index_raises_value_error(arena_index):
    with pytest.raises(ValueError, match="arena_index"):
        Aligner(arena_index=arena_index)


def test_arena_full_error_is_a_memory_error():
    # A full arena cannot be provoked from Python (it needs 2^32 nodes), see the Rust tests of lib_tsalign.
    assert issubclass(tsalign.ArenaFullError, MemoryError)
    assert "arena_index" in tsalign.ArenaFullError.__doc__


def test_tsaialign_reports_unfinished_before_reading_input_or_costs(tmp_path):
    with pytest.raises(NotImplementedError, match="The aialigner is still under development"):
        tsalign.align(REFERENCE, QUERY, method="tsaialign")
    with pytest.raises(NotImplementedError, match="The aialigner is still under development"):
        tsalign.align(object(), object(), method="tsaialign", costs_file=tmp_path / "missing")


# Exercise the zero-switch baseline through its internal binding while the public method is gated.
@pytest.mark.parametrize(("reference", "query"), [
    ("ACGT", "ACGT"), ("GGAGGAGGTT", "AACCTCCTCC"),
    ("ACGTTTTGCA", "ACGGCA"), ("ACGGCA", "ACGTTTTGCA"),
    ("C" * 1025, "C" * 1024),
])
def test_tsaialign_matches_classic_without_switches(reference, query):
    # The classic default has the same primary A/C/G/T costs as metric v1.
    expected = Aligner(no_ts=True).align(reference, query)
    actual = tsalign._align_tsaialign(reference, query)
    assert actual.stats()["cost"] == expected.stats()["cost"]
    assert actual.stats()["template_switch_amount"] == 0


def test_tsaialign_default_and_explicit_metric():
    metric = pathlib.Path(__file__).resolve().parents[2] / "lib_tsaialign" / "metric-v1.tsa"
    for kwargs in ({}, {"costs_file": metric}, {"costs": metric.read_text() + "\n"}):
        assert tsalign._align_tsaialign(REFERENCE, QUERY, **kwargs).stats()["template_switch_amount"] == 0

    with pytest.raises(ValueError, match="differs from tsaialign metric v1"):
        tsalign._align_tsaialign(REFERENCE, QUERY, costs=tsalign.CHAIN_ALIGNER_DEFAULT_COSTS)


@pytest.mark.parametrize("kwargs", [
    {"range": AlignmentRange(reference_start=1, reference_end=3, query_end=2)},
    {"reference_limit": 3, "query_start": 1},
    # A range object overrides individual endpoints, including its open ends.
    {"range": AlignmentRange(query_start=len(QUERY)), "reference_limit": 1000},
])
def test_tsaialign_accepts_ranges(kwargs):
    assert tsalign._align_tsaialign(REFERENCE, QUERY, **kwargs) is not None


@pytest.mark.parametrize(("kwargs", "message"), [
    ({"reference_limit": len(REFERENCE) + 1}, "exceeds the sequences"),
    ({"range": AlignmentRange(query_start=4, query_end=2)}, "offset after its limit"),
])
def test_tsaialign_reports_invalid_ranges(kwargs, message):
    with pytest.raises(ValueError, match=message):
        tsalign._align_tsaialign(REFERENCE, QUERY, **kwargs)


def test_tsaialign_names_and_gap_characters():
    args = {"gap_characters": "-.",
            "reference_name": "ref1 alpha", "query_name": "q2 beta"}
    for kwargs in ({}, {"range": AlignmentRange(reference_end=4, query_end=2)}):
        result = tsalign._align_tsaialign("A.-C.-GT", "A--.G", **args, **kwargs)
        assert result.stats()["sequences"]["reference_name"] == "ref1 alpha"
        assert result.stats()["sequences"]["query_name"] == "q2 beta"
    with pytest.raises(ValueError, match="reference length: 4, query length: 2"):
        tsalign._align_tsaialign("A.-C.-GT", "A--.G", **args, query_limit=3)
    assert tsalign._align_tsaialign("AC", "TT").cigar() == "2X"
    with pytest.raises(ValueError, match="gap_characters must contain only ASCII characters"):
        tsalign._align_tsaialign("AC", "TT", gap_characters="é")


# Issue #296: the classic aligner stores its coordinates in 16 bits, so it supports sequences of at most 65535
# characters (after removing the gap characters). Longer sequences raise ValueError instead of a Rust panic.
MAX_SEQUENCE_LENGTH = 65535


def random_sequence(length):
    import random

    rng = random.Random(296)
    return "".join(rng.choice("ACGT") for _ in range(length))


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_sequences_of_max_length(align):
    sequence = random_sequence(MAX_SEQUENCE_LENGTH)
    result = align(sequence, sequence)
    assert result is not None
    assert result.cigar() == f"{MAX_SEQUENCE_LENGTH}="
    assert result.stats()["cost"] == 0
    # Gap characters do not count.
    result = align("-" + sequence + "-", sequence, gap_characters="-")
    assert result is not None
    assert result.cigar() == f"{MAX_SEQUENCE_LENGTH}="


@pytest.mark.parametrize("align", [tsalign.align, Aligner().align])
def test_too_long_sequences_raise_value_error(align):
    long = random_sequence(MAX_SEQUENCE_LENGTH + 1)
    short = long[:100]
    message = "is too long for the classic aligner: it has 65536 characters, but at most 65535 are supported"
    with pytest.raises(ValueError, match="Reference " + message):
        align(long, short)
    with pytest.raises(ValueError, match="Query " + message):
        align(short, long)
    # The coordinates refer to the whole sequences, so a short range does not help.
    with pytest.raises(ValueError, match="Reference " + message):
        align(long, short, reference_limit=10, query_limit=10)
    with pytest.raises(ValueError, match="tsalign.ChainAligner"):
        align(long, short)
