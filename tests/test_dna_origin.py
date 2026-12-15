import pytest
from Sequence import DNAOrigin

def test_from_sequence_builds_complementary_roots():
    duplex = DNAOrigin("ATGC")
    assert duplex.root_sequences == ("ATGC", "TACG")

@pytest.mark.parametrize("sequence", ["", "ATGN", "atgc"])
def test_from_sequence_rejects_invalid_sequence(sequence):
    with pytest.raises(ValueError):
        DNAOrigin(sequence)

def test_from_sequence_requires_string():
    with pytest.raises(TypeError):
        DNAOrigin(None)


@pytest.mark.parametrize(
    ("sequence", "complement"),
    [("A", "T"), ("GCTA", "CGAT"), ("TTAA", "AATT")],
)
def test_from_sequence_builds_complement(sequence, complement):
    duplex = DNAOrigin(sequence)
    assert duplex.root_sequences == (sequence, complement)


def test_duplex_supports_integer_and_string_indexing():
    duplex = DNAOrigin("ATGC")
    assert duplex[0] == "ATGC"
    assert duplex[1] == "TACG"
    assert duplex["0"] == "ATGC"
    assert duplex["1"] == "TACG"


def test_duplex_index_out_of_range_raises_index_error():
    duplex = DNAOrigin("ATGC")
    with pytest.raises(IndexError):
        duplex[2]


def test_counters_start_at_zero_and_are_independent():
    first = DNAOrigin("ATGC")
    second = DNAOrigin("T")

    assert next(first.sequence_counter) == 0
    assert next(first.sequence_counter) == 1
    assert next(first.strand_counter) == 0
    assert next(second.sequence_counter) == 0
    assert next(second.strand_counter) == 0



