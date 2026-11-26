import pytest
from Sequence.dna_origin import DNAOrigin

def test_from_sequence_builds_complementary_roots():
    duplex = DNAOrigin.from_sequence("ATGC")
    assert duplex.root_sequences == ("ATGC", "TACG")

@pytest.mark.parametrize("sequence", ["", "ATGN", "atgc"])
def test_from_sequence_rejects_invalid_sequence(sequence):
    with pytest.raises(ValueError):
        DNAOrigin.from_sequence(sequence)

def test_from_sequence_requires_string():
    with pytest.raises(TypeError):
        DNAOrigin.from_sequence(None)

def test_duplex_rejects_non_tuple_roots():
    with pytest.raises(TypeError):
        DNAOrigin(["ATGC", "TACG"])

@pytest.mark.parametrize(
    "roots",
    [
        ("ATGC", "TAC"),       # unequal lengths
        ("ATGC", "TAGC"),      # not complementary
        ("ATGN", "TACN"),      # invalid nucleotide
        ("", ""),              # empty sequence
    ],
)
def test_duplex_rejects_invalid_root_pairs(roots):
    with pytest.raises(ValueError):
        DNAOrigin(roots)
