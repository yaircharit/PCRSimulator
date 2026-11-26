import pytest
from Sequence.dna_sequence import DNASequence

@pytest.fixture
def dna():
    # 12 nt: four codons, with two internal codons eligible for mutation.
    return DNASequence.from_sequence("ATGAAACCCTAA")
