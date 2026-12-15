import pytest
from Sequence import DNASequence
from Simulator import OutputConfig


@pytest.fixture
def dna():
    OutputConfig.DEEP_VALIDATION = True  # Enable deep validation for testing purposes

    # 12 nt: four codons, with two internal codons eligible for mutation.
    return DNASequence.from_sequence("ATGAAACCCTAA")
