from random import Random

import pytest

from Sequence.dna_sequence import DNASequence

def test_from_sequence_creates_initial_duplex(dna):
    assert dna.generation == 0
    assert dna.strand_a.root_index != dna.strand_b.root_index
    assert dna.strand_a.sequence == "ATGAAACCCTAA"
    assert dna.strand_b.sequence == "TACTTTGGGATT"

def test_replication_returns_two_daughters(dna):
    daughter_a, daughter_b = dna.replicate(Random(42), mutations_number=0)
    assert daughter_a.generation == daughter_b.generation == 1
    assert daughter_a.strand_a is dna.strand_a
    assert daughter_b.strand_a is dna.strand_b
    assert daughter_a.strand_b.parent is dna.strand_a
    assert daughter_b.strand_b.parent is dna.strand_b

def test_each_daughter_contains_opposite_root_lineages(dna):
    daughter_a, daughter_b = dna.replicate(Random(42), mutations_number=0)
    for daughter in (daughter_a, daughter_b):
        assert daughter.strand_a.root_index != daughter.strand_b.root_index

def test_replication_without_errors_preserves_complementarity(dna):
    daughter_a, daughter_b = dna.replicate(Random(42), mutations_number=0)
    for daughter in (daughter_a, daughter_b):
        assert daughter.strand_b.sequence == daughter.strand_a.complement

def test_replication_with_errors_creates_mismatches(dna):
    daughter_a, daughter_b = dna.replicate(Random(42), mutations_number=1)
    assert any(
        base_a != {"A":"T", "T":"A", "C":"G", "G":"C"}[base_b]
        for base_a, base_b in zip(daughter_a.strand_a.sequence, daughter_a.strand_b.sequence)
    ) or any(
        base_a != {"A":"T", "T":"A", "C":"G", "G":"C"}[base_b]
        for base_a, base_b in zip(daughter_b.strand_a.sequence, daughter_b.strand_b.sequence)
    )

def test_replication_is_reproducible_with_same_seed(dna):
    first = dna.replicate(Random(99), mutations_number=2)
    second = dna.replicate(Random(99), mutations_number=2)
    assert [s._mutations for d in first for s in (d.strand_a, d.strand_b) if s.parent is not None] == [
        s._mutations for d in second for s in (d.strand_a, d.strand_b) if s.parent is not None
    ]

def test_population_doubles_each_generation(dna):
    population = [dna]
    seed = Random(10)
    for _ in range(4):
        next_population = []
        for molecule in population:
            next_population.extend(molecule.replicate(seed, mutations_number=0))
        population = next_population
        assert len(population) == 2 ** (_ + 1)
        assert all(molecule.generation == _ + 1 for molecule in population)

def test_dna_sequence_rejects_non_strand_members():
    with pytest.raises(TypeError):
        DNASequence("A", "B", generation=0)

def test_dna_sequence_rejects_different_origins(dna):
    other = DNASequence.from_sequence("ATGAAACCCTAA")
    with pytest.raises(ValueError):
        DNASequence(dna.strand_a, other.strand_b, generation=0)

def test_dna_sequence_rejects_invalid_generation(dna):
    with pytest.raises(TypeError):
        DNASequence(dna.strand_a, dna.strand_b, generation=True)
    with pytest.raises(ValueError):
        DNASequence(dna.strand_a, dna.strand_b, generation=-1)

def test_str_representation_contains_generation_and_both_sequences(dna):
    rendered = repr(dna)
    assert "generation=0" in rendered
    assert "ATG AAA CCC TAA" in rendered
    assert "TAC TTT GGG ATT" in rendered
