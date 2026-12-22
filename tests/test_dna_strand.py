from random import Random

import pytest

from Sequence import DNAStrand, Mutation

def test_initial_strands_represent_opposite_roots(dna):
    assert dna.strand_a.root_index == 0
    assert dna.strand_b.root_index == 1
    assert dna.strand_a.sequence == dna.strand_a.origin.root_sequences[0]
    assert dna.strand_b.sequence == dna.strand_b.origin.root_sequences[1]

def test_root_strand_has_no_parent_or_mutations(dna):
    strand = dna.strand_a
    assert strand.parent is None
    assert strand.generation == 0
    assert strand.mutations == ()

def test_synthesis_without_mutations_flips_root_index(dna):
    parent = dna.strand_a
    child = parent.synthesize(Random(1), mutation_probability=0)
    assert child.parent is parent
    assert child.generation == parent.generation + 1
    assert child.root_index == 1 - parent.root_index
    assert child.sequence == parent.complement
    assert child.mutations == ()

def test_synthesis_creates_requested_number_of_unique_mutations(dna):
    parent = dna.strand_a
    child = parent.synthesize(Random(7), mutation_probability=3/dna.length)
    assert len(child._mutations) == len({m.position for m in child._mutations})
    assert 0 <= len(child._mutations) <= dna.length
    for mutation in child._mutations:
        assert 0 <= mutation.position < len(parent.sequence)
        assert mutation.old_base == parent.complement[mutation.position]
        assert mutation.new_base != mutation.old_base

def test_synthesis_is_reproducible_with_same_seed(dna):
    first = dna.strand_a.synthesize(Random(123), mutation_probability=2/dna.length)
    second = dna.strand_a.synthesize(Random(123), mutation_probability=2/dna.length)
    assert first._mutations == second._mutations
    assert first.sequence == second.sequence

@pytest.mark.parametrize(
    ("probability", "expected"),
    [(-1, ValueError), (17, ValueError), (1.5, ValueError), (True, TypeError)],
)
def test_synthesis_rejects_invalid_mutation_probability(dna, probability, expected):
    with pytest.raises(expected):
        dna.strand_a.synthesize(
            Random(1),
            generation=dna.generation + 1,
            mutation_probability=probability,
        )


def test_mutation_history_changes_orientation_at_each_synthesis(dna):
    parent = dna.strand_a
    old_base = parent.complement[4]
    child = DNAStrand(
        origin=parent.origin,
        root_index=1 - parent.root_index,
        parent=parent,
        mutations=(Mutation(4, old_base, "A" if old_base != "A" else "C"),),
    )
    event = child._mutations[0]
    grandchild = DNAStrand(
        origin=parent.origin,
        root_index=parent.root_index,
        parent=child,
        mutations=(),
    )
    inherited = grandchild.mutations
    assert len(inherited) == 1
    assert inherited[0].position == event.position
    assert inherited[0].old_base == {"A":"T", "T":"A", "C":"G", "G":"C"}[event.old_base]
    assert inherited[0].new_base == {"A":"T", "T":"A", "C":"G", "G":"C"}[event.new_base]

def test_reversion_at_same_position_is_replayed_in_order(dna):
    parent = dna.strand_a
    first_old = parent.complement[4]
    first_new = "A" if first_old != "A" else "C"
    child = DNAStrand(
        origin=parent.origin,
        root_index=1,
        parent=parent,
        mutations=(Mutation(4, first_old, first_new),),
    )
    # In the next synthesis, the expected base is the complement of child base.
    second_old = child.complement[4]
    second_new = parent.sequence[4]  # restore the original base in this lineage
    grandchild = DNAStrand(
        origin=parent.origin,
        root_index=0,
        parent=child,
        mutations=(Mutation(4, second_old, second_new),),
    )
    assert len(grandchild.mutations) == 2
    assert grandchild.sequence[4] == second_new


def test_child_must_have_opposite_root_index(dna):
    parent = dna.strand_a
    with pytest.raises(ValueError):
        DNAStrand(
            origin=parent.origin,
            root_index=parent.root_index,
            parent=parent,
        )

def test_child_must_share_parent_origin(dna):
    other = type(dna).from_sequence("ATGAAACCCTAA")
    with pytest.raises(ValueError):
        DNAStrand(
            origin=other.strand_a.origin,
            root_index=1,
            parent=dna.strand_a,
        )

def test_child_rejects_duplicate_mutation_positions(dna):
    parent = dna.strand_a
    old = parent.complement[4]
    other = "A" if old != "A" else "C"
    with pytest.raises(ValueError):
        DNAStrand(
            origin=parent.origin,
            root_index=1,
            parent=parent,
            mutations=(Mutation(4, old, other), Mutation(4, old, "G" if old != "G" else "T")),
        )

def test_child_rejects_mutation_with_wrong_old_base(dna):
    parent = dna.strand_a
    with pytest.raises(ValueError):
        DNAStrand(
            origin=parent.origin,
            root_index=1,
            parent=parent,
            mutations=(Mutation(4, "N" if parent.complement[4] != "N" else "A", "C"),),
        )

def test_child_rejects_mutation_outside_template(dna):
    parent = dna.strand_a
    with pytest.raises(ValueError):
        DNAStrand(
            origin=parent.origin,
            root_index=1,
            parent=parent,
            mutations=(Mutation(len(parent.sequence), "A", "C"),),
        )
