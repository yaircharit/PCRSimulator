import pytest
from Sequence.mutation import Mutation

def test_valid_mutation():
    mutation = Mutation(position=4, old_base="A", new_base="C")
    assert (mutation.position, mutation.old_base, mutation.new_base) == (4, "A", "C")

@pytest.mark.parametrize("position", [-1, 1.5, True])
def test_invalid_position(position):
    expected = TypeError if not isinstance(position, int) or isinstance(position, bool) else ValueError
    with pytest.raises(expected):
        Mutation(position=position, old_base="A", new_base="C")

@pytest.mark.parametrize("old,new", [("N", "A"), ("A", "N")])
def test_invalid_nucleotide(old, new):
    with pytest.raises(ValueError):
        Mutation(position=0, old_base=old, new_base=new)

def test_mutation_must_change_base():
    with pytest.raises(ValueError):
        Mutation(position=0, old_base="G", new_base="G")

def test_mutation_is_immutable():
    mutation = Mutation(position=0, old_base="A", new_base="T")
    with pytest.raises(AttributeError):
        mutation.position = 2
