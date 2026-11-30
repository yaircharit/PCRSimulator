from __future__ import annotations

from dataclasses import dataclass
from itertools import count
from random import Random

from .dna_origin import DNAOrigin
from .dna_strand import DNAStrand


sequence_count = count()


@dataclass(frozen=True, slots=True, init=False)
class DNASequence:
    id: int
    strand_a: DNAStrand
    strand_b: DNAStrand
    parent: DNASequence | None

    def __init__(
        self,
        strand_a: DNAStrand,
        strand_b: DNAStrand,
        parent: DNASequence = None
    ):
        object.__setattr__(self, "id", next(sequence_count))
        object.__setattr__(self, "strand_a", strand_a)
        object.__setattr__(self, "strand_b", strand_b)
        object.__setattr__(self, "parent", parent)

        self.validate(self.strand_a, self.strand_b, self.generation)


    @property
    def generation(self) -> int:
        if self.parent is None:
            return 0

        return self.parent.generation + 1

    @staticmethod
    def validate(
        strand_a: DNAStrand,
        strand_b: DNAStrand,
        generation: int,
    ) -> None:
        if not isinstance(strand_a, DNAStrand) or not isinstance(strand_b, DNAStrand):
            raise TypeError("A DNA sequence must contain two DNAStrand instances")

        if len(strand_a.root_sequence) != len(strand_b.root_sequence):
            raise ValueError("Both strands must have equal lengths")

        if strand_a.origin is not strand_b.origin:
            raise ValueError("Both strands must share the same origin")

        if not isinstance(generation, int) or isinstance(generation, bool):
            raise TypeError("generation must be an integer")

        if generation < 0:
            raise ValueError("generation cannot be negative")


    @classmethod
    def from_sequence(cls, sequence: str) -> DNASequence:
        """Create the initial DNA duplex from one sequence."""

        origin = DNAOrigin.from_sequence(sequence)

        strand_a = DNAStrand(
            origin=origin,
            root_index=0,
        )

        strand_b = DNAStrand(
            origin=origin,
            root_index=1,
        )

        return cls(
            strand_a=strand_a,
            strand_b=strand_b,
        )

    def replicate(
        self,
        seed: Random,
        mutations_number: int = 1,
    ) -> tuple[DNASequence, DNASequence]:
        """
        Replicate the DNA sequence into two daughter molecules.

        Each original strand acts as a template for one newly synthesized
        complementary strand.
        """

        new_a = self.strand_a.synthesize(seed, mutations_number)
        new_b = self.strand_b.synthesize(seed, mutations_number)

        daughter_a = DNASequence(
            strand_a=self.strand_a,
            strand_b=new_a,
            parent=self
        )

        daughter_b = DNASequence(
            strand_a=self.strand_b,
            strand_b=new_b,
            parent=self,
        )

        return daughter_a, daughter_b

    def __str__(self) -> str:
        lines = '||| ' * (len(self.strand_a.sequence)//3)
        strand_a_mutations = self.strand_a.mutations
        strand_b_mutations = self.strand_b.mutations
        return (
            f"\nDNA #{self.id} (Gen {self.generation})\n"
            f"  Strand A (ID: {self.strand_a.id}, Gen: {self.strand_a.generation})\n"
            f"  > {self.strand_a.colored_sequence}  | {len(strand_a_mutations)} Mutations: {strand_a_mutations}\n"
            f'    {lines} |\n'
            f"  > {self.strand_b.colored_sequence}  | {len(strand_b_mutations)} Mutations: {strand_b_mutations}\n"
            f"  Strand B (ID: {self.strand_b.id}, Gen: {self.strand_b.generation})"
        )


    def __repr__(self) -> str:
        return (
            f"DNASequence("
            f"id={self.id}, "
            f"generation={self.generation}, "
            f"strand_a={self.strand_a!r}, "
            f"strand_b={self.strand_b!r}"
            f")"
        )

def print_generation(generation: int, sequences: list[DNASequence]) -> None:
    print(f"\n{'=' * 70}")
    print(f"GENERATION {generation} — {len(sequences)} DNA molecules")
    print(f"{'=' * 70}")
    
    for sequence in sequences:
        print(sequence)


def run_dna_sequence(inital_sequence: str, generations: int = 3, mutations_per_strand: int = 1, rng: int = 42):
    seed = Random(rng)
    
    initial_dna = DNASequence.from_sequence(inital_sequence)

    population = [initial_dna]

    for generation in range(generations + 1):
        print_generation(generation, population)

        if generation == generations:
            break

        next_generation = []

        for dna in population:
            daughter_a, daughter_b = dna.replicate(
                seed=seed,
                mutations_number=mutations_per_strand,
            )

            next_generation.extend((daughter_a, daughter_b))

        population = next_generation


if __name__ == "__main__":
    run_dna_sequence("ATGTATCGCTAA")
