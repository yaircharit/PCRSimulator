from __future__ import annotations

from dataclasses import dataclass
from itertools import count
from random import Random

from .dna_origin import DNAOrigin
from .mutation import Mutation
from .nucleotides import COMPLEMENT, MUTATION_POSSIBILITIES

from colorama import init, Fore, Style

init()


strand_count = count()

RED = "\033[91m"
RESET = "\033[0m"

@dataclass(frozen=True, slots=True, init=False)
class DNAStrand:
    id: int
    origin: DNAOrigin
    root_index: int
    generation: int
    parent: DNAStrand | None
    _mutations: tuple[Mutation, ...]

    def __init__(
        self,
        origin: DNAOrigin,
        root_index: int,
        generation: int = 0,
        parent: DNAStrand | None = None,
        mutations: tuple[Mutation, ...] = (),
    ):
        mutations = tuple(mutations)

        self.validate(
            origin,
            root_index,
            generation,
            parent,
            mutations,
        )

        object.__setattr__(self, "id", next(strand_count))
        object.__setattr__(self, "origin", origin)
        object.__setattr__(self, "root_index", root_index)
        object.__setattr__(self, "generation", generation)
        object.__setattr__(self, "parent", parent)
        object.__setattr__(self, "_mutations", mutations)

    @staticmethod
    def validate(
        origin: DNAOrigin,
        root_index: int,
        generation: int,
        parent: DNAStrand | None,
        mutations: tuple[Mutation, ...],
    ) -> None:
        if not isinstance(origin, DNAOrigin):
            raise TypeError("origin must be a DNAOrigin")

        if not isinstance(root_index, int) or isinstance(root_index, bool):
            raise TypeError("root_index must be an integer")
        if root_index not in (0, 1):
            raise ValueError("root_index must be either 0 or 1")

        if not isinstance(generation, int) or isinstance(generation, bool):
            raise TypeError("generation must be an integer")
        if generation < 0:
            raise ValueError("generation cannot be negative")

        if parent is None:
            if generation != 0:
                raise ValueError("A root strand must have generation 0")
            if mutations:
                raise ValueError("A root strand cannot have synthesis mutations")
            return

        if not isinstance(parent, DNAStrand):
            raise TypeError("parent must be a DNAStrand")

        if origin is not parent.origin:
            raise ValueError("A strand must share its parent's origin")

        if root_index != 1 - parent.root_index:
            raise ValueError("A synthesized strand must have the opposite root index")

        if generation != parent.generation + 1:
            raise ValueError("A synthesized strand must be one generation after its parent")

        template_sequence = parent.complement
        positions = set()

        for mutation in mutations:
            if not isinstance(mutation, Mutation):
                raise TypeError("mutations must contain Mutation instances")

            if mutation.position >= len(template_sequence):
                raise ValueError("Mutation position is outside the template")

            if mutation.position in positions:
                raise ValueError(
                    "A strand cannot have multiple mutations at one position"
                )

            if mutation.old_base != template_sequence[mutation.position]:
                raise ValueError("Mutation old_base does not match the template")

            positions.add(mutation.position)

    @property
    def mutations(self) -> tuple[Mutation, ...]:
        """Return all ancestral mutations in this strand's orientation."""

        lineage = []
        strand = self

        while strand.parent is not None:
            lineage.append(strand)
            strand = strand.parent

        history = []

        # Traverse from the oldest ancestor to the current strand.
        for ancestor in reversed(lineage):
            for mutation in ancestor._mutations:

                # Transform each mutation into the current strand's orientation.
                if (self.generation - ancestor.generation) % 2:
                    old_base = COMPLEMENT[mutation.old_base]
                    new_base = COMPLEMENT[mutation.new_base]
                else:
                    old_base = mutation.old_base
                    new_base = mutation.new_base

                history.append(
                    Mutation(
                        position=mutation.position,
                        old_base=old_base,
                        new_base=new_base,
                    )
                )

        return tuple(history)

    @property
    def sequence(self) -> str:
        """Reconstruct the sequence from the original duplex and mutation history."""

        root_index = self.root_index
        sequence = list(self.origin.root_sequences[root_index])

        for mutation in self.mutations:
            if sequence[mutation.position] != mutation.old_base:
                raise ValueError(
                    f"Inconsistent mutation history at position "
                    f"{mutation.position}"
                )

            sequence[mutation.position] = mutation.new_base

        return "".join(sequence)

    @property
    def complement(self) -> str:
        """Return the complementary DNA sequence."""
        return "".join(COMPLEMENT[base] for base in self.sequence)

    def synthesize(
        self,
        seed: Random,
        mutations_number: int = 0,
    ) -> DNAStrand:
        """Synthesize a complementary strand with new mutations."""

        if not isinstance(seed, Random):
            raise TypeError("seed must be an instance of random.Random")

        if not isinstance(mutations_number, int) or isinstance(mutations_number, bool):
            raise TypeError("mutations_number must be an integer")

        template_sequence = self.complement

        # Exclude the first and last codons.
        eligible_positions = range(3, len(template_sequence) - 3)

        if not 0 <= mutations_number <= len(eligible_positions):
            raise ValueError("Invalid mutation count")

        new_mutations = []
        positions = seed.sample(eligible_positions, mutations_number)

        for position in positions:
            old_base = template_sequence[position]
            new_base = seed.choice(MUTATION_POSSIBILITIES[old_base])

            new_mutations.append(
                Mutation(
                    position=position,
                    old_base=old_base,
                    new_base=new_base,
                )
            )

        return DNAStrand(
            origin=self.origin,
            root_index= 1-self.root_index,
            generation=self.generation + 1,
            parent=self,
            mutations=tuple(new_mutations),
        )

    def __str__(self) -> str:
        return (
            f"Strand #{self.id} (Gen {self.generation})\n"
            f"  > {self.colored_sequence}\n"
        )


    def __repr__(self) -> str:
        return (
            f"DNAStrand("
            f"id={self.id}, "
            f"root_index={self.root_index}, "
            f"generation={self.generation},"
            f"sequence={self.seperate_nucleotides(self.sequence)},"
            f"mutations={self.mutations},"
            f")"
        )


    @property
    def colored_sequence(self) -> str:
        mutated_positions = {
            mutation.position for mutation in self.mutations
        }

        codons = []

        for i in range(0, len(self.sequence), 3):
            codon = "".join(
                f"{Fore.RED}{base}{Style.RESET_ALL}"
                if j in mutated_positions else base
                for j, base in enumerate(
                    self.sequence[i:i + 3],
                    start=i
                )
            )
            codons.append(codon)

        return " ".join(codons)

    @staticmethod
    def seperate_nucleotides(sequence: str, group_size: int = 3, seperator: str = ' '):
        return  f"{seperator.join(sequence[i:i + group_size] for i in range(0, len(sequence), group_size))}"
