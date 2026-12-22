from __future__ import annotations

from dataclasses import dataclass, field
from itertools import count
from numbers import Real
from random import Random
from numpy import flatnonzero

from .dna_origin import DNAOrigin
from .mutation import Mutation
from .codons import translate_sequence
from .nucleotides import COMPLEMENT, BASES, MUTATION_MATRIX

from Simulator.output_config import OutputConfig

from colorama import init, Fore, Style

init()


strand_count = count()

RED = "\033[91m"
RESET = "\033[0m"

@dataclass(frozen=True, slots=True, init=False)
class DNAStrand:
    id: int
    origin: DNAOrigin
    root_index: int #should be 1 or 0
    parent: DNAStrand | None
    generation: int
    _mutations: tuple[Mutation, ...]
    _mutation_history: tuple[Mutation, ...] | None = field(
        default=None,
        init=False,
        repr=False,
        compare=False,
    )

    def __init__(
        self,
        origin: DNAOrigin,
        root_index: bytes,
        generation: int = 0,
        parent: DNAStrand | None = None,
        mutations: tuple[Mutation, ...] = (),
    ):
        object.__setattr__(self, "id", next(origin.strand_counter))
        object.__setattr__(self, "origin", origin)
        object.__setattr__(self, "root_index", root_index)
        object.__setattr__(self, "generation", generation)
        object.__setattr__(self, "parent", parent)
        object.__setattr__(self, "_mutations", mutations)
        object.__setattr__(self, "_mutation_history", None)

        if OutputConfig.DEEP_VALIDATION:
            self.validate(self.origin, self.root_index, self.generation, self.parent, self._mutations)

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

        # if generation <= parent.generation:
        #     raise ValueError(f"A synthesized strand generation must be bigger than its parent's ({generation} <= {parent.generation})")

        if mutations:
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
    def length(self) -> int:
        return len(self.root_sequence)
    
    @property
    def root_sequence(self) -> str:
        return self.origin[self.root_index]

    @property
    def root_comp_sequence(self) -> str:
        return self.origin[1-self.root_index]

    @property
    def root_protein(self) -> str:
        return translate_sequence(self.root_sequence)

    @property
    def ancestor(self) -> DNAStrand:
        """Return the root strand of this strand's origin."""
        if self.parent is None:
            return self
        return self.parent.ancestor

    @property
    def mutations(self) -> tuple[Mutation, ...]:
        """Return all ancestral mutations in this strand's orientation."""

        if self._mutation_history is not None:
            return self._mutation_history

        history = []

        if self.parent is not None:
            
            if self.parent.parent is not None:
                # grandparents' mutations should be in the right orientation
                history.extend(self.parent.parent.mutations)
                opposite_mutations = self.parent._mutations
            else:
                opposite_mutations = self.parent.mutations

            # Inherited mutations must be transformed into this strand's orientation.
            for mutation in opposite_mutations:
                history.append(
                    Mutation(
                        position=mutation.position,
                        old_base=COMPLEMENT[mutation.old_base],
                        new_base=COMPLEMENT[mutation.new_base],
                    )
                )

        # New mutations are already in this strand's orientation.
        history.extend(self._mutations)

        result = tuple(history)

        object.__setattr__(self, "_mutation_history", result)

        return result

    @property
    def sequence(self) -> str:
        """Reconstruct the sequence from the original duplex and mutation history."""

        sequence = list(self.root_sequence)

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
        complement = list(self.root_comp_sequence)

        comp_mutations = []

        if self.parent is not None:
            comp_mutations.extend(self.parent.mutations)
        comp_mutations.extend([mut.complement for mut in self._mutations])
        
        for mutation in comp_mutations:
            if complement[mutation.position] != mutation.old_base:
                raise ValueError(
                    f"Inconsistent mutation history at position "
                    f"{mutation.position}"
                )

            complement[mutation.position] = mutation.new_base

        return "".join(complement)


    def synthesize(
        self,
        rng: Random,
        generation: int | None = None,
        mutation_probability: float = 0,
    ) -> DNAStrand:
        """Synthesize a complementary strand with new mutations."""

        if not isinstance(rng, Random):
            raise TypeError("rng must be an instance of random.Random")

        if not isinstance(mutation_probability, Real) or isinstance(mutation_probability, bool):
            raise TypeError("mutation_probability must be a number")

        mutation_probability = float(mutation_probability)

        if not 0 <= mutation_probability <= 1:
            raise ValueError(f"Invalid mutation probability {mutation_probability}")
        
        new_mutations = []

        for pos,nuc in enumerate(self.complement): # TODO: TAKES A VERY LONG TIME! (current performance bottleneck)
            if rng.random() < mutation_probability:
                new_base = rng.choices(
                            population=BASES,
                            weights=MUTATION_MATRIX[nuc].values(),
                            )[0]
                new_mutations.append(Mutation(position=pos,old_base=nuc,new_base=new_base))
        
        #TODO: Exclude the first and last codons? should be 3 on either side

        return DNAStrand(
            origin=self.origin,
            root_index= 1-self.root_index,
            generation= generation or self.generation+1,
            parent=self,
            mutations=tuple(new_mutations),
        )

    @property
    def protein(self) -> str:
        return translate_sequence(self.sequence)

    @property
    def nucleotide_differences(self) -> list[tuple[int, str, str]]:
        """Return the list of nucleotide differences between this strand and its parent."""
        if self.parent is None:
            return []

        differences = []
        for i, (a, b) in enumerate(zip(self.sequence, self.root_sequence)):
            if a != b:
                differences.append((i, a, b))

        return differences

    @property
    def number_of_different_bases(self) -> int:
        """Return the number of different bases between this strand and its parent."""
        return len(self.nucleotide_differences)

    @property
    def amino_acid_differences(self) -> list[tuple[int, str, str]]:
        """Return the list of amino acid differences between this strand and its parent."""
        if self.parent is None:
            return []
        #TODO: save in cache protein??
        differences = []
        for i, (a, b) in enumerate(zip(self.protein, self.root_protein)):
            if a != b:
                differences.append((i, a, b))

        return differences

    @property
    def number_of_different_amino_acids(self) -> int:
        """Return the number of different amino acids between this strand and its parent."""
        return len(self.amino_acid_differences) 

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
        sequence = self.sequence

        mutated_positions = {
            mutation.position for mutation in self.mutations
        }

        codons = []

        for i in range(0, len(sequence), 3):
            codon = "".join(
                f"{Fore.RED}{base}{Style.RESET_ALL}"
                if j in mutated_positions else base
                for j, base in enumerate(
                    sequence[i:i + 3],
                    start=i
                )
            )

            codons.append(codon)

        return " ".join(codons)

    @staticmethod
    def seperate_nucleotides(sequence: str, group_size: int = 3, seperator: str = ' '):
        return  f"{seperator.join(sequence[i:i + group_size] for i in range(0, len(sequence), group_size))}"
