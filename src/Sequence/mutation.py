
from __future__ import annotations
from dataclasses import dataclass
from typing import Iterable
from numpy import uint16

from Simulator.output_config import OutputConfig
from .nucleotides import COMPLEMENT


@dataclass(frozen=True, slots=True)
class Mutation:
    """A single nucleotide misincorporation during strand synthesis."""

    position: uint16 #limited to ~65k
    old_base: str #TODO: Store both in 1 byte
    new_base: str

    @property
    def complement(self) -> Mutation:
        return Mutation(self.position, COMPLEMENT[self.old_base], COMPLEMENT[self.new_base])

    def __post_init__(self) -> None:
        if OutputConfig.DEEP_VALIDATION:
            self.validate()

    def validate(self) -> None:
        if not isinstance(self.position, int) or isinstance(self.position, bool):
            raise TypeError("Mutation position must be an integer")
        
        if self.position < 0:
            raise ValueError("Mutation position cannot be negative")
        
        if self.old_base not in COMPLEMENT or self.new_base not in COMPLEMENT:
            raise ValueError("Mutation bases must be valid DNA nucleotides")
        
        if self.old_base == self.new_base:
            raise ValueError("A mutation must change the nucleotide")

    @classmethod
    def from_string(cls, mutation_str: str, delimiter: str = ",") -> "Mutation":
        """Create a Mutation instance from a string representation."""
        try:
            position_str, old_base, new_base = map(str.strip, mutation_str.split(delimiter))
            position = int(position_str)
            return cls(position=position, old_base=old_base, new_base=new_base)
        except Exception as e:
            raise ValueError(f"Invalid mutation string format: {mutation_str}") from e

    @staticmethod
    def to_string(mutations: Iterable[Mutation]) -> str:
        return ";".join(map(repr, mutations))

    def __str__(self):
        return f'[{self.position}]: {self.old_base} -> {self.new_base}'

    def __repr__(self):
        return f'{self.position},{self.old_base},{self.new_base}'