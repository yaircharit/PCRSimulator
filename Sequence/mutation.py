
from dataclasses import dataclass

from .nucleotides import COMPLEMENT


@dataclass(frozen=True, slots=True)
class Mutation:
    """A single nucleotide misincorporation during strand synthesis."""

    position: int
    old_base: str
    new_base: str

    def __post_init__(self) -> None:
        if not isinstance(self.position, int) or isinstance(self.position, bool):
            raise TypeError("Mutation position must be an integer")
        
        if self.position < 0:
            raise ValueError("Mutation position cannot be negative")
        
        if self.old_base not in COMPLEMENT or self.new_base not in COMPLEMENT:
            raise ValueError("Mutation bases must be valid DNA nucleotides")
        
        if self.old_base == self.new_base:
            raise ValueError("A mutation must change the nucleotide")

    def __repr__(self):
        return f'[{self.position}]: {self.old_base} -> {self.new_base}'