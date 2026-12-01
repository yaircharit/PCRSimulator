
from dataclasses import dataclass
from numpy import byte, uint16

from src.Simulator.output_config import OutputConfig
from .nucleotides import COMPLEMENT


@dataclass(frozen=True, slots=True)
class Mutation:
    """A single nucleotide misincorporation during strand synthesis."""

    position: uint16 #limited to ~65k
    old_base: byte #TODO: Store both in 1 byte
    new_base: byte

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

    def __repr__(self):
        return f'[{self.position}]: {self.old_base} -> {self.new_base}'