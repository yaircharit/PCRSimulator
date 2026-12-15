from __future__ import annotations
from itertools import count

from .nucleotides import COMPLEMENT_TABLE, COMPLEMENT


class DNAOrigin:
    """Immutable reference containing the two original DNA strands."""

    root_sequences: tuple[str, str]
    sequence_counter: count # TODO: make private?
    strand_counter: count # TODO: make private?

    
    def __init__(self, sequence: str) -> DNAOrigin:
        """Create the original duplex from one DNA sequence."""

        if not isinstance(sequence, str):
            raise TypeError("sequence must be a string")

        if not sequence or set(sequence) - set(COMPLEMENT):
            raise ValueError("Invalid DNA sequence")

        self.root_sequences = ( sequence, sequence.translate(COMPLEMENT_TABLE) )
        self.sequence_counter = count()
        self.strand_counter = count()


    def __post_init__(self) -> None:
        if not isinstance(self.root_sequences, tuple) or len(self.root_sequences) != 2:
            raise TypeError("root_sequences must contain exactly two sequences")

        for sequence in self.root_sequences:
            if not isinstance(sequence, str):
                raise TypeError("Root sequences must be strings")
            if not sequence or set(sequence) - set(COMPLEMENT):
                raise ValueError("Invalid root DNA sequence")

        if len(self.root_sequences[0]) != len(self.root_sequences[1]):
            raise ValueError("Root sequences must have equal lengths")
        # TODO: start/stop codons
        
        expected_complement =  self.root_sequences[0].translate(COMPLEMENT_TABLE)

        if self.root_sequences[1] != expected_complement:
            raise ValueError("Root sequences must be complementary")

    def __getitem__(self, key):
        if isinstance(key,str):
            key = int(key)
        return self.root_sequences[key]

 
