

from dataclasses import dataclass

from src.Sequence import codons
from src.Sequence.mutation import Mutation


# @dataclass (frozen=True,slots=True,init=True)
class AnalyzerStrand:
    id: int
    root_sequence: str
    sequence: str
    root_protein: str
    protein: str
    mutations: tuple[Mutation]
    generation: int

    def __init__(self, id: int, generation: int, root_sequence: str, mutations: tuple[Mutation] | None):
        self.id = id
        self.generation = generation
        self.root_sequence = root_sequence
        self.mutations = mutations

        self.root_protein = codons.translate_sequence(root_sequence)
        self._generate_sequence()
        self.protein = codons.translate_sequence(self.sequence)

    def _generate_sequence(self):
        sequence = list(self.root_sequence)
        
        for mutation in self.mutations:
            if sequence[mutation.position] != mutation.old_base:
                raise ValueError(
                    f"Inconsistent mutation history at position "
                    f"{mutation.position}"
                )

            sequence[mutation.position] = mutation.new_base

        self.sequence = "".join(sequence)

    def get_bases_differences(self):
        self.nuc_diffs = self._get_diffs(self.sequence,self.root_sequence)
        return self.nuc_diffs

    def get_amino_acids_differences(self):
        self.aa_diffs = self._get_diffs(self.protein,self.root_protein)
        return self.aa_diffs

    def get_amino_acids_precentages(self, precision: int = 5):


        return { f'{value}%': round(self.protein.count(key) / len(self.protein), precision) 
                for (key, value) 
                in codons.AMINO_ACIDS.items()}


    @staticmethod
    def _get_diffs(str1: str, str2: str)-> tuple:
        if len(str1) != len(str2):
            raise ValueError("Strings must be the same length")

        return [(v1,v2) for v1,v2 in zip(str1,str2) if v1 != v2]