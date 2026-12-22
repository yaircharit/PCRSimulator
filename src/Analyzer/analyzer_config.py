
from Sequence.codons import AMINO_ACIDS


COLUMNS = [
    "Molecule ID",
    "Strand ID",
    "Parent Strand ID",
    "Origin Strand ID",
    "generation",
    "number of mutations",
    "different bases",
    "different amino acids",
    "protein",
    "sequence",
    "mutations"
]
COLUMNS.extend(f'{val}%' for val in AMINO_ACIDS.values())

AMINO_ACID_COLORS = {
    "Ala": "#1f77b4",
    "Asp": "#ff7f0e",
    "Glu": "#2ca02c", 
    "Ile": "#d62728", 
    "Met": "#9467bd",
    "Ser": "#8c564b", 
    "Tyr": "#e377c2", 
    "Arg": "#7f7f7f",
    "Cys": "#bcbd22",
    "Gly": "#17becf",
    "Leu": "#393b79",
    "Phe": "#637939",
    "Thr": "#8c6d31",
    "Val": "#843c39",
    "Asn": "#bd9e39",
    "Gln": "#a339bd",
    "His": "#e7969c",
    "Lys": "#7b4173",
    "Pro": "#31a354",
    "Trp": "#756bb1",
    "STOP": "#636363",
}
