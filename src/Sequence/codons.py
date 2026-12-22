
CODONS_TABLE = {
"TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
"TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
"TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
"TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
"CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
"CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
"CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
"CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
"ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
"ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
"AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
"AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
"GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
"GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
"GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
"GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"
}

START_CODON = "ATG"
STOP_CODONS = ["TAA", "TAG", "TGA"]

NON_STOP_CODONS = [codon for codon in CODONS_TABLE.keys() if codon not in STOP_CODONS]

AMINO_ACIDS = {
    "A": "Ala", "R": "Arg", "N": "Asn",
    "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His",
    "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "STOP"
}

def translate_codon(codon: str) -> str:
    """Translate a codon (3 nucleotides) into its corresponding amino acid."""
    return CODONS_TABLE.get(codon, "?")  # Return '?' for unknown codons

def translate_sequence(sequence: str) -> str:
    """Translate a DNA sequence into its corresponding amino acid sequence."""
    amino_acids = []
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i + 3]
        amino_acid = translate_codon(codon)
        amino_acids.append(amino_acid)
    return ''.join(amino_acids)