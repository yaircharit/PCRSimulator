COMPLEMENT = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
}

MUTATION_POSSIBILITIES = {
    base: [alt for alt in COMPLEMENT if alt != base]
    for base in COMPLEMENT
}

COMPLEMENT_TABLE = str.maketrans({
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
})