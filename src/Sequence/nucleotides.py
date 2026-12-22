COMPLEMENT = {
    "A": "T",
    "C": "G",
    "G": "C",
    "T": "A",

}

BASES = [
    key for key in COMPLEMENT.keys()
]

MUTATION_POSSIBILITIES = {
    base: [alt for alt in COMPLEMENT if alt != base]
    for base in COMPLEMENT
}

COMPLEMENT_TABLE = str.maketrans({
    old: new for old, new in COMPLEMENT.items()
})

MUTATION_MATRIX = {
    "A": {"A": 0, "C": 0.167, "G": 0.666, "T": 0.167},
    "C": {"A": 0.167, "C": 0, "G": 0.167, "T": 0.666},
    "G": {"A": 0.666, "C": 0.167, "G": 0, "T": 0.167},
    "T": {"A": 0.167, "C": 0.666, "G": 0.167, "T": 0},
}