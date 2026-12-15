from random import Random

from .codons import CODONS_TABLE, NON_STOP_CODONS, START_CODON, STOP_CODONS


class SequenceGenerator:
    """Generate random DNA sequences using A, C, G, and T."""

    @staticmethod
    def generate_random_sequence(
        length: int = 1200,
        allow_internal_stop_codons: bool = False,
        start_codon: bool = False,
        stop_codon: bool = False,
        seed: int | None = None,
    ) -> str:
        if not isinstance(length, int) or length < 0:
            raise ValueError("length must be a non-negative integer")

        if length % 3 != 0:
            raise ValueError("length must be divisible by 3")

        if seed is None:
            seed = Random().randint(0, 2**32 - 1)
        rng = Random(seed)

        internal_length = length - 3 * (start_codon + stop_codon)
        if internal_length < 0:
            raise ValueError("Sequence is too short")

        sequence = []

        if start_codon:
            sequence.append(START_CODON)

        if allow_internal_stop_codons:
            available_codons = list(CODONS_TABLE)
        else:
            available_codons = NON_STOP_CODONS

        # TODO: use codon frequencies to generate more realistic sequences?
        sequence.extend(rng.choices(available_codons, k=internal_length // 3))

        if stop_codon:
            sequence.append(rng.choice(STOP_CODONS))

        result = "".join(sequence)
        return result
		