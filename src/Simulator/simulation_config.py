from datetime import datetime
from random import Random
from Sequence.sequence_generator import SequenceGenerator
from Sequence.nucleotides import MUTATION_MATRIX
import hashlib


TIMESTAMP_FORMAT = "%Y%m%d_%H%M%S"

def get_now_timestamp(format: str = TIMESTAMP_FORMAT) -> str:
    return datetime.now().strftime(format)


class SimulationConfig:
    initial_sequence: str
    generations: int
    seed: int | None
    mutations_per_strand: int
    mutation_probability: float

    def __init__(self, initial_sequence: str | int = 255, generations: int = 12, seed: int | None = None, mutations_per_strand: int = 1, **kwargs):
        
        self._validate(initial_sequence,generations,seed, mutations_per_strand)

        self.seed = seed  #if seed else Random().randint(0,2**32-1)
        self.initial_sequence = initial_sequence if isinstance(initial_sequence, str) else SequenceGenerator.generate_random_sequence(length=initial_sequence, seed=self.seed)
        self.generations = generations
        self.mutations_per_strand = mutations_per_strand
        self.sequence_length = len(self.initial_sequence)
        self.mutation_probability = mutations_per_strand / self.sequence_length
        self.mutation_matrix = MUTATION_MATRIX

    def set_seed(self, random: Random):
        self.seed = random.randint(0,2**32-1)

    @property
    def sequence_id(self):
        value = hashlib.blake2b(
            self.initial_sequence.encode("ascii"),
            digest_size=8
        ).digest()
    
        return _base36(int.from_bytes(value, "big"))

    @staticmethod
    def _validate(initial_sequence: str | int , generations: int, seed: int | None , mutations_per_strand: int):
        if not (isinstance(initial_sequence,str) or isinstance(initial_sequence,int)):
            raise TypeError("initial_sequence must be a string or int (length)")

        if not (isinstance(seed,int) or seed is None):
            raise TypeError("seed must be an integer or None (randomly assigned)")

        if (isinstance(initial_sequence,int) and initial_sequence % 3 != 0) or (isinstance(initial_sequence, str) and len(initial_sequence) % 3 != 0):
            raise ValueError("initial_sequence length must be divisable by 3")

        if (mutations_per_strand < 0):
            raise ValueError("mutations_per_strand must be non-negative integer")

        if generations < 0 or not isinstance(generations,int):
            raise ValueError("generations must be non-negative integer")


def _base36(number: int) -> str:
    alphabet = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"

    if number == 0:
        return "0"

    result = ""
    while number:
        number, remainder = divmod(number, 36)
        result = alphabet[remainder] + result

    return result