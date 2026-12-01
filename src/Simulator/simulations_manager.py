from random import Random

from .pcr_simulator import PCRSimulator
from src.Sequence import SequenceGenerator


class SimulationManager:

    generations: int
    mutations_per_strand: int
    _random: Random
    simulations: list[PCRSimulator]
    
    def __init__(self, rng: int | None = None) -> None:
        self._random = Random(rng)
        self.simulations: list[PCRSimulator] = []

    @property
    def initial_sequences(self) -> list[str]:
        return [sim.initial_dna.strand_a.sequence for sim in self.simulations]

    def add_simulation(self, initial_sequence: str, generations: int = 10, mutations_per_strand: int = 1) -> PCRSimulator:
        sim = PCRSimulator(initial_sequence, generations, mutations_per_strand, self._random)
        self.simulations.append(sim)
        return sim

    def generate_simulation(self, length: int, generations: int = 10, mutations_per_strand: int = 1) -> PCRSimulator:
        initial_sequence = SequenceGenerator.generate_random_sequence(length, self._random)

        return self.add_simulation(initial_sequence, generations, mutations_per_strand)

    def run_simulations(self) -> list[list[PCRSimulator]]:
        results = []
        for sim in self.simulations:
            result = sim.run()
            results.append(sim)
        return results
