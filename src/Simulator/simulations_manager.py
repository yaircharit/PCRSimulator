from random import Random

from .pcr_simulator import PCRSimulator
from src.Sequence import SequenceGenerator


class SimulationManager:

    generations: int
    mutations_per_strand: int
    simulations: list[PCRSimulator]
    
    def __init__(self) -> None:
        self.simulations: list[PCRSimulator] = []

    @property
    def initial_sequences(self) -> list[str]:
        return [sim.initial_dna.strand_a.sequence for sim in self.simulations]

    def add_simulation(self, initial_sequence: str, mutations_per_strand: int = 1, seed: int | None = None) -> PCRSimulator:
        sim = PCRSimulator(initial_sequence, mutations_per_strand, seed)
        self.simulations.append(sim)
        return sim

    def generate_simulation(self, length: int, mutations_per_strand: int = 1, seed: int | None = None) -> PCRSimulator:
        initial_sequence = SequenceGenerator.generate_random_sequence(length, seed)

        return self.add_simulation(initial_sequence, mutations_per_strand, seed)

    def run_simulations(self, required_generations: int = 12) -> list[list[PCRSimulator]]:
        results = []
        for sim in self.simulations:
            result = sim.run(required_generations)
            results.append(sim)
        return results
