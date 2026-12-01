from __future__ import annotations

from random import Random

from src.Analyzer import SimulationAnalyzer
from src.Sequence import DNASequence

from .simulation_logger import SimulationLogger


class PCRSimulator:
	"""Manage a DNA population and replicate it one generation at a time."""

	generations: int # Number of generations to simulate
	mutations_per_strand: int # Number of mutations to introduce per strand during replication

	_random: Random # Random number generator for reproducibility
	history: list[list[DNASequence]] # history of DNA populations, one list per generation
	
	logger: SimulationLogger # Logger for simulation events
	analyzer: SimulationAnalyzer # Placeholder for future analysis functionality
	
	def __init__(
		self,
		initial_sequence: str, # Can represent either the sequence itself or the desired length of the randomly generated sequence
		generations: int = 10,
		mutations_per_strand: int = 1,
		rng: Random | None = None,

	) -> None:
		# TODO: add validations for initial_sequence length
		
		self._random = rng if rng is not None else Random()
		self.generations = generations
		self.mutations_per_strand = mutations_per_strand

		self.initial_dna = DNASequence.from_sequence(initial_sequence)

		self.history: list[list[DNASequence]] = [[self.initial_dna]]
		self.logger = SimulationLogger()
		self.analyzer = SimulationAnalyzer(self.logger.output_dir)

	@property
	def population(self) -> list[DNASequence]:
		"""The DNA molecules in the current generation."""
		return self.history[-1]

	@property
	def generation(self) -> int:
		return len(self.history) - 1

	def step(self) -> list[DNASequence]:
		"""Replicate each molecule in order and advance by one generation."""
		
		next_generation: list[DNASequence] = []

		for dna in self.population:
			daughter_a, daughter_b = dna.replicate(
				seed=self._random,
				mutations_number=self.mutations_per_strand,
			)
			next_generation.extend((daughter_a, daughter_b))

		self.history.append(next_generation)
		return next_generation

	def run(self) -> list[list[DNASequence]]:
		"""Run until the configured generation count is reached."""

		if not isinstance(self.generations, int) or isinstance(self.generations, bool) or self.generations < 0:
			raise ValueError("generations must be a non-negative integer")

		self.logger.log_generation(self.population)

		for i in range(self.generations):
			self.step()
			self.logger.log_generation(self.population)

		self.analyzer.analyze()

		return self.history
