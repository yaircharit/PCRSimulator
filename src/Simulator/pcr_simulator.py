from __future__ import annotations

from pathlib import Path
from random import Random

from src.Analyzer import SimulationAnalyzer
from src.Sequence import DNASequence

from .simulation_logger import SimulationLogger


class PCRSimulator:
	"""Manage a DNA population and replicate it one generation at a time."""

	mutations_per_strand: int # Number of mutations to introduce per strand during replication

	_random: Random # Random number generator for reproducibility
	history: list[list[DNASequence]] # history of DNA populations, one list per generation
	
	logger: SimulationLogger # Logger for simulation events
	analyzer: SimulationAnalyzer # Placeholder for future analysis functionality
	
	def __init__(
		self,
		initial_sequence: str, # Can represent either the sequence itself or the desired length of the randomly generated sequence
		mutations_per_strand: int = 1,
		rng: Random | None = None,

	) -> None:
		# TODO: add validations for initial_sequence length
		
		self._random = rng if rng is not None else Random()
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
				rng=self._random,
				mutations_number=self.mutations_per_strand,
			)
			next_generation.extend((daughter_a, daughter_b))

		self.history.append(next_generation)
		return next_generation

	def run(self, required_generations: int = 12) -> list[list[DNASequence]]:
		"""Run until the configured generation count is reached."""

		if not isinstance(required_generations, int) or required_generations < 0:
			raise ValueError("required_generations must be a non-negative integer")

		self.log_population()

		for i in range(required_generations):
			self.step()
			self.log_population()

		self.analyzer.analyze()

		return self.history

	def log_population(self) -> Path:
		return self.logger.log_generation(self.population,self.generation)