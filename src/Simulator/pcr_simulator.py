from __future__ import annotations

from datetime import datetime
from pathlib import Path
from random import Random

from src.Simulator.simulation_config import SimulationConfig, get_now_timestamp
from src.Sequence import DNASequence


class PCRSimulator:
	"""Manage a DNA population and replicate it one generation at a time."""

	simulation_config: SimulationConfig
	
	history: list[list[DNASequence]] # history of DNA populations, one list per generation
	_random: Random # Random number generator for reproducibility
	
	def __init__(self, simulation_config: SimulationConfig) -> None:
		
		self.simulation_config = simulation_config

		self._random = Random(self.simulation_config.seed)
		self.history: list[list[DNASequence]] = [[DNASequence.from_sequence(simulation_config.initial_sequence)]]

		self.timestamp = get_now_timestamp()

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
				mutations_number=self.simulation_config.mutations_per_strand,
			)
			next_generation.extend((daughter_a, daughter_b))

		self.history.append(next_generation)
		return next_generation

	def run(self) -> list[list[DNASequence]]:
		"""Run until the configured generation count is reached."""

		for i in range(self.simulation_config.generations):
			self.step() #TODO: add loading bar/precentage
		

		return self.history
