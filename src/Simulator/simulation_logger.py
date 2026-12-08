import csv
import json
from pathlib import Path
from typing import Iterable
from datetime import datetime

from src.Sequence.mutation import Mutation
from src.Sequence import DNASequence
from .output_config import OutputConfig


class SimulationLogger:
	"""Export DNASequence strands to CSV files, one file per generation."""

	timestamp_format = "%Y%m%d_%H%M%S"
	timestamp: str

	def __init__(self, output_dir: str | Path = OutputConfig.OUTPUT_DIR) -> None:
		self.timestamp = datetime.now().strftime(self.timestamp_format)
		self.output_dir = Path(output_dir) / self.timestamp

	def log_sequence(self, sequence: DNASequence, filename: str | None = None) -> Path:
		"""Append both strands of a single DNASequence to its generation CSV."""
		generation = getattr(sequence, "generation", -1)
		path = self.output_dir / (filename or f"{self.timestamp}_generation_{generation}.csv")
		return self._write((sequence,), path, append=True)

	def log_generation(
		self,
		sequences: Iterable[DNASequence],
		generation: int | None = None,
		filename: str | None = None,
	) -> Path:
		"""Write a generation of DNASequence objects to its own CSV."""
		sequences = tuple(sequences)
		if generation is None:
			generation = getattr(sequences[0], "generation", -1) if sequences else -1
		path = self.output_dir / 'generations' / (filename or f"{self.timestamp}_generation_{generation}.csv")
		return self._write(sequences, path, append=False)


	def _write(self, sequences: Iterable[DNASequence], path: Path, append: bool) -> Path:
		path.parent.mkdir(parents=True, exist_ok=True)
		write_header = not append or not path.exists() or path.stat().st_size == 0
		mode = "a" if append else "w"

		with path.open(mode, newline="", encoding="utf-8") as csv_file:
			writer = csv.DictWriter(csv_file, fieldnames=OutputConfig.COLUMNS)
			if write_header:
				writer.writeheader()

			for sequence in sequences:
				for strand in (sequence.strand_a, sequence.strand_b):
					mutations = list(getattr(strand, "mutations", ()) or ())
					parent = self._parent_strand(strand)

					writer.writerow({
						"Molecule ID": getattr(sequence, "id", ""),
						"Strand ID": getattr(strand, "id", ""),
						"Parent Strand ID": getattr(parent, "id", "-"),
						"generation": getattr(strand, "generation", strand.generation),
						"Origin Strand ID": getattr(strand, "root_index", "-"),
						"mutations": Mutation.to_string(mutations),
					})
		return path

	@staticmethod
	def _parent_strand(strand):
		for attribute in ("parent_strand", "template_strand", "parent", "template"):
			parent = getattr(strand, attribute, None)
			if parent is not None and hasattr(parent, "id"):
				return parent
		return None

	def log_simulation_config(self, seed, initial_sequence, generations, number_of_mutations_per_strand, mutation_distribution) -> Path:
		
		path = self.output_dir / f"{self.timestamp}_simulation_config.json"
		path.parent.mkdir(parents=True, exist_ok=True)

		config = {
			"seed": seed,
			"initial_sequence": initial_sequence,
			"generations": generations,
			"number_of_mutations_per_strand": number_of_mutations_per_strand,
			"mutation_distribution": mutation_distribution,
			}

		with path.open("w", newline="", encoding="utf-8") as config_file:
			json.dump(config, config_file, indent=4)

