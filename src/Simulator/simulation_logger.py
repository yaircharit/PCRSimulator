import csv
import json
from pathlib import Path
from typing import Iterable
from datetime import datetime

from src.Simulator.pcr_simulator import PCRSimulator
from src.Sequence.mutation import Mutation
from src.Sequence import DNASequence
from .output_config import OutputConfig


class SimulationLogger:
	"""Export DNASequence strands to CSV files, one file per generation."""

	def __init__(self,path: str | Path) -> None:
		self.output_path = OutputConfig.OUTPUT_DIR / path


	def log_population(self, simulator: PCRSimulator):

		self.log_simulation_config(simulator)# HAS TO BE HERE. CSV CONTAINS ONLY MUTATIONS RAW DATA    \/

		return self._write(simulator, append=False)


	def _write(self, sim: PCRSimulator, append: bool) -> Path:

		path = self._get_path(sim, '_RAW.csv')
		
		path.parent.mkdir(parents=True, exist_ok=True)
		write_header = not append or not path.exists() or path.stat().st_size == 0
		mode = "a" if append else "w"

		with path.open(mode, newline="", encoding="utf-8") as csv_file:
			writer = csv.DictWriter(csv_file, fieldnames=OutputConfig.COLUMNS)
			if write_header:
				writer.writeheader()

			for sequence in sim.population:
				for strand in (sequence.strand_a, sequence.strand_b):
					mutations = list(getattr(strand, "mutations", ()) or ())

					writer.writerow({
						"Molecule ID": getattr(sequence, "id", ""),
						"Strand ID": getattr(strand, "id", ""),
						"Parent Strand ID": getattr(strand.parent, "id", "-"),
						"generation": getattr(strand, "generation", strand.generation),
						"Origin Strand ID": getattr(strand, "root_index", "-"),
						"mutations": Mutation.to_string(mutations),
					})
		return path

	def log_simulation_config(self, sim: PCRSimulator) -> Path:

		sim_config = sim.simulation_config
		path = self._get_path(sim,'_simulation_config.json')
		path.parent.mkdir(parents=True, exist_ok=True)

		with path.open("w", newline="", encoding="utf-8") as config_file:
			json.dump(sim_config, config_file,default=lambda o: o.__dict__, indent=4)

	def _get_path(self, sim: PCRSimulator, profix: str =''):
		return self.output_path / f'{self.get_relative_path(sim)}{profix}'

	@staticmethod
	def get_relative_path(sim: PCRSimulator) -> Path:
		seq_id = sim.simulation_config.sequence_id
		return f'{seq_id}/{seq_id}_{sim.simulation_config.seed}/{seq_id}_{sim.simulation_config.seed}_{sim.generation}'