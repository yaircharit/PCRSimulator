import csv
import json
from pathlib import Path
import pandas as pd

from Simulator import SimulationConfig
from .analyzer_strand import AnalyzerStrand
from .analyzer_config import COLUMNS
from Sequence.dna_origin import DNAOrigin
from Sequence.mutation import Mutation
from .Plotters import (
    AADiffToMutationsPlotter,
    AADifferencesPlotter,
    StrandCompositionPlotter,
)




class SimulationAnalyzer:
    """Analyze the final generation of a DNA simulation."""

    def __init__(self, path: Path):
        self.load_csv(path) # Should load analyzed csv path aswell

    @property
    def clean_path(self) -> Path:
        return self._parent_dir / self._file_name

    @property
    def config_path(self) -> Path:
        return Path(f'{self.clean_path}_simulation_config.json')

    @property
    def RAW_path(self) -> Path:
        return Path(f'{self.clean_path}_RAW.csv')

    @property
    def analyzed_path(self) -> Path:
        return Path(f'{self.clean_path}.csv')

    
    def analyze(self):

        if self._path.name.find('_RAW.csv') != -1:
            self._df = self.analyze_raw_data()

        plotters = [
            AADifferencesPlotter(),
            StrandCompositionPlotter(0),
            StrandCompositionPlotter(1),
            AADiffToMutationsPlotter(),
        ]
        for plotter in plotters:
            plotter.plot(self._df, self.clean_path)
            plotter.to_json(self._df, self.clean_path)
        

    def load_csv(self, path) -> None:
        """Load the CSV belonging to a specific generation."""
        self._path = path
        self._file_name = path.name.replace('_RAW','').replace('.csv','')
        self._parent_dir = path.parent

        self._df = self._load_data(path)

    def load_config(self) -> None:
        """Load the simulation configuration from the config CSV."""

        path = self.config_path

        if not path or not path.exists():
            raise FileNotFoundError(f"Simulation config JSON not found. {path}")

        with open(path, mode="r", newline="") as f:
            self._config = SimulationConfig(**json.load(f))

    def analyze_raw_data(self) -> pd.DataFrame:
        """Run all analysis procedures. 
        path is the absolute path of a RAW csv file with simulation config in the same folder.
        """
        self.load_config()

        initial_sequence = self._config.initial_sequence
        self.origin = DNAOrigin(initial_sequence)

        with self.analyzed_path.open(mode="w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=COLUMNS)

            writer.writeheader()
            
            for index, row in self._df.iterrows():
                mutations_text = row["mutations"].split(";") if pd.notna(row["mutations"]) else []
                mutations = [Mutation.from_string(mutation) for mutation in mutations_text]
                strand = AnalyzerStrand(id=row["Strand ID"],
                                        root_sequence=self.origin[row['Origin Strand ID']],
                                        generation=row["generation"], 
                                        mutations=tuple(mutations)
                                        )                
                row_obj = {
                    "Molecule ID": row["Molecule ID"],
                    "Strand ID": strand.id,
                    "Parent Strand ID": row["Parent Strand ID"] if pd.notna(row["Parent Strand ID"]) else None,
                    "Origin Strand ID": row['Origin Strand ID'],
                    "generation": strand.generation,
                    "number of mutations": len(strand.mutations),
                    "different bases": len(strand.get_bases_differences()),
                    "different amino acids": len(strand.get_amino_acids_differences()),
                    "protein": strand.protein,
                    "sequence": strand.sequence,
                    "mutations": Mutation.to_string(strand.mutations)
                }
                row_obj.update(strand.get_amino_acids_precentages())
                
                writer.writerow(row_obj)
        return self._load_data(self.analyzed_path)

    def _load_data(self, path: Path) -> pd.DataFrame:

        if not path or not path.exists():
            raise FileNotFoundError("Extended data file was not found.")

        return pd.read_csv(path)
    

if __name__ == "__main__":
    path_to_simulation_output = input("Enter the path to the simulation output directory: ")
    analyzer = SimulationAnalyzer()
    analyzer.analyze(path_to_simulation_output)