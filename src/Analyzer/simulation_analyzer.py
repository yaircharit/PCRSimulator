import csv
import json
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from src.Simulator.simulation_config import SimulationConfig
from src.Analyzer.analayzer_strand import AnalyzerStrand
from src.Analyzer.analayzer_config import AnalyzerConfig
from src.Sequence.dna_origin import DNAOrigin
from src.Sequence.mutation import Mutation

class SimulationAnalyzer:
    """Analyze the final generation of a DNA simulation."""

    def __init__(self):
        pass

    def analyze(self, path: Path):

        analyzed_path = path.parent / path.name.replace('_RAW','')
        
        if path.exists() and path.name.find('_RAW.csv') != -1 and not analyzed_path.exists():
            analyzed_path = self.analyze_raw_data(path)

        self.plot_aa_differences(analyzed_path)


    def load_generation(self, path: Path) -> pd.DataFrame:
        """Load the CSV belonging to a specific generation."""

        return pd.read_csv(path)

    def load_config(self,path: Path) -> SimulationConfig:
        """Load the simulation configuration from the config CSV."""

        if not path or not path.exists():
            raise FileNotFoundError(f"Simulation config JSON not found. {path}")

        with open(path, mode="r", newline="") as f:
            return SimulationConfig(**json.load(f))

    def analyze_raw_data(self, path: Path) -> Path:
        """Run all analysis procedures. 
        path is the absolute path of a RAW csv file with simulation config in the same folder.
        """
        
        config_file_path = path.parent / f'{path.name.replace('_RAW.csv','_simulation_config.json')}' 
        config = self.load_config(config_file_path)

        df = self.load_generation(path)

        initial_sequence = config.initial_sequence
        origin = DNAOrigin.from_sequence(initial_sequence)

        output_path = path.parent / f'{path.name.replace('_RAW','')}'

        with output_path.open(mode="w", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=AnalyzerConfig.COLUMNS)

            writer.writeheader()
            
            for index, row in df.iterrows():
                mutations_text = row["mutations"].split(";") if pd.notna(row["mutations"]) else []
                mutations = [Mutation.from_string(mutation) for mutation in mutations_text]
                strand = AnalyzerStrand(id=row["Strand ID"],
                                        root_sequence=origin[row['Origin Strand ID']],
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
        return output_path

    def load_data(self, path: Path) -> pd.DataFrame:

        if not path or not path.exists():
            raise FileNotFoundError("Extended data file was not found.")

        return pd.read_csv(path)
    

    def plot_aa_differences(self, path: Path) -> None:
        """Plot sequence count grouped by amino acid differences."""

        df = self.load_data(path)

        # Group sequences by amino acid differences
        distribution = (
            df.groupby("different amino acids")["Strand ID"]
            .nunique()
            .sort_index()
        )

        plt.figure(figsize=(10, 6))

        bars = plt.bar(
            distribution.index,
            distribution.values,
        )
        plt.bar_label(bars)

        plt.xlabel("Number of amino acid differences")
        plt.ylabel("Number of strands")
        plt.title(f"Amino Acid Differences - Generation {df['generation'].iloc[-1]}, {df['Strand ID'].nunique()} strands, Strands Length: {len(df['sequence'].iloc[-1])}")
        
        stats = (
            f"Mean: {df['different amino acids'].mean():.2f}\n"
            f"Median: {df['different amino acids'].median():.2f}"
        )
        plt.gca().text(0.05, 0.95, stats, transform=plt.gca().transAxes, verticalalignment="top")

        plt.grid(axis="x", alpha=0.3)
        plt.tight_layout()

        plt.savefig(path.parent / path.name.replace('.csv','.png'))




if __name__ == "__main__":
    path_to_simulation_output = input("Enter the path to the simulation output directory: ")
    analyzer = SimulationAnalyzer()
    analyzer.analyze(path_to_simulation_output)