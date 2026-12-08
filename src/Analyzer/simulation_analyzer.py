import csv
import json
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from src.Analyzer.analayzer_strand import AnalyzerStrand
from src.Analyzer.analayzer_config import AnalyzerConfig
from src.Sequence.dna_origin import DNAOrigin
from src.Sequence.mutation import Mutation

class SimulationAnalyzer:
    """Analyze the final generation of a DNA simulation."""

    def __init__(self, simulation_dir: str | Path):
        self.simulation_dir = Path(simulation_dir)
        self.generations_dir = self.simulation_dir / "generations"
        self.output_dir = self.simulation_dir

    def analyze(self):
        path = self.output_dir / 'strands.csv'
        if not path.exists():
            self.analyze_raw_data()
        self.plot_aa_differences()


    def load_generation(self, generation: int = -1) -> pd.DataFrame:
        """Load the CSV belonging to a specific generation."""

        files = list(self.generations_dir.glob("*generation_*.csv"))

        if not files:
            raise FileNotFoundError("No generation CSV files found.")

        file = max(
            files,
            key=lambda p: int(p.stem.split("_")[generation])
        )

        return pd.read_csv(file)

    def load_config(self) -> dict:
        """Load the simulation configuration from the config CSV."""

        config_file = next(self.simulation_dir.glob("*simulation_config.json"),None)

        if not config_file or not config_file.exists():
            raise FileNotFoundError("Simulation config JSON not found.")

        with open(config_file, mode="r", newline="") as f:
            return json.load(f)

    def analyze_raw_data(self) -> None:
        """Run all analysis procedures."""

        config = self.load_config()
        df = self.load_generation()

        initial_sequence = config.get("initial_sequence", "")
        origin = DNAOrigin.from_sequence(initial_sequence)

        path = self.output_dir / "strands.csv"

        with path.open(mode="w", newline="") as file:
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

                writer.writerow({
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
                })

    def load_data(self) -> pd.DataFrame:
        path = self.output_dir / 'strands.csv'
        if not path or not path.exists():
            raise FileNotFoundError("Extended data file was not found.")

        return pd.read_csv(path)
    

    def plot_aa_differences(self) -> None:
        """Plot sequence count grouped by amino acid differences."""

        df = self.load_data()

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

        plt.savefig(self.simulation_dir / "aa_differences_last_generation.png")




if __name__ == "__main__":
    path_to_simulation_output = input("Enter the path to the simulation output directory: ")
    analyzer = SimulationAnalyzer(path_to_simulation_output)
    analyzer.analyze()