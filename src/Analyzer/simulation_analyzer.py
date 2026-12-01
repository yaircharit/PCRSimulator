
import csv
from os import read
from pathlib import Path

import pandas as pd


class SimulationAnalyzer:
    """Analyze DNA simulation output."""

    def __init__(self, simulation_dir: str | Path):
        self.simulation_dir = Path(simulation_dir)
        self.generations_dir = self.simulation_dir / "generations"
        self.output_dir = self.simulation_dir / "analysis"

        self.output_dir.mkdir(parents=True, exist_ok=True)

    def analyze(self) -> None:
        """Run all analysis procedures."""

        generation_stats = self.analyze_generations()
        generation_stats.to_csv(
            self.output_dir / "generation_statistics.csv",
            index=False,
        )

    def analyze_generations(self) -> pd.DataFrame:
        """Calculate population statistics for each generation."""

        results = []

        for file in sorted(
            self.generations_dir.glob("*generation_*.csv"),
            key=lambda p: int(p.stem.split("_")[-1]),
        ):
            df = pd.read_csv(file)

            results.append({
                "generation": int(file.stem.split("_")[-1]),
                "molecule_count": df["Molecule ID"].nunique(),
                "strand_count": df["Strand ID"].nunique(),
                "average_mutations": df["number of mutations"].mean(),
                "average_different_bases": df["different bases"].mean(),
                "average_different_amino_acids":
                    df["different amino acids"].mean(),
                "unchanged_protein_percentage":
                    (df["different amino acids"] == 0).mean() * 100,
            })

        return pd.DataFrame(results)

    
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


class SimulationAnalyzer:
    """Analyze the final generation of a DNA simulation."""

    def __init__(self, simulation_dir: str | Path):
        self.simulation_dir = Path(simulation_dir)
        self.generations_dir = self.simulation_dir / "generations"
        self.output_dir = self.simulation_dir / "analysis"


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

    def analyze(self) -> None:
        """Run all analysis procedures."""
        self.plot_aa_differences()

    def plot_aa_differences(self) -> None:
        """Plot sequence count grouped by amino acid differences."""

        df = self.load_generation()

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
        plt.title(f"Amino Acid Differences - Generation {df['generation'].iloc[-1]}, {df['Strand ID'].nunique()} strands, Strands Length: {len(df['Sequence'].iloc[0])}")
        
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