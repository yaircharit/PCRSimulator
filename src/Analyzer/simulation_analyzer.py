from collections import Counter
import csv
from itertools import count
import json
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

from Sequence.codons import AMINO_ACIDS
from Simulator import SimulationConfig
from .analyzer_strand import AnalyzerStrand
from .analyzer_config import AMINO_ACID_COLORS, COLUMNS
from Sequence.dna_origin import DNAOrigin
from Sequence.mutation import Mutation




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

        self.plot_aa_differences() # TODO: make it modular! easily create and add plots somehow.
        
        self.plot_strand_composition(0)
        self.plot_strand_composition(1)

        self.plot_AADiff_to_mutations()
        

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
    

    def plot_aa_differences(self) -> None:
        """Plot sequence count grouped by amino acid differences."""

        # Group sequences by amino acid differences
        distribution = (
            self._df.groupby("different amino acids")["Strand ID"]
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
        plt.title(f"Amino Acid Differences - Generation {self._df['generation'].iloc[-1]}, {self._df['Strand ID'].nunique()} strands, Strands Length: {len(self._df['sequence'].iloc[-1])}")
        
        stats = (
            f"Mean: {self._df['different amino acids'].mean():.2f}\n"
            f"Median: {self._df['different amino acids'].median():.2f}"
        )

        fig = plt.gcf()
        fig.text(
            0.05,
            0.02,
            stats,
            ha="left",
            va="bottom",
        )
        plt.tight_layout(rect=(0, 0.08, 1, 1))
        plt.grid(axis="x", alpha=0.3)
        plt.tight_layout()

        plt.savefig(f'{self.clean_path}_AADist.png')
        #TODO: Save data as readable data (json?)

        
        plt.close()

    
    def plot_strand_composition(self,strand_id: int):

        protein = self._df.loc[self._df['Strand ID'] == strand_id, 'protein'].iloc[0]
        counts = Counter(protein)
        res = { AMINO_ACIDS[key]: value for key,value in counts.items() }
        res = dict(sorted(res.items()))

        fig, (table_ax,pie_ax) = plt.subplots(
            1, 2,
            # figsize=(12, 8),
            # gridspec_kw={"width_ratios": [1,2]}
        )

        total = sum(res.values())
        pie_ax.pie(
            res.values(),
            labels=res.keys(),
            autopct=lambda percentage: f"{round(percentage * total / 100):g}",
            colors=[AMINO_ACID_COLORS[aa] for aa in res.keys()] 
        )
        pie_ax.set_title("Amino Acid Composition") #TODO: make titles better
        pie_ax.axis("equal")

        table_rows = [
            [ aa, res.get(aa,0), f"{res.get(aa,0) / total:.1%}"]
            for aa in AMINO_ACIDS.values()
        ]
        table_ax.axis("off")
        # table_ax.set_title("Composition")
        table_ax.table(
            cellText=table_rows,
            colLabels=["Amino Acid", "Count", "Percent"],
            colWidths=[0.45, 0.25, 0.30],
            loc="center"
        )

        fig.tight_layout()
        fig.savefig(f'{self.clean_path}_Comp{strand_id}.png') #TODO: save in parent folder?
        #TODO: Save data as readable data (json?)
        
        plt.close(fig)

    def plot_AADiff_to_mutations(self):
        heatmap = (
            self._df.groupby(["number of mutations", "different amino acids"])
            .size()
            .unstack(fill_value=0)
            .T
            .fillna(0)
        )

        mutation_values = sorted(heatmap.columns)
        aa_difference_values = sorted(heatmap.index)
        heatmap = heatmap.reindex(
            index=aa_difference_values,
            columns=mutation_values,
            fill_value=0,
        )

        fig, ax = plt.subplots(figsize=(12, 7))
        counts = heatmap.to_numpy()
        cmap = plt.get_cmap("viridis").copy()
        cmap.set_under("lightgray")
        positive_max = max(counts.max(initial=0), 1)
        image = ax.imshow(
            counts,
            origin="lower",
            cmap=cmap,
            norm=plt.Normalize(vmin=0.5, vmax=positive_max),
            aspect="equal",
        )

        ax.set_xticks(range(len(mutation_values)), labels=mutation_values)
        ax.set_yticks(range(len(aa_difference_values)), labels=aa_difference_values)
        ax.set_xlabel("Number of mutations")
        ax.set_ylabel("Number of amino acid differences")
        ax.set_title("Amino Acid Differences vs. Mutations Number")

        ax.set_xticks([index - 0.5 for index in range(len(mutation_values) + 1)], minor=True)
        ax.set_yticks([index - 0.5 for index in range(len(aa_difference_values) + 1)], minor=True)
        ax.grid(which="minor", color="white", linewidth=0.6)
        ax.tick_params(which="minor", bottom=False, left=False)
        total = 0
        for row_index, row in enumerate(counts):
            for column_index, value in enumerate(row):
                if value == 0:
                    continue
                red, green, blue, _ = cmap(image.norm(value))
                text_color = "white" if 0.299 * red + 0.587 * green + 0.114 * blue < 0.5 else "black"
                ax.text(
                    column_index,
                    row_index,
                    f"{int(value)}",
                    ha="center",
                    va="center",
                    color=text_color,
                    fontsize=7,
                    clip_on=True,
                )
                total += int(value)

        fig.colorbar(image, ax=ax, label="Number of strands")
        fig.tight_layout()
        fig.savefig(f'{self.clean_path}_AADiffToMutations.png')
        plt.close(fig)



if __name__ == "__main__":
    path_to_simulation_output = input("Enter the path to the simulation output directory: ")
    analyzer = SimulationAnalyzer()
    analyzer.analyze(path_to_simulation_output)