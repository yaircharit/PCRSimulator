from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.figure import Figure

from .plotter import Plotter


class AADifferencesPlotter(Plotter):
    def plot(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Figure:
        distribution = (
            df.groupby("different amino acids")["Strand ID"]
            .nunique()
            .sort_index()
        )

        fig, ax = plt.subplots(figsize=(10, 6))
        bars = ax.bar(distribution.index, distribution.values)
        ax.bar_label(bars)
        ax.set_xlabel("Number of amino acid differences")
        ax.set_ylabel("Number of strands")
        ax.set_title(
            f"Amino Acid Differences - Generation {df['generation'].iloc[-1]}, "
            f"{df['Strand ID'].nunique()} strands, "
            f"Strands Length: {len(df['sequence'].iloc[-1])}"
        )

        stats = (
            f"Mean: {df['different amino acids'].mean():.2f}\n"
            f"Median: {df['different amino acids'].median():.2f}"
        )
        fig.text(0.05, 0.02, stats, ha="left", va="bottom")
        ax.grid(axis="x", alpha=0.3)
        fig.tight_layout(rect=(0, 0.08, 1, 1))

        fig.savefig(self.resolve_save_path(save_path, "_AADist.png", filename))
        plt.close(fig)
        return fig

    def to_json(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Path:
        distribution = (
            df.groupby("different amino acids")["Strand ID"]
            .nunique()
            .sort_index()
        )
        data = {
            "max_amino_acid_differences": int(distribution.index[-1]),
            "strand_counts": [int(value) for value in distribution.values],
            "mean": float(df["different amino acids"].mean()),
            "median": float(df["different amino acids"].median()),
        }
        return self.save_json(data, save_path, "_AADist.json", filename)
