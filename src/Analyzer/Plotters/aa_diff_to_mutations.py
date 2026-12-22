from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.figure import Figure

from .plotter import Plotter


class AADiffToMutationsPlotter(Plotter):
    def plot(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Figure:
        heatmap, mutation_values, aa_difference_values = self._heatmap(df)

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

        ax.set_xticks(
            [index - 0.5 for index in range(len(mutation_values) + 1)],
            minor=True,
        )
        ax.set_yticks(
            [index - 0.5 for index in range(len(aa_difference_values) + 1)],
            minor=True,
        )
        ax.grid(which="minor", color="white", linewidth=0.6)
        ax.tick_params(which="minor", bottom=False, left=False)

        for row_index, row in enumerate(counts):
            for column_index, value in enumerate(row):
                if value == 0:
                    continue
                red, green, blue, _ = cmap(image.norm(value))
                text_color = (
                    "white"
                    if 0.299 * red + 0.587 * green + 0.114 * blue < 0.5
                    else "black"
                )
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

        fig.colorbar(image, ax=ax, label="Number of strands")
        fig.tight_layout()
        fig.savefig(
            self.resolve_save_path(
                save_path,
                "_AADiffToMutations.png",
                filename,
            )
        )
        plt.close(fig)
        return fig

    def to_json(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Path:
        heatmap, mutation_values, aa_difference_values = self._heatmap(df)
        data = {
            "max_mutations": mutation_values[-1],
            "max_amino_acid_differences": aa_difference_values[-1],
            "counts": [
                [int(value) for value in row]
                for row in heatmap.to_numpy()
            ],
        }
        return self.save_json(
            data,
            save_path,
            "_AADiffToMutations.json",
            filename,
        )

    def _heatmap(self, df: pd.DataFrame):
        heatmap = (
            df.groupby(["number of mutations", "different amino acids"])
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
        return heatmap, mutation_values, aa_difference_values
