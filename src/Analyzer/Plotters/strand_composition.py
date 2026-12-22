from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.figure import Figure

from Sequence.codons import AMINO_ACIDS
from ..analyzer_config import AMINO_ACID_COLORS
from .plotter import Plotter


class StrandCompositionPlotter(Plotter):
    def __init__(self, strand_id: int) -> None:
        self.strand_id = strand_id

    def plot(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Figure:
        strand = df.loc[df["Strand ID"] == self.strand_id].iloc[0]
        protein = strand["protein"]
        sequence = strand['sequence']
        counts = Counter(protein)
        res = {AMINO_ACIDS[key]: value for key, value in counts.items()}
        res = dict(sorted(res.items()))

        fig, (table_ax, pie_ax) = plt.subplots(1, 2)
        total = sum(res.values())
        pie_ax.pie(
            res.values(),
            labels=res.keys(),
            autopct=lambda percentage: f"{round(percentage * total / 100):g}",
            colors=[AMINO_ACID_COLORS[aa] for aa in res.keys()],
        )
        pie_ax.set_title("Amino Acid Composition")
        pie_ax.axis("equal")

        table_rows = [
            [aa, res.get(aa, 0), f"{res.get(aa, 0) / total:.1%}"]
            for aa in AMINO_ACIDS.values()
        ]
        table_ax.axis("off")
        table_ax.table(
            cellText=table_rows,
            colLabels=["Amino Acid", "Count", "Percent"],
            colWidths=[0.45, 0.25, 0.30],
            loc="center",
        )

        fig.tight_layout()
        fig.savefig(
            self.resolve_save_path(
                save_path,
                f"_Comp{self.strand_id}.png",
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
        strand = df.loc[df["Strand ID"] == self.strand_id].iloc[0]
        protein = strand["protein"]
        sequence = strand['sequence']
        # protein = df.loc[df["Strand ID"] == self.strand_id, "protein"].iloc[0]
        counts = Counter(protein)
        res = {AMINO_ACIDS[key]: value for key, value in counts.items()}
        total = sum(res.values())
        data = {
            "strand_id": int(self.strand_id),
            "sequence": sequence,
            "protein": protein,
            "amino_acids": [
                {
                    "amino_acid": amino_acid,
                    "count": int(res.get(amino_acid, 0)),
                    "percentage": float(res.get(amino_acid, 0) / total),
                }
                for amino_acid in AMINO_ACIDS.values()
            ],
        }
        return self.save_json(
            data,
            save_path,
            f"_Comp{self.strand_id}.json",
            filename,
        )
