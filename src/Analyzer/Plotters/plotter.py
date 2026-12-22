from abc import ABC, abstractmethod
import json
from pathlib import Path

import pandas as pd
from matplotlib.figure import Figure


class Plotter(ABC):
    @abstractmethod
    def plot(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Figure:
        """Plot df and save it to save_path."""

    @abstractmethod
    def to_json(
        self,
        df: pd.DataFrame,
        save_path: Path,
        filename: str | None = None,
    ) -> Path:
        """Save plot data as JSON and return the JSON path."""

    def resolve_save_path(
        self,
        save_path: Path,
        default_suffix: str,
        filename: str | None,
    ) -> Path:
        save_path = Path(save_path)
        if filename is not None:
            filename_path = Path(filename)
            if filename_path.is_absolute():
                resolved_path = filename_path
            else:
                resolved_path = save_path.parent / filename_path
        else:
            resolved_path = save_path.parent / f"{save_path.name}{default_suffix}"
        resolved_path.parent.mkdir(parents=True, exist_ok=True)
        return resolved_path

    def save_json(
        self,
        data: dict,
        save_path: Path,
        default_suffix: str,
        filename: str | None,
    ) -> Path:
        json_path = self.resolve_save_path(save_path, default_suffix, filename)
        json_path.parent.mkdir(parents=True, exist_ok=True)
        with json_path.open("w", encoding="utf-8") as file:
            json.dump(data, file, indent=2)
        return json_path
