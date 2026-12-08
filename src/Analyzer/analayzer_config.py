
from dataclasses import dataclass

@dataclass (frozen=True,slots=True)
class AnalyzerConfig:
    """
    Configuration class for the Analyzer module.
    This class holds various settings and parameters that control the behavior of the Analyzer.
    """
    COLUMNS = (
        "Molecule ID",
        "Strand ID",
        "Parent Strand ID",
        "Origin Strand ID",
        "generation",
        "number of mutations",
        "different bases",
        "different amino acids",
        "protein",
        "sequence",
        "mutations"
    )
