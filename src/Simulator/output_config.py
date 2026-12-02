from dataclasses import dataclass
from pathlib import Path

@dataclass(frozen=True, slots=True)
class OutputConfig:
	"""
	Configuration for output settings.
	"""

	OUTPUT_DIR = Path(__file__).parent.parent.parent / "results"

	COLUMNS = (
			"Molecule ID",
			"Strand ID",
			"Parent Strand ID",
			"generation",
			"root index",
			"number of mutations",
			"different bases",
			"different amino acids",
			"Protein Sequence",
			"Sequence",
			"all mutations",
		)

	DEEP_VALIDATION = True  # Set to True to enable deep validation of DNA sequences during simulation