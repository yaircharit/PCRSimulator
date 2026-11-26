# DNA Sequence Test Suite

These tests target the implementation in the `Sequence` directory

## Layout

Copy the `tests/` directory and `pytest.ini` into the root of your project:

```text
your-project/
├── Sequence/
│   ├── __init__.py
│   ├── dna_duplex.py
│   ├── dna_sequence.py
│   ├── dna_strand.py
│   ├── mutation.py
│   └── nucleotides.py
├── tests/
│   ├── conftest.py
│   ├── test_dna_duplex.py
│   ├── test_dna_sequence.py
│   ├── test_dna_strand.py
│   └── test_mutation.py
└── pytest.ini
```

The source package is not duplicated in this test bundle. The tests import it as `Sequence`, matching the imports in the uploaded source files.

## Run

Install pytest if needed:

```bash
python -m pip install pytest
```

From the project root:

```bash
python -m pytest
```

## Coverage

- `test_mutation.py`: mutation validation and immutability.
- `test_dna_duplex.py`: root duplex construction and validation.
- `test_dna_strand.py`: root identity, synthesis, mutation validation, deterministic mutation placement, ancestry reconstruction, orientation changes, and reversions.
- `test_dna_sequence.py`: initial molecule construction, semiconservative replication, lineage identity, mismatch behavior, reproducibility, population growth, and input validation.

The tests intentionally distinguish:
- `DNAStrand._mutations`: mutations introduced during that strand's own synthesis.
- `DNAStrand.mutations`: the complete inherited mutation history in the current strand's orientation, as implemented in the uploaded version.

Some tests inspect `_mutations` because the current implementation does not expose a separate public property for newly introduced mutations.

## Test result against the uploaded source

The suite was run against the source files from the uploaded archive:

```text
49 passed
```

This verifies the behaviors covered by these tests; it does not establish that every biological assumption or untested edge case is correct.
