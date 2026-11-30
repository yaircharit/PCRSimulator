# DNA Sequence Test Suite

These tests cover the implementation in the `Sequence` package.

## Layout

```text
PCRSimulator/
├── main.py
├── pyproject.toml
├── Sequence/
│   ├── __init__.py
│   ├── dna_origin.py
│   ├── dna_sequence.py
│   ├── dna_strand.py
│   ├── mutation.py
│   └── nucleotides.py
└── tests/
    ├── conftest.py
    ├── test_dna_origin.py
    ├── test_dna_sequence.py
    ├── test_dna_strand.py
    └── test_mutation.py
```

The tests import the source package as `Sequence`. `conftest.py` provides the
shared `dna` fixture used by the test modules.

## Running the Tests

Install the package and test dependencies from the project root:

```bash
python -m pip install -e ".[test]"
python -m pytest
```

Pytest configuration is defined in `pyproject.toml`; tests are discovered
under the `tests/` directory.

## Coverage

- `test_dna_origin.py`: DNA origin construction and validation.
- `test_mutation.py`: mutation validation and immutability.
- `test_dna_strand.py`: root identity, synthesis, mutation placement,
  ancestry reconstruction, orientation changes, and reversions.
- `test_dna_sequence.py`: initial duplex construction, replication,
  population growth, reproducibility, mismatch behavior, and validation.

The tests distinguish:

- `DNAStrand._mutations`: mutations introduced during that strand's own
  synthesis.
- `DNAStrand.mutations`: the complete inherited mutation history in the
  current strand's orientation.

Some tests inspect `_mutations` because the implementation does not expose a
separate public property for newly introduced mutations.

