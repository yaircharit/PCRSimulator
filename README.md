# DNA Replication and Mutation Simulator

A Python-based simulation of DNA replication, strand inheritance, and mutation accumulation across successive generations.

The project models DNA as double-stranded molecules that replicate semiconservatively. Each parental strand serves as a template for a newly synthesized complementary strand. Mutations can be introduced during synthesis, and their history is tracked throughout subsequent generations.

## Overview

The simulator currently supports:

- Creating an initial double-stranded DNA sequence.
- Semiconservative DNA replication.
- Tracking individual DNA strands and their ancestry.
- Introducing mutations during strand synthesis.
- Reconstructing sequences from their original strands and inherited mutations.
- Tracking mutation history across changes in strand orientation.
- Simulating populations of DNA molecules across multiple generations.
- Reproducible simulations using Python's random number generator.

## Project Structure

```text
PCRSimulator/
│
├── src/
│   ├── Analyzer/
│   │   ├── __init__.py
│   │   └── ...
│   ├── Sequence/
│   │   ├── __init__.py
│   │   └── ...
│   └── Simulator/
│       ├── __init__.py
│       └── ...
│
├── tests/
│   ├── conftest.py
│   └── ...
│
├── pyproject.toml
├── main.py
└── README.md
```

Install the project in editable mode for local use with `python -m pip install -e .`.
Imports use the top-level packages, for example `from Sequence import DNASequence`,
`from Simulator import OutputConfig`, and `from Analyzer import SimulationAnalyzer`.

### Core Components

| Module | Responsibility |
|---|---|
| `dna_sequence.py` | Represents a double-stranded DNA molecule and handles replication. |
| `dna_strand.py` | Represents an individual DNA strand, its ancestry, sequence, and mutation history. |
| `dna_origin.py` | Stores the original pair of complementary DNA sequences. |
| `mutation.py` | Defines an individual nucleotide substitution. |
| `nucleotides.py` | Defines nucleotide complements and possible substitution bases. |

### Object Relationships

**DNASequence**

Represents a double-stranded DNA molecule.

Each molecule contains two `DNAStrand` instances and has its own generation number.

**DNAStrand**

Represents an individual physical DNA strand.

Each strand maintains:
- A reference to its original `DNAOrigin`.
- Its root strand index.
- Its synthesis generation.
- A reference to its parent strand, if it was synthesized.
- The mutations introduced during its own synthesis.

The complete sequence and inherited mutation history are reconstructed from the original strand and its ancestry.

**DNAOrigin**

Stores the two original complementary sequences. Descendant strands share a reference to this object rather than storing independent copies of the original sequences.

**Mutation**

Represents a single nucleotide substitution:

- `position`: Zero-based nucleotide position.
- `old_base`: Original nucleotide at that position.
- `new_base`: Replacement nucleotide.

---

## Replication Model

The simulator uses semiconservative replication.

Each parental DNA strand acts as a template for a newly synthesized complementary strand.

For example:

```text
Initial DNA:

Strand A: ATG TAT CGC TAA
Strand B: TAC ATA GCG ATT
```

After one replication event:

```text
Daughter 1:

Parental strand A
New complementary strand B'

Daughter 2:

Parental strand B
New complementary strand A'
```

The original strands are retained unchanged. Only newly synthesized strands can acquire new synthesis errors.

Each daughter molecule therefore contains:
- One parental strand.
- One newly synthesized strand.

This process continues independently for every molecule in the population.

## Mutation Model

Mutations are currently modeled as nucleotide substitutions introduced during DNA synthesis.

The `synthesize()` method:

1. Generates the complementary sequence of the parental template.
2. Identifies eligible mutation positions.
3. Randomly selects the requested number of distinct positions.
4. Replaces each selected nucleotide with a different nucleotide.
5. Records each substitution as a `Mutation` object.

### Current assumptions

- Mutations are substitutions only.
- Each newly synthesized strand receives a specified number of mutations.
- Mutation positions are selected uniformly from eligible positions.
- The first and last codons are excluded from mutation.
- Each selected position can receive at most one new mutation during a single synthesis event.
- All three alternative nucleotides currently have equal selection probability.
- Mutations are independently generated for the two daughter lineages.

The current model does not yet implement:
- Transition/transversion probability differences.
- Sequence-context-dependent mutation rates.
- CpG-associated mutation biases.
- Insertions or deletions.
- DNA proofreading or mismatch repair.
- Natural selection or differential replication fitness.

These are potential extensions rather than assumptions about real biological mutation processes.

## Mutation History and Sequence Reconstruction

An important design decision is that each strand stores only the mutations introduced during its own synthesis.

The complete mutation history is reconstructed by traversing its ancestral lineage.

Because each synthesis event creates a complementary strand, the orientation of inherited mutations alternates between generations.

For example:

```text
Original orientation:

Position 3: A -> C

Complementary orientation:

Position 3: T -> G
```

Both mutations describe the same underlying substitution viewed from opposite strands.

The implementation distinguishes between:

- `_mutations`: Mutations introduced during the strand's own synthesis.
- `mutations`: The complete inherited mutation history, expressed in the current strand's orientation.

The actual sequence is reconstructed by applying the inherited mutation history to the appropriate original root sequence.

This avoids storing a complete independent sequence and mutation history in every descendant strand.

---

## Running the Simulation

The simulation can be initialized using `DNASequence.from_sequence()`.

Example:

```python
from random import Random

from Sequence.dna_sequence import DNASequence


# Create the initial DNA molecule.
dna = DNASequence.from_sequence("ATGTATCGCTAA")

# Initialize a reproducible random generator.
seed = Random(42)

# Create the initial population.
population = [dna]

# Simulate five generations.
for generation in range(5):

    next_population = []

    for molecule in population:
        daughters = molecule.replicate(
            seed=seed,
            mutations_number=1,
        )

        next_population.extend(daughters)

    population = next_population

    print(f"Generation {generation + 1}: {len(population)} molecules")
```

The expected population size doubles with each generation:

| Generation | DNA molecules |
|---:|---:|
| 0 | 1 |
| 1 | 2 |
| 2 | 4 |
| 3 | 8 |
| 4 | 16 |
| 5 | 32 |

`mutations_number` specifies the number of new mutations introduced into each newly synthesized strand, not the total number of mutations in a molecule's history.

Using the same random seed and the same simulation parameters produces reproducible results.

---

## Testing

The project uses `pytest` for automated testing.

Install pytest:

```bash
python -m pip install pytest
```

Run the complete test suite from the project root:

```bash
python -m pytest
```

Run with verbose output:

```bash
python -m pytest -v
```

Run a specific test module:

```bash
python -m pytest tests/test_dna_strand.py -v
```

The tests cover:

- DNA strand and duplex construction.
- Input validation.
- Semiconservative replication.
- Strand ancestry and lineage identity.
- Mutation generation and validation.
- Mutation inheritance and orientation changes.
- Sequence reconstruction.
- Reproducibility.
- Population growth across generations.

---

## Future Development

Potential directions for extending the simulator include:

1. **Biologically informed mutation models**
   - Nucleotide-specific mutation probabilities.
   - Transition/transversion matrices.
   - Sequence-context-dependent mutation rates.
   - CpG mutation bias.

2. **Evolutionary analysis**
   - Mutation accumulation across generations.
   - Synonymous and nonsynonymous substitutions.
   - Codon and amino acid sequence analysis.
   - Comparing mutation susceptibility between different DNA sequences.

3. **Population-level simulation**
   - Multiple initial DNA sequences.
   - Larger populations and multiple independent replicates.
   - Population-level statistics and data export.

4. **Experimental comparison**
   - Comparing simulated mutation patterns with in-vitro DNA replication experiments.
   - Estimating the number of experimental samples needed to distinguish between different mutation models.

## Scientific Scope

This project is a computational model of DNA replication and mutation inheritance. Its current implementation deliberately uses simplified assumptions to establish the underlying data structures and replication logic.

The simulation should not be interpreted as a complete model of cellular DNA replication or evolution. In particular, synthesis errors are not yet subjected to proofreading, mismatch repair, selection, or other biological processes that influence observed mutation rates and mutation frequencies.