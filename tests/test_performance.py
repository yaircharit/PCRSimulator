
import time
import tracemalloc
from random import Random

import pytest

from src.Sequence import DNASequence
from src.Simulator.output_config import OutputConfig

@pytest.mark.parametrize("sequence_length, generations, mutations_number, seed", [
    (1200, 20, 1, 42),
])
def test_replication_performance(sequence_length: int, generations: int, mutations_number: int, seed: int) -> None:
    OutputConfig.DEEP_VALIDATION = True  # Disable deep validation for performance testing

    rng = Random(seed)  # Use a fixed seed for reproducibility
    population = [DNASequence.generate_random(sequence_length, 
                                              start_codon=False, 
                                              stop_codon=False, 
                                              rng=rng)]  # Start with a single random sequence

    tracemalloc.start()

    print("\n")
    print("=" * 90)
    print(f"DNA REPLICATION PERFORMANCE")
    print(f"SEQUENCE LENGTH: {sequence_length}, GENERATIONS: {generations}, MUTATIONS PER STRAND: {mutations_number}, VALIDATIONS: {OutputConfig.DEEP_VALIDATION}")
    print(f"Seed: {seed}")
    print("=" * 90)
    print(
        f"{'Generation':<12}"
        f"{'Strands':<15}"
        f"{'Time (s)':<15}"
        f"{'Current MB':<15}"
        f"{'Peak MB':<15}"
        f"{'KB per strand':<15}"
    )
    print("-" * 90)

    previous_time = time.perf_counter()

    try:
        for generation in range(generations + 1):

            if generation > 0:
                next_population = []

                for molecule in population:
                    daughters = molecule.replicate(
                        rng=rng,
                        mutations_number=mutations_number,
                    )
                    next_population.extend(daughters)

                population = next_population

            elapsed = time.perf_counter() - previous_time
            previous_time = time.perf_counter()

            current_memory, peak_memory = tracemalloc.get_traced_memory()

            print(
                f"{generation:<12}"
                f"{len(population) * 2:<15}"
                f"{elapsed:<15.4f}"
                f"{current_memory / 1024**2:<15.2f}"
                f"{peak_memory / 1024**2:<15.2f}"
                f"{current_memory / 1024 / (len(population) * 2):<15.4f}"
            )

            # Basic correctness check alongside the benchmark.
            assert len(population) == 2 ** generation

    finally:
        tracemalloc.stop()

    print("=" * 90)
    print("Benchmark completed.")
