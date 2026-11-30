
import time
import tracemalloc
from random import Random

from Sequence.dna_sequence import DNASequence


def test_replication_performance():
    sequence = "ATGTATCGCTAA"*100

    generations = 20
    mutations_number = 1

    seed = Random(42)
    population = [DNASequence.from_sequence(sequence)]

    tracemalloc.start()

    print("\n")
    print("=" * 90)
    print(f"DNA REPLICATION PERFORMANCE - SEQUENCE LENGTH: {len(sequence)}")
    print("=" * 90)
    print(
        f"{'Generation':<12}"
        f"{'Molecules':<15}"
        f"{'Time (s)':<15}"
        f"{'Current MB':<15}"
        f"{'Peak MB':<15}"
        f"{'KB per sequence':<15}"
    )
    print("-" * 90)

    previous_time = time.perf_counter()

    try:
        for generation in range(generations + 1):

            if generation > 0:
                next_population = []

                for molecule in population:
                    daughters = molecule.replicate(
                        seed=seed,
                        mutations_number=mutations_number,
                    )
                    next_population.extend(daughters)

                population = next_population

            elapsed = time.perf_counter() - previous_time
            previous_time = time.perf_counter()

            current_memory, peak_memory = tracemalloc.get_traced_memory()

            print(
                f"{generation:<12}"
                f"{len(population):<15}"
                f"{elapsed:<15.4f}"
                f"{current_memory / 1024**2:<15.2f}"
                f"{peak_memory / 1024**2:<15.2f}"
                f"{current_memory / 1024 / len(population):<15.4f}"
            )

            # Basic correctness check alongside the benchmark.
            assert len(population) == 2 ** generation

    finally:
        tracemalloc.stop()

    print("=" * 90)
    print("Benchmark completed.")
