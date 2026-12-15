from Simulator.simulation_config import SimulationConfig
from Simulator.simulation_manager import SimulationManager


def run_dna_sequence() -> None:
    manager = SimulationManager()
    manager.run(SimulationConfig())


if __name__ == "__main__":
    run_dna_sequence()
