from src.Simulator.simulation_config import SimulationConfig
from src.Simulator.simulations_manager import SimulationManager


if __name__ == "__main__":
    manager = SimulationManager()
    manager.run(SimulationConfig())
