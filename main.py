from src.Simulator.simulations_manager import SimulationManager


if __name__ == "__main__":
    manager = SimulationManager()

    manager.generate_simulation(length=1200, generations=12, mutations_per_strand=1)

    results = manager.run_simulations()
