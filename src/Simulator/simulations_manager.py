from copy import deepcopy
from random import Random

from src.Analyzer.simulation_analyzer import SimulationAnalyzer
from src.Simulator.simulation_config import SimulationConfig, get_now_timestamp
from src.Simulator.simulation_logger import SimulationLogger

from .pcr_simulator import PCRSimulator


class SimulationManager:

    seed: int
    _random: Random
    timestamp: str
    
    def __init__(self, seed: int | None = None) -> None:
        self.seed = seed if seed is not None else Random().randint(0, 2**32 - 1)
        self._random = Random(self.seed)
        self.timestamp = get_now_timestamp()

    def run(self, config: SimulationConfig, repetitions: int = 10) -> None:
        
        logger = SimulationLogger(f'{self.timestamp}')
        analayzer = SimulationAnalyzer()
        new_config = deepcopy(config)

        for i in range(repetitions):
            if config.seed is None:
                new_config.set_seed(self._random)

            sim = PCRSimulator(new_config)
            sim.run()

            log_path = logger.log_population(sim)
            analayzer.analyze(log_path)
        
