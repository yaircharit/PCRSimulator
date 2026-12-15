from importlib import import_module

from .output_config import OutputConfig

_EXPORTS = {
    "SimulationConfig": (".simulation_config", "SimulationConfig"),
    "get_now_timestamp": (".simulation_config", "get_now_timestamp"),
    "PCRSimulator": (".pcr_simulator", "PCRSimulator"),
    "SimulationLogger": (".simulation_logger", "SimulationLogger"),
    "SimulationManager": (".simulation_manager", "SimulationManager"),
}
__all__ = ["OutputConfig", *_EXPORTS]


def __getattr__(name: str):
    try:
        module_name, attribute_name = _EXPORTS[name]
    except KeyError:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from None

    value = getattr(import_module(module_name, __name__), attribute_name)
    globals()[name] = value
    return value