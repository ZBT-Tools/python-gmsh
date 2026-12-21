"""Built-in geometry builders."""
from collections.abc import Callable
from typing import Literal

from .mesh import ElementOrdering, Mesh

Selection = Literal["all", "fluid"]


class GeometryBuilder:
    def build_mesh(self, selection: Selection) -> Mesh:
        raise NotImplementedError

    def plot(self, mode, outfile):
        raise ValueError(f"{mode} is not supported by this geometry.")

    def export_surfaces(self, options):
        raise ValueError("export_surfaces is not supported by this geometry.")

    def cgns_ordering(self, hex_order: str | None) -> ElementOrdering:
        if hex_order is not None:
            raise ValueError("hex_order is not supported by this geometry.")
        return ElementOrdering()


def _helix_factory(parameters, resolution, report):
    from .geometries.helix_pipe import create_builder

    return create_builder(parameters, resolution, report)


def _channel_transition_factory(parameters, resolution, report):
    from .geometries.channel_transition import create_builder

    return create_builder(parameters, resolution, report)


GEOMETRIES: dict[str, Callable] = {
    "helix_pipe": _helix_factory,
    "channel_transition": _channel_transition_factory,
}


def geometry_factory(key: str) -> Callable:
    if key not in GEOMETRIES:
        raise ValueError(f"Unknown geometry_type {key!r}. Available types: {', '.join(sorted(GEOMETRIES))}.")
    return GEOMETRIES[key]
