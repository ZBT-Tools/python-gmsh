"""Named HEX8 regions and QUAD4 boundaries in native Gmsh ordering."""

from collections.abc import Mapping
from dataclasses import dataclass
from math import isfinite

Hex = tuple[int, int, int, int, int, int, int, int]
Quad = tuple[int, int, int, int]
Point = tuple[float, float, float]


@dataclass(frozen=True)
class VolumeRegion:
    key: str
    name: str
    hexes: tuple[Hex, ...]


@dataclass(frozen=True)
class BoundaryGroup:
    key: str
    entity_name: str
    physical_name: str | None
    region_keys: tuple[str, ...]
    quads: tuple[Quad, ...]


@dataclass(frozen=True)
class Mesh:
    nodes: Mapping[int, Point]
    regions: tuple[VolumeRegion, ...]
    boundaries: tuple[BoundaryGroup, ...]

    def validate(self) -> None:
        for node, xyz in self.nodes.items():
            if type(node) is not int or node <= 0 or len(xyz) != 3 or not all(map(isfinite, xyz)):
                raise ValueError(f"Invalid mesh node {node}.")
        regions = {region.key for region in self.regions}
        if not regions or len(regions) != len(self.regions):
            raise ValueError("Mesh requires unique volume region keys.")
        if len({group.key for group in self.boundaries}) != len(self.boundaries):
            raise ValueError("Boundary group keys must be unique.")
        for region in self.regions:
            self._validate_connectivity(region.key, region.hexes, 8)
        for group in self.boundaries:
            owners = set(group.region_keys)
            if len(owners) not in (1, 2) or len(owners) != len(group.region_keys) or not owners <= regions:
                raise ValueError(f"Invalid region references in boundary {group.key}.")
            self._validate_connectivity(group.key, group.quads, 4)

    def _validate_connectivity(self, key, elements, arity):
        for nodes in elements:
            if len(nodes) != arity or len(set(nodes)) != arity or any(node not in self.nodes for node in nodes):
                raise ValueError(f"Invalid {arity}-node element in {key}: {nodes}.")


@dataclass(frozen=True)
class ElementOrdering:
    hexes: tuple[int, ...] = tuple(range(8))
    quads: tuple[int, ...] = tuple(range(4))
