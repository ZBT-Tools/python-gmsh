"""Structured mesh of a tapered open channel and the surrounding solid."""

from collections import defaultdict
from dataclasses import dataclass, fields
from math import isfinite

from ..geometry import GeometryBuilder, Selection
from ..mesh import BoundaryGroup, Mesh, VolumeRegion


@dataclass(frozen=True)
class ChannelDimensions:
    outer_half_width: float
    channel_top_half_width: float
    bottom_y: float
    top_y: float
    z_min: float
    z_max: float
    floor_half_width_at_z_min: float
    floor_half_width_at_z_max: float
    floor_y_at_z_min: float
    floor_y_at_z_max: float

    def section(self, floor_half_width, floor_y):
        outer = self.outer_half_width
        top = self.channel_top_half_width
        split_y = (self.bottom_y + self.top_y) / 2
        return (
            ((-outer, self.bottom_y), (-floor_half_width, self.bottom_y),
             (floor_half_width, self.bottom_y), (outer, self.bottom_y)),
            ((-outer, split_y), (-floor_half_width, floor_y),
             (floor_half_width, floor_y), (outer, split_y)),
            ((-outer, self.top_y), (-top, self.top_y), (top, self.top_y), (outer, self.top_y)),
        )

    def validate(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if type(value) not in (int, float) or not isfinite(value):
                raise ValueError(f"{field.name} must be finite.")
        if self.z_min >= self.z_max or self.bottom_y >= self.top_y:
            raise ValueError("The Z interval and the solid height must be positive.")
        if not (0 < self.channel_top_half_width < self.outer_half_width):
            raise ValueError("channel_top_half_width must be between zero and outer_half_width.")
        for width, height in (
            (self.floor_half_width_at_z_min, self.floor_y_at_z_min),
            (self.floor_half_width_at_z_max, self.floor_y_at_z_max),
        ):
            if not (0 < width < self.channel_top_half_width and self.bottom_y < height < self.top_y):
                raise ValueError("Each channel floor must be narrower than the opening and lie inside the solid height.")


@dataclass(frozen=True)
class ChannelResolution:
    n_width: int = 12
    n_side: int = 4
    n_lower: int = 5
    n_upper: int = 8
    n_z: int = 16

    def validate(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if type(value) is not int or value < 1:
                raise ValueError(f"{field.name} must be a positive integer.")


def _interpolate(a, b, t):
    if t == 1:
        return b
    return tuple(start + t * (end - start) for start, end in zip(a, b))


def _block_corners(section, column, row):
    bottom, top = section[row:row + 2]
    return bottom[column], bottom[column + 1], top[column + 1], top[column]


def _corner_area(points, corner):
    x, y = points[corner]
    nx, ny = points[(corner + 1) % 4]
    px, py = points[(corner - 1) % 4]
    return (nx - x) * (py - y) - (ny - y) * (px - x)


def _validate_block(start, end):
    # The bilinear section Jacobian is affine across each block. At its four
    # corners it varies quadratically along Z, so also check any interior minimum.
    mid = tuple(_interpolate(a, b, 0.5) for a, b in zip(start, end))
    for corner in range(4):
        first, half, last = (_corner_area(points, corner) for points in (start, mid, end))
        quadratic = 2 * (first + last - 2 * half)
        linear = last - first - quadratic
        minimum = min(first, last)
        if quadratic > 0 and 0 < (t := -linear / (2 * quadratic)) < 1:
            minimum = min(minimum, (quadratic * t + linear) * t + first)
        if not minimum > 0:
            raise ValueError("The channel transition dimensions create an inverted or degenerate block.")


def _map_section(corners, u, v):
    a, b, c, d = corners
    return _interpolate(_interpolate(a, b, u), _interpolate(d, c, u), v)


class ChannelTransitionBuilder(GeometryBuilder):
    def __init__(self, dimensions, resolution, report=None):
        self.dimensions = dimensions
        self.resolution = resolution
        self.report = report

    def build_mesh(self, selection: Selection) -> Mesh:
        dims, res = self.dimensions, self.resolution
        start = dims.section(dims.floor_half_width_at_z_min, dims.floor_y_at_z_min)
        end = dims.section(dims.floor_half_width_at_z_max, dims.floor_y_at_z_max)
        columns = (0, res.n_side, res.n_side + res.n_width, 2 * res.n_side + res.n_width)
        rows = (0, res.n_lower, res.n_lower + res.n_upper)
        endpoints = {}
        sections = defaultdict(list)

        # A logical (i, j) key is shared by adjacent blocks, including the fluid/solid interface.
        for row in range(2):
            for col in range(3):
                region = "fluid" if (col, row) == (1, 1) else "solid"
                if selection == "fluid" and region == "solid":
                    continue
                first, last = (_block_corners(section, col, row) for section in (start, end))
                _validate_block(first, last)
                nx, ny = columns[col + 1] - columns[col], rows[row + 1] - rows[row]
                for j in range(ny + 1):
                    for i in range(nx + 1):
                        key = columns[col] + i, rows[row] + j
                        if key not in endpoints:
                            endpoints[key] = tuple(_map_section(corners, i / nx, j / ny) for corners in (first, last))
                sections[region].extend(
                    (i, j) for j in range(rows[row], rows[row + 1]) for i in range(columns[col], columns[col + 1])
                )

        nodes = {}
        layers = []
        for layer in range(res.n_z + 1):
            t = layer / res.n_z
            z = (1 - t) * dims.z_min + t * dims.z_max
            tags = {}
            for key, (first, last) in endpoints.items():
                tag = len(nodes) + 1
                nodes[tag] = (*_interpolate(first, last, t), z)
                tags[key] = tag
            layers.append(tags)

        def face(i, j, layer):
            tags = layers[layer]
            return tags[i, j], tags[i + 1, j], tags[i + 1, j + 1], tags[i, j + 1]

        names = {"fluid": "DOM_ChannelFluid", "solid": "DOM_OuterSolid"}
        regions = tuple(
            VolumeRegion(region, names[region], tuple(
                face(i, j, k) + face(i, j, k + 1)
                for k in range(res.n_z) for i, j in sections[region]
            ))
            for region in names if region in sections
        )

        def sweep_edges(edges):
            return tuple(
                (low[a], low[b], high[b], high[a])
                for a, b in edges for low, high in zip(layers, layers[1:])
            )

        groups = []

        def add(key, name, owners, quads):
            groups.append(BoundaryGroup(key, name, name, owners, tuple(quads)))

        # Both regions expose their own boundary on the same top plane.
        left, right = columns[1:3]
        lower, top = rows[1:]
        interface_edges = (
            [((i, lower), (i + 1, lower)) for i in range(left, right)]
            + [((right, j), (right, j + 1)) for j in range(lower, top)]
            + [((left, j + 1), (left, j)) for j in range(lower, top)]
        )
        for region in names:
            if region not in sections:
                continue
            label = region.title()
            add(f"{region}_z_min", f"BND_{label}ZMin", (region,),
                (face(i, j, 0)[::-1] for i, j in sections[region]))
            add(f"{region}_z_max", f"BND_{label}ZMax", (region,),
                (face(i, j, res.n_z) for i, j in sections[region]))
            add(f"{region}_top", f"BND_{label}Top", (region,), sweep_edges(
                ((i + 1, top), (i, top)) for i, j in sections[region] if j == top - 1
            ))
        if selection == "all":
            outer_right = columns[-1]
            outer_edges = (
                [((i, 0), (i + 1, 0)) for i in range(outer_right)]
                + [((outer_right, j), (outer_right, j + 1)) for j in range(top)]
                + [((0, j + 1), (0, j)) for j in range(top)]
            )
            add("solid_exterior", "BND_SolidExterior", ("solid",), sweep_edges(outer_edges))
            add("fluid_solid_interface", "BND_FluidSolidInterface", ("fluid", "solid"), sweep_edges(interface_edges))
        else:
            add("fluid_walls", "BND_FluidWalls", ("fluid",), sweep_edges(interface_edges))

        if self.report is not None:
            counts = ", ".join(f"{region.key}: {len(region.hexes)}" for region in regions)
            self.report(f"Channel transition HEX8 cells ({counts})")
        return Mesh(nodes, regions, tuple(groups))


def create_builder(parameters, resolution, report=None):
    try:
        dimensions = ChannelDimensions(**parameters)
        counts = ChannelResolution(**resolution)
    except TypeError as exc:
        raise ValueError(f"Invalid channel_transition configuration. {exc}") from exc
    dimensions.validate()
    counts.validate()
    return ChannelTransitionBuilder(dimensions, counts, report)
