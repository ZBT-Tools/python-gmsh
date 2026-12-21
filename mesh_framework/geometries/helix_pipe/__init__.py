"""The helix algorithms and their adapter to the shared framework."""
from dataclasses import replace

from . import boundaries, extrude, mesh2d, topology
from .params import HelixMeshParams
from .surface_export import export_surface_bundle

from ...config import HELIX_PARAMETERS, HELIX_RESOLUTION, SURFACE_OPTIONS
from ...geometry import GeometryBuilder, Selection
from ...mesh import BoundaryGroup, ElementOrdering, Mesh, VolumeRegion


def adapt_mesh(mesh, params, *, fluid_only, export_data=None):
    if export_data is None:
        export_data = boundaries.build_gmsh_export_data(mesh, params, fluid_only)
    if fluid_only:
        volumes = {"fluid": export_data.fluid_hexes}
        names = boundaries.FLUID_BOUNDARY_EXPORT_NAMES
    else:
        volumes = export_data.volume_hexes
        names = boundaries.FULL_BOUNDARY_EXPORT_NAMES
    groups = []
    for key, faces in export_data.boundary_faces.items():
        if key == "fluid_solid_interface":
            owners = ("fluid", "rib_solid")
        elif not fluid_only and key in {"inlet_rib", "outlet_rib", "rib_wall"}:
            owners = ("rib_solid",)
        else:
            owners = ("fluid",)
        name = names.get(key)
        groups.append(BoundaryGroup(key, name or key, name, owners, tuple(face.node_ids[::-1] for face in faces)))
    reverse = boundaries.reorder_hex_for_export
    regions = tuple(
        VolumeRegion(key, boundaries.FULL_VOLUME_EXPORT_NAMES[key],
                     tuple(reverse(element.node_ids, "reverse") for element in elements))
        for key, elements in volumes.items()
    )
    return Mesh({node: mesh.nodes[node] for node in export_data.used_node_ids}, regions, tuple(groups))


def legacy_ordering(hex_order: str, *, native_boundaries: bool = False) -> ElementOrdering:
    raw = boundaries.reorder_hex_for_export(tuple(range(8)), "reverse")
    return ElementOrdering(
        boundaries.reorder_hex_for_export(raw, hex_order),
        tuple(range(4)) if native_boundaries else (3, 2, 1, 0),
    )


class HelixBuilder(GeometryBuilder):
    def __init__(self, params, report):
        self.params = params
        self.report = report

    def _cross_section(self):
        points, patches = topology.build_topology(self.params)
        if self.report is not None:
            self.report(topology.topology_summary(patches))
        return points, patches

    def _volume(self):
        return extrude.build_mesh3d(mesh2d.build_mesh2d(*self._cross_section()), self.params)

    def build_mesh(self, selection: Selection) -> Mesh:
        return adapt_mesh(self._volume(), self.params, fluid_only=selection == "fluid")

    def cgns_ordering(self, hex_order: str | None) -> ElementOrdering:
        return legacy_ordering("reverse" if hex_order is None else hex_order)

    def plot(self, mode, outfile):
        points, patches = self._cross_section()
        if mode == "plot_2d":
            topology.plot_topology(points, patches, self.params, outfile)
            return
        surface = mesh2d.build_mesh2d(points, patches)
        if mode == "plot_2d_mesh":
            mesh2d.plot_mesh2d(surface, points, patches, self.params, outfile)
        else:
            extrude.plot_3d_preview(extrude.build_mesh3d(surface, self.params), self.params, outfile)

    def export_surfaces(self, options):
        params = replace(self.params, **{key: options[name] for key, name in SURFACE_OPTIONS.items() if name in options})
        if not params.surface_output_dir:
            raise ValueError("surface_output_dir must not be empty.")
        from math import isfinite

        if not isfinite(params.surface_z_min_m):
            raise ValueError("surface_z_min_m must be finite.")
        extension = params.surface_inlet_extension_m
        if not isfinite(extension) or extension < 0:
            raise ValueError("surface_inlet_extension_m must be non-negative and finite.")
        cutoff = params.surface_cfd_z_max_m
        if cutoff is not None and not params.surface_z_min_m < cutoff <= params.surface_z_min_m + params.length:
            raise ValueError("surface_cfd_z_max_m must be within the ribbed section.")
        export_surface_bundle(self._volume(), params)


def create_builder(parameters, resolution, report=None):
    for section, values, fields in (
        ("parameters", parameters, HELIX_PARAMETERS), ("resolution", resolution, HELIX_RESOLUTION)
    ):
        unknown = set(values) - fields
        if unknown:
            raise ValueError(f"Unknown helix_pipe {section}: {', '.join(sorted(unknown))}.")
    params = HelixMeshParams(**parameters, **resolution)
    params.validate()
    return HelixBuilder(params, report)
