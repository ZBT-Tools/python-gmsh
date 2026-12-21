"""Compatibility entry points for the original helix Gmsh API."""
from pathlib import Path

from mesh_framework.mesh import ElementOrdering
from mesh_framework.writers import gmsh as writer

from .boundaries import (
    BOUNDARY_NAMES, FLUID_BOUNDARY_EXPORT_NAMES, FLUID_VOLUME_EXPORT_NAME,
    FULL_BOUNDARY_EXPORT_NAMES, FULL_BOUNDARY_NAMES, FULL_VOLUME_EXPORT_NAMES,
    HEX_FACE_NODE_IDS, HEX_ORDER_MODES, BoundaryFace, FaceOwner, GmshExportData,
    GmshFullExportData, _assign_entity_and_physical_name, build_gmsh_export_data,
    build_gmsh_full_export_data, classify_fluid_boundary_faces, collect_face_adjacency,
    reorder_hex_for_export,
)


def export_gmsh_discrete(mesh3d, params, outfile, fluid_only=True, hex_order=None):
    from mesh_framework.geometries.helix_pipe import adapt_mesh, legacy_ordering

    ordering = ElementOrdering() if hex_order is None else legacy_ordering(hex_order)
    writer.write_msh(adapt_mesh(mesh3d, params, fluid_only=fluid_only), outfile,
                     msh_version=params.msh_version, ordering=ordering, model_name="helix_mesh")


def write_gmsh_intermediate(mesh3d, params, outfile, fluid_only, hex_order, save_all):
    from mesh_framework.geometries.helix_pipe import adapt_mesh, legacy_ordering

    writer.write_intermediate(adapt_mesh(mesh3d, params, fluid_only=fluid_only), Path(outfile),
                              ordering=legacy_ordering(hex_order), save_all=save_all)


def populate_gmsh_model(gmsh_module, mesh3d, params, export_data=None, fluid_only=True,
                        hex_order="default", model_name="helix_mesh", *, reverse_boundary_winding=False):
    from mesh_framework.geometries.helix_pipe import adapt_mesh, legacy_ordering

    mesh = adapt_mesh(mesh3d, params, fluid_only=fluid_only, export_data=export_data)
    writer.populate_model(gmsh_module, mesh, model_name=model_name, msh_version=params.msh_version,
                          ordering=legacy_ordering(hex_order, native_boundaries=reverse_boundary_winding))
