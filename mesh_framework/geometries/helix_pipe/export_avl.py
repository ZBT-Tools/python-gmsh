"""Compatibility entry points for the original helix CGNS API."""
from pathlib import Path

from mesh_framework.writers import avl as writer
from .export_gmsh import write_gmsh_intermediate
from .extrude import Mesh3D
from .params import HelixMeshParams

build_gmsh_cgns_command = writer.build_gmsh_cgns_command
convert_msh_to_cgns_with_gmsh_executable = writer.convert_msh_to_cgns_with_gmsh_executable
resolve_gmsh_python_module = writer.resolve_gmsh_python_module
resolve_gmsh_executable = writer.resolve_gmsh_executable
strip_prefixed_cgns_names = writer.strip_prefixed_cgns_names


def convert_msh_to_cgns_with_python_api(
    intermediate_msh: str | Path,
    outfile: str | Path,
    save_all: bool = False,
) -> None:
    gmsh = resolve_gmsh_python_module()
    if gmsh is None:
        raise ModuleNotFoundError("Python gmsh module is not available.")

    gmsh.initialize()
    try:
        if save_all:
            gmsh.option.setNumber("Mesh.SaveAll", 1)
        gmsh.open(str(intermediate_msh))
        gmsh.write(str(outfile))
    finally:
        gmsh.finalize()


def write_cgns_directly_with_python_api(
    mesh3d: Mesh3D,
    params: HelixMeshParams,
    outfile: str | Path,
    intermediate_msh: str | Path | None = None,
    export_solids: bool = True,
    save_all: bool = False,
    hex_order: str = "reverse",
) -> None:
    from mesh_framework.geometries.helix_pipe import adapt_mesh, legacy_ordering

    writer.write_direct_cgns(
        adapt_mesh(mesh3d, params, fluid_only=not export_solids), outfile,
        intermediate_msh=intermediate_msh, msh_version=params.msh_version,
        ordering=legacy_ordering(hex_order), save_all=save_all, resolve_module=resolve_gmsh_python_module,
    )


def export_avl_cgns_via_gmsh(
    mesh3d: Mesh3D,
    params: HelixMeshParams,
    outfile: str,
    gmsh_exe: str = "gmsh",
    keep_intermediate: bool = False,
    intermediate_msh: str | None = None,
    export_solids: bool = True,
    save_all: bool = False,
    hex_order: str = "reverse",
    strip_cgns_prefixes: bool = False,
) -> None:
    def write_direct(path, intermediate):
        write_cgns_directly_with_python_api(
            mesh3d, params, path, intermediate_msh=intermediate,
            export_solids=export_solids, save_all=save_all, hex_order=hex_order,
        )

    def write_fallback(path):
        write_gmsh_intermediate(mesh3d, params, path, not export_solids, hex_order, save_all)

    writer.export_cgns_transaction(
        outfile, gmsh_exe, keep_intermediate, intermediate_msh, save_all, strip_cgns_prefixes,
        write_direct, write_fallback, resolve_gmsh_executable,
        convert_msh_to_cgns_with_gmsh_executable, strip_prefixed_cgns_names,
    )
