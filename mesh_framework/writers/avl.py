from __future__ import annotations

import importlib
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ..mesh import ElementOrdering, Mesh
from .gmsh import populate_model, write_intermediate


def resolve_gmsh_python_module():
    try:
        return importlib.import_module("gmsh")
    except ModuleNotFoundError:
        return None


def resolve_gmsh_executable(gmsh_exe: str = "gmsh") -> str | None:
    if Path(gmsh_exe).exists():
        return str(Path(gmsh_exe))
    return shutil.which(gmsh_exe)


def build_gmsh_cgns_command(
    intermediate_msh: str | Path,
    outfile: str | Path,
    gmsh_exe: str,
    save_all: bool = False,
) -> list[str]:
    command = [gmsh_exe, str(intermediate_msh), "-0", "-format", "cgns", "-o", str(outfile)]
    if save_all:
        command.append("-save_all")
    return command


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


def convert_msh_to_cgns_with_gmsh_executable(
    intermediate_msh: str | Path,
    outfile: str | Path,
    gmsh_exe: str,
    save_all: bool = False,
) -> subprocess.CompletedProcess[str]:
    command = build_gmsh_cgns_command(
        intermediate_msh=intermediate_msh,
        outfile=outfile,
        gmsh_exe=gmsh_exe,
        save_all=save_all,
    )
    return subprocess.run(
        command,
        check=True,
        capture_output=True,
        text=True,
    )


def _encode_cgns_string(value: str):
    return value.encode("ascii")


def _write_cgns_name_attr(obj, value: str) -> None:
    if "name" in obj.attrs:
        del obj.attrs["name"]
    obj.attrs["name"] = np.bytes_(value)


def _write_cgns_char_dataset(group, dataset_name: str, value: str) -> None:
    encoded = np.frombuffer(value.encode("ascii"), dtype=np.int8)
    if dataset_name in group:
        del group[dataset_name]
    group.create_dataset(dataset_name, data=encoded)


def _has_cgns_label(obj, expected: bytes) -> bool:
    return obj.attrs.get("label") == np.bytes_(expected)


def _strip_cgns_prefix(name: str) -> str:
    if name.startswith(("S_", "V_")):
        parts = name.split("_", 2)
        if len(parts) == 3:
            return parts[2]
    if name.startswith(("4_S_", "8_V_")):
        parts = name.split("_", 3)
        if len(parts) == 4:
            return parts[3]
    return name


def strip_prefixed_cgns_names(outfile: str | Path) -> None:
    import h5py

    outpath = Path(outfile)
    with h5py.File(outpath, "r+") as handle:
        base_name = outpath.name
        if base_name not in handle:
            raise RuntimeError(f"Unexpected CGNS root layout in {outpath}.")

        base = handle[base_name]

        part_group = None
        for name in base.keys():
            if name.endswith("_Part0"):
                part_group = base[name]
                break
        if part_group is None:
            raise RuntimeError(f"Could not locate CGNS part zone in {outpath}.")

        part_renames: dict[str, str] = {}
        for name in list(part_group.keys()):
            stripped = _strip_cgns_prefix(name)
            if stripped != name:
                part_renames[name] = stripped

        for old_name, new_name in part_renames.items():
            part_group.move(old_name, new_name)
            _write_cgns_name_attr(part_group[new_name], new_name)

        for name in list(part_group.keys()):
            child = part_group[name]
            if _has_cgns_label(child, b"Elements_t"):
                _write_cgns_name_attr(child, name)

        if "ZoneBC" in part_group:
            zone_bc = part_group["ZoneBC"]
            zone_bc_renames: dict[str, str] = {}
            for name in list(zone_bc.keys()):
                stripped = _strip_cgns_prefix(name)
                if stripped != name:
                    zone_bc_renames[name] = stripped

            for old_name, new_name in zone_bc_renames.items():
                zone_bc.move(old_name, new_name)
                bc_group = zone_bc[new_name]
                _write_cgns_name_attr(bc_group, new_name)

            for name in list(zone_bc.keys()):
                bc_group = zone_bc[name]
                _write_cgns_name_attr(bc_group, name)


def write_direct_cgns(mesh: Mesh, outfile: str | Path, *, intermediate_msh=None,
                      msh_version: float = 2.2, ordering: ElementOrdering = ElementOrdering(),
                      save_all: bool = False, resolve_module=None) -> None:
    gmsh = (resolve_module or resolve_gmsh_python_module)()
    if gmsh is None:
        raise ModuleNotFoundError("Python gmsh module is not available.")
    gmsh.initialize()
    try:
        if save_all:
            gmsh.option.setNumber("Mesh.SaveAll", 1)
        populate_model(gmsh, mesh, model_name=Path(outfile).stem, msh_version=msh_version, ordering=ordering)
        if intermediate_msh is not None:
            gmsh.write(str(intermediate_msh))
        gmsh.write(str(outfile))
    finally:
        gmsh.finalize()


def write_cgns(mesh: Mesh, outfile: str | Path, *, msh_version: float = 2.2,
               ordering: ElementOrdering = ElementOrdering(), gmsh_exe: str = "gmsh",
               keep_intermediate: bool = False, intermediate_msh: str | None = None,
               save_all: bool = False, strip_cgns_prefixes: bool = False) -> None:
    def write_direct(path, intermediate):
        write_direct_cgns(mesh, path, intermediate_msh=intermediate, msh_version=msh_version,
                          ordering=ordering, save_all=save_all)

    def write_fallback(path):
        write_intermediate(mesh, path, ordering=ordering, save_all=save_all)

    export_cgns_transaction(
        outfile, gmsh_exe, keep_intermediate, intermediate_msh, save_all, strip_cgns_prefixes,
        write_direct, write_fallback, resolve_gmsh_executable,
        convert_msh_to_cgns_with_gmsh_executable, strip_prefixed_cgns_names,
    )


def export_cgns_transaction(outfile, gmsh_exe, keep_intermediate, intermediate_msh, save_all,
                            strip_cgns_prefixes, write_direct, write_fallback, resolve_executable,
                            convert_executable, strip_names):
    outpath = Path(outfile)
    intermediate_path = Path(intermediate_msh) if intermediate_msh is not None else None
    if keep_intermediate and intermediate_path is None:
        intermediate_path = outpath.with_suffix(".intermediate.msh")
    if intermediate_path is not None:
        if intermediate_path.resolve() == outpath.resolve() or (
            intermediate_path.exists() and outpath.exists() and intermediate_path.samefile(outpath)
        ):
            raise ValueError("The CGNS output and intermediate MSH must be different files.")
        if intermediate_path.suffix.lower() != ".msh":
            raise ValueError("The intermediate MSH path must have a .msh extension.")
        intermediate_path.parent.mkdir(parents=True, exist_ok=True)

    outpath.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".cgns-export-", dir=outpath.parent) as tmp:
        staged_output = Path(tmp) / outpath.name
        try:
            write_direct(staged_output, intermediate_path)
        except Exception as python_error:
            resolved_gmsh = resolve_executable(gmsh_exe)
            if resolved_gmsh is None:
                raise RuntimeError(
                    "CGNS conversion failed with the Python gmsh API, and no Gmsh executable was found for fallback.\n"
                    f"Python error: {python_error}\n"
                    f"Requested executable: {gmsh_exe}"
                ) from python_error

            staged_output.unlink(missing_ok=True)
            fallback_msh = intermediate_path or Path(tmp) / "intermediate.msh"
            write_fallback(fallback_msh)
            try:
                result = convert_executable(
                    fallback_msh, staged_output, gmsh_exe=resolved_gmsh, save_all=save_all
                )
            except OSError as exc:
                raise RuntimeError(
                    "CGNS conversion failed with the Python gmsh API and the Gmsh executable could not run.\n"
                    f"Python error: {python_error}\n"
                    f"Executable error: {exc}"
                ) from exc
            except subprocess.CalledProcessError as exc:
                raise RuntimeError(
                    "CGNS conversion failed with both the Python gmsh API and the Gmsh executable fallback.\n"
                    f"Python error: {python_error}\n"
                    f"Command: {' '.join(exc.cmd)}\n"
                    f"stdout:\n{exc.stdout}\n"
                    f"stderr:\n{exc.stderr}"
                ) from exc
            if not staged_output.is_file() or staged_output.stat().st_size == 0:
                raise RuntimeError(
                    "Gmsh executable reported success but the CGNS output is missing or empty.\n"
                    f"Python error: {python_error}\n"
                    f"stdout:\n{result.stdout}\n"
                    f"stderr:\n{result.stderr}"
                ) from python_error

        if not staged_output.is_file() or staged_output.stat().st_size == 0:
            raise RuntimeError(
                "CGNS conversion reported success but the CGNS output file is missing or empty."
            )

        if strip_cgns_prefixes:
            strip_names(staged_output)
        staged_output.replace(outpath)

    if intermediate_path is not None and not keep_intermediate:
        try:
            intermediate_path.unlink(missing_ok=True)
        except PermissionError:
            pass
