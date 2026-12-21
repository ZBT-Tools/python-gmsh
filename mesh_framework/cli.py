from __future__ import annotations

import argparse

from .config import (
    CGNS_OPTIONS, DEFAULT_CONFIG_PATH, DEFAULT_OUTFILES, HELIX_PARAMETERS, HELIX_RESOLUTION,
    MSH_MODES, MeshJobConfig, load_job_config, validate_output_options,
)
from .geometry import geometry_factory
from .writers.avl import write_cgns
from .writers.gmsh import write_msh


def _resolve_output_mode(args: argparse.Namespace, config: MeshJobConfig) -> str:
    selections = {
        "plot_2d": args.plot_2d,
        "plot_2d_mesh": args.plot_2d_mesh,
        "plot_3d_preview": args.plot_3d_preview,
        "export_gmsh": args.export_gmsh is not None,
        "export_gmsh_full": args.export_gmsh_full is not None,
        "export_avl_cgns": args.export_avl_cgns is not None,
        "export_surfaces": args.export_surfaces,
    }
    chosen = [mode for mode, enabled in selections.items() if enabled]
    if len(chosen) > 1:
        raise ValueError(
            "Choose exactly one of --plot-2d, --plot-2d-mesh, --plot-3d-preview, "
            "--export-gmsh, --export-gmsh-full, --export-avl-cgns, or --export-surfaces."
        )
    if len(chosen) == 1:
        return chosen[0]
    return config.output_mode


def _resolve_outfile(mode: str, args: argparse.Namespace, config: MeshJobConfig) -> str:
    if mode == "export_gmsh" and args.export_gmsh is not None:
        return args.export_gmsh
    if mode == "export_gmsh_full" and args.export_gmsh_full is not None:
        return args.export_gmsh_full
    if mode == "export_avl_cgns" and args.export_avl_cgns is not None:
        return args.export_avl_cgns
    if args.outfile:
        return args.outfile
    if mode == config.output_mode and config.outfile:
        return config.outfile
    return DEFAULT_OUTFILES[mode]


def main() -> None:
    parser = argparse.ArgumentParser(description="Structured geometry mesh utility.")
    parser.add_argument("--config", "--params", dest="config_path", default=str(DEFAULT_CONFIG_PATH), help="Path to the JSON configuration file.")
    parser.add_argument("--plot-2d", action="store_true", help="Write the 2D topology debug plot.")
    parser.add_argument("--plot-2d-mesh", action="store_true", help="Write the structured 2D mesh debug plot.")
    parser.add_argument("--plot-3d-preview", action="store_true", help="Write the twisted 3D mesh preview plot.")
    parser.add_argument("--export-surfaces", action="store_true", help="Export fluid boundary STL surfaces using surface_output_dir.")
    parser.add_argument("--export-gmsh", metavar="OUTFILE", default=None, help="Write the fluid-only discrete Gmsh mesh.")
    parser.add_argument("--export-gmsh-full", metavar="OUTFILE", default=None, help="Write the full fluid+solid discrete Gmsh mesh.")
    parser.add_argument("--export-avl-cgns", metavar="OUTFILE", default=None, help="Write the AVL-oriented CGNS multi-domain mesh.")
    parser.add_argument("--outfile", default=None, help="Generic output path override. If omitted, the value from the JSON configuration is used.")
    parser.add_argument("--geometry-type", default=None, help="Geometry type selector.")
    parser.add_argument("--fluid-only", action="store_true", help="For AVL export only: omit the solid volume and export the interface as a wall.")
    parser.add_argument("--gmsh-exe", default=None, help="Path to the Gmsh executable used for CGNS conversion fallback.")
    parser.add_argument("--keep-intermediate", action="store_true", help="Keep the intermediate Gmsh .msh file during AVL export.")
    parser.add_argument("--intermediate-msh", default=None, help="Explicit path for the intermediate Gmsh .msh file during AVL export.")
    parser.add_argument("--save-all", action="store_true", help="Pass -save_all to the Gmsh CGNS conversion step.")
    parser.add_argument("--hex-order", choices=("default", "flip_i", "flip_k", "reverse"), default=None, help="Export-time hex node ordering used for AVL CGNS conversion.")
    parser.add_argument("--strip-cgns-prefixes", action="store_true", help="Experimental CGNS post-processing. Disabled by default.")
    parser.add_argument("--length", type=float, default=None, help="Override pipe length.")
    parser.add_argument("--nz", type=int, default=None, help="Override the number of axial layers.")
    parser.add_argument("--pitch-angle-deg", type=float, default=None, help="Override the helix pitch angle in degrees.")
    parser.add_argument("--core-mode", choices=["center_point", "annulus_tube"], default=None, help="Choose the inner topology mode.")
    parser.add_argument("--r-inner-tube", type=float, default=None, help="Override the free inner tube radius for annulus_tube mode.")
    parser.add_argument("--r-pipe", type=float, default=None, help="Override the pipe radius.")
    parser.add_argument("--rib-height", type=float, default=None, help="Override the rib height.")
    parser.add_argument("--rib-width-outer", type=float, default=None, help="Override the outer rib width distance in meters.")
    parser.add_argument("--rib-width-inner", type=float, default=None, help="Override the inner rib width distance in meters.")
    args = parser.parse_args()

    try:
        job = load_job_config(args.config_path)
        mode = _resolve_output_mode(args, job)
        geometry_type = args.geometry_type if args.geometry_type is not None else job.geometry_type
        factory = geometry_factory(geometry_type)
        overrides = {key: getattr(args, key, None) for key in HELIX_PARAMETERS | HELIX_RESOLUTION}
        overrides["n_z"] = args.nz
        overrides = {key: value for key, value in overrides.items() if value is not None}
        if overrides and geometry_type != "helix_pipe":
            raise ValueError("Helix geometry overrides require geometry_type helix_pipe.")
        if geometry_type != job.geometry_type and (job.parameters or job.resolution):
            raise ValueError("Choose a configuration with parameters for the selected geometry_type.")
        parameters = {**job.parameters, **{key: value for key, value in overrides.items() if key in HELIX_PARAMETERS}}
        resolution = {**job.resolution, **{key: value for key, value in overrides.items() if key in HELIX_RESOLUTION}}
        options = job.options_for(mode)
        if mode == "export_avl_cgns":
            for key in CGNS_OPTIONS:
                value = getattr(args, key, None)
                if value is not None and value is not False:
                    options[key] = value
        validate_output_options(mode, options)
        builder = factory(parameters, resolution, print)

        if mode == "export_surfaces":
            builder.export_surfaces(options)
            return
        outfile = _resolve_outfile(mode, args, job)
        if mode in MSH_MODES:
            selection = "fluid" if mode == "export_gmsh" else "all"
            write_msh(builder.build_mesh(selection), outfile, **options)
        elif mode == "export_avl_cgns":
            ordering = builder.cgns_ordering(options.pop("hex_order", None))
            selection = "fluid" if options.pop("fluid_only", False) else "all"
            write_cgns(builder.build_mesh(selection), outfile, ordering=ordering, **options)
        else:
            builder.plot(mode, outfile)
    except ValueError as exc:
        parser.error(str(exc))
