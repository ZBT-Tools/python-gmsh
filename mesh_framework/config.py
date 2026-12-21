"""Job configuration and flat-file compatibility for the CLI."""
import json
from dataclasses import dataclass
from math import isfinite
from pathlib import Path

DEFAULT_CONFIG_PATH = Path(__file__).resolve().parent.parent / "parameters.json"
HELIX_PARAMETERS = frozenset({
    "r_pipe", "length", "n_ribs", "rib_height", "rib_width_outer", "rib_width_inner",
    "pitch_angle_deg", "core_mode", "core_radius_fraction", "r_inner_tube",
})
HELIX_RESOLUTION = frozenset({
    "n_z", "n_radial_outer", "n_radial_inner", "n_tangential_rib_half",
    "n_tangential_gap_half", "n_tangential_inner",
})
SURFACE_OPTIONS = {
    "surface_output_dir": "directory", "surface_z_min_m": "z_min_m",
    "surface_inlet_extension_m": "inlet_extension_m", "surface_cfd_z_max_m": "cfd_z_max_m",
}
CGNS_OPTIONS = frozenset({
    "msh_version", "fluid_only", "gmsh_exe", "keep_intermediate",
    "intermediate_msh", "save_all", "hex_order", "strip_cgns_prefixes",
})
MSH_MODES = ("export_gmsh", "export_gmsh_full")
VOLUME_MODES = (*MSH_MODES, "export_avl_cgns")
DEFAULT_OUTFILES = {
    "plot_2d": "debug_cross_section.png",
    "plot_2d_mesh": "debug_cross_section_mesh.png",
    "plot_3d_preview": "debug_3d_preview.png",
    "export_gmsh": "structured_geometry.msh",
    "export_gmsh_full": "structured_geometry_full.msh",
    "export_avl_cgns": "geometry_multidomain.cgns",
}
OPTION_KEYS = {mode: set() for mode in DEFAULT_OUTFILES}
OPTION_KEYS.update({mode: {"msh_version"} for mode in MSH_MODES})
OPTION_KEYS["export_avl_cgns"] = CGNS_OPTIONS
OPTION_KEYS["export_surfaces"] = set(SURFACE_OPTIONS.values())


@dataclass(frozen=True)
class MeshJobConfig:
    geometry_type: str
    parameters: dict
    resolution: dict
    output_mode: str
    outfile: str | None
    options_by_mode: dict[str, dict]

    def options_for(self, mode: str) -> dict:
        options = dict(self.options_by_mode.get(mode, {}))
        if mode in VOLUME_MODES and self.output_mode in VOLUME_MODES:
            previous = self.options_by_mode.get(self.output_mode, {})
            if "msh_version" in previous:
                options.setdefault("msh_version", previous["msh_version"])
        return options


def _object(value, section, allowed=None):
    if not isinstance(value, dict):
        raise ValueError(f"{section} must be a JSON object.")
    if allowed is not None:
        unknown = set(value) - allowed
        if unknown:
            raise ValueError(f"Unknown keys in {section}: {', '.join(sorted(unknown))}.")
    return value


def _mode(value):
    if not isinstance(value, str) or value not in OPTION_KEYS:
        raise ValueError(f"Unknown output mode {value!r}. Available modes: {', '.join(OPTION_KEYS)}.")
    return value


def _nonempty(value, label):
    if not isinstance(value, str) or not value:
        raise ValueError(f"{label} must be a non-empty string.")
    return value


def load_job_config(path: str | Path = DEFAULT_CONFIG_PATH) -> MeshJobConfig:
    data = _object(json.loads(Path(path).read_text(encoding="utf-8")), "Parameter file")
    if "type" in data:
        _object(data, "Parameter file", {"type", "output"})
        types = _object(data["type"], "type")
        if len(types) != 1:
            raise ValueError("type must contain exactly one selected geometry type.")
        key, settings = next(iter(types.items()))
        _nonempty(key, "type key")
        settings = _object(settings, f"type.{key}", {"geometry", "resolution"})
        parameters = _object(settings.get("geometry", {}), f"type.{key}.geometry")
        resolution = _object(settings.get("resolution", {}), f"type.{key}.resolution")
        output = _object(data.get("output"), "output", {"mode", "path", "options"})
        mode = _mode(output.get("mode"))
        outfile = _nonempty(output["path"], "output.path") if "path" in output else None
        if "path" in output and mode == "export_surfaces":
            raise ValueError("Surface export uses output.options.directory.")
        options = _object(output.get("options", {}), "output.options", OPTION_KEYS[mode])
        return MeshJobConfig(key, parameters, resolution, mode, outfile, {mode: options})
    if "geometry" in data or "output" in data:
        _object(data, "Parameter file", {"geometry", "resolution", "output"})
        geometry = _object(data.get("geometry"), "geometry", {"type", "parameters", "resolution"})
        if "resolution" in data and "resolution" in geometry:
            raise ValueError("Specify resolution either at the top level or under geometry, not both.")
        resolution = data.get("resolution", geometry.get("resolution", {}))
        output = _object(data.get("output"), "output", {"mode", "path", "options"})
        key = _nonempty(geometry.get("type"), "geometry.type")
        mode = _mode(output.get("mode"))
        outfile = _nonempty(output["path"], "output.path") if "path" in output else None
        if "path" in output and mode == "export_surfaces":
            raise ValueError("Surface export uses output.options.directory.")
        options = _object(output.get("options", {}), "output.options", OPTION_KEYS[mode])
        return MeshJobConfig(key, _object(geometry.get("parameters", {}), "geometry.parameters"),
                             _object(resolution, "resolution"),
                             mode, outfile, {mode: options})

    allowed = HELIX_PARAMETERS | HELIX_RESOLUTION | CGNS_OPTIONS | SURFACE_OPTIONS.keys() | {
        "geometry_type", "output_mode", "outfile",
    }
    _object(data, "Parameter file", allowed)
    key = _nonempty(data.get("geometry_type", "helix_pipe"), "geometry_type")
    mode = _mode(data.get("output_mode", "export_gmsh"))
    outfile = _nonempty(data.get("outfile", "helix_pipe_structured.msh"), "outfile")
    options_by_mode = {
        **{mode: {key: data[key] for key in OPTION_KEYS[mode] if key in data} for mode in VOLUME_MODES},
        "export_surfaces": {name: data[key] for key, name in SURFACE_OPTIONS.items() if key in data},
    }
    return MeshJobConfig(key, {key: data[key] for key in HELIX_PARAMETERS if key in data},
                         {key: data[key] for key in HELIX_RESOLUTION if key in data},
                         mode, outfile, options_by_mode)


def validate_output_options(mode: str, options: dict) -> None:
    _object(options, f"{mode} options", OPTION_KEYS[mode])
    if "msh_version" in options:
        version = options["msh_version"]
        if type(version) not in (int, float) or not isfinite(version) or version <= 0:
            raise ValueError("msh_version must be a positive finite number.")
    for key in ("fluid_only", "keep_intermediate", "save_all", "strip_cgns_prefixes"):
        if key in options and not isinstance(options[key], bool):
            raise ValueError(f"{key} must be a boolean.")
    for key in ("gmsh_exe", "directory"):
        if key in options:
            _nonempty(options[key], key)
    intermediate = options.get("intermediate_msh")
    if intermediate is not None and Path(_nonempty(intermediate, "intermediate_msh")).suffix.lower() != ".msh":
        raise ValueError("The intermediate MSH path must have a .msh extension.")
    if options.get("hex_order") not in (None, "default", "reverse", "flip_i", "flip_k"):
        raise ValueError("Unknown hex_order.")
    for key in ("z_min_m", "inlet_extension_m", "cfd_z_max_m"):
        if key in options and not (key == "cfd_z_max_m" and options[key] is None):
            value = options[key]
            if type(value) not in (int, float) or not isfinite(value):
                raise ValueError(f"{key} must be a finite number.")


def __getattr__(name):
    if name == "MeshGeneratorConfig":
        from .compat import MeshGeneratorConfig

        return MeshGeneratorConfig
    raise AttributeError(name)
