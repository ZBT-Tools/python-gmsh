"""Compatibility imports for the original helix API."""
from dataclasses import dataclass

from .geometries.helix_pipe import export_avl as legacy_export_avl
from .geometries.helix_pipe import export_gmsh as legacy_export_gmsh
from .geometries.helix_pipe import extrude as legacy_extrude
from .geometries.helix_pipe import mesh2d as legacy_mesh2d
from .geometries.helix_pipe import params as legacy_params
from .geometries.helix_pipe import topology as legacy_topology


@dataclass
class MeshGeneratorConfig(legacy_params.HelixMeshParams):
    geometry_type: str = "helix_pipe"

    @classmethod
    def from_json(cls, path):
        import json
        from pathlib import Path
        from .config import SURFACE_OPTIONS, load_job_config

        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if "type" not in data and "geometry" not in data and "output" not in data:
            return super().from_json(path)
        job = load_job_config(path)
        if job.geometry_type != "helix_pipe":
            raise ValueError("MeshGeneratorConfig supports helix_pipe only.")
        options = dict(job.options_for(job.output_mode))
        for field, name in SURFACE_OPTIONS.items():
            if name in options and job.output_mode == "export_surfaces":
                options[field] = options.pop(name)
        values = {**job.parameters, **job.resolution, **options, "geometry_type": job.geometry_type,
                  "output_mode": job.output_mode}
        if job.outfile is not None:
            values["outfile"] = job.outfile
        return cls(**values)

    def validate(self) -> None:
        if self.geometry_type != "helix_pipe":
            raise ValueError("geometry_type must be one of: helix_pipe.")
        super().validate()
