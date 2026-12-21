"""Compatibility imports for the former helix_mesh package."""

import importlib
import sys

for _name in ("params", "topology", "mesh2d", "extrude", "boundaries",
              "surface_export", "export_gmsh", "export_avl"):
    _module = importlib.import_module(f"mesh_framework.geometries.helix_pipe.{_name}")
    sys.modules[f"{__name__}.{_name}"] = _module
    globals()[_name] = _module
