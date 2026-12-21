import json
import sys
from argparse import Namespace

import gmsh
import h5py
import pytest

from mesh_framework import cli
from mesh_framework.config import MeshJobConfig, load_job_config
from mesh_framework.geometry import GEOMETRIES, GeometryBuilder
from mesh_framework.geometries.helix_pipe import legacy_ordering
from mesh_framework.mesh import BoundaryGroup, Mesh, VolumeRegion


class BrickBuilder(GeometryBuilder):
    def build_mesh(self, selection):
        nodes = dict(enumerate(
            ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
             (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)), 1
        ))
        faces = {
            "floor": (1, 4, 3, 2), "ceiling": (5, 6, 7, 8),
            "west": (1, 5, 8, 4), "east": (2, 3, 7, 6),
            "south": (1, 2, 6, 5), "north": (4, 8, 7, 3),
        }
        region = VolumeRegion("brick", "brick", (tuple(nodes),))
        groups = tuple(BoundaryGroup(name, name, name, ("brick",), (face,)) for name, face in faces.items())
        return Mesh(nodes, (region,), groups)


@pytest.fixture
def brick(monkeypatch, tmp_path):
    def factory(parameters, resolution, report):
        assert parameters == {"size": 1}
        assert resolution == {}
        return BrickBuilder()

    monkeypatch.setitem(GEOMETRIES, "brick", factory)

    def invoke(mode, extension, *overrides):
        config = tmp_path / "parameters.json"
        outfile = tmp_path / f"brick.{extension}"
        config.write_text(json.dumps({
            "geometry": {"type": "brick", "parameters": {"size": 1}},
            "output": {"mode": mode, "path": str(outfile)},
        }))
        monkeypatch.setattr(sys, "argv", ["generate_mesh.py", "--config", str(config), *overrides])
        cli.main()
        return outfile

    return invoke


def test_brick_uses_native_gmsh_writer(brick):
    outfile = brick("export_gmsh_full", "msh")
    gmsh.initialize()
    try:
        gmsh.open(str(outfile))
        names = {gmsh.model.getPhysicalName(dim, tag) for dim, tag in gmsh.model.getPhysicalGroups()}
        assert names == {"brick", "floor", "ceiling", "west", "east", "south", "north"}
        _, determinants, _ = gmsh.model.mesh.getJacobians(5, [0.0, 0.0, 0.0])
        assert list(determinants) == pytest.approx([0.125])
    finally:
        gmsh.finalize()


def test_brick_uses_default_cgns_ordering(brick):
    outfile = brick("export_avl_cgns", "cgns", "--keep-intermediate")
    with h5py.File(outfile) as dataset:
        names = []
        dataset.visit(names.append)
        assert any("V_1_brick" in name for name in names)
    gmsh.initialize()
    try:
        gmsh.open(str(outfile.with_suffix(".intermediate.msh")))
        _, determinants, _ = gmsh.model.mesh.getJacobians(5, [0.0, 0.0, 0.0])
        assert list(determinants) == pytest.approx([0.125])
    finally:
        gmsh.finalize()


@pytest.mark.parametrize(("flag", "error"), [
    ("--plot-2d", "not supported by this geometry"),
    ("--export-surfaces", "not supported by this geometry"),
])
def test_brick_rejects_unsupported_modes(brick, capsys, flag, error):
    with pytest.raises(SystemExit) as exc:
        brick("export_gmsh_full", "msh", flag)
    assert exc.value.code == 2
    assert error in capsys.readouterr().err


def test_flat_and_nested_configuration(tmp_path):
    flat = {"r_pipe": 0.01, "n_z": 4, "msh_version": 4.1, "output_mode": "export_avl_cgns",
            "fluid_only": True, "outfile": "test.cgns"}
    nested = {
        "geometry": {"type": "helix_pipe", "parameters": {"r_pipe": 0.01}},
        "resolution": {"n_z": 4},
        "output": {"mode": "export_avl_cgns", "path": "test.cgns", "options": {
            "msh_version": 4.1, "fluid_only": True,
        }},
    }
    config = tmp_path / "job.json"
    jobs = []
    for data in (flat, nested):
        config.write_text(json.dumps(data))
        jobs.append(load_job_config(config))
    a, b = jobs
    assert (a.geometry_type, a.parameters, a.resolution, a.outfile) == (
        b.geometry_type, b.parameters, b.resolution, b.outfile
    )
    assert a.options_for(a.output_mode) == b.options_for(b.output_mode)
    assert a.options_for("export_gmsh") == b.options_for("export_gmsh") == {"msh_version": 4.1}

    current = {
        "type": {"helix_pipe": {"geometry": {"r_pipe": 0.01}, "resolution": {"n_z": 4}}},
        "output": nested["output"],
    }
    config.write_text(json.dumps(current))
    assert load_job_config(config) == b

    nested["geometry"]["resolution"] = nested.pop("resolution")
    config.write_text(json.dumps(nested))
    assert load_job_config(config).resolution == b.resolution
    nested["resolution"] = {"n_z": 5}
    config.write_text(json.dumps(nested))
    with pytest.raises(ValueError, match="Specify resolution"):
        load_job_config(config)


def test_output_path_precedence():
    job = MeshJobConfig("helix_pipe", {}, {}, "export_avl_cgns", "configured.cgns", {})
    args = Namespace(export_avl_cgns="positional.cgns", outfile="override.cgns", export_gmsh=None)
    assert cli._resolve_outfile("export_avl_cgns", args, job) == "positional.cgns"
    args.export_avl_cgns = None
    assert cli._resolve_outfile("export_avl_cgns", args, job) == "override.cgns"
    args.outfile = None
    assert cli._resolve_outfile("export_avl_cgns", args, job) == "configured.cgns"
    assert cli._resolve_outfile("export_gmsh", args, job) == "structured_geometry.msh"


def test_unknown_geometry_reports_available_types(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["generate_mesh.py", "--geometry-type", "unknown"])
    with pytest.raises(SystemExit) as exc:
        cli.main()
    assert exc.value.code == 2
    assert "Available types: channel_transition, helix_pipe" in capsys.readouterr().err


@pytest.mark.parametrize("data", [
    {"type": {}, "output": {"mode": "plot_2d"}},
    {"type": {"helix_pipe": {}, "channel_transition": {}}, "output": {"mode": "plot_2d"}},
    {"type": {"helix_pipe": {"geometry": []}}, "output": {"mode": "plot_2d"}},
    {"type": {"helix_pipe": {}}, "geometry": {}, "output": {"mode": "plot_2d"}},
    {"geometry": {}, "output": {}, "r_pipe": 0.007},
    {"geometry": {"type": "helix_pipe", "parameters": []}, "output": {"mode": "plot_2d"}},
    {"geometry": {"type": "helix_pipe"}, "output": {"mode": "plot_2d", "options": {"fluid_only": True}}},
])
def test_rejects_invalid_configuration(tmp_path, data):
    config = tmp_path / "job.json"
    config.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        load_job_config(config)


@pytest.mark.parametrize(("mode", "expected"), [
    ("default", (3, 2, 1, 0, 7, 6, 5, 4)),
    ("flip_i", (3, 0, 1, 2, 7, 4, 5, 6)),
    ("flip_k", (7, 6, 5, 4, 3, 2, 1, 0)),
    ("reverse", tuple(range(8))),
])
def test_legacy_cgns_ordering(mode, expected):
    ordering = legacy_ordering(mode)
    assert ordering.hexes == expected
    assert ordering.quads == (3, 2, 1, 0)
