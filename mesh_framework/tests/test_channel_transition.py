from collections import defaultdict
from pathlib import Path

import gmsh
import pytest

from mesh_framework.config import load_job_config
from mesh_framework.geometry import geometry_factory
from mesh_framework.writers.gmsh import populate_model

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "channel_transition.json"
HEX_FACES = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))


@pytest.fixture
def transition():
    job = load_job_config(EXAMPLE)
    return geometry_factory(job.geometry_type)(job.parameters, job.resolution, None)


@pytest.mark.parametrize("selection", ("fluid", "all"))
def test_boundary_faces_and_shared_interface(transition, selection):
    mesh = transition.build_mesh(selection)
    mesh.validate()
    owners = defaultdict(list)
    for region in mesh.regions:
        for hexes in region.hexes:
            for face in HEX_FACES:
                owners[tuple(sorted(hexes[i] for i in face))].append(region.key)
    expected = {key: set(regions) for key, regions in owners.items() if len(regions) == 1 or len(set(regions)) == 2}
    actual = {}
    for group in mesh.boundaries:
        for quad in group.quads:
            key = tuple(sorted(quad))
            assert key not in actual
            actual[key] = set(group.region_keys)
            if group.key.endswith("_top"):
                assert {mesh.nodes[node][1] for node in quad} == {transition.dimensions.top_y}
    assert actual == expected
    counts = {region.key: len(region.hexes) for region in mesh.regions}
    assert counts == ({"fluid": 1536} if selection == "fluid" else {"fluid": 1536, "solid": 2624})
    interface = next(group for group in mesh.boundaries if group.key in ("fluid_solid_interface", "fluid_walls"))
    assert len(interface.quads) == (12 + 2 * 8) * 16


def test_positive_jacobians_and_cad_volumes(transition):
    mesh = transition.build_mesh("all")
    gmsh.initialize()
    try:
        populate_model(gmsh, mesh, model_name="transition")
        # Check the layer endpoints and integrate the trilinear HEX8 volumes.
        corners = [v for x in (-1, 1) for y in (-1, 1) for z in (-1, 1) for v in (x, y, z)]
        points, weights = gmsh.model.mesh.getIntegrationPoints(5, "Gauss3")
        for tag, cad_volume_mm3 in ((1, 1.873823214), (2, 4.018447839)):
            _, determinants, _ = gmsh.model.mesh.getJacobians(5, corners, tag)
            assert len(determinants) > 0
            assert min(determinants) > 0
            _, determinants, _ = gmsh.model.mesh.getJacobians(5, points, tag)
            volume = (determinants.reshape(-1, len(weights)) @ weights).sum()
            assert volume * 1e9 == pytest.approx(cad_volume_mm3, rel=1e-8)
    finally:
        gmsh.finalize()
