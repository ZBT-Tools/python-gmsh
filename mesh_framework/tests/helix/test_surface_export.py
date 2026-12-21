import json
import math
import struct
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
import sys

from mesh_framework.config import MeshGeneratorConfig
from mesh_framework.generator import build_cross_section_topology, build_surface_mesh, build_volume_mesh
from mesh_framework.surface_export import export_surface_bundle, export_surfaces


def make_export(path, z_min=0, length=.012, n_z=6, core='center_point'):
    p = MeshGeneratorConfig(length=length, n_z=n_z, surface_z_min_m=z_min,
                            surface_output_dir=str(path), core_mode=core)
    points, patches = build_cross_section_topology(p)
    mesh = build_volume_mesh(build_surface_mesh(points, patches), p)
    export_surfaces(mesh, p)
    return json.loads((path/'surface_manifest.json').read_text())


def read_stl(path):
    data = path.read_bytes()
    n = struct.unpack_from('<I', data, 80)[0]
    assert len(data) == 84 + 50*n
    for i in range(n):
        row = struct.unpack_from('<12fH', data, 84+50*i)
        yield tuple(row[3:6]), tuple(row[6:9]), tuple(row[9:12])


def test_exported_triangle_surface_is_closed_and_outward(tmp_path):
    manifest = make_export(tmp_path)
    edges = defaultdict(list)
    volume = 0.0
    for name in ('tube_wall.stl','inlet.stl','outlet.stl'):
        triangles = list(read_stl(tmp_path/name))
        assert len(triangles) == manifest['triangle_counts'][name]
        for a,b,c in triangles:
            for u,v in ((a,b),(b,c),(c,a)):
                edges[tuple(sorted((u,v)))].append(1 if u < v else -1)
            volume += (a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2]) + a[2]*(b[0]*c[1]-b[1]*c[0]))/6
    assert all(len(v)==2 and sum(v)==0 for v in edges.values())
    assert volume > 0
    assert math.isclose(volume, manifest['enclosed_volume_m3'], rel_tol=1e-5)


def test_shifted_sections_share_global_helix_phase(tmp_path):
    a=tmp_path/'a';b=tmp_path/'b'
    make_export(a,z_min=-.004,length=.012,n_z=6)
    make_export(b,z_min=0,length=.008,n_z=4)
    def wall_slice(path):
        return {tuple(round(x,8) for x in vertex) for tri in read_stl(path/'tube_wall.stl')
                for vertex in tri if abs(vertex[2]-.004)<1e-8}
    assert wall_slice(a)
    assert wall_slice(a)==wall_slice(b)


def test_annular_core_is_in_wall_and_boundary_closed(tmp_path):
    manifest = make_export(tmp_path, core='annulus_tube')
    assert manifest['boundary_quads']['axis_core'] > 0
    edges=Counter(tuple(sorted((u,v))) for name in ('tube_wall.stl','inlet.stl','outlet.stl')
                  for tri in read_stl(tmp_path/name) for u,v in zip(tri,tri[1:]+tri[:1]))
    assert set(edges.values()) == {2}


def test_cli_uses_json_surface_configuration(tmp_path):
    root = Path(__file__).resolve().parents[3]
    config = json.loads((root/'parameters.json').read_text())
    config['type']['helix_pipe']['geometry']['length'] = .012
    config['type']['helix_pipe']['resolution']['n_z'] = 6
    config['output']['options'].update(directory=str(tmp_path/'out'), z_min_m=-.004,
                                       inlet_extension_m=0, cfd_z_max_m=.004)
    config_path=tmp_path/'params.json'
    config_path.write_text(json.dumps(config))
    result=subprocess.run([sys.executable, str(root/'generate_mesh.py'), '--config', str(config_path)],
                          cwd=root, capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    manifest=json.loads((tmp_path/'out/surface_manifest.json').read_text())
    assert manifest['z_min_m']==-.004
    assert math.isclose(manifest['z_max_m'],.004)
    assert math.isclose(manifest['packing_z_max_m'],.008)
    assert (tmp_path/'out/packing_tube_wall.stl').exists()
    cfd = set(read_stl(tmp_path/'out/tube_wall.stl'))
    packing = set(read_stl(tmp_path/'out/packing_tube_wall.stl'))
    assert cfd <= packing
    assert manifest['rib_height_m']==.002


def test_cli_plot_length_override_ignores_surface_cutoff(tmp_path):
    root = Path(__file__).resolve().parents[3]
    result = subprocess.run(
        [sys.executable, str(root / 'generate_mesh.py'), '--plot-2d', '--length', '0.012'],
        cwd=tmp_path, capture_output=True, text=True, timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / 'debug_cross_section.png').is_file()


def test_single_domain_rerun_clears_previous_packing_wall(tmp_path):
    config = MeshGeneratorConfig(
        length=.012, n_z=2, surface_output_dir=str(tmp_path), surface_cfd_z_max_m=.006,
    )
    mesh = build_volume_mesh(build_surface_mesh(*build_cross_section_topology(config)), config)
    export_surface_bundle(mesh, config)
    packing_wall = tmp_path / 'packing_tube_wall.stl'
    assert packing_wall.is_file()

    config.surface_cfd_z_max_m = None
    export_surface_bundle(mesh, config)
    assert not packing_wall.exists()
    manifest = json.loads((tmp_path / 'surface_manifest.json').read_text())
    assert manifest['z_max_m'] == config.length


def test_smooth_inlet_closes_rib_entrances(tmp_path):
    p=MeshGeneratorConfig(length=.012, n_z=6, surface_z_min_m=0,
                          surface_inlet_extension_m=.02, surface_output_dir=str(tmp_path))
    points, patches=build_cross_section_topology(p)
    mesh=build_volume_mesh(build_surface_mesh(points, patches), p)
    export_surfaces(mesh,p)
    wall=list(read_stl(tmp_path/'tube_wall.stl'))
    transition=[tri for tri in wall if all(abs(v[2]) < 1e-9 for v in tri)]
    assert len(transition)>0
    for a,b,c in transition:
        cross_z=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
        assert cross_z>0
    tris=[tri for name in ('tube_wall.stl','inlet.stl','outlet.stl') for tri in read_stl(tmp_path/name)]
    edges=defaultdict(list)
    for tri in tris:
        for u,v in zip(tri,tri[1:]+tri[:1]): edges[tuple(sorted((u,v)))].append(1 if u<v else -1)
    assert all(len(v)==2 and sum(v)==0 for v in edges.values())
    manifest=json.loads((tmp_path/'surface_manifest.json').read_text())
    assert manifest['z_min_m']==-.02 and manifest['rib_start_z_m']==0
