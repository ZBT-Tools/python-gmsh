"""Export a consistently oriented triangulated fluid boundary in metres."""
from __future__ import annotations

from collections import defaultdict
import json
import copy
import shutil
import math
import os
from pathlib import Path
import struct
import tempfile

from . import boundaries


def _triangles(quads):
    for a, b, c, d in quads:
        yield (a, b, c)
        yield (a, c, d)


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _write_stl(path, triangles, points, reverse):
    with path.open('wb') as stream:
        stream.write(b'Fluid boundary, coordinates in metres'.ljust(80, b'\0'))
        stream.write(struct.pack('<I', len(triangles)))
        for a, b, c in triangles:
            if reverse:
                b, c = c, b
            # Verify the float32 coordinates actually written, not only the input mesh.
            xyz = [struct.unpack('<3f', struct.pack('<3f', *points[i])) for i in (a, b, c)]
            u = tuple(xyz[1][i]-xyz[0][i] for i in range(3))
            v = tuple(xyz[2][i]-xyz[0][i] for i in range(3))
            normal = _cross(u, v)
            mag = math.sqrt(sum(x*x for x in normal))
            if not math.isfinite(mag) or mag == 0:
                raise ValueError('Surface contains a degenerate triangle after STL conversion')
            stream.write(struct.pack('<12fH', *(tuple(x/mag for x in normal) + xyz[0] + xyz[1] + xyz[2]), 0))


def export_surfaces(mesh, config):
    """Write wall (including ribs/core), inlet and outlet as matching STL patches.

    z_min translates the section and rotates it to keep the helix phase anchored
    at global z=0. Fluid boundary normals point outward from the fluid volume.
    """
    if not config.surface_output_dir:
        raise ValueError("surface_output_dir must not be empty.")
    if not math.isfinite(config.surface_z_min_m):
        raise ValueError("surface_z_min_m must be finite.")
    extension = config.surface_inlet_extension_m
    if not math.isfinite(extension) or extension < 0:
        raise ValueError("surface_inlet_extension_m must be non-negative and finite.")

    nodes = dict(mesh.nodes)
    faces = boundaries.classify_fluid_boundary_faces(mesh, config)
    groups = {
        'tube_wall.stl': list(_triangles(faces['outer_wall'] + faces['rib_wall'] + faces['axis_core'])),
        'inlet.stl': list(_triangles(faces['inlet'])),
        'outlet.stl': list(_triangles(faces['outlet'])),
    }
    if extension:
        full = boundaries.build_gmsh_full_export_data(mesh, config)
        rib_quads = [face.node_ids for face in full.boundary_faces['inlet_rib']]
        cap_quads = faces['inlet'] + rib_quads
        # All cap triangles are oriented toward +z in this mesh's original winding.
        cap_tris = list(_triangles(cap_quads))
        cap_edges = defaultdict(list)
        for a, b, c in cap_tris:
            for u, v in ((a,b),(b,c),(c,a)):
                cap_edges[tuple(sorted((u,v)))].append((u,v))
        if any(len(v) > 2 for v in cap_edges.values()):
            raise ValueError('Invalid rib and gas inlet topology')
        perimeter = [values[0] for values in cap_edges.values() if len(values)==1]
        if not perimeter:
            raise ValueError('Cannot construct smooth inlet perimeter')
        base_ids = {node for tri in cap_tris for node in tri}
        first_id = max(mesh.nodes) + 1
        bottom = {node: first_id+i for i,node in enumerate(sorted(base_ids))}
        for node, new_id in bottom.items():
            x,y,z = mesh.nodes[node]
            nodes[new_id] = (x,y,z-extension)
        groups['inlet.stl'] = [tuple(bottom[i] for i in tri) for tri in cap_tris]
        # Reverse rib cross-section winding: these faces bound the fluid upstream.
        groups['tube_wall.stl'].extend((a,c,b) for a,b,c in _triangles(rib_quads))
        for u,v in perimeter:
            groups['tube_wall.stl'].extend(((bottom[v],bottom[u],u),(bottom[v],u,v)))
    if any(not items for items in groups.values()):
        raise ValueError('Wall, inlet and outlet must all contain faces')
    angle = config.total_twist * config.surface_z_min_m / config.length
    cs, sn = math.cos(angle), math.sin(angle)
    points = {i: (cs*x-sn*y, sn*x+cs*y, z+config.surface_z_min_m)
              for i, (x, y, z) in nodes.items()}
    edges = defaultdict(list)
    signed_volume = 0.0
    for triangles in groups.values():
        for tri in triangles:
            a, b, c = tri
            for u, v in ((a, b), (b, c), (c, a)):
                edges[tuple(sorted((u, v)))].append(1 if u < v else -1)
            v = _cross(points[b], points[c])
            signed_volume += sum(points[a][i]*v[i] for i in range(3))/6
    if any(len(dirs) != 2 or sum(dirs) != 0 for dirs in edges.values()):
        raise ValueError('Combined boundary is not closed and consistently oriented')
    if not math.isfinite(signed_volume) or abs(signed_volume) < 1e-24:
        raise ValueError('Combined boundary has zero or invalid signed volume')
    reverse = signed_volume < 0
    output = Path(config.surface_output_dir)
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.surface-export-', dir=output) as tmp:
        stage = Path(tmp)
        for name, triangles in groups.items():
            _write_stl(stage / name, triangles, points, reverse)
        manifest = {
            'units': 'm', 'normal_direction': 'outward_from_fluid',
            'z_min_m': config.surface_z_min_m - extension,
            'rib_start_z_m': config.surface_z_min_m,
            'smooth_inlet_extension_m': extension,
            'z_max_m': config.surface_z_min_m + mesh.length,
            'phase_reference': 'zero radians at z=0',
            'r_pipe_m': config.r_pipe, 'rib_height_m': config.rib_height,
            'rib_width_outer_m': config.rib_width_outer, 'rib_width_inner_m': config.rib_width_inner,
            'n_ribs': config.n_ribs, 'pitch_angle_deg': config.pitch_angle_deg,
            'n_z': mesh.n_z, 'core_mode': config.core_mode,
            'ribbed_fluid_area_m2': sum(abs((mesh.nodes[b][0]-mesh.nodes[a][0])*(mesh.nodes[c][1]-mesh.nodes[a][1]) - (mesh.nodes[b][1]-mesh.nodes[a][1])*(mesh.nodes[c][0]-mesh.nodes[a][0])) / 2 for a,b,c in _triangles(faces['inlet'])),
            'boundary_quads': {name: len(items) for name, items in faces.items()},
            'triangle_counts': {name: len(items) for name, items in groups.items()},
            'enclosed_volume_m3': abs(signed_volume),
        }
        (stage / 'surface_manifest.json').write_text(json.dumps(manifest, indent=2)+'\n', encoding='utf-8')
        for name in (*groups, 'surface_manifest.json'):
            os.replace(stage / name, output / name)
    print(f'Exported fluid boundary surfaces to {output}')


def export_surface_bundle(mesh, config):
    """Export a long packing collider and optionally a shorter matching CFD domain."""
    cutoff = config.surface_cfd_z_max_m
    if cutoff is None:
        export_surfaces(mesh, config)
        (Path(config.surface_output_dir) / 'packing_tube_wall.stl').unlink(missing_ok=True)
        return
    if not config.surface_z_min_m < cutoff <= config.surface_z_min_m + mesh.length:
        raise ValueError("surface_cfd_z_max_m must be within the ribbed section.")
    if not config.surface_output_dir:
        raise ValueError("surface_output_dir must not be empty.")
    from dataclasses import replace
    output = Path(config.surface_output_dir)
    output.mkdir(parents=True, exist_ok=True)
    step = mesh.length / mesh.n_z
    layers = min(mesh.n_z, max(1, math.ceil((cutoff-config.surface_z_min_m)/step - 1e-10)))
    shortened = copy.copy(mesh)
    shortened.hexes = [hex_element for hex_element in mesh.hexes if hex_element.layer < layers]
    shortened.n_z = layers
    shortened.length = layers * step
    with tempfile.TemporaryDirectory(prefix='.packing-surface-', dir=output) as tmp:
        export_surfaces(mesh, replace(config, surface_output_dir=tmp))
        export_surfaces(shortened, config)
        shutil.copy2(Path(tmp)/'tube_wall.stl', output/'packing_tube_wall.stl')
        manifest_path = output/'surface_manifest.json'
        manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
        manifest['packing_z_max_m'] = config.surface_z_min_m + mesh.length
        manifest['packing_n_z'] = mesh.n_z
        manifest['requested_cfd_z_max_m'] = cutoff
        manifest['cfd_z_max_snapped_to_mesh_layer'] = True
        manifest_path.write_text(json.dumps(manifest, indent=2)+'\n', encoding='utf-8')
