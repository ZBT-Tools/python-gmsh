# Structured Geometry Mesh Framework

This project generates structured hexahedral meshes for two geometries:

- `helix_pipe` is a pipe with three helical ribs and fluid and rib-solid domains.
- `channel_transition` is a tapered open channel and the surrounding solid.

The shared `mesh_framework` package selects a geometry builder and writes Gmsh
MSH or CGNS files. The helix topology, meshing, and surface export live together
in `mesh_framework/geometries/helix_pipe`. The top-level `helix_mesh` package
provides compatibility imports and the earlier command-line entry point.

## Setup and first run

From the repository root in PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe .\generate_mesh.py
```

The last command reads the root [parameters.json](parameters.json). It currently
selects `helix_pipe` and exports the helix STL surface bundle to
`outputs/surfaces_short_bed`. Relative input and output paths are resolved from
the current working directory.

To generate the channel-transition example:

```powershell
.\.venv\Scripts\python.exe .\generate_mesh.py --config .\examples\channel_transition.json
.\.venv\Scripts\python.exe .\generate_mesh.py --config .\examples\channel_transition.json --export-avl-cgns outputs/channel_transition/channel_transition.cgns
```

The example's configured output is a full fluid-and-solid Gmsh mesh. Use the
second command for CGNS. Both output formats use metres for the configured
coordinates.

## Configuration

The root [parameters.json](parameters.json) is the default configuration.
The [channel example](examples/channel_transition.json) provides a complete
configuration for the other geometry. Use `--config PATH` or `--params PATH`
to select another file.

The `type` object contains exactly one selected geometry. Its `geometry` and
`resolution` objects contain parameters for that geometry. `output` controls
the requested operation:

```json
{
  "type": {
    "helix_pipe": {
      "geometry": {"length": 0.012, "core_mode": "center_point"},
      "resolution": {"n_z": 6}
    }
  },
  "output": {
    "mode": "export_avl_cgns",
    "path": "sample.cgns",
    "options": {"hex_order": "reverse"}
  }
}
```

The helix builder fills omitted geometry and resolution values from its
defaults. The channel builder requires all geometry dimensions and supplies
defaults for omitted resolution values. Unknown parameters and invalid settings
are rejected. JSON does not support comments.

The loader also accepts the earlier nested formats and legacy flat helix files.
[examples/helix_legacy.json](examples/helix_legacy.json) preserves the previous
flat configuration. The root file is the current schema example.

## Output modes

Choose the mode with `output.mode` or an output flag. Supply a file name in
`output.path` for file modes, or use the path attached to an export flag.

| Mode | CLI flag | Geometry support | Result |
| --- | --- | --- | --- |
| `plot_2d` | `--plot-2d` | Helix | Cross-section topology image |
| `plot_2d_mesh` | `--plot-2d-mesh` | Helix | Cross-section mesh image |
| `plot_3d_preview` | `--plot-3d-preview` | Helix | Volume mesh preview image |
| `export_gmsh` | `--export-gmsh OUTFILE` | Both | Fluid-only Gmsh MSH |
| `export_gmsh_full` | `--export-gmsh-full OUTFILE` | Both | Fluid and solid Gmsh MSH |
| `export_avl_cgns` | `--export-avl-cgns OUTFILE` | Both | CGNS, with both domains by default |
| `export_surfaces` | `--export-surfaces` | Helix | Fluid-boundary STL bundle |

Only one output-mode flag may be selected. A CLI mode takes precedence over
`output.mode`. For file modes, the path on an export flag takes precedence over
`--outfile`, followed by `output.path` when the selected mode matches the
configured mode. Otherwise the mode's default file name is used. Surface export
uses `output.options.directory`.

### Output options

Put options in `output.options` for the configured mode.

| Option | Modes | Meaning |
| --- | --- | --- |
| `msh_version` | Gmsh and CGNS | Gmsh MSH version, default `2.2` |
| `fluid_only` | CGNS | Export the fluid domain alone, default `false` |
| `gmsh_exe` | CGNS | Gmsh executable for fallback conversion, default `"gmsh"` |
| `keep_intermediate` | CGNS | Keep the intermediate MSH, default `false` |
| `intermediate_msh` | CGNS | Optional explicit intermediate `.msh` path |
| `save_all` | CGNS | Ask Gmsh to save all entities, default `false` |
| `hex_order` | Helix CGNS | `reverse`, `default`, `flip_i`, or `flip_k`; helix default `reverse` |
| `strip_cgns_prefixes` | CGNS | Experimental name post-processing, default `false` |
| `directory` | Helix STL | Output directory for the surface bundle |
| `z_min_m` | Helix STL | Global start of the ribbed section in metres |
| `inlet_extension_m` | Helix STL | Smooth upstream extension in metres |
| `cfd_z_max_m` | Helix STL | Optional global CFD outlet Z coordinate |

The channel uses standard hexahedral connectivity for CGNS and does not accept
`hex_order`. The helix `reverse` ordering and raw Gmsh CGNS names have been used
for AVL FIRE M. Keep `strip_cgns_prefixes` disabled for that workflow. Raw
names can include prefixes such as `V_1_` and `S_1_`.

CGNS export first uses the Python Gmsh API. If it fails or is unavailable, the
exporter writes an ASCII MSH 2.2 intermediate and calls the configured Gmsh
executable. The executable must support CGNS output.

If a CLI flag selects a different mode, options from a current-format JSON file
apply to its configured mode. An explicitly configured `msh_version` also
carries over between Gmsh and CGNS modes. Other destination-mode options use
their defaults unless overridden on the command line.

### CLI overrides

The CGNS flags are `--fluid-only`, `--gmsh-exe PATH`,
`--keep-intermediate`, `--intermediate-msh PATH`, `--save-all`,
`--hex-order reverse|flip_i|flip_k|default`, and `--strip-cgns-prefixes`.
The ordering flag applies to the helix builder.

The helix geometry also accepts `--length`, `--nz`, `--pitch-angle-deg`,
`--core-mode`, `--r-inner-tube`, `--r-pipe`, `--rib-height`,
`--rib-width-outer`, and `--rib-width-inner`. Set channel dimensions and
resolution in its JSON file. `--geometry-type` selects a registered builder,
but changing the type of a configuration that already contains geometry
parameters is rejected. Use a configuration for the desired geometry.

## Helix pipe

The helix has three ribs. In `center_point` mode, the cross-section has 18
quadrilateral patches, with six inner fluid patches, six outer fluid gap
patches, and six rib-solid patches. The inner patches meet at the center.
`annulus_tube` creates an inner circular boundary around a tube or probe
instead. The `axis_core` group is empty in center-point mode and contains
faces in annulus mode.

Helix `geometry` settings use metres except for angles:

| Parameter | Meaning |
| --- | --- |
| `r_pipe`, `length` | Outer pipe radius and axial length |
| `n_ribs` | Rib count; currently exactly `3` |
| `rib_height` | Radial height of each rib |
| `rib_width_outer`, `rib_width_inner` | Rib widths as chord distances at the outer wall and tip |
| `pitch_angle_deg` | Helix angle in degrees, measured against the circumferential direction |
| `core_mode` | `center_point` or `annulus_tube` |
| `core_radius_fraction` | Legacy reference radius as a fraction of the tip radius |
| `r_inner_tube` | Inner boundary radius in annulus mode |

The total rotation follows
`length / (pi * (2 * r_pipe) * tan(pitch_angle_deg * pi / 180)) * 360`
degrees. At `90` degrees the total twist is zero. Rib chord widths are converted
to angular widths using `2 * asin(width / (2 * radius))`.

The helix `resolution` uses `n_z` axial layers, `n_radial_inner` and
`n_radial_outer` radial subdivisions, and `n_tangential_inner`,
`n_tangential_rib_half`, and `n_tangential_gap_half` for patch subdivisions.
Shared patch edges must have matching subdivisions.

Full helix exports contain `DOM_GasVolume` and `DOM_RibVolume`. Boundary
names include `BND_I_Inlet_Gas`, `BND_O_Outlet_Gas`,
`BND_I_Inlet_Rib`, `BND_O_Outlet_Rib`, `BND_W_ReactorWall`,
`BND_W_RibWall`, and `axis_core`. In fluid-only output the omitted rib
interface is exported as `BND_W_RibWall`.

### Helix surface bundle

Set `output.mode` to `export_surfaces` and use the STL options above. The
exporter writes `tube_wall.stl`, `inlet.stl`, `outlet.stl`, and
`surface_manifest.json`. Coordinates are in metres and normals point outward
from the fluid. Helix phase is anchored at global Z = 0.

An `inlet_extension_m` creates a smooth upstream section.
`cfd_z_max_m` shortens the CFD surface to the next axial mesh layer while
`packing_tube_wall.stl` extends through the full ribbed length. Set the cutoff
to `null` for the full section. A successful single-domain export removes a
previous packing wall from that output directory. Inspect the manifest for
actual bounds and run surface diagnostics for the intended application.

## Channel transition

The [channel example](examples/channel_transition.json) contains dimensions
measured from the supplied STEP model, converted from millimetres to metres.
The geometry is symmetric about X = 0 and interpolates linearly between its Z
end sections. Its one fluid block and five solid blocks share nodes at their
interfaces. The side-block splits run from the channel-floor corners to the
outer walls at half the solid height.

All channel `geometry` values are required and expressed in metres:

| Parameter | Meaning |
| --- | --- |
| `outer_half_width` | Half-width of the outer solid envelope |
| `channel_top_half_width` | Half-width of the channel opening on the top plane |
| `bottom_y`, `top_y` | Y coordinates of the bottom and common top planes |
| `z_min`, `z_max` | Z coordinates of the two end sections |
| `floor_half_width_at_z_min`, `floor_half_width_at_z_max` | Channel-floor half-width at each end |
| `floor_y_at_z_min`, `floor_y_at_z_max` | Channel-floor Y coordinate at each end |

The `resolution` values are positive cell counts:

| Parameter | Direction | Default |
| --- | --- | --- |
| `n_width` | Across the channel and central lower block | 12 |
| `n_side` | Across each side column | 4 |
| `n_lower` | Through the lower row of solid blocks | 5 |
| `n_upper` | Through the upper row and channel | 8 |
| `n_z` | Along the transition | 16 |

The full mesh names its volumes `DOM_ChannelFluid` and `DOM_OuterSolid`.
`BND_FluidTop` and `BND_SolidTop` are separate on the common top plane.
`BND_FluidSolidInterface` contains the three contact surfaces, and
`BND_SolidExterior` contains the outer bottom and side faces. The end groups
are `BND_FluidZMin`, `BND_FluidZMax`, `BND_SolidZMin`, and
`BND_SolidZMax`. Assign inlet and outlet according to the intended flow
direction. Fluid-only output uses `BND_FluidWalls` for the channel walls.

## Checking exports

Inspect an MSH file with Gmsh:

```powershell
gmsh outputs/channel_transition/channel_transition.msh
```

In AVL FIRE M, use the CGNS importer and check the volume regions and boundary
groups for the selected geometry. Gmsh MSH and AVL's Gambit MSH importer are
different formats. If CGNS conversion needs investigation, use
`--keep-intermediate` to retain the MSH file. A manual conversion is:

```powershell
gmsh intermediate.msh -0 -format cgns -o test.cgns
```

Run the test suite from the repository root:

```powershell
$env:MPLBACKEND = 'Agg'
.\.venv\Scripts\python.exe -m pytest -q
```

Some CGNS tests need a callable Gmsh executable on `PATH`. The Python
environment also needs the packages in [requirements.txt](requirements.txt).

## Adding a geometry

Register a builder in [mesh_framework/geometry.py](mesh_framework/geometry.py).
The builder validates its own geometry and resolution parameters and returns
a labeled 3D mesh using the HEX8 regions and QUAD4 boundary groups in
[mesh_framework/mesh.py](mesh_framework/mesh.py). Return positively ordered
hexahedra and outward-oriented quadrilaterals, with the owner listed first for
shared interfaces. The shared MSH and CGNS writers consume these groups.
Preview and STL operations are optional builder capabilities.
