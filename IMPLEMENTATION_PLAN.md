# Generalize the mesh framework

## Goal and scope

Make the helix one geometry implementation behind a small framework interface. A builder for a second geometry must be able to supply a 3D mesh with named regions and boundaries directly. The shared Gmsh and CGNS writers should work from that mesh without knowing how it was generated.

This refactor covers the existing eight-node hexahedra and four-node quadrilateral faces. The non-tubular production geometry, additional element types, and a choice of CAD or meshing engine belong to the next task. Use a single Cartesian brick in tests to show that the framework works without helix parameters or a cross-section workflow.

Keep the two launch scripts, existing CLI flags, both flat JSON configurations, and the functions and types currently listed in `mesh_framework.__all__` working. Preserve the shipped configuration values, output paths, and mode defaults. Retain the current helix algorithms and solver-specific output behavior. Avoid regenerated meshes and binary reference files in the patch.

## Target structure

| File | Responsibility |
| --- | --- |
| `mesh_framework/config.py` | Parse job configuration, normalize legacy JSON, and resolve mode-specific output options. |
| `mesh_framework/compat.py` | Own the existing `MeshGeneratorConfig` class and any imports needed by the old Python API. Re-export that class lazily from `mesh_framework.config` and from the package root. |
| `mesh_framework/geometry.py` | Define the builder interface, the built-in registry, and dispatch. |
| `mesh_framework/mesh.py` | Define the shared mesh data and its structural validation. |
| `mesh_framework/geometries/helix_pipe.py` | Parse helix parameters, call the helix algorithms, and convert their results to the shared mesh. Supply the helix preview, STL bundle, and CGNS ordering behavior. |
| `mesh_framework/writers/gmsh.py` | Populate the Gmsh model and write native MSH. Also write the ASCII MSH 2.2 intermediate used by the executable fallback. |
| `mesh_framework/writers/avl.py` | Coordinate direct and executable CGNS export, temporary files, diagnostics, and optional name stripping. |
| `helix_mesh/` | Own the helix algorithms and compatibility wrappers. Add `boundaries.py` for face adjacency and helix boundary classification, and move the particle-resolved STL workflow to `surface_export.py`. |
| `mesh_framework/cli.py` | Parse existing flags, load the job, resolve the requested mode, and dispatch to the builder or writer. |

Use ordinary package imports. Register a factory in `geometry.py` that imports the helix builder inside the factory function. The builder can then depend on the interface without creating an import cycle. The shared mesh and writer modules must be importable without loading `helix_mesh`, Matplotlib, or the Python Gmsh binding. Keep the compatibility imports lazy at the package root and in `config.py`. Load the Gmsh binding at the operation that uses it.

## Configuration contract

Support the current flat file and a nested form. A document containing either `geometry` or `output` uses the nested form and must supply both. A flat file continues to accept the existing keys and defaults to `helix_pipe` when `geometry_type` is absent. Reject mixed forms, unknown keys, and non-object sections with an error that identifies the offending key or section.

```json
{
  "geometry": {
    "type": "helix_pipe",
    "parameters": {
      "r_pipe": 0.007,
      "length": 0.391,
      "core_mode": "center_point",
      "pitch_angle_deg": 60
    },
    "resolution": {
      "n_z": 200,
      "n_radial_outer": 4
    }
  },
  "output": {
    "mode": "export_avl_cgns",
    "path": "helix_pipe.cgns",
    "options": {
      "hex_order": "reverse"
    }
  }
}
```

In the nested form, `geometry.type` and `output.mode` are required. The geometry parameter and resolution objects, the output path for file modes, and the output options object are optional. Missing values use the existing helix defaults or the defaults for the selected output mode. Validate the helix settings in the helix implementation. Keep the existing mutable `MeshGeneratorConfig` API and its flat `from_json` behavior. Add a separate `load_job_config(path)` function for the new CLI path. It returns a `MeshJobConfig` with the geometry key, separate parameter and resolution mappings, the configured output mode and path, and output options indexed by mode. The flat adapter can fill several options entries, while the nested reader fills only the configured mode.

| Current flat keys | Nested location |
| --- | --- |
| `geometry_type` | `geometry.type` |
| `r_pipe`, `length`, `n_ribs`, `rib_height`, `rib_width_outer`, `rib_width_inner`, `pitch_angle_deg`, `core_mode`, `core_radius_fraction`, `r_inner_tube` | `geometry.parameters`, with the same names |
| `n_z`, `n_radial_outer`, `n_radial_inner`, `n_tangential_rib_half`, `n_tangential_gap_half`, `n_tangential_inner` | `geometry.resolution`, with the same names |
| `output_mode`, `outfile` | `output.mode`, `output.path` for file modes |
| `msh_version` | `output.options.msh_version` for native MSH or CGNS |
| `fluid_only`, `gmsh_exe`, `keep_intermediate`, `intermediate_msh`, `save_all`, `hex_order`, `strip_cgns_prefixes` | CGNS `output.options`, with the same names |
| `surface_output_dir`, `surface_z_min_m`, `surface_inlet_extension_m`, `surface_cfd_z_max_m` | STL `output.options.directory`, `z_min_m`, `inlet_extension_m`, `cfd_z_max_m` |

### CLI precedence

1. Select the config file using `--config` or `--params`. Resolve the geometry type and apply explicitly supplied geometry flags before calling that geometry's parser. The existing geometry-specific flags are helix overrides. Reject them with a clear error if a different builder is selected.
2. Select the effective output mode. Preserve the current mutually exclusive mode flags and use the JSON mode when no flag is passed. Use the export flag's positional path first, then `--outfile`, then the JSON path when the mode matches, then the existing mode default. Surface export continues to use its directory.
3. For a flat file, retain settings for every mode during normalization so an explicit mode can use applicable saved options. For a nested file, use the configured options when the effective mode matches. When changing modes, start with the destination mode's defaults. Preserve an explicitly configured `msh_version` when switching between native MSH and CGNS. Apply explicit CLI output overrides last. The existing store-true flags continue to override only when present.
4. Validate settings for the effective mode before generating the mesh. Keep STL cutoff and offset checks on the STL path. Leave relative paths relative to the process working directory, as they are today.

## Geometry and mesh contracts

The registry maps a geometry key to a factory that accepts the normalized geometry parameter and resolution objects. The factory validates the geometry and returns a configured builder. Use one explicit built-in registration for `helix_pipe`. Unknown-type errors should list the registered keys.

The required builder operation is `build_mesh(selection)`, where `selection` is `"all"` or `"fluid"`. Keep previews and the STL bundle as optional operations with a clear unsupported-mode error by default. Allow an optional CGNS ordering override on the builder. A builder with standard connectivity needs only `build_mesh` to support the native Gmsh and default CGNS paths. Construct the builder once per CLI invocation.

### Mesh fields

- `Mesh` holds a mapping from positive node IDs to XYZ coordinates in metres, an ordered sequence of `VolumeRegion` entries, and an ordered sequence of `BoundaryGroup` entries.
- `VolumeRegion` has a unique internal key, an export name, and a sequence of eight-node connectivities in standard positive Gmsh HEX8 order.
- `BoundaryGroup` has a unique internal key, an entity name, an optional physical name, one or two region keys, and a sequence of four-node connectivities. A single region means an exterior face. For an interface, list the owner first and orient the face outward from that owner. Preserve empty groups, since the helix currently declares an empty `axis_core` group in center-point mode.
- Validation covers finite coordinates, distinct node IDs per element, references to existing nodes and regions, unique group keys, and supported element sizes. Keep geometry-specific quality checks with the builder. Use a positive center Jacobian on the test brick and helix regression cases to check the ordering convention. Avoid a second face-adjacency pass in the shared writer.

The builder returns the requested, already labeled mesh. For helix `"fluid"`, it omits solids and supplies exposed rib-wall faces. For `"all"`, it includes solids and supplies the shared interface. The writer should receive both views through the same signature and should only read the supplied groups. This preserves current labeling without building a general mesh-subsetting algorithm.

### Ordering and names for AVL FIRE M

The legacy helix volume tuples and boundary windings differ from the native writer convention. Apply the existing native MSH transformation once when adapting legacy helix data to `Mesh`.

- For volume connectivity, `canonical = legacy_reverse(raw)`. The current `reverse` permutation is its own inverse. For CGNS, compute `raw = legacy_reverse(canonical)` and then apply the configured legacy `hex_order` to `raw`. This preserves `default`, `flip_i`, `flip_k`, and `reverse`. The shipped AVL default remains `reverse`.
- For boundary connectivity, reverse the four-node tuple when converting from the helix tuple to canonical form. Reverse it again for the helix CGNS path to preserve the established boundary winding. Apply both CGNS permutations in the shared writer input path for direct conversion and for the executable fallback.
- Pass the two export permutations as writer arguments computed at the geometry boundary. Represent an unspecified CGNS `hex_order` as `None` in the shared options. The generic builder maps it to two identity permutations. The helix builder maps it to the established `reverse` profile. Reject explicit legacy `hex_order` values for builders without that profile.
- Preserve region and boundary order, region-to-surface relationships, entity and physical names, and the physical group assignment sequence. In full helix mode, `fluid_solid_interface` is a shared discrete entity with no physical name. In fluid-only mode, the exposed rib wall is a named physical group. Keep raw CGNS prefixes by default and preserve existing behavior for `save_all` and optional prefix stripping.

## Implementation sequence

### 0. Establish the compatibility baseline

- [ ] Inspect `git status --short`, record the starting commit and any existing local edits, and preserve the user's work. Use an isolated copy of the starting source for before-and-after exports if needed. Avoid writing to the repository's existing mesh or output directories.
- [ ] Run the current full suite. The last known result is 110 passed with the local Gmsh launcher enabled. Record the actual result for the starting revision and investigate failures before modifying the code.
- [ ] Generate representative exports in a temporary directory. Start with the shipped geometry and override `length = 0.012` m and `n_z = 6`. Test center-point and annular cores, both Gmsh inclusion modes, direct CGNS with the established defaults, and the STL bundle. For the bundle, use `surface_z_min_m = 0`, `surface_inlet_extension_m = 0.002`, and `surface_cfd_z_max_m = 0.005`. Expect three CFD layers with the outlet at `0.006` m and six packing layers. Save the exact inputs and comparison method so the exports can be repeated after the writer changes.
- [ ] Compare CGNS by group names, coordinates, and ordered vertex coordinates within each element. Permit node-ID renumbering and changes in element listing order. Check Gmsh region and boundary names, cell counts, and positive center Jacobians by reopening both MSH variants. Keep generated binaries in temporary storage.

### 1. Clean up package imports

- [ ] Add `helix_mesh/__init__.py`. Convert bare sibling imports in `topology.py`, `mesh2d.py`, `extrude.py`, `export_gmsh.py`, and `export_avl.py` to relative imports. Update `mesh_framework/compat.py` and tests to use package-qualified imports. Remove test `sys.path` changes that exist only to make bare imports work.
- [ ] Keep the legacy script callable by path. Retain its repository-root bootstrap if it is required when the script is launched from a different working directory. Remove the process-wide insertion of the helix source directory.
- [ ] Verify root-package imports, both scripts' `--help`, and the framework API and parameter tests. This phase should leave the CLI and meshing behavior intact.

### 2. Add configuration normalization and geometry registration

- [ ] Introduce the nested job loader and output option types. Keep effective-mode and output-path resolution testable without running Gmsh. Normalize legacy field names at the loader boundary and construct `HelixMeshParams` from the geometry inputs in the helix factory. Move the old `MeshGeneratorConfig` class to `compat.py` and preserve both public import paths through module `__getattr__`. Keep `DEFAULT_CONFIG_PATH` available at the same two import paths.
- [ ] Add the registry and helix factory. Share the existing helix geometry validation and dataclass defaults. Preserve the two core modes, the three-rib constraint, and the mesh quality checks from the current algorithms.
- [ ] Add focused tests for flat and nested equivalence, defaults, unknown keys and types, output-path precedence, and mode overrides. Keep the existing CLI operational while the writers are migrated.

### 3. Adapt the helix to the shared mesh

- [ ] Move adjacency collection, boundary classification, and the legacy export group names from `helix_mesh/export_gmsh.py` into `helix_mesh/boundaries.py`. Re-export existing helper names from their old module where callers or tests use them. Keep one implementation of the face classification rules.
- [ ] Implement `Mesh` and adapt the existing full and fluid-only classification results. Reuse the legacy node IDs and points. Convert winding at the adapter and preserve order within each region and boundary group. Apply each group's owning region keys, physical name, and entity name explicitly.
- [ ] Keep `Mesh2D`, `Mesh3D`, layer indices, patch grids, and legacy builders available for the public Python wrappers, previews, and STL bundle. The shared mesh carries only writer-facing geometry and groups. Move the STL bundle code to the helix package with a forwarding wrapper at `mesh_framework/surface_export.py`. Keep its existing triangulation diagonal, winding, global phase, inlet extension, axial snapping, manifest fields, and stale packing-wall cleanup.
- [ ] Test both selections for both helix core modes. Assert equality with the old classification for node references, region membership, boundary membership, empty groups, and shared interfaces. Assert the exact canonical and CGNS permutations on a known HEX8 and QUAD4. Include both gas and rib cells in the parity check.

### 4. Generalize the Gmsh and CGNS writers

- [ ] Extract the common Gmsh model population logic into `writers/gmsh.py`. Create discrete surfaces in boundary order and volumes in region order. Attach surfaces using their region keys. Reclassify nodes and use the current deterministic node-tag remapping. Assign physical groups for volumes, then named surfaces in order. Keep no-physical-name surfaces as entities.
- [ ] Use the shared mesh in the ASCII MSH 2.2 fallback. Keep the current fallback semantics for `save_all`, zero or omitted physical tags on unnamed entities, and the `-0` executable conversion. Reuse group and tag ordering rather than independently classifying the mesh.
- [ ] Move the CGNS conversion code into `writers/avl.py`, keeping the staged output basename, atomic replacement on success, explicit intermediate path checks, intermediate retention, no-output diagnostics, and failure protection for an existing CGNS. Preserve the Python API path and the executable path that runs without the Python Gmsh binding.
- [ ] Forward the existing `helix_mesh.export_gmsh`, `helix_mesh.export_avl`, and `mesh_framework.export` entry points to the shared writers through the helix adapter. Keep their existing arguments and return behavior. Legacy low-level calls that request an explicit `hex_order` must keep their current permutations and boundary winding.
- [ ] Repeat the baseline file comparisons. Check all four legacy order options at the permutation boundary. Reopen default CGNS files for full and fluid-only cases and verify named regions, boundaries, and ordered vertex coordinates. Force the executable fallback with the Python binding unavailable in the main process. Compare fallback output against the prior fallback as a separate path. Run focused export tests before continuing.

### 5. Switch the CLI and document the extension point

- [ ] Route `cli.main` through the job loader and registry. Send `"fluid"` for `export_gmsh`, `"all"` for `export_gmsh_full`, and the selection from CGNS `fluid_only` for `export_avl_cgns`. Route the three plot modes and the STL bundle through the builder's optional operations. Keep plot-only commands free of unneeded volume generation and preserve the helix CLI topology summary.
- [ ] Keep both shipped flat JSON files as compatibility examples. `mesh_framework/parameters.json` stays the default STL job and `helix_mesh/parameters.json` stays the explicit CGNS example. This preserves `MeshGeneratorConfig.from_json(DEFAULT_CONFIG_PATH)` for existing Python callers. Use the nested form in the README and test fixtures for new jobs.
- [ ] Update the README with the nested example, legacy configuration support, and a checklist for adding a geometry. Explain that a builder can generate its volume mesh directly, use arbitrary group names, and opt into previews or geometry-specific STL export.
- [ ] Add a test-only Cartesian brick registered through the same registry. Use the unit cube with nodes 1–4 at `(0,0,0)`, `(1,0,0)`, `(1,1,0)`, `(0,1,0)`, and nodes 5–8 at the same XY coordinates with `z = 1`. Its standard HEX8 connectivity is `(1,2,3,4,5,6,7,8)`. Use a region named `brick` and independently named exterior groups, such as `floor` for face `(1,4,3,2)` and `ceiling` for face `(5,6,7,8)`. Use pytest's `monkeypatch` to register the builder and set the CLI arguments, then call `cli.main()` in the same process so the registration is visible. Load the brick through nested JSON and reopen its native MSH to verify its names and a positive center Jacobian. Exercise the default CGNS ordering on the same fixture and check that unsupported geometry-specific modes fail clearly. Let `monkeypatch` restore the registry and arguments after each test.

### 6. Final verification

- [ ] Run the full suite from the repository root. Enable the local Gmsh launcher when available so the existing executable-dependent cases run. Report passes and skips separately. Treat missing AVL FIRE M as a limit on solver-level verification and record what the file comparison established.
- [ ] Smoke-test both scripts, both configuration forms, all seven modes, and the default STL bundle in temporary output locations. Verify that repeating STL export with the cutoff disabled removes the stale packing wall. Confirm that the default CGNS output still uses the established solver-facing order.
- [ ] Check the import direction and working-tree diff. Generic writers must have no dependence on helix settings, patch names, layer numbers, or legacy mesh classes. Keep user-owned outputs and generated files out of the changes.

## Commands for the implementation session

Run these commands from the repository root in PowerShell with the local virtual environment installed.

```powershell
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:MPLBACKEND = 'Agg'
$env:PATH = (Resolve-Path .\.venv\Scripts).Path + [IO.Path]::PathSeparator + $env:PATH
.\.venv\Scripts\python.exe -m pytest -q -p no:cacheprovider -rs
git diff --check
```

Run the relevant existing tests and the new phase regressions after each phase. Record the full-suite result at the start and end. Advance past the writer migration only after the native MSH and AVL CGNS parity checks pass.
