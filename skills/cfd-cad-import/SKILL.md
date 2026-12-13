---
name: cfd-cad-import
description: Import user CAD (STEP/IGES/BREP assemblies or STL/OBJ meshes) from <case>/imported_cad/ into an OpenFOAM 13 case - inventory the parts, fix units and orientation, resolve multi-part assemblies into one consistent fluid geometry, check watertightness, build the snappyHexMesh setup, and verify the meshed geometry against the CAD. Use whenever a simulation should use real designed parts instead of a blockMesh primitive.
---

# CAD / STL / STEP Import for OpenFOAM 13

Files live in `cases/<case_name>/imported_cad/`. **Never edit the originals there.** Derived files go in
`imported_cad/processed/`; decisions and the exact commands go in `imported_cad/MANIFEST.md` and a
re-runnable `imported_cad/prepare.sh` (so `Allrun` stays reproducible: `prepare.sh` -> `make_snappy_case.py` -> `Allmesh`).
Helper scripts (stdlib + numpy/scipy; the only CAD kernel installed is **gmsh 4.12 with OpenCASCADE**; FreeCAD/CadQuery/trimesh/MeshLab are NOT installed):

| script (in `~/.claude/skills/cfd-cad-import/scripts/`) | does |
|---|---|
| `step_to_stl.py in.step --out DIR [--unit M] [--fuse] [--drop "4"] [--size-max]` | STEP/IGES/BREP -> `part_<i>.stl` (one watertight STL per solid, or one fused body), `inventory.txt` (bbox + volume per part), then runs the inspector |
| `stl_inspect.py *.stl [--json]` | bbox, area, signed volume, open edges, non-manifold edges, orientation clashes, components, degenerate triangles. Exit 1 if not closed |
| `stl_split.py in.stl OUTDIR [--components]` | split multi-`solid` STL (or disconnected pieces) into files |
| `make_snappy_case.py --case CASE --dx D [...] [--zone-stl Z.stl --zone-level N --axis-centre "x y z" --rotor-radius R --wake-cyl "x0 x1 r level"]` | copies STLs to `constant/geometry`, writes `blockMeshDict`, `surfaceFeaturesDict`, `snappyHexMeshDict`, stub `controlDict/fvSchemes/fvSolution` (only if missing), and `Allmesh` |

Run with `python3 -I <script>` from outside the CAD folder. Use `source /opt/openfoam13/etc/bashrc` before any OpenFOAM tool.

## 1. Inventory and ask what you cannot infer
- `ls imported_cad/`; file type decides the path: **STEP/IGES/BREP** -> `step_to_stl.py`; **STL/OBJ** -> `stl_inspect.py` (+ `stl_split.py`).
- **Units.** STEP declares units (the script prints them and converts to metres with `--unit M`). **STL has no units**: infer from the bbox (a car that is "4500" is mm) and state it. If the size is ambiguous or the user gave no expected dimension, ask once; a wrong unit invalidates everything. Always compare the printed bbox with a dimension the user knows.
- **Geometry generated with gmsh (OCC) here:** gmsh always declares **mm** in the STEP it writes. Build the model in mm, or `Dilate {{0,0,0},{1000,1000,1000}}` before `Save "x.step"`, then convert with `--unit M`. A model built in metres came out 1000× too small; the bbox check caught it.
- **Part names are not preserved** by the converter: parts are numbered `part_1...` in file order. Map numbers to real parts using `inventory.txt` (bbox/volume) and record the mapping in `MANIFEST.md`; ask the user if two parts are indistinguishable and the difference matters (e.g. per-part forces).
- **Orientation.** Workspace convention: flow along **+x**, up **+y**. If the CAD differs, rotate/scale/translate the processed STLs:
  `surfaceTransformPoints "scale=(0.001 0.001 0.001), Rz=90, translate=(0 0 0)" in.stl out.stl` (applied in order; run on every part with the same transform).
- Decide the case type: **external** (flow around the part) or **internal** (flow through it). The assembly rules differ (section 2).

## 2. Resolve a multi-part assembly into one fluid geometry
The mesher needs closed surfaces that bound the fluid. Classify every part, write the decision per part in `MANIFEST.md`:

| Part situation | Action |
|---|---|
| Parts overlap or touch and act as one rigid body to the flow | **`--fuse`** (boolean union). Removes overlaps and contact faces. Verified: overlapping cylinder + coincident tab + buried sphere fused into one closed solid with the correct volume. |
| Part fully enclosed inside another (hidden internals, buried sphere) | Not wetted: drop it (`--drop`), or `--fuse` removes it automatically. |
| Need separate loads/BCs per part (e.g. force on a wing vs fuselage) | Mesh the **fused** body, then carve patches afterwards with `createPatch` (box/plane `zone`, see section 5). Do NOT feed touching, unfused STLs to snappyHexMesh: coincident faces give slivers and leaks. Separate STLs are fine only when they do not touch (gap >= 3 finest cells) or are different physics. |
| Fasteners, small fillets, logos, threads smaller than ~4 finest cells (`dx/2^level`) | Defeature: drop or accept being smeared. Say what was removed. Do not refine 10x for a bolt unless the bolt is the point. |
| Thin plate/sheet thinner than ~2 finest cells (fins, baffles, shells) | Cannot be a thin solid: thicken in CAD to >= 2-3 finest cells, or treat as zero-thickness baffle (not covered here). |
| Gaps/slots narrower than ~3 finest cells | Either close them (fuse + say so) or refine locally with a `refinementRegions` box. |
| Shell-only STEP (surfaces, no solids; script reports "No volumes found") | Needs sewing/closing in CAD; ask the user for a solid export. Do not guess. |
| Solid housing of an **internal** passage (engine duct, nozzle, combustor) | Need the **fluid volume**, not the metal: ask for/export the flow-path solid with inlet/outlet capped. If only the housing exists: cap the openings with thin plug bodies in the STEP, fuse, then the cavity is an inner shell: split with `stl_split.py --components` and use only the inner shell, with `--inside-point` in the cavity (insidePoint flood-fill needs closed surfaces, not oriented normals). Untested on a real housing; verify with the checks in section 4. |
| Rotating parts (rotor, impeller, propeller, fan) | Keep the rotor a **separate body** from the stator/casing (never fuse across the rotating interface); define the rotating `cellZone` and the interface surface explicitly; then follow skill `cfd-rotating-machinery`. The generator here does not create the zone or couples. With `--zone-stl` (a closed surface around the rotor, e.g. a cylinder built in gmsh) the generator writes the zone: cellZone + faceZone, `mode inside`, `allowFreeStandingZoneFaces false`, zone `.eMesh`, and refinement inside the zone. Also pass `--axis-centre` (otherwise the domain is centred on the part bbox, which is off-axis for odd blade counts) and `--rotor-radius` (blockage from π R²). Couples/MRF setup: `cfd-rotating-machinery` section 3a. |
| Conjugate-heat-transfer solids | Out of scope here (`multiRegion` CHT: see tutorial `multiRegion/CHT/heatedDuct`). Say so and ask. |

Run: `step_to_stl.py imported_cad/x.step --out imported_cad/processed [--fuse] [--drop ...] [--size-max S]`.
Triangle size `--size-max` must be <= about half the finest mesh cell and the default curvature refinement (`--curv 12`) resolves round features; use `--curv 20` for tight fillets. STL facets are the geometry the mesh will see.

## 3. Watertightness gate
`stl_inspect.py processed/*.stl` and `surfaceCheck <file>` (in `constant/geometry`) must show: closed, 0 open edges, 0 non-manifold edges, 0 orientation clashes, 0 degenerate triangles, and **volume > 0** (outward normals).
- Wrong normals only: `surfaceOrient in.stl out.stl "(x y z)"` with a point known to be outside the part.
- Degenerate/tiny triangles: `surfaceClean in.stl out.stl <minLength> <minQuality>` (choose minLength << finest cell).
- Open edges/holes, self-intersections, non-manifold geometry in a **user-supplied STL**: no repair tool is installed. Re-export from CAD (finer tolerance, "export as solid"), or for STEP use the fused conversion here. Do not push a leaky surface into snappyHexMesh: it floods the domain or deletes the body. `surfaceSplitNonManifolds` can isolate the offending pieces for inspection.
- Multi-body STL: `stl_split.py in.stl processed --components`, then classify per section 2.

## 4. Build the mesh and verify it against the CAD
`make_snappy_case.py --case cases/<case> --dx <D> [options]`
- External: `--ground` if the part sits on a floor (its lowest face is the floor plane), `--up 3 --down 8 --lat 3 --top 4` (x `Lref`; `Lref` = largest part extent, override with `--lref`), blockage printed; **keep blockage < 5%** or say it is blocked (the cube study had 4%). Patches: `inlet, outlet, floor, top, sideA, sideB`; each part becomes a `wall` patch named after its STL.
- Rotor (propeller, fan, impeller): add `--zone-stl rotatingZone.stl --zone-level N` (zone surface file in the STL dir, not meshed as a wall; default level = surf-level min − 2), `--axis-centre "x y z"` (domain symmetric about the axis, flow along +x), `--rotor-radius R` (blockage from π R²) and optionally `--wake-cyl "x0 x1 radius level"` (refined wake cylinder on the axis). Verified on `cases/propeller_mrf_sliding`: Mesh OK, zone 347,696 of 623,493 cells. Read the zone cell count from `checkMesh`/`constant/polyMesh/cellZones`.
- Internal: `--mode internal --inside-point "x y z"` (a point inside the fluid). The background box patch disappears after snapping; then carve `inlet`/`outlet` (section 5).
- Resolution: level-0 cell `D`; level n cell is `D/2^n`. `--surf-level min max` (default 2 3), `--feat-level` (default 3), `--wake-level`/`--wake-len` for a refined wake box (external only). Pick `D` so the smallest feature you must keep is >= 4 finest cells, and total cells fit memory (14 GB RAM here: stay under ~5-8 M cells serial; larger needs `decomposePar` + `snappyHexMesh -parallel`).
- `--layers N` adds boundary layers when wall quantities matter (skin friction, heat flux, separation); the default (0) is wall-function-only. Without layers the wall-adjacent cell is `D/2^maxlevel`: compute the y+ you will get (see cfd-spec-setup step 2) and say it. With layers, check `log.snappyHexMesh` for the achieved layer coverage; partial coverage is a result to report, not hide.
- Run `./Allmesh` (surfaceCheck, surfaceFeatures, blockMesh, snappyHexMesh -overwrite, `checkMesh`). **`checkMesh` must print `Mesh OK` before any solver run** (CLAUDE.md rule 4); `Allmesh` stops otherwise. It also writes `log.checkMesh.all` (`-allGeometry -allTopology`): concave-cell warnings there are common for snappy meshes; mention the count, they are not fatal.
- Check also: `Number of regions: 1` (else the mesh has isolated pockets: `insidePoint` wrong or a leak), max non-orthogonality < 65, max skewness < 4, and **geometry fidelity**: compare the meshed wall to the CAD:
  `surfaceMeshTriangulate -patches '(part_1)' meshpatch.stl` (path is relative to the case), then `stl_inspect.py meshpatch.stl`. Its area should match the CAD STL area (minus any face lying on a ground/symmetry plane) and its bbox the CAD bbox. Verified: 0.11775 vs 0.11776 m^2 for a ground-mounted body. (The mesh patch shows open edges and negative volume: its normals point out of the fluid and it is cut by the floor; that is expected.)
- Look at it: `foamToVTK` / `paraview` or a slice plot; confirm the right parts are present and holes are not filled by snapping.
- Body flush with a floor/symmetry plane worked without special treatment. If snappy fails there, extend the part 1-2 base cells below the floor plane in CAD.
- A coarse and a fine `D` are a mesh study: vary `--dx` or the levels (keep the first-cell/layer settings fixed, per cfd-mesh-quality), one case directory per level, and put the shared CAD in each `imported_cad/`.

## 5. Patches, BCs and handing over to the solver
- Surfaces keep the STL name as patch name (`part_1`...). Rename by naming files meaningfully before `make_snappy_case.py` (e.g. `fuselage.stl`); keep the numbered-to-real-name mapping in `MANIFEST.md`.
- Carve patches from a wall patch (verified in OpenFOAM 13; run after `snappyHexMesh`, from the case):
  ```
  createPatch -overwrite    # system/createPatchDict:
  patches { inlet { patchInfo { type patch; } constructFrom zone; zone { type box; box (-0.001 -1 -1) (0.0005 1 1); } } }
  ```
  Use the same pattern to split `part_1` into `wing`/`fuselage` for separate force patches, or to mark inlets/outlets of an internal-flow fluid STL. Then re-run `checkMesh`.
- Put `0/` fields, `momentumTransport`, `physicalProperties`, `fvSchemes/fvSolution`, function objects (forces on the right patches, `Aref` from the CAD frontal area) via cfd-spec-setup. Replace the stub `controlDict/fvSchemes/fvSolution` written by the generator; they exist only so the mesh tools run.
- `make_snappy_case.py` overwrites `blockMeshDict`, `surfaceFeaturesDict`, `snappyHexMeshDict`, `Allmesh`. Change settings by re-running with different flags, not by hand-editing, or copy the edited dict aside and say so.
- `Allrun` order: `imported_cad/prepare.sh` (conversion/transforms) -> `python3 -I make_snappy_case.py ...` -> `./Allmesh` -> `createPatch` if used -> `decomposePar` -> `foamRun`. Log every step (`log.*`). Do not delete `imported_cad/`.

## 6. Report
State: file(s) used and their units/orientation transform, per-part decision (fused/dropped/defeatured, and what was removed), triangle size, `dx`/levels, cell count, `checkMesh` result, geometry-fidelity numbers, blockage, and what was not verified (e.g. features below the finest cell, layers, mesh independence if only one `dx` was run).
