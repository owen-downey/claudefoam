---
name: cfd-mesh-quality
description: Generate and verify 2D or 3D meshes (blockMesh, snappyHexMesh, or imported Gmsh/Fluent meshes), check quality metrics before solving, and plan mesh-independence studies. Use when building or refining geometry and grids for any CFD case.
---

# 2D / 3D Meshing & Quality Gate

1. **Select the Meshing Strategy:**
   - Simple parametric channels, nozzles, cavities, or structured 2D airfoils -> `blockMesh` (with grading toward walls/shocks).
   - Complex 2D/3D STL/OBJ geometries -> `blockMesh` background domain + `surfaceFeatures` + `snappyHexMesh -overwrite` (adding boundary layers for viscous wall-bounded flows). **For user CAD (STEP/IGES/STL, multi-part assemblies) use skill `cfd-cad-import`**: it converts, resolves assemblies, checks watertightness and generates this setup.
   - Rotating machinery: the rotor must be a separate `cellZone` with an explicit interface surface (MRF zone or non-conformal couple); mesh one blade passage with rotational periodic patches when blade counts allow; wall-resolve blade boundary layers (y+ ~ 1) if efficiency or losses are reported. See `cfd-rotating-machinery`.
   - Reacting flows: the flame/reaction zone must be resolved (laminar combustion: >= ~5-10 cells across the flame thickness; EDC/PaSR: refine the flame brush, flameholder wake, shear layers and shocks); the smallest cell and the chemistry time scale drive cost (see `cfd-reacting-flow`).
   - External `.msh` files -> `gmshToFoam` or `fluentMeshToFoam`, then inspect and fix patch types in `constant/polyMesh/boundary`.
   - Near walls where wall quantities matter, prefer grid lines close to wall-normal.

2. **Enforce 2D vs. 3D Topology:**
   - For 2D runs, verify there is strictly 1 cell across the spanwise axis and both spanwise patches are `type empty;` in `constant/polyMesh/boundary` and all `0/*` files. Axisymmetric 2D runs use a pair of `type wedge;` patches instead.
   - Hypersonic heating: shock-aligned structured mesh and first cell set by the wall-cell Reynolds number, not `y+` alone (skill `cfd-hypersonic-aerothermo` section 4).

3. **Run `checkMesh` and Verify:**
   - Execute `checkMesh | tee log.checkMesh`.
   - Confirm `Mesh OK`, zero negative-volume cells, zero severely skewed faces, and acceptable non-orthogonality (add non-orthogonal correctors in `fvSolution` if max non-orthogonality exceeds `70`).
   - A passing `checkMesh` shows the mesh is usable, not that it is fine enough.
   - **Sliding mesh / non-conformal couples:** run the strict `Mesh OK` gate on the mesh **before** `createBaffles`/`splitBaffles`. After the split, interface faces are re-evaluated as boundary faces, and a few can exceed skewness 4 (seen: 1 face at 4.196 on a mesh whose internal max was 3.36). That makes `checkMesh` report `Failed 1 mesh checks`. Tolerate only `highly skew faces` on the NCC patches, at most ~5 faces; anything else stays fatal. Recipe and gate script: skill `cfd-rotating-machinery` section 3a.
   - Take cellZone sizes (e.g. a rotating zone) from the `checkMesh` output: solver logs do not print them.

4. **Mesh-Independence Study (default for any reported number):**
   - Generate the mesh from a script with a refinement factor and run at least three levels, each in its own case directory.
   - Sweeps (angles, speeds): to save time, run three levels at the most demanding condition and the medium mesh elsewhere, and say which points have no mesh study.
   - Compute the observed order. If it is not near the scheme's order, do not quote Richardson/GCI; a second limiter approaching from the other side gives a usable uncertainty.
   - Never prefer a coarse mesh because it matches data better: that is usually cancelling errors.
   - Do not make cells finer than the deliverables need: the smallest cell limits the time step and convergence rate.
   - With wall functions, hold the first-cell height fixed and say that near-wall dependence on it is untested. Wall-resolved: keep `y+` about 1 or below on every level.
   - When copying a case, copy only the initial fields. Function-object output left in `0/` (e.g. `yPlus`, `Ma`) has the old mesh size and makes `decomposePar` fail.
