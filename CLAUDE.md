# OpenFOAM 13 CFD Workspace Rules

These rules apply to every simulation run from this repository. The repository root is the workspace.

1. **Environment:** Always source OpenFOAM 13 (`source /opt/openfoam13/etc/bashrc`) before executing OpenFOAM binaries. Verify `$WM_PROJECT_DIR` is non-empty.
2. **Case Isolation:** Never run solvers in the repository root. Create a dedicated subdirectory `cases/<case_name>/` for every simulation (`cases/` is git-ignored; promote finished, verified work to `examples/` or `case_studies/`).
3. **OpenFOAM 13 Conventions:** Use `foamRun` with the appropriate `-solver` module (`incompressibleFluid`, `fluid`, `shockFluid`, `multicomponentFluid`, `multiphaseEuler`, etc.) rather than deprecated legacy solver names unless a specialized utility requires them.
4. **Verification Gate:** Never run a solver until `checkMesh` succeeds with zero fatal mesh errors.
5. **Reproducibility:** Maintain an executable `Allrun` script and a `<case_name>.foam` file in every case directory, and log every command (`log.blockMesh`, `log.snappyHexMesh`, `log.foamRun`).
6. **Verification before reporting:** Compare every reported number with an independent reference (exact solution, theory, correlation or measured data) and state its mesh and iterative convergence. Results go in `<case>/results/` (`README.md`, `metrics.json`, figures).
