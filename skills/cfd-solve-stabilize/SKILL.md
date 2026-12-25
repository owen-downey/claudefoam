---
name: cfd-solve-stabilize
description: Run OpenFOAM 13 simulations via foamRun (serial or MPI parallel), monitor residuals, Courant number and convergence, and stabilize diverging runs across subsonic, supersonic, or transient regimes. Use when executing or debugging a solver run.
---

# OpenFOAM 13 Solver Execution & Stabilization

1. **Parallel vs. Serial Execution:**
   - For large meshes or long runs, configure `system/decomposeParDict` (`scotch` method), run `decomposePar`, execute `mpirun -np <N> foamRun -parallel > log.foamRun`, and run `reconstructPar` after completion.
   - For small meshes, run `foamRun > log.foamRun`.
   - Run anything likely to exceed a few minutes in the background. Shortly after launch, confirm every case is actually iterating.
   - Set `numberOfSubdomains` from the same variable that sets `mpirun -np`. Allrun: `foamDictionary -entry numberOfSubdomains -set $NP system/decomposeParDict`. A dict for 6 with `-np 4` aborts.
   - **Stopping a run:** stop only the run you mean to. List candidates with `pgrep -ax 'mpirun|foamRun'`, confirm the case with `readlink /proc/<pid>/cwd`, then `kill <pid>` (the `mpirun` PID for a parallel run; it takes its ranks down). `pkill -x foamRun` also kills every other case that is running, and `pkill -f "foamRun -parallel"` matches the invoking shell's own command line and kills it.
   - **OF13 log time lines carry a unit:** `Time = 165s` (steady and transient). Match them with `^Time = <t>s$`; a pattern like `^Time = 165$` never matches.
   - **Waiting on output:** a "wait until `processorN/<time>/T` exists" loop is fooled by files left from the previous run. Compare the file's mtime with the launch time, or wait on a fresh `log.foamRun` line.
   - Check the first ~50 iterations of every new stage for: the selected models in the log header, the expected stoichiometric ratios/heat of combustion for reacting runs, and `max(T)`/`max(p)` of the start state.

   - **Speed (without dropping checks):**
     - Size MPI by physical cores (`lscpu`: cores per socket x sockets), not `nproc`, which counts threads. Do not run cases concurrently beyond that total.
     - Before a batch, run a pilot on the **production (medium) mesh** long enough to show ripples, wall temperature trend and iteration rate. A coarse-only pilot can miss problems and force the whole batch to be rerun.
     - Run the full checks on the first finished case before launching the rest. Estimate total run time and tell the user.
     - Stop each stage when monitored quantities level off, not only at a fixed iteration count.
     - Consider starting finer meshes and nearby conditions from a converged solution with `mapFields <case> -consistent -sourceTime latestTime` instead of from uniform flow (worked for a medium-to-fine LTS restart; delete the mapped `0/rho`, `0/phi`, `0/rDeltaT` first; keep `Allrun` reproducible).
     - Symmetric geometry at zero incidence: a half domain with a symmetry plane halves the cells. Say that symmetry was assumed, not checked.

2. **Make `Allrun` Rerunnable:**
   - Use `set -e` so a failed step stops the script.
   - Remove old time directories, `processor*`, `postProcessing` and stale files in `0/` first.
   - For staged runs, make sure `writeInterval` writes the last step of each stage, or the restart begins from an earlier time.
   - **Clean time directories with a numeric-only match**, e.g. `find . -maxdepth 1 -type d -regex "./[0-9.e+-]+" -exec rm -rf {} +`. A glob like `[1-9]*` also deletes saved states such as `15000_cold/`; this happened once.
   - **Give saved restart states names that do not start with a digit** (`B1cold_15000/`), and copy them in Allrun.
   - If a generator script (`gen.py`) writes the dictionaries, re-running it **overwrites stage settings** (schemes, `maxCo`, `chemistry on/off`, `endTime`). Apply stage settings in Allrun with `foamDictionary` after generation, never by hand.
   - Keep failed attempts' logs under descriptive names (`log.foamRun.C_blowout_kernelOnly`) and list what each attempt changed in an Allrun header comment.

3. **Monitor Stability & Convergence:**
   - Check `log.foamRun` for residual trends, continuity errors, Courant number (`Co`), and bounding warnings (`bounding k`, `bounding omega`, `bounding T`).
   - Verify target quantities (`Cl`/`Cd`, mass flow, pressure drop, wall shear, heat flux) level off rather than relying on initial residuals.
   - Report residuals that plateau instead of calling the run fully converged.
   - Run any automatic stop script once by hand before relying on it: one failed silently (a missing numpy function) and the stage would have run to its limit.
   - With a resolved wall, wall temperature settles far more slowly than forces. Record its history and require it to level off.
   - **Check for surface oscillations on every mesh level.** With `shockFluid` + LTS, a Courant number that is smooth on a coarse mesh can sustain pressure ripples on finer ones (seen: about 10% at `maxCo 0.2`, wall-resolved). They also shift wall temperature while forces still look correct. Add a final stage at `maxCo 0.1`; this removed them, and did better than extra time-step smoothing. **It does not always work:** on a Mach 10.6 cone ripples stayed at 10-19 % at `maxCo` 0.05-0.1; `nOuterCorrectors 2` plus `vanAlbada` instead of `vanLeer` removed them (0.1 %).
   - Re-running a case setup script resets staged settings (`startFrom`, schemes, `maxCo`); re-check them before a test restart.
   - **Under LTS (`localEuler`), `runTime.deltaT()` is the controlDict `deltaT`, normally 1.** Any model that uses `mesh.time().deltaT()` therefore sees 1 s: `infinitelyFastChemistry` (its `C`), relaxation-type models, `table` BCs and `fvModels` whose "time" is the iteration count. Read the source of any such model before trusting its coefficients under LTS.
   - **OF13 has no `fieldMinMax` function object.** For min/max histories use `volFieldValue` with `cellZone all; operation max;` (and a `min` copy).
   - **Not converging in LTS** (persistent oscillation of mass imbalance, `max(T)`, `max(p)` for > 10k iterations) is often the real flow being unsteady: dump steps, bluff bodies, combustion. Do not keep lowering `maxCo` to chase it. Average with `fieldAverage`, report mean and range (skill `cfd-reacting-flow` section 5), or propose a time-accurate run with a cost estimate.

   - **Rotating machinery:** run the steady MRF solution first, then (if needed) enable the sliding-mesh `mover` and restart; for sliding meshes choose the time step from the Courant number in the smallest blade-surface cells (1°/step gave max Co 5–7 on a snapped propeller mesh), check max Co over the first 20 steps, and average over whole revolutions after the start-up transient (≈ 1 revolution from an MRF start). Estimate the run time from the time per step (≈ 36 min per revolution at 0.6 M cells on 6 cores); steady MRF near choke/stall oscillates, so report the mean and range of the last window. Details: skill `cfd-rotating-machinery`.
   - **Reacting flows** (`multicomponentFluid`/`XiFluid`): start with chemistry off until the flow is developed, then switch it on and ignite; use LTS with the tutorial settings; chemistry makes each iteration far more expensive, so pilot on the production mesh and report the estimate first. Details and restart pattern: skill `cfd-reacting-flow`. Watch `max(T)`, `sum(Yi)`, `bounding Yi`, and flame position, not only residuals; a run that never ignited or blew out has converged to the wrong state.

4. **Recovery if Divergence Occurs:**
   - First find where it fails: write fields often, then locate the extreme `p`/`T` cells.
   - **Compressible shock instability:** start first-order (`upwind` reconstruction), then restart second-order (`vanLeer`); lower `maxCo` (about 0.2); for LTS, smooth the time step more (smaller `rDeltaTSmoothingCoeff`, e.g. 0.1); or ramp boundary conditions.
   - **Steady-state oscillation:** reduce under-relaxation factors in `system/fvSolution` or switch to pseudo-transient (`localEuler` / LTS).
   - Clean failed time directories (`foamListTimes -rm`) before restarting.
   - **Reacting-flow instability:** raise the ODE solver accuracy/lower `initialChemicalTimeStep`; lower `maxCo`/`alphaTemp`; start species/energy convection first order; ramp inlet fuel flow or restart from a cold-flow solution; check mechanism thermo temperature range.
     - A pressure jump of ~T_kernel/T right after ignition means the stored `rho` disagrees with a `setFields`-edited T: delete `rho` and restart.
     - An ODE solve that crawls on one-step mechanisms: switch `seulex` → `EulerImplicit` (`cTauChem 1`). Details: `cfd-reacting-flow` sections 2 and 3.
   - **Hypersonic start-up, carbuncle and heat-flux convergence:** skill `cfd-hypersonic-aerothermo` section 5. Also check the log for `out of temperature range`: `janaf` clamps T silently.
   - Do not hide instability with field limiters without saying so.
