---
name: cfd-post-arbitrary
description: Extract post-processing metrics (forces, Cl/Cd, pressure drop, Mach contours, shock locations, heat transfer, wall shear, streamlines, profiles), check them for physical plausibility, and generate ParaView files and Python plots. Use after a simulation completes or when analyzing results.
---

# CFD Post-Processing, Plausibility Checks & Reporting

1. **Map Results to the User's Explicit Goals:**
   - **Aerodynamics / Hydrodynamics:** `Cd`, `Cl`, `Cm`, and surface `Cp` from `postProcessing/forceCoeffs*` or `forces*`.
   - **Internal Flows:** inlet/outlet mass- or area-averaged `p`, `U`, `T`, `Mach` using `foamPostProcess -func ...` for pressure drop, recovery, or choked mass flow.
   - **Thermal / Wall Flows:** `wallHeatFlux`, `wallShearStress`, and `yPlus`. `wallHeatFlux` is **negative** when heat enters the wall.
   - **Hypersonic heating:** compare with Fay-Riddell / reference-enthalpy theory and the measured NASA data tabulated in skill `cfd-hypersonic-aerothermo` (sections 7-9).
   - **Turbomachinery** (fan, compressor, turbine, engine components): mass-flux-averaged total pressure/temperature ratio on stated planes, isentropic efficiency (state the definition), mass flow, torque and shaft power from `forces` about the axis, and the check `P = torque * omega` vs `mdot * delta(h0)`; state the velocity frame and whether the run is frozen-rotor or time-averaged. Skill `cfd-rotating-machinery`.
   - **Propulsion / Reacting Flows** (nozzle, ramjet, combustor): thrust (exit momentum + pressure flux, cross-checked with wall-force integration), `Cf`, `c*`, `Isp`, mass capture, total pressure recovery, combustion efficiency, exit-plane averages of `T`, `Ma`, species; flame position. Definitions, checks (mass, elemental C/H/O/N balance, total enthalpy, `sum(Yi)=1`, adiabatic flame temperature, 1-D area-Mach) and limits: skill `cfd-reacting-flow`.
   - **Transient Flows:** time histories at probes/patches and time averages after the initial transient.
   - **Total pressure in compressible flow: do not use OF13's `totalPressureCompressible` field output for recovery.** It is `p + ½ρU²`, not the isentropic p0, and it is far off at M > 0.5.
     - Compute `p0 = p(1 + (γ-1)/2 M²)^(γ/(γ-1))` and `T0` in post-processing.
     - For mixtures use the **local γ**, from the `Ma` field (`MachNo` function object): `γ = (|U|/Ma)²/(R T)`, with R from the species.
     - Mass-average p0 and T0 over cross-sections. On block-structured meshes, use the vertical cell columns as stations.
   - **Supersonic inlets:** measure shock angles from the field (pressure-jump locus fitted to a line) and compare with oblique-shock theory. Also report plateau pressures, isolator-end recovery against the ideal critical value (normal shock at the throat Mach), and terminal-shock position (first station where the mass-averaged M < 1).

2. **Check Plausibility Before Reporting (do this unprompted):**
   - Compare the bulk flow with an independent reference where one exists (oblique/normal shock or isentropic relations, mass and energy balance).
   - For wall-bounded flows, also check the near-wall solution, which an inviscid match does not test: skin friction against a flat-plate correlation (van Driest II if compressible), boundary-layer thickness, adiabatic wall temperature against the recovery temperature.
   - Agreement of forces and surface pressure with theory is not enough. Also check: total temperature outside wall layers stays at freestream (adiabatic, steady flow); an adiabatic wall in air does not exceed total temperature; symmetric cases give symmetric results; mass balances.
   - If a check fails, find the cause in the fields, source or settings before reporting; do not explain it with an untested guess.
   - When sampling near walls with `vtkProbeFilter`, drop points where `vtkValidPointMask` is 0; they read as zeros.
   - Compare mesh levels for each reported quantity, including local minima such as wall shear near separation, not only averages.
   - Inspect profiles for wiggles. If they do not shrink with refinement, say so.
   - Matching theory is not validation of a turbulence model; that needs measured data. Label values recalled from memory as unchecked.
   - **Hard physical bounds:** check these on every reacting/compressible result before plotting.
     - T ≤ T_ad of the local mixture.
     - Static p ≤ the upstream total p.
     - Y_products ≤ the stoichiometric product fraction.
     - No products where no fuel ever reached.
     - When any bound is violated, the result is wrong. Find the cause before reporting: stale initial state, model setup, Lewis number, transient.
   - **Unconverged or oscillating runs:** quantify the unsteadiness over the last window: mean ± std of the monitored histories, and the range of each metric over saved snapshots.
     - Report time- or iteration-averaged fields (`fieldAverage`), not one snapshot.
     - Fluxes computed from averaged fields (`ρ̄ Ū Ȳ`) are approximate (Reynolds/Favre correlations ignored). Prefer **ratios through one plane** over in/out balances.
     - Give each reported metric a confidence label (high/medium/low/indicative).

3. **Generate Visual Outputs:**
   - **Streamlines: extract once, at the very end.** Only after every run has finished and passed its checks, and only from the final reported solution (one per physical condition). Never as a solver function object, never inside a monitoring or restart loop, and not for mesh-study, pilot or test cases **unless the user asks for them**.
   - **Streamlines across a sliding (non-conformal) interface:** ParaView sees `nonCouple1/2` as two coincident boundaries, i.e. two disconnected volumes, so `StreamTracer` stops at the rotating-zone surface. Run `ResampleToImage` on the internal mesh first (uniform grid around the rotor and wake, ~5 mm spacing for a 0.4 m rotor), and trace on that. The same applies to any baffled or multi-region mesh. Compute the Q-criterion on the original mesh: the resampled grid is too coarse for the blades.
   - **Rotating machinery views:** instantaneous streamlines of absolute velocity seeded on an upstream disc, a Q-criterion iso-surface (vortex cores), blade surface gauge pressure, and an axial-plane speed slice. For a sliding mesh, render one frame per written time over the last revolution and assemble a GIF (no ffmpeg installed: PIL, template `case_studies/propeller_mrf_sliding/post/make_gif.py`). Spread frame rendering over several pvbatch processes when there are many frames (≈ 80 s per frame serial): `~/.claude/skills/cfd-post-arbitrary/scripts/pvbatch_parallel.sh N LOG pvbatch render.py anim CASE FRAMES t0` runs N processes, appending `i N` to the arguments; the script renders frames with index % N == i. Choose N from memory, not cores: ≈ 1.45 GB per process at 0.6 M cells with the resample, so N = 4 on 14 GB. Measured 2.4× faster with 4 processes.
   - Split `postprocess.py` into a quick pass for every case (forces, surface data, checks) and a final plotting step (contours, schlieren, streamlines) run on reported cases only, e.g. `postprocess.py --final`.
   - Create `<case_name>.foam` for ParaView inspection.
   - **pvbatch (ParaView 5.11) pitfalls, all hit once.** A working template is `case_studies/propeller_mrf_sliding/post/render.py`.
     - `OpenFOAMReader` skips time 0 by default: set `SkipZeroTime = 0`.
     - `ExtractBlock` selectors for patches are `/Root/boundary/<patch>`. In `MeshRegions` they are `patch/<patch>`.
     - The first `Render()` resets the camera: render once, then place the camera.
     - `ColorBy` rescales the colour map: set `AutomaticRescaleRangeMode = 'Never'` and the range **after** `ColorBy`.
     - Solid-colour display of a possibly empty contour: `rep.ColorArrayName = ['POINTS', '']`. `ColorBy(rep, None)` crashes with "invalid association NONE".
     - `|` in a `Text` source splits the text into columns.
     - Diverging colour maps (pressure) need a symmetric range around 0.
   - Write and run `postprocess.py` (`matplotlib`, `numpy`, `vtk` on `foamToVTK` output; check which libraries are installed) to export PNG plots for every requested deliverable and a convergence history. Look at each plot before reporting it.
     - Check for legends covering labels or data.
     - Set colour scales to the data range: a fixed 2300 K cap washed out a field that peaked at 1100 K.
     - Draw reference lines (theory, T_ad, freestream T0) with labels.
     - Titles must say whether a field is a snapshot or an average.
   - The convergence plot must read the function-object names each case actually wrote. Check `ls postProcessing/` per case: one case had a combined `massFlow` (net sum over patches), another `mdot_inlet`/`mdot_outlet`/`mdot_fuel`.
   - When a run is restarted from an earlier case's state, stitch the histories by iteration range so they don't overlap.
   - If a "temperature plot" is requested but the flame blew out or the model cannot support T (e.g. no combustion), say so. Do not deliver a cold field as a combustion result.

4. **Deliver a Structured Engineering Summary:**
   - Setup assumptions, cell count, convergence status, table of requested metrics against references, and paths to plots and data.
   - Say for each result whether it is reliable, uncertain or not supported by this setup.
   - Put a `README.md` in `results/` with the metric tables, confidence labels, model caveats and the list of failed attempts with their causes. `metrics.json` holds the numbers. Record abandoned approaches in `metrics.json` too (e.g. a blown-out finite-rate run), not only the reported one.
