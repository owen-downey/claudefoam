# propeller_mrf_sliding: 3-blade propeller in subsonic axial flow (workflow test)

**Purpose:** test the CFD skill chain on a rotating 3D geometry and show what the outputs look like.
It is not a validation study. All numbers are **indicative** (one mesh, no mesh-independence study, model airfoil).

## Case

| | |
|---|---|
| Geometry | 3-blade propeller, D = 0.4 m, NACA 4415 sections, pitch 0.4 m, chord 60 → 41 mm, spinner R 35 mm (gmsh/OCC → STEP → STL, `cad/`) |
| Operating point | U∞ = 10 m/s (+x), 2000 rpm about +x, J = 0.75, tip speed 41.9 m/s, **tip Mach 0.126** (incompressible), Re_c(0.75R) ≈ 1.0e5 |
| Fluid | air, ρ = 1.2 kg/m³ (for force output only), ν = 1.5e-5 m²/s |
| Domain | box: 3D upstream, 8D downstream, ±3D laterally; symmetryPlane sides; fixed-U inlet, fixed-p outlet |
| Mesh | snappyHexMesh, **621 276 cells**, blade surface level 6 (≈1.6 mm), rotating zone R 0.24 m × 0.24 m long (346 551 cells), no prism layers. checkMesh: OK (max non-ortho 65°, max skewness 3.36). Meshed blade area within 0.2 % of the CAD |
| Solver | OpenFOAM 13 `foamRun -solver incompressibleFluid`, k-ω SST + wall functions, 6 MPI ranks |
| Stage 1 | **MRF** (frozen rotor), steady SIMPLE, 1000 iterations (`mrf/`, 12 min) |
| Stage 2 | **Sliding mesh** (solidBody rotation, non-conformal couples), PIMPLE, 1°/step, 5 revolutions started from the MRF field (`sliding/`, 3 h). Animation frames every 6° over the last revolution |

## Results

| Metric | MRF (steady) | Sliding mesh (rev 5 mean) | BEMT (model polar) |
|---|---|---|---|
| Thrust T [N] | 5.341 | **5.134** (±0.003) | 4.97 |
| Torque Q [N·m] | 0.3851 | **0.3665** (±0.0002) | 0.322 |
| Shaft power [W] | 80.6 | 76.8 | 67.4 |
| K_T | 0.1565 | 0.1504 | 0.1456 |
| K_Q | 0.0282 | 0.0268 | 0.0236 |
| η = J·K_T/(2π·K_Q) | 0.662 | 0.669 | 0.738 |

- The **sliding mesh is the better answer**: it has no frozen-rotor assumption. MRF over-predicts T by 4 % and Q by 5 %,
  which is a typical MRF bias for an open rotor.
- The sliding-mesh means for each revolution (rev 2–5) agree within 0.04 %. Time convergence is not a concern.
- The force ripple is about ±0.1 %. Its dominant component is 4/rev, which is a numerical interface artefact (see SKILL_NOTES item 19).
  The physical blade/box interaction at 12/rev is 10× smaller.
- BEMT uses a generic airfoil polar, so agreement within 3 % (T) and 14 % (Q) is all one can expect. It is a
  sanity check, not validation. CFD torque is higher, consistent with the extra skin-friction drag from y+ ≈ 3 cells with wall
  functions (see caveats).
- 16/16 automated plausibility checks pass (`metrics.json → checks`): sign of T and Q, η < actuator-disc ideal (0.87),
  inlet/outlet mass balance, side force < 0.4 % of T (3-fold symmetry), surface-integrated p·dS = forces FO (0.02 %),
  sliding within 10 % of MRF, CFD within ±35 % of BEMT.

## Files

| File | What |
|---|---|
| `sliding_streamlines_iso.gif` | **Animation**, last revolution (60 frames, 6°/frame): instantaneous streamlines of absolute velocity seeded upstream, coloured by speed; Q-criterion vortex surfaces (orange, tip and hub vortices); blade surface pressure |
| `sliding_slice_side.gif` | **Animation**, side view: axial-plane speed (slipstream contraction and acceleration), Q-surfaces, blade pressure |
| `forces_sliding.png` | T and Q vs revolutions for the sliding mesh, with the MRF value and the averaging window |
| `convergence_mrf.png` | MRF residuals and force convergence |
| `radial_thrust_loading.png` | Spanwise thrust loading dT/dr: CFD (MRF, from p·dS on the blade) vs BEMT |
| `mrf_streamlines_iso.png`, `mrf_slice_side.png` | Static MRF views (the tip vortex is smeared into a ring: frozen-rotor artefact) |
| `mrf_blade_pressure_upstream.png` / `_downstream.png` | Blade gauge pressure, suction and pressure sides |
| `metrics.json` | All numbers, including per-revolution means and the check list |
| `SKILL_NOTES.md` | **What should change in the skills** (22 items, ordered by importance) |

Reproduce everything: `case_studies/propeller_mrf_sliding/Allrun` (cad → mrf → sliding → post). Each stage also has its own `Allrun`.
Open `mrf/mrf.foam` or `sliding/sliding.foam` in ParaView.

## Caveats (confidence: indicative)

1. **Near-wall resolution:** blade y+ averages 2.6 (max 30) with wall functions and no prism layers. That is in the
   buffer region, so skin friction (torque, efficiency) is the least reliable number. For real numbers, add layers and
   use wall-resolved y+ ≈ 1, or coarsen to y+ > 30.
2. **No mesh-independence study** (one mesh, 0.6 M cells). Expect a few % change in T/Q with refinement.
3. **Transitional Reynolds number** (1e5) with a fully turbulent model: likely over-predicts drag.
4. **Max Courant number 5.3** at 1°/step (in tiny snapped cells at the blade). Stable and smooth, but 0.5°/step would be
   the next check.
5. The **tip vortex dissipates within ~⅓ revolution downstream** because the wake mesh coarsens (level 3, ≈12 mm).
   Resolving the helical wake needs a refined wake cylinder at level 4–5.
6. The far-field sides are symmetry planes at ±3D (blockage ≈ 2 % by disc area): fine for a test.

## Failed attempts / fixes during the run (details in SKILL_NOTES)

- gmsh STEP was written in mm while the model was in m → geometry 1000× too small. Fixed by scaling before export.
- `splitBaffles -fields` failed (wall-function BC not loaded). Fixed by running without `-fields`, as the OF13 tutorial does.
- checkMesh after creating the sliding interface flags 1 skew interface face. The gate was relaxed for NCC faces only.
- First animation pass: streamlines stopped at the sliding interface. Fixed by resampling onto a uniform grid before tracing.
