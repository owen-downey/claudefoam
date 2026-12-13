---
name: cfd-rotating-machinery
description: Set up, run and check OpenFOAM 13 simulations with rotating geometry - fans, compressors, turbines, propellers, impellers, and turbojet/turbofan engines (component-wise, with or without combustor chemistry). Covers MRF (frozen rotor), sliding-mesh (non-conformal couples), actuator models, rotational periodic sectors, rotating-wall/total-pressure BCs, and turbomachinery metrics (pressure ratio, efficiency, torque, power, work balance). Use whenever any part of the geometry rotates or the flow passes through blade rows.
---

# Rotating Geometry & Turbomachinery (OpenFOAM 13)

Use with cfd-spec-setup (classification), cfd-cad-import (blade/rotor CAD), cfd-mesh-quality, cfd-solve-stabilize, cfd-post-arbitrary, and **cfd-reacting-flow** for combustors/chemistry. Facts below were verified against `/opt/openfoam13` tutorials and source; **untested** = not run here.

## 1. What OpenFOAM 13 offers, and what it does not
| Need | Tool in OpenFOAM 13 | Status |
|---|---|---|
| Steady rotor-stator, frozen rotor | **MRF**: `constant/MRFProperties` `MRF { cellZone rotor; origin (0 0 0); axis (0 0 1); omega 10000 [rpm]; }` | Built into `isothermalFluid`, so available in `incompressibleFluid`, `fluid` (tutorial `fluid/mixerVessel2DMRF`, compressible), and by inheritance `multicomponentFluid`/`XiFluid` (**chemistry + MRF untested**). **`shockFluid` has no MRF.** |
| Transient rotor-stator / true unsteady interaction | **Sliding mesh**: `constant/dynamicMeshDict` `mover { type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody; cellZone rotating; solidBodyMotionFunction rotatingMotion; origin; axis; omega 60 [rpm]; }` + non-conformal interfaces from `createNonConformalCouples` (`system/createNonConformalCouplesDict`: `nonConformalCouples { name { patches (a b); transform none; } }`) | Tutorials `incompressibleFluid/impeller`, `simpleRushtonNCC`; `XiFluid/engine2Valve2D` is the only shipped moving-mesh + combustion example. `shockFluid` has a mesh-motion code path (untested here). |
| One blade passage of an annulus | **Rotational periodic couple**: `transform rotational; rotationAxis; rotationCentre` in `createNonConformalCouplesDict`, or conformal `cyclic` patches in blockMesh (tutorial `impeller`) | Assumes identical pitch on both sides of every interface. |
| Represent a blade row without resolving blades | `fvModels`: `actuationDisk`, `radialActuationDisk`, `rotorDisk` (blade-element, tutorial `rotorDisk`) | Good for propellers/fans/open rotors, coarse for compressor aerodynamics. |
| Rotating-frame BCs | `rotatingWallVelocity`, `rotatingTotalPressure`, `rotatingPressureInletOutletVelocity`, `swirlInletVelocity`, `swirlFlowRateInletVelocity`, `totalPressure`, `totalTemperature`, `fanPressure`, `fanPressureJump`, `timeVaryingMappedFixedValue`, `fixedProfile` | Exist as source. |
| **Mixing-plane stage interface** | **Not in OpenFOAM 13** (nothing in `src`) | Steady rotor-stator = frozen-rotor MRF only: results depend on the relative blade position. |
| Turbomachinery tooling (blade-row mesher, throughflow, performance-map tools, tip-clearance meshing, stall/surge) | **Not provided** | Say so. |

**Gap to state:** the solvers that can do reacting flow (`multicomponentFluid`, `XiFluid`) are pressure-based; the shock-capturing one (`shockFluid`) cannot rotate (no MRF). A transonic compressor/turbine stage with chemistry is therefore outside what is verified. Do such components in the non-reacting `fluid` solver and the combustor in `multicomponentFluid`, never both at once (section 4).

## 2. Choose the rotation model (state it as an assumption)
- **MRF** (steady): fast, gives performance at a design-like operating point; the rotor/stator relative position is frozen, wakes are not convected through the interface, results change with blade clocking. Repeat at two or more rotor positions if the number matters; label as frozen-rotor. Put the MRF zone interfaces on surfaces where the flow is nearly axisymmetric, >= ~1 chord from blade edges.
- **Sliding mesh** (transient, `solidBody` rotating cellZone + non-conformal couples): captures rotor-stator interaction; costs 10-100x more; needs a time step chosen from the Courant number, not only from degrees per step (section 3a), and several revolutions or blade-passing periods before averaging. The tutorial pattern is: run the **MRF** steady solution first, then enable the `mover` (the `simpleRushtonNCC` tutorial toggles `mover`/`mover-disabled` in `dynamicMeshDict`) and restart.
- **Actuator/blade-element models** for open propellers or fans where blade flow detail is not needed.
- Sector (one pitch of the annulus) vs full annulus: a sector needs identical blade counts or a stated pitch-scaling approximation; different counts have no mixing plane here -> either full annulus (expensive) or an approximation you state.

## 3. Setup rules
- Axis, `omega` sign and units (`[rpm]` or rad/s) in `MRFProperties` / `dynamicMeshDict` (keep them identical in both stages). Rotor-wall `U` BC by stage (verified, `case_studies/propeller_mrf_sliding`):

  | Patch | MRF stage | Sliding-mesh stage |
  |---|---|---|
  | rotor wall (inside the rotating zone) | `MRFnoSlip` | `movingWallVelocity` (the wall moves with the mesh) |
  | NCC interface patches `nonCouple1/2` | (do not exist) | `U movingWallSlipVelocity`, `nut calculated`, others `zeroGradient` |
  | stationary walls | `noSlip` | `noSlip` |

  `rotatingWallVelocity` is for a rotating wall in a **non-moving** mesh without MRF (e.g. a spinning shaft in a stationary domain), not for either stage above.
- Rotating zone as a `cellZone` (from `topoSet`/`createZones`, or `snappyHexMesh` cellZone output); the zone name in `MRFProperties`/`dynamicMeshDict` must match. **OF13 `foamRun` does not print the zone cell count** (only `creating MRF zone: <name>`): take it from `checkMesh` (`cellZones` section) or `constant/polyMesh/cellZones`, and report it.
- The velocity frame of the written `U` (absolute vs relative) must be stated; for blade loading compute relative velocity `W = U - omega x r` explicitly when needed.
- Inlet: `totalPressure`/`totalTemperature` (+ `swirlInletVelocity` if swirl is known) for subsonic inlets or fixed mass flow; outlet: static pressure or mass-flow control; to trace a speed line, step the back pressure. Radial profiles: `fixedProfile` or `timeVaryingMappedFixedValue` (profiles exported from an upstream component).
- Compressible, high speed: `fluid` solver, `janaf`/`hConst` thermo as appropriate, `thermophysicalTransport` explicit (cfd-spec-setup), gas hot-section thermo with T-varying cp (a perfect-gas constant-gamma model is a stated approximation).
- Meshing: blade passage mesh from CAD via cfd-cad-import (rotor and stator are **separate bodies**: never fuse across the rotor/stator interface; the interface surface and the rotating cellZone must be defined explicitly); for any loss/efficiency claim the blade boundary layers need wall-resolved cells (y+ ~ 1) - wall functions are not adequate for efficiency; tip clearance resolved or stated absent.

## 3a. Verified recipe: propeller/fan in open flow, MRF then sliding mesh (OpenFOAM 13, `case_studies/propeller_mrf_sliding`)
Run on a 3-blade propeller, 621k cells, 6 cores. Copy `case_studies/propeller_mrf_sliding/{mrf,sliding,post}` as the starting template.

**Mesh (snappyHexMesh + rotating zone).** Use the generator's rotor options (cfd-cad-import section 4), e.g.
`make_snappy_case.py --case . --parts propeller.stl --dx 0.1 --lref 0.4 --surf-level 6 6 --feat-level 6 --zone-stl rotatingZone.stl --zone-level 4 --axis-centre "0 0 0" --rotor-radius 0.2 --wake-cyl "-0.25 0.9 0.28 3"`.
They write the following; check them in the generated dict. (The test case itself used the older hand-patch script `mrf/add_rotating_zone.py`, which gives an equivalent mesh.)
- Zone geometry: a closed cylinder STL around the rotor (`rotatingZone.stl`, radius ≈ 1.2 R_tip, axial length ≈ 0.6 D centred on the rotor; generate it in gmsh next to the rotor), plus its `.eMesh` added to `surfaceFeaturesDict` at the zone level (sharp rims give a clean interface). `--zone-stl` keeps the zone surface out of the wall patches.
- `refinementSurfaces { rotatingZone { level (4 4); cellZone rotatingZone; faceZone rotatingZone; mode inside; } }`, `refinementRegions { rotatingZone { mode inside; level 4; } }`, and `allowFreeStandingZoneFaces false;`.
- A refined wake cylinder (radius ≈ 0.7 D, to ≥ 2 D downstream). At level 3 (12 mm here) the tip vortex disappeared within ⅓ revolution; to show helical tip vortices use level 4–5 in the near wake.
- Pass `--axis-centre`: without it the domain is centred on the part bbox, which for an odd-bladed rotor is off-axis (0.075 m here). Pass `--rotor-radius` so blockage comes from the disc area π R², not the bbox.

**Stage 1, MRF:** `constant/MRFProperties` `MRF1 { cellZone rotatingZone; origin (0 0 0); axis (1 0 0); omega 2000 [rpm]; }`, rotor wall `MRFnoSlip`, steady SIMPLE (consistent), kOmegaSST, `bounded Gauss linearUpwindV`. Forces levelled off by ~300 iterations; stop on force levelling, not at a fixed count.

**Hand-over to the sliding mesh** (`case_studies/propeller_mrf_sliding/sliding/Allrun`), in this order:
1. Copy `constant/polyMesh` and the converged MRF fields into `0/`; `foamDictionary -entry boundaryField/<rotor>/type -set movingWallVelocity 0/U`.
2. `constant/dynamicMeshDict`: `mover { type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody; cellZone rotatingZone; solidBodyMotionFunction rotatingMotion; origin (0 0 0); axis (1 0 0); omega 2000 [rpm]; }`. Remove/rename `MRFProperties`.
3. `createBaffles` with `system/createBafflesDict`:
   ```
   internalFacesOnly true;
   fields true;
   baffles { nonCouple { type faceZone; zoneName rotatingZone;
       owner     { name nonCouple1; type patch; patchFields { #include "nonCouplePatchFields" } }
       neighbour { name nonCouple2; type patch; patchFields { #include "nonCouplePatchFields" } } } }
   ```
   `system/nonCouplePatchFields`: `U { type movingWallSlipVelocity; value uniform (0 0 0); } nut { type calculated; value uniform 0; } "(p|k|omega)" { type zeroGradient; }`
4. `splitBaffles`, **without `-fields`**. With `-fields` it fails with `Unknown patchField type nutkWallFunction` because the utility does not load the turbulence library. The OF13 tutorials also run it without `-fields`.
5. `createNonConformalCouples -fields nonCouple1 nonCouple2`.
6. `checkMesh` gate for the NCC: see below. Then `decomposePar`.
7. PIMPLE: `nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 1; correctPhi yes; correctMeshPhi yes;`, `Euler`, `linearUpwind`.

**checkMesh after splitting the interface.** The same mesh passed (max skewness 3.36) before the split. Afterwards, 1 interface face is re-evaluated as a *boundary* face (skewness 4.196) and `checkMesh` prints `Failed 1 mesh checks`. Policy (implemented in `sliding/Allrun`): run the strict `Mesh OK` gate on the **pre-split** mesh. On the post-split mesh, tolerate only `highly skew faces` warnings, and only up to ~5 faces. Any other `***` failure (negative volumes, topology, orientation) is fatal. Record the count in the log and the report.

**Time step: set it from Co, not from degrees.** At 1°/step (D 0.4 m, 2000 rpm), max Co was **5.3–7.3** in the 0.7–1.6 mm snapped cells at the blade (mean Co 0.01). The run stayed stable with 2×2 PIMPLE correctors and the forces were smooth, but this is above the OF13 propeller tutorial's maxCo 2. Rule: estimate `Co_max ≈ (omega·R_tip + U) · dt / dx_min` before launching and read the max Co of the first 20 steps. If it is > ~5, halve the step or add outer correctors, and state the value. Report max Co with the result.

**Cost for planning (6 cores, 0.62 M cells):**

| Step | Cost |
|---|---|
| MRF, 1000 iterations | 12 min |
| Sliding mesh, 1°/step | ≈ 6 s/step = 36 min per revolution |
| 5 revolutions | ≈ 3 h |
| Render, per animation frame (2 views, pvbatch, serial) | ≈ 80 s |

Get the per-step time from the first 20 steps, give the user a time estimate, and run long stages in the background. Only write frames over the last revolution (e.g. every 6°): earlier revolutions need one write per revolution.

**Start-up transient:** starting from the MRF field, the forces dropped ~4 % within ~0.3 revolution and were steady (per-revolution means within 0.04 %) from revolution 2. Average over revolutions ≥ 2 and report the per-revolution means.

## 4. Turbojet / turbofan: do it by component, then assemble
A full-engine rotating + reacting simulation is beyond this machine (6 physical cores, 14 GB: roughly 5-8 M cells) and beyond verified solver capability. Treat the engine as a chain, each component its own case directory with its own mesh study:
1. **Cycle reference first** (0-D/1-D from user data or a stated Brayton estimate with component efficiencies): mass flow, OPR, TIT, spool speed, thrust. No cycle code is installed: do it by hand/python and label assumptions. It supplies boundary conditions and plausibility targets.
2. **Intake/nacelle** (external + internal, non-reacting): `shockFluid` is fine here (no rotation); capture ratio, total-pressure recovery, distortion at the fan face.
3. **Fan/compressor stage(s)**: single-passage sector, `fluid` + MRF, or sliding mesh for interaction; inlet total p/T from step 2/cycle, back-pressure sweep for a few points on one speed line; report pressure ratio, efficiency, mass flow, torque. Stall/surge are not predicted by a steady run: stop at the last converged point and say so.
4. **Combustor** (annular sector), `multicomponentFluid` + cfd-reacting-flow: compressor exit profile as inlet (`timeVaryingMappedFixedValue`/`fixedProfile`), fuel as gaseous injection (liquid spray via parcels is untested), swirlers as static geometry or `swirlInletVelocity` approximations. Report outlet temperature profile/pattern factor, total-pressure loss, combustion efficiency. Emissions (NOx/soot): not covered. Liner cooling holes: resolve or lump; state which.
5. **Turbine stage(s)**: `fluid` + MRF/sliding, hot-gas thermo; inlet from the combustor exit profile; cooling flows and blade conduction are not modeled (CHT is out of scope): state that blade/endwall temperatures are not predicted.
6. **Nozzle** (+ mixer for turbofans: core and bypass streams with their own T, p, composition): cfd-reacting-flow nozzle recipe; thrust accounting per stream.
7. **Assemble** the operating point from component results and compare with the cycle estimate; component interfaces are one-way (upstream profile -> downstream inlet), so component interaction (back-pressure effect on the compressor, turbine-combustor coupling) is not captured: say so.

## 5. Checks (do unprompted)
- Mass balance across every component; periodicity/sector assumption stated; zone cell counts; `omega` sign and axis by looking at the flow (swirl direction, torque sign).
- **Shaft power vs enthalpy**, the main turbomachinery check: torque about the axis from `forces` (CofR on the axis, rotor patches) gives `P = torque * omega`; for an adiabatic stage `P ~= mdot * (h0_out - h0_in)` using mass-flux-averaged total enthalpy; mismatch means an inconsistent frame, bad averaging planes, or an unconverged run. Euler work `h0_out - h0_in = omega (r c_theta,out - r c_theta,in)` at the mean radius is a quick sanity check.
- Efficiency: isentropic total-to-total with variable cp via enthalpy/entropy (state the definition); pressure ratio from mass-flux-averaged total pressure on stated planes (not a point value).
- Frozen rotor: result sensitivity to rotor position, or note it is one position. Sliding mesh: time-average over whole blade-passing periods, report fluctuation range.
- **Frozen-rotor artefact (open rotors):** outside the MRF zone, the tip vortices are smeared into an axisymmetric ring/sheet. Do not present MRF renders as showing the tip vortex; only the sliding mesh shows the helices. For the open propeller test, MRF was 4 % high on T and 5 % high on Q compared with the sliding mesh: treat MRF numbers as a first estimate.
- **Harmonic check on sliding-mesh forces:** FFT the force/torque history over the averaging window. For a rotor with N blades in a stationary environment, total-force harmonics can only be multiples of N per revolution. Other harmonics are numerical. Seen: a 4/rev ripple (0.09 % of T) from two Cartesian (snappy) meshes meeting at the NCC interface, whose overlap pattern repeats every 90°. Report the amplitude of such artefacts; if they exceed ~1 %, refine the interface.
- **Spanwise loading:** integrate p·dS (and wall shear) over the rotor patch in radial bins to get dT/dr. It must reproduce the `forces` function object total (it matched to 0.02 % here). Compare with a BEMT/blade-element reference (template `case_studies/propeller_mrf_sliding/post/{bemt.py,radial_loading.py}`). BEMT needs a tip-loss model and a cap on axial induction (a ≤ 1) to avoid a singularity in the tip element.
- **Rotor y+ after ~100 iterations:** read `postProcessing/yPlus` on the blades and compare it with the wall treatment chosen (cfd-spec-setup step 2). A flat-plate estimate with the relative speed was ~30× too high for a propeller (estimate 86, actual average 2.6), so the wall-function setup was in the buffer layer. Torque/efficiency then get a low confidence label.
- Convergence: steady MRF may oscillate near choke/stall; report mean and range of the last window; choked? say so (mass flow insensitive to back pressure).
- Mesh independence on pressure ratio, efficiency and mass flow; for efficiency the wall-resolved requirement above.
- Nothing here is validation against measurements; compare with user data if given. State what is not modeled: tip-leakage/cooling/conduction (unless modeled), transition, unsteady rotor-stator interaction (MRF), stall.
