---
name: cfd-reacting-flow
description: Set up, run and check OpenFOAM 13 reacting / combustion simulations (multicomponentFluid, XiFluid): species, chemistry mechanisms, combustion models (laminar, EDC, PaSR, infinitelyFastChemistry), ignition and flame blowout diagnosis, mixing-limited screening, staged startup, plus propulsion cases (rocket nozzle, ramjet/scramjet, combustor) and their thrust, Isp, c*, Cf, efficiency and conservation checks. Use whenever the problem has chemical reaction, flames, heat release, multiple gas species, or a propulsion flow path.
---

# Reacting Flow, Combustion & Propulsion (OpenFOAM 13)

Turbojet/turbofan or any rotating component: also `cfd-rotating-machinery` (component-by-component approach; `shockFluid` cannot rotate). Use together with cfd-spec-setup (classification, BC consistency), cfd-mesh-quality, cfd-solve-stabilize and cfd-post-arbitrary; this skill adds what they lack. Real CAD geometry: cfd-cad-import (internal mode for combustors/nozzles/ducts).
Facts below were checked against this install (`/opt/openfoam13` tutorials and source); items marked **untested** were not run here.

## 1. Pick the solver (decide before anything else)
| Physics | Module (`solver` in `system/controlDict`, run with `foamRun`) | Notes |
|---|---|---|
| Reacting multi-species gas: finite-rate or mixing-limited combustion, diffusion flames, burners, combustors, pool fires | **`multicomponentFluid`** | Pressure-based PIMPLE, transient or steady via LTS (`ddtSchemes default localEuler`, tutorials `counterFlowFlame2DLTS`, `SandiaD_LTS`). Smoke-tested: `foamRun` selects it from `controlDict`, builds the chemistry, runs. |
| Premixed turbulent flame (flame-front tracking, engines, explosions) | `XiFluid` | Needs `laminarFlameSpeed` and an ignition `fvModels` (`bXiIgnited`, tutorials `XiFluid/*`). Not for non-premixed. |
| Single-gas, no chemistry, buoyancy/thermal | `fluid` | |
| Shocks, supersonic, hypersonic, nozzle/inlet shock structure | `shockFluid` | **Single-component thermo (`psiThermo`, `pureMixture` in all tutorials): no species, no reactions.** |
| Dispersed liquid fuel / parcels | `multicomponentFluid` + `clouds` fvModel (tutorials `parcelInBox`, `aachenBomb`) | Not covered here. |

**Gap to state openly:** OpenFOAM 13 has no density-based shock-capturing solver with chemistry. A ramjet/scramjet/rocket with chemistry **and** strong shocks must use the pressure-based `multicomponentFluid` (it has a `transonic` PIMPLE switch used by the shared pressure corrector; **untested with chemistry here**) and will smear shocks more than `shockFluid`. Mitigation, always: (a) run the same geometry **cold/frozen on `shockFluid`** and compare shock positions, pressure recovery and mass flow with the `multicomponentFluid` cold run (chemistry off); only trust the hot run's shock structure to that level; (b) say which results are shock-structure-sensitive (inlet recovery, thrust) and which are not (heat release, composition). Detonation/DDT: **not supported**; say so.

## 2. Case files for `multicomponentFluid` (names as in the tutorials)
- `constant/physicalProperties`: `thermoType { type hePsiThermo; mixture multicomponentMixture; transport sutherland; thermo janaf; energy sensibleEnthalpy; equationOfState perfectGas; specie specie; }`, `defaultSpecie N2;` (the inert balance species), `#include "thermo.compressibleGas"` (JANAF + Sutherland per species). `coefficientWilkeMulticomponentMixture` is the mixture-averaged-transport variant used by `counterFlowFlame2D`. **Perfect gas only**: say so above ~50 bar (cryogenic rocket chambers) -- real-gas EoS **untested here**.
- `constant/reactions` (from `#include "reactions"` in `chemistryProperties`) and `thermo.*` from a mechanism. CHEMKIN input: `chemkinToFoam` (installed). **Never invent rate constants.** Mechanism provenance (reference, validity range, fuel, pressure) goes in the case notes. The shipped one-step CH4 mechanism says in its header it was fitted to one counter-flow flame and "should not be considered general-purpose": a global step gives wrong flame speed/temperature outside its fit; reduced or detailed mechanisms (GRI-3.0 tutorials `*_GRI*`) cost orders of magnitude more.
- `constant/chemistryProperties`: `chemistryType { solver ode; }`, `chemistry on;` (switchable), `initialChemicalTimeStep 1e-7;` (tutorial value), `odeCoeffs { solver seulex; absTol 1e-8; relTol 1e-1; }` (stiff solver; tutorial values), for big mechanisms `#includeEtc "caseDicts/solvers/chemistry/TDAC/chemistryPropertiesFlame.cfg"` (reduction + tabulation) with a `tabulation { scaleFactor { Temperature 1000; } }`.
  - **One-step / global mechanisms (e.g. the shipped Westbrook–Dryer CH4) under LTS:** `seulex` stalled on a hot ignition kernel (ramjet test, iterations crawled). Use what `tutorials/multiRegion/CHT/reverseBurner` ships with this mechanism: `chemistryType { solver EulerImplicit; } EulerImplicitCoeffs { cTauChem 1; }`. It worked.
- `constant/combustionProperties`: `combustionModel laminar;` (resolved flames / no sub-grid turbulence interaction: needs mesh to resolve the flame, >= ~5-10 cells across the thickness), `EDC` (`EDCCoeffs { version v2005; }`), `PaSR`, `infinitelyFastChemistry`, `diffusion`, `noCombustion`. Turbulent flames on RANS: EDC/PaSR; their constants are not universal: sensitivity is a result to report. Also present: `FSD`, `singleStepCombustion`, `zoneCombustion` (not exercised here).
- **`infinitelyFastChemistry` (mixed-is-burnt), verified in the ramjet test. Get every item right or the result is wrong without any error message:**
  - `constant/combustionProperties`:
    ```
    combustionModel infinitelyFastChemistry;
    infinitelyFastChemistryCoeffs { semiImplicit yes; C 1e-5; }
    reaction { reaction "CH4 + 2O2 + 7.52N2 = CO2 + 2H2O + 7.52N2"; }
    ```
    Also add `fuel CH4;` in `physicalProperties`. No `chemistryProperties` reactions are used; set `chemistry off`.
  - **The inert N2 must appear on both sides, with the coefficient matching the case air:** `2 x (YN2/W_N2)/(YO2/W_O2)`, which is 7.52 for YO2 0.233. `singleStepCombustion` takes the air/fuel ratio and the "complete-combustion" product targets from it.
    - Without N2, pure air is mapped to ~77 % products. CO2/H2O appear with no fuel, and C/H conservation breaks.
    - Check the log: `stoichiometric air-fuel ratio` must be the real value (17.1 for CH4-air), not the O2/fuel ratio (3.99).
  - **Rate:** `w = rho/(deltaT*C)*min(Y_fuel, Y_O2/s)`. Under LTS, `deltaT` is the controlDict value (1), so **C is a time constant in seconds**.
    - The tutorial value `C 5` is for real time steps. Under LTS it would barely burn.
    - Use C ~ 1e-5 s, i.e. 100x shorter than the flow residence time, and `semiImplicit yes` so Y stays bounded for any local time step.
  - **Use unity turbulent Lewis number:** `Sct = Prt` in `nonUnityLewisEddyDiffusivity`, or a unity-Lewis model. Mixed-is-burnt assumes a single conserved scalar.
  - **Caveats to state in the report:**
    - It cannot predict ignition, blowout, lean limits or flame anchoring: it always burns.
    - It burns on *mean* overlap (no sub-grid unmixedness), so it puts heat release too early and too complete.
    - Complete combustion to CO2/H2O without dissociation makes peak T too high (CH4-air stoichiometric ~2480 K vs ~2230 K real).
    - Use it as the **mixing-limited upper bound**: heat-release ceiling, unstart / thermal-choke margin, and the quality of the fuel-injection layout.
- `constant/momentumTransport` (RAS/LES/laminar as usual). Write `constant/thermophysicalTransport` explicitly (see cfd-spec-setup: `eddyDiffusivity`, `Prt 0.9` for RAS) and confirm in the log which model was selected (laminar default is `unityLewisFourier`): unity Lewis number is an assumption, state it.
  - With `nonUnityLewisEddyDiffusivity`, Sct 0.7 / Prt 0.9 (turbulent Le 0.78) lets reactants diffuse into a thin reacting layer faster than heat leaves it. Cells above T_ad there (seen at a dump-step lip) are a Lewis-number effect, not physics to report.
- `0/`: `T` (K), `p` (Pa, absolute), `U`, one file per species `Yi` (`0/CH4`, `0/O2`, ...) plus `Ydefault` template, turbulence fields, `alphat`. BC pattern from `SandiaD_LTS`: inlet `fixedValue` Y per stream (every inlet must sum to 1; the default specie takes the balance), outlet `inletOutlet` with `inletValue`, walls `zeroGradient`, axisymmetric `wedge`. Wall heat: adiabatic (`zeroGradient T`) vs fixed T is an assumption; wall functions do not give reliable wall heat flux (cfd-spec-setup step 2).
- Radiation: `fvModels` `radiation` + `constant/radiationProperties` (tutorials). Off by default; neglecting it overpredicts T in sooty/large flames: say which.
- Not covered/untested: soot, NOx post-processing, liquid sprays, real-gas EoS, conjugate wall heat transfer.

## 3. Run it in stages (this is how the shipped `SandiaD_LTS/Allrun` does it)
1. **Cold flow, chemistry off** until the flow field is developed: `foamDictionary -entry chemistry -set off constant/chemistryProperties`, run, check mass balance and shock/jet structure.
   - **Before anything modifies the cold state, back it up** to a directory whose name does **not** start with a digit (e.g. `B1cold_15000/`; time-dir cleanup globs like `[1-9]*` delete `15000_cold/`). Write the backup's T range into Allrun.
   - Check `max(T)` of any state you restart from. In the ramjet test, `reacting/15000` silently carried an old 2000 K ignition kernel, and a later run inherited it.
2. **Light it**: a hot kernel/region in the initial field (`setFields`, as `SandiaD_LTS/system/setFieldsDict`) or a pre-heated initial `T` in the flame zone; XiFluid uses its ignition fvModel. Without ignition the flame stays out and the run "converges" to cold flow: check `max(T)`.
   - **`setFields` on a restart needs `-time <restartTime>`.** Without it, it edits `0/` and the kernel never appears. In parallel use `mpirun ... setFields -parallel -time T`.
   - **After `setFields` changes T, delete the stored `rho`** (`rm processor*/T/rho`, or `T/rho`) so it is rebuilt from `psi*p`. A stale rho with a hot kernel gave a ~4x pressure spike (~2 MPa) that unstarted the inlet.
   - Size the kernel small. A large kernel added after cold fuel had accumulated also unstarted the inlet.
   - **Place ignition aids (kernel, `heatSource` fvModel) where the mixture is burnable.** First map local phi and T in the recirculation zone of the cold fuel-on field.
     - Ramjet test: the aid sat on the pure-fuel injection face (phi ≈ 4). It heated fuel only, while the zone a few mm away was at phi ≈ 1 and 440 K. The flame blew out once the aid stopped.
   - **Blowout diagnosis** (finite-rate):
     - `max(T)` history from a `volFieldValue` `max` function object.
     - `max(Y_CO2)` ~ 0 at the end.
     - Unburnt fuel flux at the exit.
     - phi and T in the recirculation zone.
   - **A blowout on steady RANS with a global mechanism + EDC is not a verdict on the design.** That combination is known to over-predict extinction. Report it as "model does not sustain a flame", not "design cannot hold a flame".
3. **Chemistry on**, restart from stage 1 (`startFrom latestTime` or set `startTime`), `foamDictionary -entry chemistry -set on ...`; make sure `writeInterval` lands on the last step of each stage.
   - Ramp the fuel in over ~2000 iterations: `flowRateInletVelocity` with `massFlowRate table ((0 0) (t0 0) (t0+2000 mdot) (1e9 mdot))` on the fuel patch. Under LTS, "time" is the iteration count.
   - When restarting from a saved state, re-set the BC table on the restart `U`. The saved file keeps the table it was written with.
4. Steady target: LTS (`localEuler`) with the tutorial PIMPLE settings as a start: `maxCo 1; alphaTemp 0.05; rDeltaTSmoothingCoeff 1; rDeltaTDampingCoeff 1; maxDeltaT ...; momentumPredictor no; nOuterCorrectors 1; nCorrectors 1-2; relaxationFactors equations ".*" 1`. Transient/LES/combustion instability: adjustable `deltaT`, `maxCo 0.2-0.4`, additionally limited by chemistry.
   - **Supersonic inlet + combustor (ramjet test, stable throughout):**
     - `PIMPLE { transonic yes; nOuterCorrectors 1; maxCo 0.5 (cold) → 0.2 (reacting); rDeltaTSmoothingCoeff 0.1; rDeltaTDampingCoeff 0.5; alphaTemp 0.05; }`
     - GAMG for p.
     - Upwind for the first 3000 iterations, then `limitedLinear(V) 1` for U, `Yi_h`, `K`, `phid,p`; k/omega left upwind.
     - `hePsiThermo` (psi-based) is required for `transonic`.
5. Schemes: tutorials use `limitedLinear 1` for U, `Yi_h`, `K`, turbulence. For supersonic start-up begin with upwind, then second order. Species must stay in [0,1] and sum to 1: watch `bounding` warnings; a rising number of them means the scheme/time step, not the physics.
6. **Cost**: chemical integration dominates. Do a pilot on the production mesh to measure s/iteration (6 MPI ranks on this machine, cfd-solve-stabilize step 1) and report an estimate before the full run. Detailed mechanisms: TDAC/mechanism reduction or a skeletal mechanism, state which.
7. Thermo validity: JANAF polynomials have a T range (typically 200-6000 K); report if `T` hits the limits. If any temperature/species limiter or clipping is used to survive, say so (cfd-solve-stabilize step 4); do not call a clipped run converged.

## 4. Propulsion recipes
**Rocket nozzle (chamber + converging-diverging nozzle)**
- Do the nozzle first as **frozen perfect gas** (`shockFluid` or chemistry-off `multicomponentFluid`; gamma and R from the burned-gas composition) and compare with the 1-D area-Mach relation before adding chemistry. Axisymmetric: 2-D `wedge` mesh (cfd-mesh-quality) with a small angle; 3-D only if the geometry or flow is not axisymmetric.
- BCs: chamber inlet = injector face with `fixedValue` mass flux/velocity, T, Y (or total p/T for a stagnation-chamber inflow); exit supersonic: `zeroGradient` on all fields; if the exit may be subsonic or the ambient is set (over-expanded, separation), use a pressure BC with `inletOutlet` for the others and **put the far-field domain extension** outside the nozzle exit so shock-induced separation is not forced by the BC. Walls: adiabatic or fixed T, wall functions (no wall heat-flux claim). Chemistry: finite rate in the chamber, frozen vs shifting equilibrium in the nozzle is a model choice: state it.
- Report: mass flow, chamber p/T, throat location, exit Mach/p/T, **thrust** `F = integral(rho u_x u_x + (p - p_amb)) dA` at the exit, and cross-check with the force integrated on wall patches plus the inlet momentum/pressure flux; `Cf = F/(p_c A_t)`, `c* = p_c A_t / mdot`, `Isp = F/(mdot g0)`, and the ratios to the ideal values. Check them against isentropic relations with the **local** gamma; a gap of a few percent is expected from viscous/divergence losses, larger needs explaining (usually the thermo, the BC or an unconverged chamber).

**Ramjet / scramjet / combustor with inlet**
- Free-stream from altitude (state the atmosphere model: p, T, Mach -> inlet total conditions). Supersonic inlet: resolve the compression ramps/cowl lip; the shock train and boundary-layer interaction are the hard part, see the gap in section 1. Fuel injection: inlet patch with fuel `Y`, mass flow matched to the target equivalence ratio (compute and state phi). Flameholder/recirculation zone sets stability: fine mesh there.
- **Recommended workflow.** The ramjet test cost three failed ignition runs before this order was found. Each stage is a gate.
  0. **Theory scripts.**
     - Oblique/normal-shock theory for the inlet. Design the ramp so the reflected shock lands on the shoulder.
     - A **1-D cycle model**: diffuser normal shock → dump → Rayleigh heating at the target phi. Use it to choose the outlet back pressure (fixed-p outlet) and to tabulate terminal-shock position vs T0 ratio. Thermal choke and unstart margins come from this, before any CFD.
     - **Re-match the fixed-p outlet whenever the heat release changes.** A fixed-p outlet stands for an ideal nozzle, so the right value depends on how much burns. Ramjet test 2: upstream injection raised the burnt fraction from 0.3 to ~0.95. The cold-design 500 kPa then unstarted the inlet (~iteration 29000); 440 kPa put the shock at the isolator exit; 370 kPa held it mid-diffuser. Size p_back from the loss chain (isolator x diffuser x dump x Rayleigh) at the *expected* T0, with ≥10 % margin. Watch the terminal-shock x every snapshot: steady forward creep while exit T0 is still rising means unstart is coming, so stop early. A supersonic-inflow BC cannot spill air, so an unstarted solution is invalid (seen: 4.7 MPa spike); archive it.
     - The reverse also happens: if the flame blows out, the same p_back is too low for cold flow, and the shock moves downstream past upstream injectors (test 2: x 0.16 → 0.33 m). Report it as part of the blowout.
  1. **Cold shock verification:** `shockFluid` and chemistry-off `multicomponentFluid` on the same mesh.
     - Compare shock angles, plateau pressures, recovery and terminal-shock position. Agreement in the ramjet test was within 1°, 2 % and 0.01.
     - Set the subsonic part with `setFields` at a sensible start-up pressure, so the terminal shock does not start inside the isolator.
  2. **Mixing screen** (cheap, before any finite-rate chemistry). Do one of the following and look at the fuel distribution at the combustor exit and in the flameholder zone:
     - cold fuel-on run (passive mixing), or
     - `infinitelyFastChemistry` (section 2).
     - If the exit burnt fraction is low even with infinitely fast chemistry (ramjet test: ~0.4 with pure CH4 injected from the dump-step face, which stayed as a rich wall layer), **fix the injection first**: upstream injection in the diffuser, struts/cross-flow jets, or a fuelled pilot zone. No combustion model will rescue it.
  3. **Flame-holding estimate** before igniting: recirculation residence time `tau_res ≈ L_rz / U_lip` (L_rz ≈ 4-8 step heights) vs chemical time `tau_chem ≈ alpha/S_L²` at the zone's phi, T and p (Zukoski–Marble / Damköhler). Methane with ~500 K inflow is marginal: autoignition ~800 K+, slow S_L. Say so, and suggest a pilot.
  4. **Finite-rate** (EDC/PaSR + mechanism) from the cold fuel-on state, with an ignition aid placed per section 3. Diagnose any blowout as in section 3; do not loop through ignition variants blindly.
- **Budget iterations from the slowest scalar time, not from the inlet.**
  - Flushing the recirculation zone behind a dump step takes ~ L_rz/U_rz ≈ 10 ms. At LTS local time steps of ~3e-7 s (maxCo 0.2, mm cells, acoustic speed) that is ~3e4 iterations.
  - 20,000 reacting iterations were not enough: fuel was still accumulating.
  - Estimate `n_iter ≈ tau_flush / dt_local` and tell the user.
- Report: mass capture, **total pressure recovery**, combustor exit T and composition, **combustion efficiency** (heat release or unburnt fuel at exit vs ideal), **net thrust = (momentum flux out - in) + pressure integral over all wetted surfaces** (state the control volume; separate drag of external surfaces), and whether the flame is anchored or blows out/flashes back during the run.

## 5. Plausibility checks (do unprompted, cheap)
- **Mass** in = out (`surfaceFieldValue` sum of `phi`); `sum(Yi) = 1`; elemental balance (C, H, O, N flux in vs out from species fluxes), the strongest chemistry check.
- **Local element check (works even on unconverged runs, so do it first).** With unity Lewis number, the mixture fractions from each element must agree in every cell:
  - `Z_N2 = 1 - Y_N2/Y_N2,air`
  - `Z_C = (Y_CH4/W_CH4 + Y_CO2/W_CO2)·W_CH4`
  - `Z_H` from CH4 + H2O
  - Mismatch > ~0.01 means the model or reaction setup is wrong.
  - It caught the missing-N2 IFC error (Y_CO2 0.33 where the stoichiometric maximum is 0.151).
  - Also check: no products in pure-air regions, and max(Y_CO2) ≤ the stoichiometric product mass fraction (printed in the log for single-step models).
- **The global in/out balance only closes on a converged run.** LTS pseudo-time is not conservative during transients: each cell advances its own dt.
  - An oscillating or unconverged run gave exit carbon flux 1.1–3.2x the injection, while every cell conserved elements.
  - Do not report `1 - CH4_out/CH4_in` from such a run.
  - Report the **exit-plane burnt fraction** instead: carbon leaving as CO2 / all carbon leaving, a ratio through one plane. Give its range over snapshots.
- **Energy**: adiabatic, radiation-free case -> total enthalpy flux in = out; outside the flame the total temperature must equal the supply value; adiabatic flame temperature compared to a reference. **No equilibrium tool is installed (Cantera, CEA are absent)**: take T_ad from literature/the user, or run a 0-D constant-pressure reactor (`chemFoam`, **untested here**) with the same mechanism. Without a reference, label peak T "unchecked".
  - **Cheap reference without Cantera:** compute complete-combustion T_ad (no dissociation) by bisection on the JANAF polynomials in the case's own `physicalProperties`. Use air at T0 and fuel at its inlet T.
    - Results: CH4-air 2480 K at phi 1; 1367 K at phi 0.35 with T0 540 K.
    - Valid for phi ≤ 1 as written. A rich mixture needs CO/H2 in the products.
    - It is an upper bound for single-step models. Any **T > T_ad** is a defect to find before reporting: a leftover ignition kernel, a heater, Lewis number ≠ 1, element errors, or an LTS transient.
- **p_max above the freestream total pressure is impossible in steady flow.** Treat it as an unphysical pseudo-time transient (seen: 845 vs 793 kPa) and do not report a snapshot from that window.
- Flame position/length and peak T against a measurement or a correlation if the user has one; matching a 1-D relation or T_ad is not validation of the turbulence-chemistry model.
- Mesh independence on the reported quantity (thrust, T_max, flame length), and chemistry-time-step/tolerance independence for stiff cases.
- Convergence: a steady run is converged when thrust/Isp/exit T and mass imbalance have levelled off; report residual plateaus; flames can oscillate: report the mean and range of the last window instead of a single iteration.
  - **Dump-step combustors on LTS do not converge.** The step sheds vortices; seen: outlet mdot ±20 %, T_max ±200 K, persistent for 20k iterations.
  - Extend the run with `#includeFunc fieldAverage(U, p, T, Ma, CH4, O2, CO2, H2O, N2, prime2Mean=yes, startTime=<N>, restartOnRestart=yes)` (writes `XMean`/`XPrime2Mean` at write times). **The keyword is `startTime`** (timeControl.C). `timeStart` is silently ignored: the ramjet tests averaged from the restart time, fuel ramp included, and reported a wrong window. `restartOnRestart=yes` stops a continuation from inheriting old means. **Verify** `totalIter` in `<t>/uniform/fieldAverage*Properties` equals the window length before using the means over ≥ 5000 iterations.
  - Report averaged fields plus the snapshot range of each metric, with a confidence label. Inlet-side quantities are usually robust; exit-plane, efficiency and thrust are not.
  - Say the average is over pseudo-time, not physical time.
  - A physically meaningful unsteady answer needs a time-accurate run (cost: dt ~ 1e-8 s on 4e-5 m cells). Estimate it before proposing.
