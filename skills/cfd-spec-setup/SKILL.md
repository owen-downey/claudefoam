---
name: cfd-spec-setup
description: Classify an arbitrary CFD problem (2D/3D, incompressible/compressible/supersonic/hypersonic, laminar/turbulent, steady/transient, thermal/multiphase) and build a complete OpenFOAM 13 case directory. Use at the start of any CFD simulation request.
---

# Arbitrary CFD Regime & OpenFOAM 13 Case Setup

1. **Classify the Physics from the User Prompt:**
   - **Dimensionality:** `2D` (1 cell thick in `z`, front/back patches set to `empty`), `2D axisymmetric` (1 cell thick, `wedge` patches) or `3D` (all physical boundaries).
   - **Compressibility & Speed:**
     - Low-speed (`Ma < 0.3`, constant density) -> `foamRun -solver incompressibleFluid` (kinematic pressure `p` in `m^2/s^2`).
     - Compressible subsonic / mildly transonic / thermal -> `foamRun -solver fluid` (thermodynamic pressure `p` in `Pa`, plus `0/T` and `constant/physicalProperties`).
     - Supersonic or strong shocks -> `foamRun -solver shockFluid` (Kurganov fluxes). For a steady answer use `localEuler` (LTS) time stepping.
     - **Hypersonic (`Ma` > ~5) or any high-Mach wall-heating request** -> still `shockFluid`, but load skill `cfd-hypersonic-aerothermo` first: constant-cp gas, `janaf` sets starting at 200 K, wall functions and adiabatic walls all give wrong heating there.
     - Multiphase / free-surface -> `foamRun -solver multiphaseEuler` or `incompressibleVoF`.
     - **Reacting / combustion / multiple gas species** (flames, combustors, ramjet/scramjet, rocket chamber + nozzle) -> `foamRun -solver multicomponentFluid` (non-premixed or finite-rate) or `XiFluid` (premixed). **`fluid` and `shockFluid` are single-gas only: never use them when species or chemistry matter.** Load skill `cfd-reacting-flow` for the full setup (mechanism, combustion model, staged startup, propulsion metrics) and state the shock-capturing limitation it describes.
     - **Rotating geometry** (fan, compressor, turbine, propeller, impeller, turbojet/turbofan components) -> skill `cfd-rotating-machinery`: MRF (steady frozen rotor) or sliding mesh with non-conformal couples (transient); `shockFluid` cannot rotate (no MRF); no mixing-plane in OpenFOAM 13. Turbojet/turbofan with chemistry is run component-by-component (compressor `fluid`, combustor `multicomponentFluid`), never as one full-engine case.
     - Real CAD geometry (STEP/STL in `<case>/imported_cad/`) -> skill `cfd-cad-import` before meshing.
   - **Time Treatment:** Steady-state (`steadyState` ddtScheme with `SIMPLE`/`PIMPLE`, or LTS for `shockFluid`) vs. transient (`Euler`/`backward`/`CrankNicolson`, CFL-controlled `maxCo`).
   - **Turbulence:** Laminar (`simulationType laminar;`) vs. RAS/LES (`simulationType RAS;`, e.g., `kOmegaSST`, `kEpsilon`, `SpalartAllmaras`) in `constant/momentumTransport`.

2. **Choose the Wall Treatment from the Quantities That Matter (before meshing):**
   - Pressure loads, shock position, bulk pressure drop -> wall functions (`y+` about 30-100) are usually adequate.
   - Skin friction, viscous drag, heat flux, wall temperature, separation or reattachment -> resolve the wall (`y+` about 1): `nutLowReWallFunction`, low-Re `k`, `omegaWallFunction`.
   - High-speed flow with wall functions: do not report wall temperature or heating; resolve the wall for those.
   - Estimate the first-cell height from the target `y+` using wall density and viscosity (at the wall temperature, not freestream, for compressible flow).
   - **With snappyHexMesh and no layers the wall-adjacent cell is `dx/2^level`.** Compute y+ from that size, not from a chosen first-cell height.
   - **Then measure y+:** run the `yPlus` function object for the first ~100 iterations and compare it with the target band before the production run. For a propeller, the flat-plate estimate with the relative blade speed gave y+ ≈ 86; the real mesh had an average of 2.6 (max 30), i.e. a wall-function setup sitting in the buffer layer.
   - Rotor blades at Re_c(0.75R) ~ 1e5 are transitional. A fully turbulent model over-predicts drag/torque there: say so.
   - If the user did not ask about wall quantities, say which of them the chosen setup cannot support.

   - **Compressible RAS: always write `constant/thermophysicalTransport` explicitly.** The OpenFOAM 13 default (`unityLewisEddyDiffusivity`, `Prt 1`) applies turbulent diffusivity to the energy gradient; with `sensibleInternalEnergy` this gives 1.4x too little turbulent conduction and adiabatic walls above total temperature. Use:
     ```
     RAS
     {
         model   eddyDiffusivity;
         Prt     0.9;
     }
     ```
     Confirm the model name in the solver log (`Selecting RAS thermophysical transport model`).

3. **Configure Boundary Conditions Consistently:**
   - Subsonic inlets/outlets: velocity/mass-flow inlet and fixed pressure outlet (or `inletOutlet`).
   - Compressible: non-reflecting or characteristic conditions (`waveTransmissive`, `totalPressure`, `totalTemperature`); supersonic: `fixedValue` inlet and `zeroGradient` outlet.
   - Keep boundaries far enough away that shocks and waves leave without reflecting onto the region of interest.
   - **Internal supersonic inlet with a subsonic combustor/duct (ramjet, supersonic diffuser):**
     - The outlet static pressure sets the terminal-shock position. Choose it from a 1-D model (normal shock + area change + heat addition), not by guessing, and state it.
     - Too low a pressure swallows the shock to the outlet; too high unstarts the inlet.
     - Initialise the subsonic part with `setFields` (box downstream of the isolator, p ≈ back pressure, low U), so the start-up shock does not have to travel the whole duct.

4. **State Every Assumption the User Did Not Specify** (domain lengths, wall type, thermal condition, inlet turbulence intensity and viscosity ratio, gas model).

5. **Register Function Objects Early:**
   - Configure function objects (`forceCoeffs`, `forces`, `surfaceFieldValue`, `volFieldValue`, `probes`, `yPlus`, `wallShearStress`, `MachNo`) before running so data is recorded during the solve.
   - Files pulled in with `#include "functions"` inside `controlDict { functions { ... } }` must have **no `FoamFile` header**: the header is parsed as a function-object entry and the run fails. Alternatively use `#includeFunc`.
   - Keep the solve lean: field functions (`MachNo`, `yPlus`, `wallShearStress`) at `writeTime` (their OpenFOAM 13 default), force and monitor histories every 20-100 steps, and no streamline functions.
   - Use `writeFormat binary`, a small `purgeWrite`, and a `writeInterval` no finer than monitoring and stage restarts need.
