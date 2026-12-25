---
name: cfd-hypersonic-aerothermo
description: Set up, run and validate 2D (planar or axisymmetric) hypersonic aerothermodynamics cases in OpenFOAM 13 with shockFluid - bow shocks, blunt bodies, cylinders, cones, wedges and ramps at Mach above about 5, wall heat flux, stagnation heating, thermally perfect gas properties, cold-wall boundary-layer meshing, and comparison with measured NASA heating data. Use whenever the free stream is hypersonic or the user asks for aeroheating, wall heat flux at high Mach, or hypersonic validation.
---

# 2D Hypersonic Aerothermodynamics (OpenFOAM 13, `shockFluid`)

Status: source-code facts below were checked in `/opt/openfoam13`. One hypersonic case has been run: the sharp cone of section 8 (2026-12-23, settings in section 10; its case folder no longer exists). It met the theory and mesh targets but **missed the 15 % data target on 3 of 5 rows**, so entries marked *(start value)* stay **unproven**; section 10 lists what that run used. 3D is out of scope.

## 1. Check that the solver can represent the flow

- `shockFluid` is a single gas, one temperature: no dissociation, no vibrational nonequilibrium, no radiation.
- Estimate T0 from total enthalpy, not from `1 + 0.2 M^2` (constant cp overpredicts T0 above ~800 K).
  - T0 < ~2000 K: thermally perfect air is adequate.
  - 2000-2500 K: usable, state the limitation.
  - Above ~2500 K: oxygen dissociates. Say `shockFluid` is not adequate; do not report heating as a prediction.
- Rarefaction: Kn = mean free path / nose radius (or boundary-layer length). Kn < 0.001: no-slip walls. 0.001-0.1: slip walls (`maxwellSlipU`, `smoluchowskiJumpT`, see tutorial). Above: not continuum.
- Laminar or turbulent: decide from Re and the experiment. Default laminar for blunt bodies at Re_D < ~1e6. A fully turbulent RAS model at a laminar stagnation point overpredicts heating.
- Reference tutorial: `$FOAM_TUTORIALS/shockFluid/biconic25-55Run35` (laminar nitrogen, axisymmetric, LTS, `wallHeatFlux`). Its `0/` is an already converged solution, so its short `endTime` is not a guide to run length.

## 2. Gas properties

- Use `hePsiThermo`, `sutherland`, `perfectGas`, `sensibleInternalEnergy` with **`janaf`**. `hConst` is acceptable only if T0 < ~800 K.
- **`janaf` clamps T at `Tlow`/`Thigh` with only a warning.** Standard sets start at 200 K; wind-tunnel free streams are often 50-150 K. Use this set (40-4000 K, fitted to N2/O2 vibration, cp within 0.2 %):
  ```
  specie         { molWeight 28.9647; }
  thermodynamics
  {
      Tlow 40; Thigh 4000; Tcommon 1000;
      highCpCoeffs ( 2.8490999 0.0017483538 -7.8807472e-07 1.660325e-10 -1.3373778e-14 -895.73657 4.0450659 );
      lowCpCoeffs  ( 3.5137434 -0.00016901224 1.4223496e-07 1.5178616e-09 -1.0427901e-12 -1043.8743 0.71282658 );
  }
  transport      { As 1.458e-06; Ts 110.4; }
  ```
  At the end of a run, `grep -c "out of temperature range" log.foamRun` must be 0 (a few during start-up are tolerable).
- `psiThermo` offers only `hConst`, `eConst` and `janaf`; `hPolynomial`/`hTabulated` are not available.
- `sutherland` ignores any `Pr` entry: conductivity is `mu*Cv*(1.32 + 1.77 R/Cv)`, which gives Pr = 0.69 for cold air.
- Write `constant/thermophysicalTransport` explicitly: `laminar { model Fourier; }` (uses grad T directly). Turbulent cases: `eddyDiffusivity`, `Prt 0.9` (skill `cfd-spec-setup`).

## 3. Free stream and boundaries

- Set `p`, `T`, `U` from the test, not Mach alone. Check rho = p/(RT), M, Re and total enthalpy against the reported values before meshing.
- Inlet/far field: `fixedValue` for all three. Outlet: `zeroGradient` for all three, and supersonic everywhere outside the boundary layer.
- Wall: `noSlip`, `p zeroGradient`, `T fixedValue` at the measured wall temperature. Short-duration facilities stay near 294 K. Never use an adiabatic wall for a heating case.
- 2D planar: one cell, `empty` front/back. **Axisymmetric:** `wedge` patches, total angle <= 5 deg, one cell; the axis edge collapses or becomes a zero-area `empty` patch.
- Half body at zero incidence: `symmetryPlane` on the stagnation line. Say symmetry was assumed.

## 4. Mesh

- Structured `blockMesh`, body-fitted, grid lines normal to the wall. Do not use snappyHexMesh or cut cells for wall heat flux.
- **Shape the outer boundary to follow the bow shock.** Stair-stepped shock/grid crossings create entropy errors that reach the stagnation point and spoil heating.
- Bow-shock standoff to size the domain (Billig, perfect air): cylinder `0.386 R exp(4.67/M^2)`, sphere `0.143 R exp(3.24/M^2)`. Put the inflow boundary at 1.5-2 standoff distances. Shocks must leave through the outlet, never touch the inflow patch.
- First cell *(start value)*: use the wall-cell Reynolds number `Re_c = rho_w a_w dy / mu_w` with T_w and the wall pressure. Start at Re_c <= 10, then halve until heat flux changes < 2 %. For cylinder run 31 this is about 0.6 um. y+ < 1 alone is not a sufficient criterion for cold-wall heating. On the cone, halving only this cell (Re_c 3.3 to 1.7) moved heating 0.4 % or less: refine the whole mesh, not just the wall.
- Wall-normal growth <= 1.1 through the boundary layer, at least 30 cells inside the thermal layer, and at least 20 cells between shock and boundary-layer edge.
- High aspect ratio at the wall is normal. `checkMesh` flags aspect ratio > 1000: if that is the **only** failure and it is confined to wall layers, record it and continue. Any other failure stays fatal.
- Three mesh levels, refining dy with the rest. **Heat flux converges much more slowly than pressure: a mesh-independent pressure proves nothing about heating.**

## 5. Schemes and run stages

- `fluxScheme Kurganov`; `reconstruct(rho) vanAlbada; reconstruct(U) vanAlbadaV; reconstruct(T) vanAlbada`; `ddtSchemes localEuler` for the steady answer; `PIMPLE { nOuterCorrectors 2; }`.
- **Do not use `vanLeer` for wall heat flux with LTS:** on the cone it left ripples of 34 % RMS (1 corrector, `maxCo 0.2`), 10-19 % at `maxCo` 0.05-0.1, and 2-4 % with 2 correctors. `Minmod` is clean but dissipative (heating 3 % high on the medium mesh).
- Stages, driven from `Allrun` with `foamDictionary` (keep a separate log for each):
  1. `upwind` reconstruction, `maxCo 0.1-0.2`, until the bow shock is detached and stationary.
  2. `vanAlbada`, 1 outer corrector, `maxCo 0.2` *(start value)*: short, only to clear the start-up. It may never settle (7 % travelling wave on the coarse cone mesh).
  3. `nOuterCorrectors 2`, `maxCo 0.2` *(start value)*, until wall heat flux settles. `maxCo` 0.3 and 0.4 crashed on the cone, even with 2 correctors.
- PIMPLE: `rDeltaTSmoothingCoeff 0.1`, and set `maxDeltaT` about 0.1 L/U.
- An impulsive start at Mach 8+ can give negative T near the wall and in the wake. Start with the fore body only (no wake), first order, and ramp nothing silently.
- **Carbuncle check:** plot p, T and wall heat flux near the stagnation line. A bulge in the shock, a heat-flux spike or dip at theta = 0, or asymmetry on a full body means the solution is wrong even if converged. Align the mesh with the shock, or rerun with `fluxScheme Tadmor` to compare.
- **Convergence is judged on wall heat flux** (stagnation value and integral), not residuals or forces. Require < 1 % change over the last third of the run; better, stop when the integral changes < 0.05 % and every face < 0.3 % per 5000 iterations (10000 on a fine mesh).

## 6. Heat-flux output

- Register `wallHeatFlux`, and sample the wall patch (`p`, `T`, `wallHeatFlux`).
- **Sign: OpenFOAM's `wallHeatFlux` is negative when heat enters the wall.** Report heating as positive and say so.

## 7. Checks before comparing with data

| Quantity | Reference | Accept |
|---|---|---|
| Stagnation pressure | Normal-shock pitot (variable cp) | 2 % |
| Shock standoff | Billig | 10 % |
| Pressure shape, cylinder | cos^2(theta) (modified Newtonian), theta < 60 deg | 0.05 in p/p0 |
| Cone surface pressure and shock angle | Taylor-Maccoll | 2 % |
| Total temperature outside the boundary layer | Free-stream T0 | 1 % |
| Stagnation heating | Fay-Riddell: 0.763 (axisymmetric), 0.57 (planar) | 15 % |
| Cone / flat-plate heating | Eckert reference enthalpy (cone = sqrt(3) x plate) | 15 % |

## 8. Validation data (all that is needed is here)

**Sharp 15 deg half-angle cone, absolute heat flux** (Cleary, NASA TN D-5450, 1969, <https://ntrs.nasa.gov/citations/19690028226>). Axisymmetric, air, M 10.6, alpha 0, sharp length L 568.7 mm, T0 1111 K, Tw 294.4 K, Re 3.94e6 per m. Free stream derived from these: T 49.8 K, U 1499.5 m/s, p 120.0 Pa. Laminar rows, axial distance from the apex:

| x (m) | 0.1177 | 0.1422 | 0.1666 | 0.2161 | 0.2650 |
|---|---|---|---|---|---|
| Measured q (kW/m2) | 26.76 | 23.74 | 23.30 | 21.58 | 17.50 |
| Laminar theory (kW/m2) | 30.34 | 27.61 | 25.50 | 22.39 | 20.22 |

- Repeatability is about 6 %. Transition starts near x/L = 0.5: do not compare further aft.
- **Laminar theory itself is 4-16 % above these rows**, so a correct laminar run fails a strict 15 % per-row test; expect about +13 % mean.

**76.2 mm diameter cylinder, pressure and heating shape** (Wieting, NASA TM-100484, 1987, run 31, <https://ntrs.nasa.gov/citations/19870017721>). Planar, air, M 8.03, p 855 Pa, T 124.9 K, U 1800.5 m/s, T0 1583 K, Re_D 3.67e5, Tw 294.4 K. Stagnation: p0 72.2 kPa, measured q0 721 kW/m2, Fay-Riddell 498 kW/m2.

| theta (deg) | -51.0 | -23.1 | 0 | 19.4 | 26.5 | 33.7 | 40.9 | 48.0 | 62.4 |
|---|---|---|---|---|---|---|---|---|---|
| p/p0 | 0.437 | 0.873 | 0.999 | 0.883 | 0.783 | 0.689 | 0.571 | 0.457 | 0.259 |

| theta (deg) | -39.4 | -30.3 | -24.2 | -15.0 | -0.1 | 16.3 | 25.5 | 34.7 | 40.8 | 46.9 | 53.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| q/q0 | 0.57 | 0.73 | 0.83 | 0.97 | 1.00 | 0.84 | 0.77 | 0.66 | 0.54 | 0.50 | 0.40 |

- Gauges scatter by about 5 %.
- **Do not calibrate to the measured q0.** It lies 34-46 % above laminar theory in every run, and published laminar CFD for run 37 of the same report is 470-546 against 670 kW/m2 measured. Compare q/q0 with the data, and q0 with Fay-Riddell.

## 9. If the comparison fails, change this first

| Symptom | Likely cause | Action |
|---|---|---|
| Pressure wrong | Free stream, gas model or domain | Recheck p, T, U, janaf range, shock touching a boundary |
| Pressure right, heating low and rising with refinement | Wall layer unresolved | Halve dy, reduce growth |
| Spike or dip at stagnation | Carbuncle or shock/grid misalignment | Section 5 check |
| Heating low by the same factor everywhere, checks in section 7 pass | Data bias (cylinder), or facility enthalpy | Compare with theory; report, do not tune |
| Heating right at the front, low downstream (cone) | Transition in the test | Compare laminar rows only |
| Heating wavy along the wall | Explicit LTS with a low-dissipation limiter | `nOuterCorrectors 2` and `vanAlbada`; lowering `maxCo` alone did not fix it |
| Mesh study not converging cleanly | Limiter dissipation | Repeat with a second limiter; if they approach from opposite sides, their fine-mesh gap is the uncertainty |
| Only the coarse mesh matches the data | Mesh error cancelling a data bias | Reject it; judge the fine mesh |

## 10. What the cone run used (this cone only; not proven for blunt bodies)

- Domain: one block in wall-normal coordinates starting at the apex (no axis patch, one collapsed edge), outer boundary 4 deg outside the wall, 2 deg wedge.
- Fine: 480 x 280 cells, first cell 5 um at x = 0.3 m (Re_c 1.7), growth 1.02, about 100 cells in the boundary layer. Medium: 240 x 140, 10 um. **Coarse, 120 x 70, 20 um, is too coarse** (up to 9 % off with `vanAlbada`).
- Stages: 2000 upwind, 8000 with 1 corrector, then 15000-20000 (coarse, medium) and 30000-40000 (fine, started by `mapFields`) with 2 correctors. Fine costs about 0.29 s per iteration on 6 cores, 2.5-3 h.
- Result: theory +1.1 to +1.6 %, medium to fine 0.8 %, about 1 % spread between limiters; data RMS 14.0 %, but 15-18 % high on 3 of 5 rows.
- Not tested: detached bow shock, stagnation point, carbuncle, cold `vanAlbada` start on medium or fine.

After a run that meets its targets, replace the *(start value)* entries.
