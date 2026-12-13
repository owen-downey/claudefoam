# Case studies

Six development cases used to build and stress-test the skills in [`../skills`](../skills). Each was run
end to end through the workflow (classify → mesh → gate → solve → verify → report) and records
**what went wrong as well as what worked**: several of the rules in the skills exist because a case
here failed first.

These are workflow tests, not validation studies. Every result folder states its own confidence level;
treat anything labelled *indicative* as exactly that. Meshes, time directories and logs are not
committed (see [`../.gitignore`](../.gitignore)); every case regenerates them from its `Allrun`.

| Case | Physics | Solver | Checked against | Headline result | Confidence |
|---|---|---|---|---|---|
| [`diamond_airfoil_m2`](diamond_airfoil_m2/results/checks.md) | Mach 2 diamond airfoil, α = 0° and 5°, RANS k-ω SST, wall-resolved (y⁺ ≈ 0.9) | `shockFluid` | Shock-expansion theory; van Driest II skin friction; 3-level mesh study | C_d within 0.25 % (α = 0°) and 0.5 % (α = 5°) of theory; shock angles within 0.3°; C_d changes 0.08–0.14 % medium → fine | High (inviscid quantities), ±10 % (friction) |
| [`ramp15_m2p5_rans`](ramp15_m2p5_rans/results/summary.json) | Mach 2.5 flow over a 15° compression ramp, RANS with wall functions | `shockFluid` | θ-β-M oblique-shock theory | β = 37.05° vs 36.94°; wall p₂/p₁ = 2.481 vs 2.468 (0.5 %) | High (inviscid quantities) |
| [`ramjet_m2_step_injection`](ramjet_m2_step_injection/results/README.md) | 2-D Mach 2 ramjet: external-compression inlet, isolator, dump combustor, CH₄ | `shockFluid` (cold) and `multicomponentFluid` (EDC, infinitely-fast chemistry) | Oblique-shock theory, 1-D cycle model, element balances | Inlet shock angles within 0.2–0.8° of theory, recovery 0.957 vs 0.955 ideal critical. Finite-rate flame **blew out**; mixing-limited bound: only 30 % of fuel burnt | High (inlet), low (combustion) |
| [`ramjet_m2_diffuser_injection`](ramjet_m2_diffuser_injection/results/README.md) | Same flow path, fuel moved upstream into the subsonic diffuser | `multicomponentFluid` | As above + T_ad and stoichiometric product bounds | Burnt fraction 30 % → 94 %; required back pressure found by an unstart study (500 kPa unstarts, 440 kPa marginal, 370 kPa holds the terminal shock) | Medium |
| [`propeller_mrf_sliding`](propeller_mrf_sliding/results/README.md) | 3-blade, 0.4 m propeller at 2000 rpm, J = 0.75: CAD → snappyHexMesh → MRF → sliding mesh | `incompressibleFluid` (MRF, non-conformal couples) | Blade-element momentum theory; 16 automated plausibility checks | Thrust 5.13 N (sliding) vs 5.34 N (MRF) vs 4.97 N (BEMT); revolution-to-revolution variation 0.04 % | Indicative (one mesh) |
| [`cube_in_channel`](cube_in_channel/results/metrics.json) | Surface-mounted cube in a channel, Re_H ≈ 6.7×10⁴, 3-D RANS k-ω SST | `incompressibleFluid` | Mass and momentum balances only | C_d = 1.44, wake reattachment 3.1 H behind the cube; mass imbalance 0.005 % | Workflow test (not validated) |

<p align="center">
  <img src="diamond_airfoil_m2/results/alpha5/shocks_schlieren.png" width="48%" alt="Numerical schlieren of a Mach 2 diamond airfoil at 5 degrees incidence with theoretical shock angles overlaid">
  <img src="propeller_mrf_sliding/results/mrf_streamlines_iso.png" width="48%" alt="Propeller streamlines, vortex iso-surfaces and blade pressure from the MRF solution">
</p>
<p align="center">
  <img src="ramjet_m2_diffuser_injection/results/temperature_phi_co2_ifc.png" width="96%" alt="Ramjet combustor temperature, local equivalence ratio and CO2 mass fraction, time-averaged">
</p>

## What these cases taught the workflow

A selection of the failures that became rules in the skills:

- **Pressure ripples that only appear on finer meshes** (`diamond_airfoil_m2`): `shockFluid` with local time
  stepping at Courant 0.2 was smooth on the coarse mesh but sustained ~10 % wall-pressure ripples on the medium and
  fine meshes. A final stage at Courant 0.1 removed them. The skill now requires an oscillation check on every
  mesh level.
- **Wrong thermophysical transport default** (`diamond_airfoil_m2`): OpenFOAM 13's default turbulent heat-flux
  model, combined with `sensibleInternalEnergy`, gives 1.4× too little turbulent conduction and adiabatic walls
  above the total temperature. The skill now always writes `thermophysicalTransport` explicitly (`eddyDiffusivity`, Pr_t = 0.9).
- **Back pressure sets the terminal-shock position** (`ramjet_*`): too low swallows the shock, too high unstarts the
  inlet; 500 kPa unstarted it once the combustor got hot. Back pressure is now chosen from a 1-D model.
- **A silently ignored keyword** (`ramjet_m2_step_injection`): `timeStart` instead of `startTime` in `fieldAverage`
  averaged over the fuel ramp-in. The error was found, corrected and documented in the results README.
- **y⁺ estimated 30× too high** (`propeller_mrf_sliding`): a flat-plate estimate with the blade speed gave y⁺ ≈ 86;
  the mesh actually gave 2.6 (buffer layer). The skill now requires measuring y⁺ in the first ~100 iterations.

The full list for the propeller is in
[`propeller_mrf_sliding/results/SKILL_NOTES.md`](propeller_mrf_sliding/results/SKILL_NOTES.md).

## Running a case

Each case has an `Allrun` (OpenFOAM 13 sourced, 6 MPI ranks where parallel). Run times on a 6-core laptop:
diamond and ramp ~15–30 min per mesh level, ramjets several hours (reacting stages), propeller ~4 h
(sliding mesh). For a quick, fully verified example see [`../examples/oblique_shock_ramp`](../examples/oblique_shock_ramp).
