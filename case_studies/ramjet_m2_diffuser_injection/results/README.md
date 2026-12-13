# ramjet_m2_diffuser_injection: fuel injection moved upstream

**Conditions:** Mach 2, 300 K, 101.325 kPa (freestream total pressure p₀∞ = 793 kPa).

**Geometry:** the flow path is unchanged from `../ramjet_m2_step_injection`:
- 10° ramp
- isolator, x = 0.10–0.15 m
- diffuser, to x = 0.35 m
- 30 mm dump step
- combustor, to x = 0.75 m

**Fuel:** CH₄ at φ = 0.35 (8.35 g/s per 1 cm span).

**Change from test 1:** test 1 injected pure CH₄ from the dump-step face. Here the fuel enters as a row of spray bars in the subsonic diffuser:
- position: x = 0.28–0.29 m, 65 mm upstream of the step
- height: y = 0.022 m up to the wall
- model: `massSource` band at 300 K

## Bottom line

1. **Upstream injection fixes the mixing problem.** With infinitely fast chemistry, about 94 % of the carbon leaving the combustor is burnt, against 30 % in test 1. Exit T₀ is 1,200 K, against 820 K in test 1 and 1,367 K for complete combustion. On this measure the fuel layout is no longer the limit.
2. **The extra heat release needed a lower back pressure.**
   - The outlet is a fixed-pressure boundary standing in for an ideal nozzle.
   - Test 1's value of 500 kPa **unstarted the inlet** once the combustor filled with hot gas.
   - 440 kPa was marginal: the terminal shock crept to the isolator exit.
   - 370 kPa holds the terminal shock in the diffuser at x ≈ 0.16 m, upstream of the spray bars.
   - In a real engine this means a larger nozzle throat for the hot cycle.
3. **The finite-rate model did not keep a flame.** The run used EDC with the one-step CH₄ mechanism.
   - It started from the burning infinitely-fast-chemistry field and burned for about 6,000 iterations.
   - It blew out at around iteration 46,000. By the end, nothing burns: exit burnt fraction 0, peak T 538 K.
   - As this model combination is known to over-predict extinction, this is "the model does not sustain a flame", not proof that the design cannot hold one.
   - A simple Damköhler estimate gives about 28, which favours flame holding. The estimate is rough (see below).

## Stages

| stage | case | what | outcome |
|---|---|---|---|
| A | `../ramjet_m2_step_injection/cold_shockFluid` | shock verification, density-based `shockFluid` (from test 1; inlet unchanged) | reused |
| B1 | `reacting/` | cold flow, `multicomponentFluid`, chemistry off, fuel off, to iteration 15,000 | terminal shock x = 0.241 m (A: 0.235 m) |
| C | `reacting_ifc/` | infinitely fast chemistry, limited to the combustor zone; p_back = 370 kPa; 15,000 → 46,000 | burns; inlet started; **averaged over 40,000–46,000** |
| E | `reacting_edc/` | EDC v2005 + one-step CH₄ (EulerImplicit), from C at 40,000 → 60,000 | **blows out at ~46,000** |
| archived | `reacting_ifc_pb500_unstart/` | C at p_back = 500 kPa | inlet unstarted at ~29,000; invalid after that |
| archived | `reacting_ifc_pb440_marginal/` | C at p_back = 440 kPa | stopped at ~26,500: terminal shock at the isolator exit |

**Why the infinitely-fast-chemistry burning is limited to the combustor (`zoneCombustion`):**
- The fuel now passes through the diffuser before the step.
- Unlimited mixed-is-burnt chemistry would burn it right at the spray bars. That would be a flame in the diffuser, which CH₄ at about 540 K cannot hold without a flameholder.
- Limiting the zone stands for "flame anchored at the dump step". I checked it: upstream of the step, peak T is 517 K and Y_CO₂ stays below 0.002.

**Iterations are not time.** All runs use local time stepping (LTS), so "iteration" is pseudo-time, not physical time.
- Every reacting run oscillates: it sheds vortices from the step.
- Reported fields are iteration averages over the stated window. Each metric also gets the range over the saved snapshots.

## Results

### Infinitely fast chemistry: mixing-limited upper bound, p_back = 370 kPa

Fields are averaged over iterations 40,000–46,000. I checked that the averaging really accumulated 6,000 iterations. Snapshots were saved at 44,500 / 45,000 / 45,500 / 46,000.

| quantity | value (snapshot range) | confidence |
|---|---|---|
| inlet started? | yes, in every snapshot | high |
| p₀ recovery, isolator end | 0.956 (0.958); theory, critical inlet: 0.955 | high |
| terminal shock position | x = 0.163 m (0.164–0.168); cold: 0.241 m | medium |
| p₀ recovery, diffuser exit | 0.90 (0.91–0.98) | medium |
| p₀ recovery, combustor exit | 0.71 (0.66–0.78) | low |
| exit burnt fraction (carbon in CO₂ ÷ all carbon at the exit) | 0.94 (0.92–0.98) | medium |
| exit T₀, mass-averaged | 1,200 K (1,150–1,270) vs 1,367 K for complete combustion, i.e. 80 % of the heat release | low–medium |
| recirculation zone behind step | φ ≈ 1.16, T ≈ 2,110 K | medium |
| peak T | 2,150 K averaged; 2,230 ± 40 K instantaneous; T_ad (φ = 1, no dissociation) = 2,480 K | consistent |
| ideal-nozzle specific thrust / fuel Isp | 320 N·s/kg air / 1,600 s (test 1: 200 / 1,000) | indicative only |

**Why the two efficiency measures differ (0.94 vs 0.80):**
- The burnt fraction compares carbon fluxes through a single plane.
- The T₀ measure compares the exit with a global balance.
- In an oscillating LTS run the global in/out balances do not close: outlet mass flow is 0.44 ± 0.11 kg/s against 0.41 captured.
- So the true value lies between them. Both are far above test 1.

**Where the fuel goes** (`temperature_phi_co2_ifc.png`):
- The bars cover only the outer half of the duct (y ≥ 0.022 m).
- The fuel stays there: the outer stream and the recirculation zone run slightly rich (φ ≈ 1.1–1.2).
- The core below y ≈ 0.02 m stays pure air.
- This layout is what ties the flame to the step. It also caps heat release: about 20 % of the possible T₀ rise is missing at the exit.
- Spreading the bars across the full height would raise heat release further. It would also need an even lower back pressure (see point 2).

**Checks:**
- **Element check:** mixture fractions from C, H and N₂ agree to within 0.004 in every cell, so species are consistent.
- **Peak temperature:** max Y_CO₂ = 0.150 ≤ 0.151, the stoichiometric product value. Peak T stays below T_ad.
- **Snapshot at 45,000:** p_max = 811 kPa, above p₀∞ = 793 kPa. That is impossible in steady flow, so this is a pseudo-time transient. The diffuser recovery of 0.98 in the same snapshot is the same artefact. The averaged p_max is 623 kPa.

### Finite-rate EDC + one-step CH₄: flame-holding test

| quantity | value |
|---|---|
| start | burning IFC field at 40,000; peak T 2,194 K |
| peak T history | about 2,200 K until ~45,000; falls through 2,000 K (45,950), 990 K (46,950) and 710 K (47,950); then about 530 K |
| final state (58,500–60,000 snapshots) | exit burnt fraction 0.00; peak T 538 K; recirculation-zone T 460 K; no CO₂ anywhere |
| terminal shock | **moved from x ≈ 0.16 m to 0.33 m**, downstream of the spray bars |
| element check | passes (less than 1e-4) |

**Averaging window:** the EDC averaging window was set with the ignored keyword (see the correction below). The averages therefore include the burning phase and are **not used**. The values above come from the final snapshots. The flame is out, the flow is cold and quasi-steady, and the snapshots agree.

**Reading the blowout:**
- Blowout cuts the heat release. At 370 kPa the outlet pressure is then too low for cold flow, so the terminal shock slides downstream past the spray bars (`mach_schlieren_edc.png`).
- The bars then inject into supersonic flow, and the step lip sees faster, colder flow.
- This reinforces the blowout. Re-ignition at this back pressure would face a worse state than the one that blew out.

**Flame-holding estimate** (in `metrics.json` → `flame_holding_estimate`, taken from the averaged IFC field):
- Step-lip velocity 133 m/s; unburnt-side temperature 485 K.
- Recirculation length 0.16 m, i.e. 5.3 step heights, from the reversed-flow extent along the wall.
- Residence time τ_res ≈ 1.2 ms.
- Chemical time τ_chem = α/S_L² ≈ 0.04 ms. S_L comes from a Gülder-type correlation at the zone pressure of 330 kPa. I recalled the correlation from memory and did not check it.
- So **Da ≈ 28**. Blowoff is usually expected around Da of order 1–10.
- This is order-of-magnitude only. It says the design is not obviously marginal, and it supports reading the EDC blowout as a model limitation. It is not a proof.

**Caveats** (as in test 1, and still valid):
- Steady RANS with EDC and a global one-step mechanism is known to over-predict extinction.
- The one-step mechanism was fitted to one counter-flow flame.
- There is no sub-grid unmixedness model and no time-accurate unsteadiness.
- A credible flame-holding answer needs at least one of:
  - a reduced or skeletal mechanism with PaSR/EDC sensitivity
  - a time-accurate run
  - rig data (the real-world route, as discussed for test 1)
- A pilot (a small fuelled or hot-gas jet into the recirculation zone) is the usual hardware fix.

## Back-pressure history (why 370 kPa)

| p_back | result |
|---|---|
| 500 kPa (test 1 cold-design value) | Burned well (burnt fraction 0.996 at 18,000). Then the terminal shock walked forward as exit T₀ rose toward ~1,380 K, and the inlet unstarted at ~29,000: captured air fell from 0.41 to ~0.30 kg/s. The supersonic-inflow boundary cannot spill air, giving a non-physical 4.7 MPa spike. Archived; invalid. |
| 440 kPa | Shock reached the isolator exit (x = 0.151 m at 25,500) while T₀ was still rising. The loss chain (isolator 0.955 × diffuser ~0.95 × dump/mixing ~0.91 × Rayleigh heating ~0.85–0.88) left a margin of about 3 %. Stopped and archived. |
| 370 kPa | Shock stable at x = 0.155–0.20 m over 20,000+ iterations; inlet started throughout. Used. |

Early in the 370 kPa run (around 24,500) the centreline core reached the outlet still supersonic (M ≈ 1.2). By the averaging window the mass-averaged exit Mach is 0.78 and the core is about M 0.95. Some snapshots still show a mildly supersonic core: 1.1 at 40,000.

**Caveat:** a fixed-pressure outlet with a supersonic core is a weak spot of this boundary condition. A modelled nozzle throat would be the better closure.

## Correction to test 1

> **Correction to test 1:** test 1's reacting results were averaged from the restart, not over the stated window. OpenFOAM 13 reads the averaging start from `startTime`; the `timeStart` keyword I used is silently ignored. Test 1's averages therefore covered 15,000–36,000, fuel ramp-in included, instead of 30,000–36,000.

I re-ran test 1's IFC case to 42,000, averaged over 36,000–42,000, and updated `../ramjet_m2_step_injection/results/` (README correction note, metrics, plots):
- Burnt fraction is now **0.30, not 0.42**.
- Exit T₀ is 820 K, not 800 K.
- Ideal-nozzle values are 200 N·s/kg / 1,000 s, not 180 / 900.
- The conclusion (mixing-limited) is unchanged.

All averages in test 2 now use `startTime`, and the post-processor checks the iteration count stored by `fieldAverage`. The skill file is corrected too.

## Files

- `mach_schlieren_{cold,ifc,edc}.png`: Mach number and numerical schlieren. The dashed line is the terminal shock; the orange box is the spray-bar band.
- `inlet_shocks_pressure.png`: inlet shock angles, CFD vs theory (39.5° / 40.1° vs 39.3° / 39.4°).
- `pressure_recovery_along_x.png`: mass-averaged p₀/p₀∞ for every stage, plus test 1 IFC dashed.
- `temperature_along_x.png`: mass-averaged T₀ along the duct.
- `temperature_phi_co2_{ifc,edc}.png`: temperature, local φ (element-based) and CO₂.
- `convergence.png`: mass imbalance (net of fuel) and peak-T history.
- `metrics.json`: all numbers, snapshot ranges, the averaging check, the flame-holding estimate and notes on the archived attempts.

**Reproduce:** `./Allrun` in `ramjet_m2_diffuser_injection/` (6 MPI ranks). Stage A comes from `../ramjet_m2_step_injection`.
