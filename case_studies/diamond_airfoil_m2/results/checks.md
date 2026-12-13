# Diamond wedge, Mach 2: results and plausibility checks

Reference: inviscid shock-expansion theory, plus a van Driest II flat-plate friction estimate.

## Force coefficients (reference area = chord; Cm about mid-chord, nose-up positive)

| α | mesh | cells | Cd | Cd pressure | Cd friction | Cl | Cm | L/D |
|---|---|---|---|---|---|---|---|---|
| 0° | coarse | 65,016 | 0.1767 | 0.1717 | 0.0051 | -0.0001 | -0.0000 | -0.000 |
| 0° | medium | 133,200 | 0.1764 | 0.1716 | 0.0048 | 0.0001 | 0.0000 | 0.000 |
| 0° | fine | 261,072 | 0.1763 | 0.1715 | 0.0047 | 0.0000 | -0.0000 | 0.000 |
| 0° | theory | - | 0.1768 | 0.1715 | 0.0054 | 0.0000 | -0.0000 | 0.000 |
| 5° | coarse | 65,016 | 0.2031 | 0.1982 | 0.0049 | 0.2363 | 0.0369 | 1.163 |
| 5° | medium | 133,200 | 0.2026 | 0.1980 | 0.0047 | 0.2361 | 0.0370 | 1.165 |
| 5° | fine | 261,072 | 0.2024 | 0.1978 | 0.0046 | 0.2357 | 0.0371 | 1.165 |
| 5° | theory | - | 0.2037 | 0.1985 | 0.0052 | 0.2397 | 0.0347 | 1.177 |

## Checks, α = 0° (medium mesh)

| check | verdict | detail |
|---|---|---|
| Forces steady (last 4000 iterations) | PASS | range Cd 1.15e-04, Cl 3.17e-04 |
| Wall temperature steady (< 2 K over last 4000 iterations) | PASS | 1.5 K |
| Drag vs theory (3%) | PASS | -0.25% |
| Zero lift by symmetry | PASS | Cl = 6.97e-05 |
| Upper/lower surface pressure symmetry | CHECK | max difference 0.0329 p∞ |
| upper leading-edge shock angle (1°) | PASS | 45.59° vs 45.34° |
| lower leading-edge shock angle (1°) | PASS | 45.58° vs 45.34° |
| upper front: pressure (3%) | PASS | 2.215 vs 2.195 p∞ |
| upper front: wall T vs recovery (15 K) | PASS | 509 vs 522 K |
| upper front: Cf / van Driest II (0.8-1.2) | PASS | 0.95 |
| upper front: log-law offset (|u+| < 2) | PASS | -0.51 |
| upper rear: pressure (3%) | PASS | 0.410 vs 0.403 p∞ |
| upper rear: wall T vs recovery (15 K) | PASS | 492 vs 506 K |
| upper rear: Cf / van Driest II (0.8-1.2) | PASS | 0.88 |
| upper rear: log-law offset (|u+| < 2) | PASS | +1.15 |
| lower front: pressure (3%) | PASS | 2.215 vs 2.195 p∞ |
| lower front: wall T vs recovery (15 K) | PASS | 509 vs 522 K |
| lower front: Cf / van Driest II (0.8-1.2) | PASS | 0.95 |
| lower front: log-law offset (|u+| < 2) | PASS | -0.50 |
| lower rear: pressure (3%) | PASS | 0.410 vs 0.403 p∞ |
| lower rear: wall T vs recovery (15 K) | PASS | 493 vs 506 K |
| lower rear: Cf / van Driest II (0.8-1.2) | PASS | 0.88 |
| lower rear: log-law offset (|u+| < 2) | PASS | +1.15 |
| Wall resolved (mean y+ < 1.5) | PASS | mean 0.91, max 3.3 |
| Mass balance (0.2%) | PASS | 0.002% |
| Total temperature outside wall layers (540 K ±2%) | PASS | 0.1-99.9 percentile 535-545 K, extremes 531-553 K |
| Reversed wall shear | INFO | upper: x/c 0.98-1.00, lower: x/c 0.98-1.00 |
| Mesh independence Cd, medium vs fine (1%) | PASS | +0.08% |
| Reversed-flow extent, medium / fine | INFO | {'upper': [0.9835857152938843, 0.9989999979734421], 'lower': [0.9835857152938843, 0.9989999979734421]} / {'upper': [0.9822172299027443, 0.9989999979734421], 'lower': [0.9822172299027443, 0.9989999979734421]} |

## Checks, α = 5° (medium mesh)

| check | verdict | detail |
|---|---|---|
| Forces steady (last 4000 iterations) | PASS | range Cd 1.07e-04, Cl 3.16e-04 |
| Wall temperature steady (< 2 K over last 4000 iterations) | CHECK | 2.1 K |
| Drag vs theory (3%) | PASS | -0.52% |
| Lift vs theory (5%) | PASS | -1.51% |
| upper leading-edge shock angle (1°) | PASS | 44.57° vs 44.31° |
| lower leading-edge shock angle (1°) | PASS | 48.66° vs 48.42° |
| upper front: pressure (3%) | PASS | 1.724 vs 1.707 p∞ |
| upper front: wall T vs recovery (15 K) | PASS | 504 vs 519 K |
| upper front: Cf / van Driest II (0.8-1.2) | PASS | 0.94 |
| upper front: log-law offset (|u+| < 2) | PASS | -0.23 |
| upper rear: pressure (3%) | PASS | 0.284 vs 0.277 p∞ |
| upper rear: wall T vs recovery (15 K) | CHECK | 482 vs 504 K |
| upper rear: Cf / van Driest II (0.8-1.2) | PASS | 0.84 |
| upper rear: log-law offset (|u+| < 2) | PASS | +1.64 |
| lower front: pressure (3%) | PASS | 2.869 vs 2.843 p∞ |
| lower front: wall T vs recovery (15 K) | PASS | 514 vs 527 K |
| lower front: Cf / van Driest II (0.8-1.2) | PASS | 0.95 |
| lower front: log-law offset (|u+| < 2) | PASS | -0.77 |
| lower rear: pressure (3%) | PASS | 0.584 vs 0.575 p∞ |
| lower rear: wall T vs recovery (15 K) | PASS | 496 vs 510 K |
| lower rear: Cf / van Driest II (0.8-1.2) | PASS | 0.92 |
| lower rear: log-law offset (|u+| < 2) | PASS | +0.77 |
| Wall resolved (mean y+ < 1.5) | PASS | mean 0.91, max 3.1 |
| Mass balance (0.2%) | PASS | 0.016% |
| Total temperature outside wall layers (540 K ±2%) | PASS | 0.1-99.9 percentile 533-545 K, extremes 527-557 K |
| Reversed wall shear | INFO | upper: x/c 0.95-1.00 |
| Mesh independence Cd, medium vs fine (1%) | PASS | +0.14% |
| Mesh independence Cl, medium vs fine (1%) | PASS | +0.18% |
| Mesh independence Cm, medium vs fine (1%) | PASS | -0.29% |
| Reversed-flow extent, medium / fine | INFO | {'upper': [0.9459289163351059, 0.9969725832343102], 'lower': None} / {'upper': [0.938103049993515, 0.9969880804419518], 'lower': None} |

## How far to trust each result

| result | rating | reason |
|---|---|---|
| Shock angles, surface pressure, Cd, Cl | reliable | within about 2% (1° for angles) of shock-expansion theory, under 1% change from medium to fine |
| Cm at 5° | reasonable | mesh independent; 6-7% above inviscid theory |
| Friction drag | about ±10% | falls with mesh refinement and sits below the flat-plate estimate; under 3% of total drag |
| Wall temperature | about ±10 K | meshes still converging towards each other (coarse from above, medium from below) |
| Trailing-edge separation | uncertain | RANS shock/boundary-layer interaction, no experimental comparison |
| Detail within 1% chord of the nose and at the shoulder | not reliable | sharp corners, y+ up to 3 |

## Setup and assumptions

- 15° half-angle (30° nose angle), chord 0.1 m, two-dimensional.
- Mach 2, 101325 Pa, 300 K, air as a perfect gas with Sutherland viscosity; chord Reynolds number 4.4e6.
- shockFluid with local time stepping, k-omega SST, turbulent from the leading edge, inlet intensity 0.5%, viscosity ratio 10.
- Adiabatic no-slip wall, first cell 2e-6 m. Heat transport: eddyDiffusivity with Prt = 0.9.
- Stages: first order, second order at Co 0.2, then second order at Co 0.1.
- Experimental validation: none. Theory agreement checks the numerics, not the turbulence model.
