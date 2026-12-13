### Stage B: smallest feasible n per scheme

| scheme | Co | n_min | cells | L1 at n_min | observed L1 order |
|---|---|---|---|---|---|
| MUSCL | 0.1 | 24 | 36288 | 3.57e-03 | 1.00 |
| MUSCL (Tadmor) | 0.1 | > 24 | – | – | – |
| Minmod | 0.2 | 18 | 20412 | 5.99e-03 | 0.99 |
| Minmod (Tadmor) | 0.2 | 24 | 36288 | 5.55e-03 | – |
| limitedLinear 1 | 0.2 | 14 | 12348 | 5.68e-03 | 1.00 |
| limitedLinear 1 (Tadmor) | 0.2 | 18 | 20412 | 5.07e-03 | – |
| upwind | 0.5 | 48 | 145152 | 6.09e-03 | 0.96 |
| upwind (Tadmor) | 0.5 | > 56 | – | – | – |
| vanAlbada | 0.2 | 16 | 16128 | 6.23e-03 | 0.98 |
| vanAlbada (Tadmor) | 0.2 | 20 | 25200 | 5.68e-03 | – |
| vanLeer | 0.1 | > 24 | – | – | 1.02 |
| vanLeer (Tadmor) | 0.1 | 18 | 20412 | 5.48e-03 | – |

### Stage C: branch and bound over schemes

| scheme | n_min | stage-B time estimate [s] | optimistic bound [s] | best so far [s] | decision |
|---|---|---|---|---|---|
| limitedLinear 1 | 14 | 11.49 | 3.94 | – | swept |
| vanAlbada | 16 | 16.69 | 5.84 | 9.19 | swept |
| Minmod | 18 | 24.02 | 8.54 | 9.19 | swept |
| limitedLinear 1 (Tadmor) | 18 | 29.40 | 10.69 | 9.19 | pruned |
| vanAlbada (Tadmor) | 20 | 38.94 | 14.28 | 9.19 | pruned |
| vanLeer (Tadmor) | 18 | 47.40 | 9.05 | 9.19 | swept |
| Minmod (Tadmor) | 24 | 70.37 | 26.27 | 9.19 | pruned |
| upwind | 48 | 80.38 | 72.34 | 9.19 | pruned |
| MUSCL | 24 | 118.96 | 28.50 | 9.19 | pruned |

### Stage C: work (cells × iterations, millions) for feasible (n, Co); – = infeasible or unsteady

**Minmod**

| n \ Co | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|
| 17 | – | – | – | – | – | – |
| 18 | 91.9 | 61.2 | 44.9 | 36.7 | 30.6 | – |
| 19 | 106.9 | 70.5 | 54.6 | 43.2 | 36.4 | – |
| 20 | 123.5 | 83.2 | 63.0 | 50.4 | 42.8 | – |
| 22 | 164.7 | 109.8 | 82.3 | 67.1 | 54.9 | – |

**limitedLinear 1**

| n \ Co | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|
| 13 | – | – | – | – | – | – |
| 14 | 44.5 | 29.6 | 21.0 | 17.3 | – | – |
| 15 | 52.4 | 35.4 | 26.9 | 21.3 | – | – |
| 16 | 62.9 | 41.9 | 32.3 | 25.8 | – | – |
| 18 | 89.8 | 59.2 | 44.9 | 36.7 | – | – |

**vanAlbada**

| n \ Co | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|
| 15 | – | – | – | – | – | – |
| 16 | 62.9 | 41.9 | 32.3 | – | – | – |
| 17 | 76.5 | 51.0 | 38.2 | – | – | – |
| 18 | 89.8 | 61.2 | 44.9 | 36.7 | 30.6 | – |
| 20 | 123.5 | 83.2 | 63.0 | – | – | – |

**vanLeer (Tadmor)**

| n \ Co | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|
| 17 | – | 61.9 | 60.1 | – | – | – |
| 18 | 136.8 | 75.5 | – | – | – | – |
| 19 | 129.6 | 86.4 | – | 61.4 | – | – |
| 20 | 153.7 | 100.8 | – | 60.5 | – | – |
| 22 | 201.2 | 134.2 | – | – | – | – |

### Stage D: serial wall-clock time (median of 3)

| scheme | n | Co | iterations | cells | time [s] | range [s] | L1 | all checks |
|---|---|---|---|---|---|---|---|---|
| limitedLinear 1 | 14 | 0.25 | 1400 | 12348 | 9.84 | 9.72–9.85 | 6.30e-03 | pass |
| limitedLinear 1 | 14 | 0.2 | 1700 | 12348 | 11.75 | 11.71–11.93 | 5.74e-03 | pass |
| vanAlbada | 18 | 0.3 | 1500 | 20412 | 17.29 | 16.89–17.85 | 5.91e-03 | pass |
| vanAlbada | 16 | 0.2 | 2000 | 16128 | 18.07 | 17.95–18.19 | 6.25e-03 | pass |
| Minmod | 18 | 0.3 | 1500 | 20412 | 18.19 | 18.10–18.36 | 6.31e-03 | pass |
| Minmod | 19 | 0.3 | 1600 | 22743 | 21.47 | 21.41–21.69 | 5.94e-03 | pass |
| vanLeer (Tadmor) | 17 | 0.2 | 3300 | 18207 | 27.37 | 27.37–27.40 | 5.97e-03 | pass |
| vanLeer (Tadmor) | 20 | 0.25 | 2400 | 25200 | 27.94 | 27.92–28.19 | 5.12e-03 | pass |

### Stage E: accelerators on the selected setting

| strategy | time [s] | checks |
|---|---|---|
| MPI, 1 rank(s) (incl. decompose/reconstruct) | 10.21 | pass |
| MPI, 2 rank(s) (incl. decompose/reconstruct) | 7.38 | pass |
| MPI, 3 rank(s) (incl. decompose/reconstruct) | 7.38 | pass |
| MPI, 4 rank(s) (incl. decompose/reconstruct) | 6.91 | pass |
| MPI, 6 rank(s) (incl. decompose/reconstruct) | 5.88 | pass |
| mesh sequencing n 7 → 14 (700 coarse it + 1350.0 fine it) | 10.93 | pass |
| mesh sequencing n 7 → 14 (1400 coarse it + 1350.0 fine it) | 12.16 | pass |
| upwind start (250 it) then switch (+1350.0 it) | 9.98 | pass |
| upwind start (500 it) then switch (+1350.0 it) | 10.55 | pass |
| upwind start (1000 it) then switch (+1350.0 it) | 11.80 | pass |
| rDeltaTSmoothingCoeff 1: k_conv = 1400.0 | – | pass |
| rDeltaTSmoothingCoeff 0.1: k_conv = 1400.0 | – | pass |
| rDeltaTSmoothingCoeff 0.02: k_conv = 1400.0 | – | pass |

### Stage F: shipped Allrun, end to end

| run | 1 | 2 | 3 | 4 | 5 | median |
|---|---|---|---|---|---|---|
| wall-clock [s] | 5.84 | 5.77 | 5.82 | 5.77 | 5.91 | 5.82 |

Breakdown: Allclean 0.01 s, blockMesh 0.10 s, checkMesh 0.14 s, decomposePar 0.17 s, foamRun (6 MPI ranks) 4.72 s, reconstructPar 0.21 s, postprocess.py 0.56 s
