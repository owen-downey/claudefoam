# Accuracy/speed optimisation study

**Question.** Which settings make the [oblique-shock example](../README.md) as fast as possible while
meeting every accuracy target, and can that be shown rather than asserted?

**Answer.** Kurganov flux + `limitedLinear 1` reconstruction, mesh n = 14 (12 348 cells),
local-time-stepping Courant number 0.27, 1250 iterations, 6 MPI ranks:
**5.8 s end to end** (median of 5, range 5.77–5.91 s; solver 4.7 s) on a 6-core laptop
(AMD Ryzen 5 PRO 8540U). Over **406 runs**, every other setting in the design space either failed a
tolerance or was measured or bounded to be slower. The sections below give the argument and its limits.

Reproduce: `python3 run_study.py` (about 2.5 h on 6 cores; stages are cached in `results/*.json`),
then `python3 plot_study.py` for the figures and [`results/tables.md`](results/tables.md).

## 1. The optimisation problem

**Minimise** the wall-clock time of the run, **subject to**:

| constraint | tolerance |
|---|---|
| shock angle β | within 0.1° of exact |
| p₂/p₁, T₂/T₁, M₂ | within 0.1 % of exact |
| freestream undisturbed upstream of the corner | M₁ within 0.01 % |
| converged | every deliverable within 0.1 × its tolerance of its final value over the last 2000 iterations |
| steady | outlet/inlet mass-flux imbalance ≤ 10⁻³ at every write in that window |

**Design space** (every value was run):

| variable | values tested |
|---|---|
| flux scheme | Kurganov (central-upwind), Tadmor (central) |
| reconstruction limiter | upwind (1st order), Minmod, vanAlbada, vanLeer, MUSCL, limitedLinear 1 |
| Courant number (local time stepping) | 0.1–0.5 (stage A); 0.1–0.4 jointly with n (stage C); 0.25–0.29 in 0.01 steps (stage R) |
| mesh resolution n (cells = 63 n²) | 10–24 for every scheme, 28–40 for two, 20–56 for upwind; every integer around each threshold |
| iterations | to 250/100/10-iteration resolution (stages B / C / R) |
| MPI ranks | 1, 2, 3, 4, 5, 6 (physical cores); 7, 8, 12 (hardware threads) |
| start-up | uniform freestream; first-order start (250–1000 iterations); mesh sequencing (n/2 solution mapped with `mapFields`) |
| local-time-step smoothing | 1 (none), 0.1, 0.02 |

**Held fixed** (each is part of the problem statement or has no effect here): the geometry and domain;
uniform mesh spacing (the shock crosses every grid line of a structured mesh, so no row or column
can be coarsened without coarsening the shock); `Gauss linear` gradients (on this near-orthogonal
mesh the alternatives are equivalent); ASCII output (one write of 12 k cells takes milliseconds).

## 2. Method

| stage | runs | what it establishes |
|---|---|---|
| A: stability screen | 60 | which (flux, limiter, Co) converge on n = 12 |
| B: mesh study | 88 | error vs n for all 12 schemes; **n_min** = coarsest mesh meeting every tolerance on it and every finer level |
| K: cost | 36 | serial cost per cell-iteration of each scheme |
| C: branch and bound | 120 | joint (n, Co) sweep for each scheme that could still win |
| S: bound check | 36 | re-checks every pruned scheme with the worst observed iteration scaling; sweeps and times the one that could still win |
| D: timing | 24 | measured serial time of the two best settings of each swept scheme |
| E: accelerators | 28 | MPI, mesh sequencing, first-order start, time-step smoothing |
| R: refinement | 8 | Co in 0.01 steps, iterations to 10-iteration resolution |
| F: confirmation | 6 | the shipped `Allrun`, end to end, timed 5× |

Stages A–C count iterations, which are deterministic, so they ran six cases at once. Stages K and D–F
measure time, so they ran one case at a time on an otherwise idle machine. Every timed run's final
state was re-verified against all checks.

## 3. Results

### Stability (stage A)

![Stability map](results/fig_stability.png)

Above Co ≈ 0.25–0.3 every 2nd-order limiter falls into a **limit cycle**: ripples radiate from the
shock and the solution never settles. Upwind is steady at every Co tested. vanLeer and MUSCL are not
steady at any Co on this mesh; they were kept in stage B anyway (at Co 0.1), since steadiness can
change with resolution.

### Mesh convergence (stage B)

![Error vs mesh](results/fig_mesh_convergence.png)

![L1 order](results/fig_L1_order.png)

- **The global L1 error converges at first order for every scheme** (fitted slopes 0.96–1.02), 2nd-order
  limiters included. TVD limiters drop to first order at the discontinuity and the captured shock
  is spread over a fixed number of cells, so the error area scales with h. The limiter changes only the
  constant: at n = 20, limitedLinear's L1 error is 3.5× smaller than upwind's.
- **T₂/T₁ and M₂, not the shock angle, set n_min.** They carry the *entropy layer*: streamlines that
  cross the smeared shock origin at the corner gain spurious entropy, which is then convected along
  the wall (measured exp(Δs/c_p) excess up to 0.5 % at the wall on a coarse mesh).
- **The pressure jump is exact even for upwind**: p₂/p₁ within 3–6 × 10⁻⁵ on every mesh, despite a
  shock smeared over several cells. This is the Lax–Wendroff theorem: a converged conservative scheme
  satisfies the Rankine–Hugoniot jump conditions.

| scheme (Kurganov flux) | n_min | cells | scheme (Tadmor flux) | n_min |
|---|---|---|---|---|
| **limitedLinear 1** | **14** | **12 348** | limitedLinear 1 | 18 |
| vanAlbada | 16 | 16 128 | vanLeer | 18 |
| Minmod | 18 | 20 412 | vanAlbada | 20 |
| MUSCL | 24 | 36 288 | Minmod | 24 |
| upwind | 48 | 145 152 | upwind | > 56 |
| vanLeer | none¹ | | MUSCL | none¹ |

¹ Meets the tolerances on one level only (vanLeer n = 18, Tadmor-MUSCL n = 20) but not on finer ones,
so it has no robust n_min. Neither could win anyway: their single feasible settings need 10.6× and
14.2× the winner's cells × iterations (at Co 0.1, the only Co at which they were steady on n = 12).

The Tadmor flux is more diffusive than Kurganov's at the same mesh and costs the same per iteration
(stage K), so it never wins.

### Branch and bound (stages K, C)

Schemes were visited in order of their stage-B time estimate. A scheme was swept over (n, Co) only if
an **optimistic lower bound** on its time beat the best time found so far:

$$T_{bound} = c_{scheme} \times N_{cells}(n_{min}) \times (k_B - 250) \times \frac{Co_B}{Co_{max}}$$

that is, the measured cost per cell-iteration, its smallest feasible mesh, its stage-B iteration
count minus the write interval, and a perfect 1/Co speed-up up to the largest Co at which it did not
diverge.

| scheme | n_min | bound [s] | best so far [s] | decision |
|---|---|---|---|---|
| limitedLinear 1 | 14 | 3.94 | – | swept → 9.19 s (estimate) |
| vanAlbada | 16 | 5.84 | 9.19 | swept, no improvement |
| Minmod | 18 | 8.54 | 9.19 | swept, no improvement |
| vanLeer (Tadmor) | 18 | 9.05 | 9.19 | swept, no improvement |
| limitedLinear 1 (Tadmor) | 18 | 10.69 | 9.19 | pruned |
| vanAlbada (Tadmor) | 20 | 14.28 | 9.19 | pruned |
| Minmod (Tadmor) | 24 | 26.27 | 9.19 | pruned |
| MUSCL | 24 | 28.50 | 9.19 | pruned |
| upwind | 48 | 72.34 | 9.19 | pruned |

**Is the bound really optimistic? Not quite, and stage S fixes that.** Two things make it
conservative: the time model (cells × iterations × cost) *under*-estimates the measured time in all 8
settings timed in stage D (measured/model = 1.05–1.14, from start-up and I/O), and 250 iterations are
subtracted. One thing does not: iterations do **not** always fall as slowly as 1/Co. Across all
stage-C sweeps the largest gain over 1/Co was 1.21× (Tadmor-vanLeer, n = 18, Co 0.1 → 0.15). Stage S
divides every pruned bound by that factor:

| pruned scheme | bound / 1.21 [s] | winner, measured [s] | result |
|---|---|---|---|
| limitedLinear 1 (Tadmor) | 8.86 | 8.99 | **could win → swept and timed: best 18.27 s** (n = 17, Co 0.3) |
| vanAlbada (Tadmor) | 11.83 | 8.99 | cannot win |
| Minmod (Tadmor) | 21.76 | 8.99 | cannot win |
| MUSCL | 23.61 | 8.99 | cannot win |
| upwind | 59.92 | 8.99 | cannot win |

Work (cells × iterations, millions) of the leader in stage C; – = fails a tolerance or not steady:

| n \ Co | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.4 |
|---|---|---|---|---|---|---|
| 13 | – | – | – | – | – | – |
| **14** | 44.5 | 29.6 | 21.0 | **17.3** | – | – |
| 15 | 52.4 | 35.4 | 26.9 | 21.3 | – | – |
| 16 | 62.9 | 41.9 | 32.3 | 25.8 | – | – |
| 18 | 89.8 | 59.2 | 44.9 | 36.7 | – | – |

n = 13 fails at every Co (T₂/T₁ error 1.0–1.1 × 10⁻³), and Co 0.3 is never steady. **The feasible
region is not monotone** for the other limiters (e.g. vanAlbada is feasible at n = 18, Co 0.3 but not
at n = 16–17, Co 0.25), because limit cycles near the threshold are irregular. That is why the search is
an exhaustive grid sweep with bounds, not a bisection. The full tables for all swept schemes are in
[`results/tables.md`](results/tables.md).

### Measured times (stages D, R)

![Timing](results/fig_timing.png)

The runners-up (vanAlbada and Minmod at n = 18, Co 0.3) are about twice as slow. A finer Co grid
between 0.3 and 0.4 cannot rescue them: even at Co 0.39 with perfect 1/Co scaling their work would be
23.5 M cell-iterations, an estimated 12.2 s, against the winner's measured 9.0 s.

**Refinement (stage R)** on the leader: Co 0.26 and 0.27 are steady and Co 0.28 and 0.29 are not, so
the optimum moved from Co 0.25 / 1400 iterations (9.84 s) to **Co 0.27 / 1250 iterations
(9.0 s serial, range 8.8–9.3 s)**: 9 % faster than the coarse-grid optimum.

![Iterative convergence](results/fig_iterations.png)

### Accuracy vs time across all settings

![Accuracy-time frontier](results/fig_pareto.png)

**Kurganov + limitedLinear is the fastest way to reach every accuracy level in the study**, not just
the shipped one. "Most accurate" and "fastest" cannot both be maximised (accuracy costs time ~ n³), but
the scheme choice is the same along the whole frontier: asking for more accuracy only means a finer
mesh (`./Allrun 28`: L1 error 2.9 × 10⁻³, about 8× the time).

### Accelerators (stage E) and parallel runs

| strategy (on the Co 0.25 setting) | time [s] | vs plain serial (10.2 s) |
|---|---|---|
| 2 / 3 / 4 / 6 MPI ranks, incl. decompose + reconstruct | 7.4 / 7.4 / 6.9 / **5.9** | **up to 1.7× faster** |
| mesh sequencing n = 7 → 14 (`mapFields`) | 10.9–12.2 | slower |
| first-order start, then limitedLinear | 10.0–11.8 | slower |
| local-time-step smoothing 0.1 / 0.02 | same iterations | no gain |

Start-up accelerators do not help because the iteration count is set by the final, limiter-dominated
approach to steady state, not by the initial transient. The final setting was re-run at every rank
count from 1 to 6 and gives **identical deliverables** (T₂/T₁ error 9.68 × 10⁻⁴ for every rank count).

## 4. What the claim covers, and what it does not

**Covered.** On this machine, no setting in the design space above meets every tolerance faster than
the shipped one. For every competing setting the evidence is either a measurement (stages D, R, S, F) or
a lower bound that uses only measured quantities and the worst scaling observed (stages C, S).

**Not covered, stated plainly:**

1. **Grid resolution.** Co was resolved to 0.01, iterations to 10, n to 1. The step between Co 0.27
   (steady) and 0.28 (not) bounds the remaining gain from Co at about 4 %.
2. **Hardware threads.** `Allrun` uses one rank per physical core (portable rule). On this laptop,
   8 ranks on hardware threads was a further **4 % faster** (median 4.45 s vs 4.63 s solver time,
   3 runs each, every 8-rank run faster than every 6-rank run; 12 ranks was slower). This depends on the
   machine, so it is not the default:
   `OMPI_MCA_hwloc_base_use_hwthreads_as_cpus=1 NP=8 ./Allrun`.
3. **Timing noise** between sessions is about 3 % (the refined winner measured 9.26 s in one session
   and 9.0 s in another). The winner's margin over the runner-up (about 2×) is far larger.
4. **The tolerances are a choice.** They were set before the study, with one exception:
   the mass-balance tolerance was first 10⁻⁵, which no 2nd-order scheme can meet (limiter switching at
   the shock leaves an outlet-flux fluctuation of order 10⁻⁴; in a diagnostic run 73 % of the
   snapshot-to-snapshot change sat within 5 mm of the shock). It was set to 10⁻³, equal to the deliverable tolerance. **This check, not the
   deliverables, sets the Courant limit**: the largest outflow imbalance over the last 2000 iterations is
   5.6, 7.3, 9.1 and 11.9 × 10⁻⁴ at Co 0.25, 0.26, 0.27 and 0.28. A tighter limit (e.g. 6 × 10⁻⁴)
   would move the optimum to Co 0.25 (about 9 % slower).
5. **Margin.** The shipped run's binding error (T₂/T₁, 9.68 × 10⁻⁴) is 3.2 % inside its tolerance.
   Being the cheapest feasible setting, it has to sit near a constraint. The margin is 5.6× the full
   limit-cycle oscillation of T₂/T₁ at this Co (5.7 × 10⁻⁶), and the result is identical on 1–6 ranks.
6. **Outside the design space.** Other OpenFOAM solvers, adaptive refinement, a shock-aligned mesh
   (which would assume the answer being verified), custom code, other machines. And, for this problem,
   the exact answer itself: `theory.py` gives it in microseconds. The CFD exists to verify the
   numerics, not to compute β.

## Files

| file | purpose |
|---|---|
| `run_study.py` | stages A–F, K, R, S (resumable; `--force X` reruns a stage, `--stop-after X`) |
| `caselib.py` | clone the case with changed settings, run, analyse histories, classify runs |
| `plot_study.py` | figures and `results/tables.md` |
| `results/*.json` | raw results of every stage (run directories are not kept) |
