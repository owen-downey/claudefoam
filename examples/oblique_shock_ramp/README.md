# Oblique shock on a 15° ramp: Mach 2.5, inviscid

A 2-D compression ramp in a uniform supersonic stream: the smallest problem that has an
**exact solution with a discontinuity**, which makes it the strictest quick test of a shock-capturing
CFD setup. Everything here is verified against that exact solution, and the solver settings come
from a [406-run optimisation study](study/README.md).

<p align="center">
  <img src="results/pressure_field.png" width="85%" alt="Converged pressure field with the exact shock line and the CFD shock locus overlaid">
</p>

## Run it

```bash
source /opt/openfoam13/etc/bashrc
./Allrun          # default: n = 14 (12 348 cells), 6 MPI ranks: 5.8 s end to end
NP=1 ./Allrun     # serial: about 10 s
./Allrun 28       # any resolution: errors fall ~1/n, run time grows ~n^3
```

`Allrun` meshes (`blockMesh`), stops unless `checkMesh` reports `Mesh OK`, solves (`foamRun`,
module `shockFluid`) and runs [`postprocess.py`](postprocess.py), which compares the result with
[`theory.py`](theory.py), writes `results/metrics.json` and the figures, and **exits non-zero if any
check fails**. Open `oblique_shock_ramp.foam` in ParaView to inspect the fields.

## Problem

| | |
|---|---|
| Freestream | M₁ = 2.5, p₁ = 101 325 Pa, T₁ = 300 K, U₁ = 868.1 m/s |
| Gas | calorically perfect air, γ = 1.4, R = 287.1 J/(kg K), inviscid (μ = 0) |
| Geometry | 25 mm flat approach, then a 15° ramp 200 mm long; domain height 175 mm |
| Boundaries | fixed supersonic inflow; zero-gradient supersonic outflow; slip wall; symmetry plane on top (undisturbed freestream, the shock leaves through the outlet) |

### Exact solution

For a calorically perfect gas a straight ramp produces a straight attached shock with **uniform states
on both sides**. The shock angle β follows from the θ-β-M relation

$$\tan\theta = 2\cot\beta\,\frac{M_1^2\sin^2\beta - 1}{M_1^2(\gamma+\cos 2\beta)+2},$$

and the jump across it is the normal-shock (Rankine–Hugoniot) jump of $M_{n1} = M_1\sin\beta$.
[`theory.py`](theory.py) solves for the weak root by bisection and is unit-tested against textbook
values and conservation identities in [`../../tests`](../../tests).

| β | p₂/p₁ | T₂/T₁ | M₂ | p₀₂/p₀₁ |
|---|---|---|---|---|
| 36.945° | 2.4675 | 1.3220 | 1.8735 | 0.9290 |

## Verification

| quantity | exact | CFD | error | tolerance |
|---|---|---|---|---|
| shock angle β | 36.945° | 36.984° | 0.039° | 0.1° |
| p₂/p₁ | 2.4675 | 2.4685 | 0.040 % | 0.1 % |
| T₂/T₁ | 1.3220 | 1.3232 | 0.097 % | 0.1 % |
| M₂ | 1.8735 | 1.8721 | 0.075 % | 0.1 % |
| M₁ upstream of the corner | 2.5000 | 2.5000 | 0.00005 % | 0.01 % |
| mass imbalance, outlet vs inlet | 0 | | 1.0e-05 | 10⁻³ |

12,348 cells, 1250 iterations; global L1 pressure error 6.79e-03 (the shock is captured within about one cell).

How each number is measured (all in [`postprocess.py`](postprocess.py)):

- **β**: in each mesh column the uppermost crossing of p = (p₁ + p₂)/2, interpolated linearly; a
  straight line fitted through the crossings for x between L/4 and L (clear of the corner).
- **p₂/p₁**: wall-cell pressure averaged over the downstream half of the ramp.
- **T₂/T₁, M₂**: volume averages over the uniform region, more than 8 cells below the shock.
- **L1 error**: $\int |p - p_{exact}|\,dA \,/\, (A\,(p_2 - p_1))$ over the whole domain, the standard
  global norm for discontinuous solutions.
- **Mass imbalance**: outlet vs inlet mass flux from the solver's face fluxes.

The tolerances (0.1° on β, 0.1 % on the ratios) were fixed **before** the study. The one later change
(the mass-balance check, see the study) is documented there with its reason.

## What the results show about the numerics

These are the findings of the [study](study/README.md); each is checked with data there.

1. **The pressure jump is exact even when the shock is smeared.** First-order upwind reproduces
   p₂/p₁ to within 3–6 × 10⁻⁵ on every mesh, although it smears the shock over several cells. A conservative
   scheme that converges gives the correct jump conditions (Lax–Wendroff theorem): smearing moves the
   error into the *position* and *shape* of the shock, not into the plateau values.
2. **Second-order schemes converge at first order.** The global L1 error falls as h^1.0 for every
   scheme tested, 2nd-order or not. Near a discontinuity TVD limiters revert to first order
   (Godunov's theorem), and a captured shock is spread over a fixed number of cells, so the error
   area scales with h. The scheme only changes the constant: at n = 20 limitedLinear's error is 3.5×
   smaller than upwind's. To meet the tolerances upwind needs n = 48 (145 k cells) instead of 14, and
   takes roughly 8× longer even though each upwind iteration is 2.4× cheaper.
3. **The binding error is an entropy layer, not the shock.** The temperature and Mach number errors
   (not the shock angle) set the mesh. Streamlines that pass through the smeared shock *origin* at the
   corner gain spurious entropy; this layer is convected along the wall and raises T and lowers M
   there (in a coarse n = 10 diagnostic run, exp(Δs/c_p) was up to 0.5 % too high next to the wall).
   The layer thins as O(h).
4. **2nd-order limiters never converge to machine zero.** The non-differentiable limiter switches
   on and off in the shock cells, so the captured shock jitters by a fraction of a cell (in a diagnostic
   run, 73 % of the snapshot-to-snapshot change sat within 5 mm of the shock) and radiates small waves;
   the outlet mass flux keeps a fluctuation of order 10⁻⁴. This is a known property of TVD schemes (Venkatakrishnan, 1993). The
   deliverables are verified to be steady to 0.1× their tolerance anyway. Upwind converges to 10⁻¹⁰.
5. **The Courant limit is set by the limiter, not by linear stability.** Under local time stepping,
   upwind is steady at every Co tested (up to 0.5), while every 2nd-order limiter develops a limit cycle
   above Co ≈ 0.25–0.4, depending on the limiter, which shows up first as ripples radiating from the
   shock. The shipped Co 0.27 is the largest steady value for limitedLinear on this mesh.

## Files

| File | Purpose |
|---|---|
| `Allrun`, `Allclean` | run / clean the case (each command logged to `log.<application>`) |
| `system/blockMeshDict` | geometry and mesh; resolution set by `./Allrun <n>` |
| `system/fvSchemes`, `system/fvSolution` | Kurganov flux, limitedLinear reconstruction, local time stepping, Courant number |
| `constant/physicalProperties` | perfect-gas air, μ = 0 (selects the inviscid path of `shockFluid`) |
| `theory.py` | exact oblique-shock solution |
| `postprocess.py` | verification, figures, `results/metrics.json`; non-zero exit on failure |
| `study/` | the optimisation study that chose the settings ([README](study/README.md)) |
| `results/` | committed reference output of the default run |
