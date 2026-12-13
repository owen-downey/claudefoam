# claudefoam

**Verification-first CFD with OpenFOAM 13 and Claude Code.** A set of [Claude Code skills](skills/)
that encode an engineering CFD workflow (classify the physics, mesh, gate on mesh quality, solve,
stabilise, verify against theory, report with confidence levels), a fully verified quick-start example,
and six case studies from supersonic aerodynamics to a reacting ramjet and a rotating propeller.

[![CI](https://github.com/owen-downey/claudefoam/actions/workflows/ci.yml/badge.svg)](https://github.com/owen-downey/claudefoam/actions/workflows/ci.yml)
![OpenFOAM 13](https://img.shields.io/badge/OpenFOAM-13-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

<p align="center">
  <img src="examples/oblique_shock_ramp/results/pressure_field.png" width="80%" alt="Converged pressure field of Mach 2.5 flow over a 15 degree ramp, with the exact oblique-shock line overlaid">
</p>

## Quick start: a verified example in 6 seconds

```bash
source /opt/openfoam13/etc/bashrc
examples/oblique_shock_ramp/Allrun
```

Inviscid Mach 2.5 flow over a 15° compression ramp, solved with the density-based `shockFluid` module and
checked against the exact oblique-shock solution (θ-β-M relation + Rankine–Hugoniot):

| quantity | exact | CFD | error | tolerance |
|---|---|---|---|---|
| shock angle β | 36.945° | 36.984° | 0.039° | 0.1° |
| p₂/p₁ | 2.4675 | 2.4685 | 0.040 % | 0.1 % |
| T₂/T₁ | 1.3220 | 1.3232 | 0.097 % | 0.1 % |
| M₂ | 1.8735 | 1.8721 | 0.075 % | 0.1 % |
| M₁ upstream of the corner | 2.5000 | 2.5000 | 0.00005 % | 0.01 % |
| mass imbalance, outlet vs inlet | 0 | | 1.0e-05 | 10⁻³ |

12,348 cells, 1250 iterations; global L1 pressure error 6.79e-03 (the shock is captured within about one cell).

The script exits non-zero if any check fails, and CI runs it on every push.

**Why these settings?** The mesh, flux scheme, limiter, Courant number, iteration count and MPI rank
count were chosen by a [406-run optimisation study](examples/oblique_shock_ramp/study/README.md). Every
other setting in the design space (2 fluxes × 6 limiters × Courant numbers × meshes × iteration counts ×
rank counts × start-up strategies) either misses a tolerance or was measured, or bounded from measured
data, to be slower. The study also states exactly what this claim does not cover. The study also shows
the physics behind the numbers: why a 2nd-order scheme converges only at first order across a shock, why
first-order upwind gets the pressure jump exactly right but the shock angle wrong, and why the binding
error is an *entropy layer* along the wall rather than the shock itself.

## What is in the repository

```
claudefoam/
├── CLAUDE.md                 workspace rules Claude Code follows (case isolation, checkMesh gate, logging)
├── skills/                   7 Claude Code skills: the workflow, as checklists of engineering decisions
├── examples/
│   └── oblique_shock_ramp/   quick, fully verified example (+ study/: the accuracy/speed optimisation)
├── case_studies/             6 development cases with results, failures and confidence labels
├── tests/                    unit tests of the exact solution used for verification
└── .github/workflows/ci.yml  CI: unit tests + runs and verifies the example with OpenFOAM 13
```

## The workflow

Each skill is a checklist that Claude Code loads when a task matches it. The checklists are written so
that an engineer can follow them by hand. See [`skills/README.md`](skills/README.md) for the diagram.

| Stage | Skill | Key decisions it forces |
|---|---|---|
| Classify & set up | [`cfd-spec-setup`](skills/cfd-spec-setup/SKILL.md) | solver from Mach number, species, rotation; wall treatment from the quantities that matter; consistent BCs |
| Mesh | [`cfd-mesh-quality`](skills/cfd-mesh-quality/SKILL.md), [`cfd-cad-import`](skills/cfd-cad-import/SKILL.md) | `checkMesh` gate before any solve; mesh-independence study for every reported number |
| Solve | [`cfd-solve-stabilize`](skills/cfd-solve-stabilize/SKILL.md) | staged first → second-order starts; Courant control; what to change when a run diverges or oscillates |
| Verify & report | [`cfd-post-arbitrary`](skills/cfd-post-arbitrary/SKILL.md) | comparison with theory, hard physical bounds, confidence label per number, documented failed attempts |
| Specialist | [`cfd-reacting-flow`](skills/cfd-reacting-flow/SKILL.md), [`cfd-rotating-machinery`](skills/cfd-rotating-machinery/SKILL.md) | combustion models and blowout diagnosis; MRF vs sliding mesh, turbomachinery metrics |

Many rules come from a case that went wrong first: for example, a Courant number that was stable on the
coarse mesh but left 10 % pressure ripples on the fine one, and a y⁺ estimate that was off by 30×.
The [case studies](case_studies/README.md) record these.

## Case studies

| Case | Physics | Verified against | Result |
|---|---|---|---|
| [Diamond airfoil, M 2](case_studies/diamond_airfoil_m2/results/checks.md) | supersonic RANS, wall-resolved | shock-expansion theory, van Driest II | C_d within 0.25–0.5 % of theory, mesh-independent to 0.1 % |
| [15° ramp, M 2.5, RANS](case_studies/ramp15_m2p5_rans/) | viscous oblique shock | θ-β-M theory | β within 0.11°, p₂/p₁ within 0.5 % |
| [Ramjet, M 2](case_studies/ramjet_m2_step_injection/results/README.md) | inlet shocks + CH₄ combustion | shock theory, 1-D cycle, element balances | inlet within 0.8° of theory; finite-rate flame blow-out diagnosed |
| [Ramjet, upstream injection](case_studies/ramjet_m2_diffuser_injection/results/README.md) | fuel-placement redesign | as above + T_ad bound | burnt fraction 30 % → 94 %; inlet unstart limit found |
| [Propeller, MRF + sliding mesh](case_studies/propeller_mrf_sliding/results/README.md) | rotating machinery, CAD → snappyHexMesh | blade-element momentum theory | thrust within 3.3 % of BEMT; 16/16 checks |
| [Cube in a channel](case_studies/cube_in_channel/) | 3-D bluff-body RANS | mass/momentum balance | workflow test |

## Using the skills with Claude Code

1. Install OpenFOAM 13 ([openfoam.org/download](https://openfoam.org/download/)) and Python 3 with NumPy and Matplotlib.
2. Clone this repository and open Claude Code in it (the repository root is the workspace; `CLAUDE.md` applies).
3. Copy the skills: `cp -r skills/cfd-* ~/.claude/skills/`.
4. Describe a flow problem; simulations go in `cases/<name>/` (git-ignored) and verified ones can be promoted
   to `examples/`.

## Limitations

- The case studies are development tests on a laptop (6 cores), mostly 2-D; several have one mesh only and
  say so. Agreement with theory verifies the numerics, not the turbulence or combustion models; that needs
  measured data.
- The skills target OpenFOAM 13 (openfoam.org). Keywords and utilities differ in other versions and in the
  ESI (openfoam.com) line.

## License

MIT, see [LICENSE](LICENSE). OpenFOAM is a trademark of OpenCFD Ltd; this project is not affiliated with or
endorsed by OpenCFD or the OpenFOAM Foundation.
