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

**New here, or an AI agent?** Go to [Run the workflow](#run-the-workflow).

## Quick start: a verified example in seconds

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

## Run the workflow

Written for a new user and for an AI agent working in a fresh clone. Run every command from the repository root.

### 1. Install the prerequisites

| Needed for | Software |
|---|---|
| Everything | OpenFOAM 13 from [openfoam.org](https://openfoam.org/download/) in `/opt/openfoam13`, Python 3 with NumPy and Matplotlib |
| Running the skills | [Claude Code](https://docs.claude.com/en/docs/claude-code/overview) |
| Most case studies | Python VTK (`python3-vtk9`) |
| CAD import, propeller case | SciPy, gmsh (with OpenCASCADE), ParaView (`pvbatch`) |

On Ubuntu 24.04 (CI uses the same steps, without the optional last line):

```bash
sudo sh -c "wget -qO - https://dl.openfoam.org/gpg.key > /etc/apt/trusted.gpg.d/openfoam.asc"
sudo add-apt-repository -y http://dl.openfoam.org/ubuntu
sudo apt-get update
sudo apt-get install -y openfoam13 python3-numpy python3-matplotlib
sudo apt-get install -y python3-scipy python3-vtk9 gmsh paraview   # optional: case studies and CAD
```

### 2. Clone and install the skills

```bash
git clone https://github.com/owen-downey/claudefoam.git
cd claudefoam
mkdir -p ~/.claude/skills
cp -r skills/cfd-* ~/.claude/skills/     # overwrites older copies of the same skills; repeat after each git pull
```

The copy is required: Claude Code does not load skills from `skills/`, and some scripts call helpers in
`~/.claude/skills/`.

### 3. Check the installation

```bash
source /opt/openfoam13/etc/bashrc
echo "$WM_PROJECT_DIR"                   # must not be empty
python3 -m unittest discover -s tests    # must end with OK
examples/oblique_shock_ramp/Allrun       # all checks PASS, exit status 0
```

Do not go on until all three work. If one fails, read `examples/oblique_shock_ramp/log.*`.

### 4. Ask for a simulation

Start `claude` in the repository root, so that `CLAUDE.md` applies, and describe the problem. Give the geometry,
the flow conditions, the quantities you want, and the accuracy or run time you need. For example:

> Simulate Mach 3 air (p = 50 kPa, T = 250 K) over a 10° half-angle 2-D wedge, 0.1 m long. I want the shock
> angle and the surface pressure, compared with oblique-shock theory, with a mesh study. Keep it under 30 minutes.

For your own CAD, put the STEP or STL files in `cases/<name>/imported_cad/` and name that folder in the request.

### 5. What happens next (agents: follow these steps in order)

1. **Read** `CLAUDE.md`, then load the skill for each stage before starting that stage. If skills cannot be
   loaded, read `skills/<name>/SKILL.md` directly.
2. **Classify and set up** with `cfd-spec-setup`: choose the solver module, wall treatment and boundary conditions,
   and create `cases/<name>/`. Load a specialist skill as well if the problem is hypersonic, reacting, rotating or
   starts from CAD.
3. **Mesh** with `cfd-mesh-quality`. Run `checkMesh` and **stop if it fails**; fix the mesh, not the check.
4. **Solve** with `cfd-solve-stabilize`: run a short pilot, estimate the total time, tell the user, then run
   `foamRun` from `Allrun`. Stop when the monitored quantities level off, not only when residuals fall.
5. **Verify** with `cfd-post-arbitrary`: compare with theory or data, repeat on finer meshes, and check physical bounds.
6. **Report** in `cases/<name>/results/`: `README.md`, `metrics.json` and figures, with a confidence label for each
   number and a record of anything that failed.

A finished case has this layout and can be rerun with `cases/<name>/Allrun`:

```
cases/<name>/
├── Allrun, <name>.foam       rerun everything; open in ParaView
├── 0/, constant/, system/    OpenFOAM inputs
├── log.*                     one log per command
└── results/                  README.md, metrics.json, figures
```

`cases/` is git-ignored. Move verified work to `examples/` or `case_studies/` to keep it in the repository.

### Without Claude Code

The skills are plain Markdown checklists: follow the same steps by hand. To rerun an existing case, use its
`Allrun`, for example `case_studies/ramp15_m2p5_rans/Allrun`. The case studies take from 15 minutes to several
hours; see [run times](case_studies/README.md#running-a-case).

## What is in the repository

```
claudefoam/
├── CLAUDE.md                 workspace rules Claude Code follows (case isolation, checkMesh gate, logging)
├── skills/                   8 Claude Code skills: the workflow, as checklists of engineering decisions
├── examples/
│   └── oblique_shock_ramp/   quick, fully verified example (+ study/: the accuracy/speed optimisation)
├── case_studies/             6 development cases with results, failures and confidence labels
├── tests/                    unit tests of the exact solution used for verification
└── .github/workflows/ci.yml  CI: unit tests + runs and verifies the example with OpenFOAM 13
```

## The skills

Each skill is a checklist that Claude Code loads when a task matches it. The checklists are written so
that an engineer can follow them by hand. See [`skills/README.md`](skills/README.md) for the diagram.

| Stage | Skill | Key decisions it forces |
|---|---|---|
| Classify & set up | [`cfd-spec-setup`](skills/cfd-spec-setup/SKILL.md) | solver from Mach number, species, rotation; wall treatment from the quantities that matter; consistent BCs |
| Mesh | [`cfd-mesh-quality`](skills/cfd-mesh-quality/SKILL.md), [`cfd-cad-import`](skills/cfd-cad-import/SKILL.md) | `checkMesh` gate before any solve; mesh-independence study for every reported number |
| Solve | [`cfd-solve-stabilize`](skills/cfd-solve-stabilize/SKILL.md) | staged first → second-order starts; Courant control; what to change when a run diverges or oscillates |
| Verify & report | [`cfd-post-arbitrary`](skills/cfd-post-arbitrary/SKILL.md) | comparison with theory, hard physical bounds, confidence label per number, documented failed attempts |
| Specialist | [`cfd-hypersonic-aerothermo`](skills/cfd-hypersonic-aerothermo/SKILL.md), [`cfd-reacting-flow`](skills/cfd-reacting-flow/SKILL.md), [`cfd-rotating-machinery`](skills/cfd-rotating-machinery/SKILL.md) | gas model, cold-wall mesh and heat-flux convergence above about Mach 5; combustion models and blowout diagnosis; MRF vs sliding mesh, turbomachinery metrics |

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

## Limitations

- The case studies are development tests on a laptop (6 cores), mostly 2-D; several have one mesh only and
  say so. Agreement with theory verifies the numerics, not the turbulence or combustion models; that needs
  measured data.
- The hypersonic skill has been exercised on one sharp-cone case only (not included here). It agreed with laminar
  theory within 2 % but missed its 15 % target against measured heating on 3 of 5 points; blunt bodies are untested.
- The skills target OpenFOAM 13 (openfoam.org). Keywords and utilities differ in other versions and in the
  ESI (openfoam.com) line.

## License

MIT, see [LICENSE](LICENSE). OpenFOAM is a trademark of OpenCFD Ltd; this project is not affiliated with or
endorsed by OpenCFD or the OpenFOAM Foundation.
