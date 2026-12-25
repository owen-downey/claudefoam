# Skills

[Claude Code skills](https://docs.claude.com/en/docs/claude-code/skills) that encode an OpenFOAM 13 CFD
workflow. Each `SKILL.md` is a checklist of engineering decisions and verification steps; Claude Code
loads the relevant one when a task matches its description. They are plain Markdown, so they also
read as a CFD practice guide.

```mermaid
flowchart LR
    A[cfd-spec-setup<br/>classify physics,<br/>build the case] --> B[cfd-mesh-quality<br/>mesh + checkMesh gate,<br/>refinement study]
    C[cfd-cad-import<br/>STEP/STL → snappyHexMesh] --> B
    B --> D[cfd-solve-stabilize<br/>run, monitor,<br/>recover from divergence]
    D --> E[cfd-post-arbitrary<br/>metrics, plausibility<br/>checks, report]
    R[cfd-reacting-flow<br/>combustion, propulsion] -.-> A & D & E
    H[cfd-hypersonic-aerothermo<br/>bow shocks, wall heating] -.-> A & B & D & E
    M[cfd-rotating-machinery<br/>MRF, sliding mesh] -.-> A & B & D & E
```

| Skill | Decides / checks |
|---|---|
| [`cfd-spec-setup`](cfd-spec-setup/SKILL.md) | Solver module from Mach number, compressibility, species and rotation; wall treatment from the quantities that matter (wall functions vs y⁺ ≈ 1); consistent subsonic/supersonic boundary conditions; explicit thermophysical transport for compressible RANS; function objects registered before the run |
| [`cfd-mesh-quality`](cfd-mesh-quality/SKILL.md) | blockMesh vs snappyHexMesh; 2-D topology (`empty` patches); the `checkMesh` gate; three-level mesh-independence study by default |
| [`cfd-cad-import`](cfd-cad-import/SKILL.md) | Units, orientation and watertightness of user CAD; multi-part assemblies resolved to one fluid volume; generated snappyHexMesh setup; meshed area checked against the CAD |
| [`cfd-solve-stabilize`](cfd-solve-stabilize/SKILL.md) | Serial vs MPI (physical cores, not threads); staged first → second-order starts; Courant control under local time stepping; rerunnable `Allrun`; what to change when a run diverges or oscillates |
| [`cfd-post-arbitrary`](cfd-post-arbitrary/SKILL.md) | Deliverables mapped to the request; plausibility checks against theory and hard physical bounds; mesh comparison of every reported number; confidence labels; `results/README.md` + `metrics.json` |
| [`cfd-hypersonic-aerothermo`](cfd-hypersonic-aerothermo/SKILL.md) | Whether `shockFluid` can represent the flow; gas properties valid at tunnel temperatures; shock-aligned, cold-wall mesh; convergence judged on heat flux; tabulated NASA validation data |
| [`cfd-reacting-flow`](cfd-reacting-flow/SKILL.md) | Combustion model choice, staged ignition, blowout diagnosis, element and enthalpy balances, thrust/Isp/c* definitions |
| [`cfd-rotating-machinery`](cfd-rotating-machinery/SKILL.md) | MRF vs sliding mesh, verified non-conformal-coupling recipe, rotor-wall BCs per stage, torque/power/efficiency checks |

## Install

Either copy the folders into your user-level skills directory:

```bash
mkdir -p ~/.claude/skills
cp -r skills/cfd-* ~/.claude/skills/
```

or keep them per project by copying them to `<project>/.claude/skills/`. Scripts in `cfd-cad-import/scripts`
and `cfd-post-arbitrary/scripts` are referenced at `~/.claude/skills/...`; adjust the paths if you install
per project.
