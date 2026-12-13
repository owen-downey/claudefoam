# Workflow test notes: what needs changing in the skills (propeller_mrf_sliding)

Test: 3-blade propeller (D = 0.4 m) in a 10 m/s freestream at 2000 rpm, run through
`cfd-spec-setup -> cfd-cad-import -> cfd-mesh-quality -> cfd-rotating-machinery -> cfd-solve-stabilize -> cfd-post-arbitrary`.
Each item says what happened, its effect, and the change I suggest. Ordered by importance.

## High: wrong or missing guidance that cost a run or would give wrong numbers

1. **cfd-spec-setup, y+ estimate for rotors (wrong by ~30x).** The hand estimate used a turbulent flat-plate Cf with
   the relative blade speed. It gave y+ ≈ 86, so I chose wall functions. The `yPlus` function object on the real mesh gave
   **average 2.6, max 30, min 0.56** on the blades. Near-wall cells sit in the viscous sublayer/buffer layer with no prism
   layers, so the setup is neither wall-function nor wall-resolved. Torque (skin friction) and efficiency get a low
   confidence label.
   *Change:* "After the first ~100 iterations, read `postProcessing/yPlus` and compare with the target band before the
   production run. With snappyHexMesh and no layers, the wall-adjacent cell is `dx/2^level`: compute y+ from that size
   AND check it with the yPlus FO. For rotors, Re_c at 0.75R ~1e5 is transitional: say so."

2. **cfd-rotating-machinery, NCC sliding-mesh recipe missing (two failed attempts).** The skill names
   `createNonConformalCouples` but not the working sequence or the patch BCs. Verified sequence in OpenFOAM 13
   (`sliding/Allrun`):
   - `createBaffles` with `fields true;` and a `patchFields { #include "nonCouplePatchFields" }` block per side
     (U `movingWallSlipVelocity`, nut `calculated`, others `zeroGradient`)
   - `splitBaffles` **without `-fields`**. With `-fields` it fails: "Unknown patchField type nutkWallFunction" (the
     utility does not load the turbulence library).
   - `createNonConformalCouples -fields nonCouple1 nonCouple2`
   - The MRF-to-sliding hand-over needs the rotor wall BC changed from `MRFnoSlip` (MRF stage) to `movingWallVelocity`
     (`foamDictionary -entry boundaryField/<rotor>/type -set movingWallVelocity 0/U`).
   *Change:* add this as a verified recipe, plus a BC table: MRF rotor wall `MRFnoSlip`; sliding rotor wall
   `movingWallVelocity`; interface patches `movingWallSlipVelocity`. The skill currently suggests `rotatingWallVelocity`,
   which is not what the OF13 tutorials use.

3. **cfd-mesh-quality / CLAUDE.md gate vs NCC.** The same mesh passes `checkMesh` (max skewness 3.36) before the
   interface is split. Afterwards, checkMesh reports "Failed 1 mesh checks": 1 interface face re-evaluated as a
   *boundary* face, skewness 4.196. A strict `grep "Mesh OK"` gate stops the workflow.
   *Change:* state the policy. Skewness/non-orthogonality warnings on the NCC patches after splitting are tolerated
   when the pre-split mesh passed and the count is small; topology errors, negative volumes and wrong orientation stay
   fatal. `sliding/Allrun` implements exactly this (<= 5 skew faces).

4. **cfd-rotating-machinery, time step "~1-2 deg per step".** 1 deg/step gave **max Co 5.3-7.3**: snapped cells at
   the blade surface are 0.7-1.6 mm while the relative speed is ~40 m/s. The run stayed stable with PIMPLE
   (2 outer x 2 correctors), but the rule does not bound Co.
   *Change:* "Check max Co of the first 20 steps. The OF13 propeller tutorial runs maxCo 2. Above ~5, cut the step or
   add outer correctors and say so."

## Medium: tooling gaps (worked around, should be built into the scripts)

5. **make_snappy_case.py cannot make a rotating zone.** I wrote `mrf/add_rotating_zone.py`, which patches the generated
   dict: adds the zone STL with `cellZone`/`faceZone`/`mode inside`, a `.eMesh` feature line for the rim, inside-zone
   refinement and `allowFreeStandingZoneFaces false`.
   *Change:* add `--zone-stl rotatingZone.stl --zone-level 4` (and optional `--region-cyl` refinement cylinders) to the
   generator. The cfd-cad-import table already says "the generator does not create the zone".

6. **make_snappy_case.py centres the domain on the part bbox and computes blockage from the bbox.** A 3-blade rotor's
   bbox is not centred on the axis, so the domain was off-axis by 0.075 m (harmless here). Blockage was reported
   as 1.5 % (bbox) instead of 2.0 % (disc area).
   *Change:* `--axis-centre "x y z"` option and blockage from the disc area pi R^2 for rotors.

7. **gmsh STEP export unit.** gmsh always declares mm in the STEP it writes. A model built in metres came out 1000x
   too small after `step_to_stl.py --unit M`. The bbox check in the skill caught it.
   *Change:* one line in cfd-cad-import: "geometry generated with gmsh: model in mm, or Dilate x1000 before
   `Save "x.step"`".

8. **"Verify the zone cell count > 0 in the log"** (cfd-rotating-machinery section 3). OF13 `foamRun` prints only
   `creating MRF zone: MRF1`, not the cell count.
   *Change:* "take the count from `checkMesh` (`cell zones`) or `constant/polyMesh/cellZones`". Here: 346 551 of 621 276.

9. **`#include "functions"` inside `controlDict functions{}`.** A `FoamFile` header in the included file is parsed as a
   function object entry.
   *Change (cfd-spec-setup step 5):* included function files carry no FoamFile header, or use `#includeFunc`.

10. **OF13 log format `Time = 165s`** (unit suffix). A wait loop on `^Time = 5$` never matched.
    *Change (cfd-solve-stabilize, waiting on output):* match `^Time = <t>s`.

## Post-processing (cfd-post-arbitrary)

11. **Streamline rule vs this request.** "Never for mesh-study, pilot or test cases" conflicts with a user asking for
    streamlines from a test case. *Change:* "unless the user asks for them". The one-extraction-at-the-end rule worked well.
12. **ParaView 5.11 recipe (cost four test renders):**
    - `OpenFOAMReader` skips time 0 by default (`SkipZeroTime`).
    - Patch blocks are `/Root/boundary/<patch>` for `ExtractBlock` (region names are `patch/<patch>`).
    - The first `Render()` resets the camera: render once before placing the camera.
    - `ColorBy` rescales the LUT: set `AutomaticRescaleRangeMode = 'Never'` and the range after `ColorBy`.
    - `|` in a `Text` source splits the text into columns.
    - `ColorBy(rep, None)` crashes on an empty contour: use `rep.ColorArrayName = ['POINTS', '']`.
    - No ffmpeg: animations via PIL GIF (`post/make_gif.py`).
    *Change:* add a short pvbatch template (`render.py` here) to the skill.
13. **Frozen-rotor artefact worth stating in the skill:** outside the MRF zone, tip vortices are smeared into an
    axisymmetric ring/sheet (visible in `mrf_streamlines_iso.png`). Only the sliding mesh shows the helices.
14. **Spanwise loading check** (`post/radial_loading.py`): integrating p*Sf over the rotor patch reproduced the forces FO
    pressure thrust to 0.02 %. It's a cheap check, worth listing for turbomachinery.
15. **Stop criterion worked:** MRF forces levelled off by ~300 iterations (last-10 % std 0.015 %), so the stage was cut
    from 2000 to 1000 iterations as cfd-solve-stabilize says.

## Workspace

16. CLAUDE.md rule 2 puts cases under `cases/<name>/`. The request put this test outside that folder,
    and I followed the request. The skills also hard-coded the case path (cfd-cad-import). Decide which is canonical.
17. Multi-stage studies (`mrf/` + `sliding/` sharing one mesh) aren't described in CLAUDE.md, which assumes one case = one
    directory with `log.foamRun`. I kept an `Allrun` + `.foam` per stage and a top-level `Allrun` chaining them.

## Added after the sliding-mesh stage and the animation pass

18. **cfd-post-arbitrary: streamlines stop at a non-conformal (sliding) interface.** In the reconstructed case the NCC
    is two coincident boundary patches (nonCouple1/2), so ParaView's `StreamTracer` sees two disconnected volumes and
    every streamline ends at the rotating-zone cylinder. The first animation pass came out like this and was discarded.
    *Fix used (`post/render.py`):* `ResampleToImage` the internal mesh onto a uniform 5 mm grid around the rotor/wake,
    then trace on that. Streamlines then pass through the rotor plane and show the slipstream contraction and swirl.
    *Change:* add to the skill: "sliding-mesh / NCC cases: trace on a resampled image, not on the polyhedral mesh".
    The same applies to any multi-region or baffled mesh.
19. **cfd-rotating-machinery: harmonic check on the sliding-mesh force signal (new diagnostic).** An FFT of the thrust
    over revolutions 2-5 gives a dominant **4/rev** ripple (0.0045 N, 0.09 %). Blade-passing harmonics at 12/rev are
    10x smaller. A 3-blade rotor in a static environment can only produce total-force harmonics at multiples of N_blades,
    so 4/rev must be numerical: the rotating and stationary meshes are both Cartesian (snappy), and their overlap
    pattern at the interface repeats every 90 deg. Here it is negligible.
    *Change:* add "FFT the forces; harmonics that are not multiples of N_blades are interface/mesh artefacts; report
    their amplitude".
20. **Item 4 update:** the Co problem persisted throughout stage B (max Co 5.3 at 1 deg/step, mean 0.01). The forces were
    smooth and per-revolution means agreed to 0.04 %, so the run is usable. A 0.5 deg/step check was not run (cost).
21. **Cost data for planning (6 cores, 621k cells):** MRF 1000 iterations = 12 min; sliding 1 deg/step ≈ 6 s/step,
    i.e. 36 min per revolution; 5 revolutions ≈ 3 h; render ≈ 80 s per animation time step (iso + side views,
    including the resample). The skills give no cost guidance for sliding meshes. A "minutes per revolution" estimate
    from the first 20 steps would help plan overnight runs.
22. **Rendering is slow and serial (pvbatch, one process).** The 60-frame animation takes ~80 min. *Change:* render
    frames in parallel by splitting the time list over N pvbatch processes (add `[t0 t1]` and stride arguments to
    the template).

## Status (2026-12-10): applied to the skills in `skills/` (previous versions kept as a backup)
- Items 1-4, 7-15, 18-21: written into the SKILL.md files (cfd-rotating-machinery section 3a holds the verified recipe).
- Items 5, 6: `make_snappy_case.py` now has `--zone-stl/--zone-name/--zone-level`, `--axis-centre`, `--rotor-radius`
  and `--wake-cyl`. Re-meshing this case with them gave Mesh OK, 623,493 cells, zone 347,696 cells, max skewness 2.62.
- Item 22: `render.py anim ... t0 part nparts` + `cfd-post-arbitrary/scripts/pvbatch_parallel.sh`; `post/Allpost`
  uses 4 processes (1.45 GB each, 2.4x faster on an 8-frame test).
- Item 16: the case was moved under `cases/` (CLAUDE.md is canonical).
