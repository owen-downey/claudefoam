#!/bin/bash
# Re-runnable CAD -> processed STL step (cfd-cad-import). Originals (*.step) are never edited.
cd "${0%/*}" || exit 1
set -e -o pipefail
S=~/.claude/skills/cfd-cad-import/scripts
rm -rf processed && mkdir -p processed
python3 -I $S/step_to_stl.py propeller.step    --out processed/prop --unit M --fuse --size-max 0.0012 --size-min 0.0003 --curv 20 > processed/log.prop 2>&1
python3 -I $S/step_to_stl.py rotatingZone.step --out processed/zone --unit M --size-max 0.006 > processed/log.zone 2>&1
cp processed/prop/part_1.stl processed/propeller.stl
cp processed/zone/part_1.stl processed/rotatingZone.stl
# watertightness gate: exit 1 if not closed
python3 -I $S/stl_inspect.py processed/propeller.stl processed/rotatingZone.stl | tee processed/inspect.txt
