#!/usr/bin/env python3
"""Add the rotating cellZone/faceZone to the snappyHexMeshDict written by make_snappy_case.py.

make_snappy_case.py (cfd-cad-import) has no option for a rotating zone, so this script patches its output
reproducibly (run after the generator, before Allmesh). Idempotent: refuses to patch twice.
  - geometry: rotatingZone.stl (closed cylinder R=0.24, x in [-0.12,0.12]) and a near-wake cylinder
  - refinementSurfaces: rotatingZone level (4 4) with cellZone/faceZone rotatingZone, mode inside
  - refinementRegions: inside rotatingZone level 4, near-wake cylinder level 3
  - features: rotatingZone.eMesh level 4 (sharp cylinder rims for the sliding interface)
  - allowFreeStandingZoneFaces false (closed zone, as in the propeller tutorial)
"""
import os, re, shutil, sys

case = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else '.')
d = f'{case}/system/snappyHexMeshDict'
s = open(d).read()
if 'rotatingZone' in s:
    sys.exit('snappyHexMeshDict already has rotatingZone: re-run make_snappy_case.py first')
shutil.copy(f'{case}/imported_cad/processed/rotatingZone.stl', f'{case}/constant/geometry/rotatingZone.stl')

s = s.replace('geometry\n{\n', '''geometry
{
    rotatingZone { type triSurface; file "rotatingZone.stl"; }
    nearWake { type cylinder; point1 (-0.25 0 0); point2 (0.9 0 0); radius 0.28; }
''', 1)
s = s.replace('    features\n    (\n', '''    features
    (
        { file "rotatingZone.eMesh"; level 4; }
''', 1)
s = s.replace('    refinementSurfaces\n    {\n', '''    refinementSurfaces
    {
        rotatingZone
        {
            level (4 4);
            cellZone rotatingZone;
            faceZone rotatingZone;
            mode inside;
        }
''', 1)
s = s.replace('    refinementRegions\n    {\n', '''    refinementRegions
    {
        rotatingZone { mode inside; level 4; }
        nearWake { mode inside; level 3; }
''', 1)
s = s.replace('allowFreeStandingZoneFaces true;', 'allowFreeStandingZoneFaces false;')
open(d, 'w').write(s)

f = f'{case}/system/surfaceFeaturesDict'
t = open(f).read()
if 'rotatingZone' not in t:
    t = t.replace('surfaces\n(\n', 'surfaces\n(\n    "rotatingZone.stl"\n', 1)
    open(f, 'w').write(t)
print('patched', d, 'and', f)
