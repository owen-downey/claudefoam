#!/usr/bin/env python3
"""Convert a STEP/IGES/BREP assembly to one watertight STL per part (via the gmsh CLI + OpenCASCADE).

Usage:
  step_to_stl.py INPUT.step --out DIR [--unit M] [--size-max 0.01] [--size-min 0.001]
                 [--fuse] [--curv 12] [--keep "1,3"] [--drop "4"]

  --unit      length unit the STL is written in (gmsh converts from the unit declared in the STEP).
              Default M (metres, what OpenFOAM wants). Use MM only if you will scale later.
  --size-max  max surface-triangle edge [unit]  (default: bbox diagonal/60)
  --size-min  min triangle edge, lower bound for curvature refinement (default: size-max/10)
  --curv      triangles per 2*pi of curvature (default 12; use 20+ for tight fillets)
  --fuse      boolean-union ALL volumes into ONE body (use for overlapping/touching parts that
              are one solid body to the flow). Result: part_1.stl.
  --keep/--drop  comma lists of part numbers (1-based, as in inventory.txt) to keep or discard
Writes DIR/part_<i>.stl (one solid per file), DIR/inventory.txt, DIR/convert.geo, DIR/log.gmsh.
Always check the printed bounding boxes against the real dimensions.
"""
import argparse, os, re, subprocess, sys

ap = argparse.ArgumentParser()
ap.add_argument('inp'); ap.add_argument('--out', required=True)
ap.add_argument('--unit', default='M'); ap.add_argument('--size-max', type=float)
ap.add_argument('--size-min', type=float); ap.add_argument('--curv', type=float, default=12)
ap.add_argument('--fuse', action='store_true')
ap.add_argument('--keep'); ap.add_argument('--drop')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
inp = os.path.abspath(a.inp); out = os.path.abspath(a.out)
here = os.path.dirname(os.path.abspath(__file__))

# declared unit in the file (informational)
try:
    head = open(inp, errors='ignore').read(200000)
    u = re.findall(r'LENGTH_UNIT\(\)\s*NAMED_UNIT\(\*\)\s*SI_UNIT\((\.\w+\.|\$),\.METRE\.\)', head)
    print('STEP declares length unit:', (u[0].strip('.').lower()+'metre') if u else 'unknown / not SI (check manually)')
except Exception:
    pass

def gmsh(geo, extra=()):
    r = subprocess.run(['gmsh', geo, *extra], capture_output=True, text=True)
    open(os.path.join(out, 'log.gmsh'), 'a').write(r.stdout + r.stderr)
    return r

# pass 1: inventory (volumes, bbox, mass) -> parsed from a Printf script
inv = os.path.join(out, 'inventory.geo')
open(inv, 'w').write(f'''SetFactory("OpenCASCADE");
Geometry.OCCTargetUnit = "{a.unit}";
Merge "{inp}";
v[] = Volume "*";
Printf("NVOL %g", #v[]);
For i In {{0:#v[]-1}}
  bb[] = BoundingBox Volume{{v[i]}};
  m = Mass Volume{{v[i]}};
  Printf("VOL %g %g %.9g %.9g %.9g %.9g %.9g %.9g %.9g", i+1, v[i], bb[0],bb[1],bb[2],bb[3],bb[4],bb[5], m);
EndFor
s[] = Surface "*";
Printf("NSURF %g", #s[]);
''')
r = gmsh(inv, ['-0', '-nopopup'])
txt = r.stdout + r.stderr
vols = [l.split()[1:] for l in re.findall(r'^(?:Info\s*:\s*)?(VOL .*)$', txt, re.M)]
if not vols:
    sys.exit('No volumes found. The file may contain only surfaces/shells (open) -> see SKILL.md "shell-only STEP". Log: ' + out + '/log.gmsh')
nsurf = re.findall(r'NSURF (\d+)', txt)
bb = [[float(x) for x in v[2:8]] for v in vols]
lo = [min(b[i] for b in bb) for i in range(3)]; hi = [max(b[i+3] for b in bb) for i in range(3)]
diag = sum((h-l)**2 for l, h in zip(lo, hi))**0.5
smax = a.size_max or diag/60; smin = a.size_min or smax/10
with open(os.path.join(out, 'inventory.txt'), 'w') as f:
    f.write(f'# {os.path.basename(inp)}  unit={a.unit}  total bbox {lo} .. {hi}  surfaces={nsurf[0] if nsurf else "?"}\n')
    f.write('# part  occ_tag  xmin ymin zmin xmax ymax zmax  volume\n')
    for v in vols: f.write(' '.join(v) + '\n')
print(open(os.path.join(out, 'inventory.txt')).read())

keep = {int(x) for x in a.keep.split(',')} if a.keep else None
drop = {int(x) for x in a.drop.split(',')} if a.drop else set()
sel = [int(v[0]) for v in vols if (keep is None or int(v[0]) in keep) and int(v[0]) not in drop]

# pass 2: surface mesh -> multi-solid STL (one solid per part)
geo = os.path.join(out, 'convert.geo')
body = ['SetFactory("OpenCASCADE");', f'Geometry.OCCTargetUnit = "{a.unit}";', f'Merge "{inp}";',
        'v[] = Volume "*";']
if a.fuse:
    body += ['If (#v[] > 1)', '  BooleanUnion{ Volume{v[0]}; Delete; }{ Volume{v[{1:#v[]-1}]}; Delete; }',
             'EndIf', 'v[] = Volume "*";', 'Physical Surface("part_1") = Boundary{ Volume{v[]}; };']
else:
    for i in sel:
        body.append(f'Physical Surface("part_{i}") = Boundary{{ Volume{{v[{i-1}]}}; }};')
body += [f'Mesh.MeshSizeMax = {smax};', f'Mesh.MeshSizeMin = {smin};',
         f'Mesh.MeshSizeFromCurvature = {a.curv};', 'Mesh.MeshSizeExtendFromBoundary = 0;',
         'Mesh.Algorithm = 6;', 'Mesh.StlOneSolidPerSurface = 2;', 'Mesh.Binary = 0;',
         'Mesh 2;', f'Save "{out}/all_parts.stl";']
open(geo, 'w').write('\n'.join(body) + '\n')
r = gmsh(geo, ['-0', '-nopopup'])
if not os.path.exists(f'{out}/all_parts.stl'):
    sys.exit('gmsh failed, see ' + out + '/log.gmsh\n' + (r.stdout + r.stderr)[-800:])

# split the multi-solid ASCII STL into part files
txt = open(f'{out}/all_parts.stl').read()
n = 0
for m in re.finditer(r'solid\s+(\S+)\n(.*?)endsolid[^\n]*', txt, re.S):
    nm = m.group(1)
    open(f'{out}/{nm}.stl', 'w').write(f'solid {nm}\n{m.group(2)}endsolid {nm}\n'); n += 1
os.remove(f'{out}/all_parts.stl')
print(f'wrote {n} STL file(s) to {out}  (triangle size {smin:.4g}..{smax:.4g} {a.unit})')
sys.stdout.flush()
subprocess.run([sys.executable, os.path.join(here, 'stl_inspect.py'), *sorted(
    os.path.join(out, f) for f in os.listdir(out) if f.startswith('part_') and f.endswith('.stl'))])
