#!/usr/bin/env python3
"""Generate the meshing files for a case whose geometry came from CAD (processed STL files).

Usage (external flow around the part, flow along +x, up = +y):
  make_snappy_case.py --case cases/NAME --dx 0.01 [--ground] [--up 3 --down 8 --lat 3 --top 4]
                      [--surf-level 2 3] [--feat-level 3] [--wake-level 2] [--layers 0]
Usage (rotor: propeller/fan/impeller with an MRF or sliding-mesh zone; axis along x through (0 0 0)):
  make_snappy_case.py --case ... --parts propeller.stl --dx 0.1 --lref 0.4 --surf-level 6 6 --feat-level 6 \
      --zone-stl rotatingZone.stl --zone-level 4 --axis-centre "0 0 0" --rotor-radius 0.2 \
      --wake-cyl "-0.25 0.9 0.28 3"
  -> cellZone + faceZone <zone-name> (mode inside, allowFreeStandingZoneFaces false), zone .eMesh features,
     refinement inside the zone, a refined wake cylinder, domain centred on the axis, blockage from pi R^2.
     Verified on case_studies/propeller_mrf_sliding (3-blade propeller): Mesh OK, 623k cells, zone 347,696 cells (hand-patched dict: 621k / 346,551).
Usage (internal flow; STL = closed fluid-domain boundary):
  make_snappy_case.py --case ... --mode internal --inside-point "x y z" --dx 0.002

Reads  CASE/imported_cad/processed/*.stl   (or --stl-dir, --parts a.stl b.stl)
Writes CASE/constant/geometry/*.stl, system/{blockMeshDict,surfaceFeaturesDict,snappyHexMeshDict}, Allmesh
Distances --up/--down/--lat/--top are in multiples of --lref (default: largest bbox extent of the parts).
Cell size at refinement level n is dx/2^n.
"""
import argparse, glob, math, os, shutil, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stl_inspect import read_stl

ap = argparse.ArgumentParser()
ap.add_argument('--case', required=True); ap.add_argument('--stl-dir'); ap.add_argument('--parts', nargs='*')
ap.add_argument('--mode', choices=['external', 'internal'], default='external')
ap.add_argument('--dx', type=float, required=True, help='background (level 0) cell size [m]')
ap.add_argument('--lref', type=float); ap.add_argument('--ground', action='store_true')
ap.add_argument('--up', type=float, default=3); ap.add_argument('--down', type=float, default=8)
ap.add_argument('--lat', type=float, default=3); ap.add_argument('--top', type=float, default=4)
ap.add_argument('--surf-level', nargs=2, type=int, default=[2, 3])
ap.add_argument('--feat-level', type=int, default=3); ap.add_argument('--wake-level', type=int, default=2)
ap.add_argument('--wake-len', type=float, default=4, help='refined wake length / lref')
ap.add_argument('--layers', type=int, default=0); ap.add_argument('--inside-point')
ap.add_argument('--max-cells', type=float, default=5e6)
# rotating machinery
ap.add_argument('--zone-stl', help='closed surface bounding the rotating region (MRF / sliding mesh); '
                'a path, or a file name in the STL dir. Not meshed as a wall: it becomes cellZone + faceZone')
ap.add_argument('--zone-name', help='cellZone/faceZone name (default: zone STL base name)')
ap.add_argument('--zone-level', type=int, help='refinement level on and inside the zone (default: surf-level min - 2)')
ap.add_argument('--axis-centre', help='"x y z" point on the rotation axis (flow along +x): centre the domain '
                'laterally on it instead of on the part bbox (an odd-bladed rotor bbox is off-axis)')
ap.add_argument('--rotor-radius', type=float, help='rotor tip radius [m]: blockage from the disc area pi R^2')
ap.add_argument('--wake-cyl', help='"x0 x1 radius level": refinement cylinder along x through the axis centre')
a = ap.parse_args()

case = os.path.abspath(os.path.expanduser(a.case))
src = a.stl_dir or os.path.join(case, 'imported_cad', 'processed')
files = [os.path.join(src, p) for p in a.parts] if a.parts else sorted(glob.glob(os.path.join(src, '*.stl')))
zone_file = None
if a.zone_stl:
    zone_file = a.zone_stl if os.path.exists(a.zone_stl) else os.path.join(src, a.zone_stl)
    if not os.path.exists(zone_file): sys.exit(f'zone STL not found: {a.zone_stl}')
    files = [f for f in files if os.path.abspath(f) != os.path.abspath(zone_file)]   # never a wall patch
    zname = a.zone_name or os.path.splitext(os.path.basename(zone_file))[0]
    zlev = a.zone_level if a.zone_level is not None else max(1, a.surf_level[0] - 2)
if not files: sys.exit(f'no STL files in {src}')
os.makedirs(f'{case}/constant/geometry', exist_ok=True); os.makedirs(f'{case}/system', exist_ok=True)
names = []
pts = []
for f in files:
    nm = os.path.splitext(os.path.basename(f))[0]; names.append(nm)
    shutil.copy(f, f'{case}/constant/geometry/{nm}.stl')
    pts += [t.reshape(-1, 3) for _, t in read_stl(f)]
P = np.vstack(pts); lo, hi = P.min(0), P.max(0); ext = hi-lo
L = a.lref or float(ext.max()); dx = a.dx
if zone_file:
    shutil.copy(zone_file, f'{case}/constant/geometry/{zname}.stl')
    Z = np.vstack([t.reshape(-1, 3) for _, t in read_stl(zone_file)])
    if not (np.all(Z.min(0) <= lo + 1e-9) and np.all(Z.max(0) >= hi - 1e-9)):
        print('WARNING: the zone surface does not enclose the rotor bbox', file=sys.stderr)
ac = np.array([float(v) for v in a.axis_centre.split()]) if a.axis_centre else None

def snap_box(l, h):  # grow upper bound so the box is a whole number of dx cells
    n = max(1, math.ceil((h-l)/dx-1e-9)); return l, l+n*dx, n

if a.mode == 'external':
    x0, x1, nx = snap_box(lo[0]-a.up*L, hi[0]+a.down*L)
    y0 = lo[1] if a.ground else lo[1]-a.lat*L
    y0, y1, ny = snap_box(y0, hi[1]+a.top*L)
    zc = 0.5*(lo[2]+hi[2]); zh = 0.5*ext[2]+a.lat*L
    if ac is not None:                     # symmetric about the rotation axis
        zc = ac[2]; zh = max(hi[2]-zc, zc-lo[2]) + a.lat*L
        if not a.ground:
            yh = max(hi[1]-ac[1], ac[1]-lo[1])
            y0 = ac[1] - yh - a.lat*L; y1 = ac[1] + yh + a.top*L
    if ac is not None and not a.ground:
        n_ = max(1, math.ceil((y1-y0)/dx-1e-9)); off = 0.5*(n_*dx-(y1-y0)); y0, y1, ny = y0-off, y0-off+n_*dx, n_
        n_ = max(1, math.ceil(2*zh/dx-1e-9)); z0, z1, nz = zc-0.5*n_*dx, zc+0.5*n_*dx, n_
    else:
        z0, z1, nz = snap_box(zc-zh, zc+zh)
    inside = (x0+0.5*a.up*L, 0.5*(y0+y1) if not a.ground else y0+0.5*(y1-y0), zc+1e-4*L+(0.37*dx if ac is not None else 0))
    blockage = (math.pi*a.rotor_radius**2 if a.rotor_radius else ext[1]*ext[2])/((y1-y0)*(z1-z0))
else:
    pad = 2*dx
    x0, x1, nx = snap_box(lo[0]-pad, hi[0]+pad); y0, y1, ny = snap_box(lo[1]-pad, hi[1]+pad)
    z0, z1, nz = snap_box(lo[2]-pad, hi[2]+pad)
    if not a.inside_point: sys.exit('--inside-point "x y z" is required for --mode internal (a point inside the FLUID)')
    inside = tuple(float(v) for v in a.inside_point.split()); blockage = float('nan')

HDR = 'FoamFile\n{{\n    format ascii;\n    class dictionary;\n    object {};\n}}\n\n'
V = [(x0,y0,z0),(x1,y0,z0),(x1,y1,z0),(x0,y1,z0),(x0,y0,z1),(x1,y0,z1),(x1,y1,z1),(x0,y1,z1)]
if a.mode == 'external':
    floor_t = 'wall' if a.ground else 'symmetryPlane'
    bnd = f'''    inlet   {{ type patch; faces ((0 4 7 3)); }}
    outlet  {{ type patch; faces ((1 2 6 5)); }}
    floor   {{ type {floor_t}; faces ((0 1 5 4)); }}
    top     {{ type symmetryPlane; faces ((3 7 6 2)); }}
    sideA   {{ type symmetryPlane; faces ((0 3 2 1)); }}
    sideB   {{ type symmetryPlane; faces ((4 5 6 7)); }}'''
else:
    bnd = '    background { type patch; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }'
open(f'{case}/system/blockMeshDict', 'w').write(HDR.format('blockMeshDict') + f'''convertToMeters 1;
vertices
(
''' + '\n'.join('    (%.9g %.9g %.9g)' % v for v in V) + f'''
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
boundary
(
{bnd}
);
''')

fnames = names + ([zname] if zone_file else [])
open(f'{case}/system/surfaceFeaturesDict', 'w').write(HDR.format('surfaceFeaturesDict') + 'surfaces\n(\n' +
    ''.join(f'    "{n}.stl"\n' for n in fnames) + ');\nincludedAngle 150;\ntrimFeatures { minElem 10; }\nwriteObj no;\n')

lv = a.surf_level
geom = ''.join(f'    {n} {{ type triSurface; file "{n}.stl"; }}\n' for n in names)
wake_lo = (lo[0]-0.1*L, lo[1] if a.ground else lo[1]-0.3*L, lo[2]-0.5*L)
wake_hi = (hi[0]+a.wake_len*L, hi[1]+0.5*L, hi[2]+0.5*L)
geom += f'    wakeBox {{ type box; min ({wake_lo[0]:.6g} {wake_lo[1]:.6g} {wake_lo[2]:.6g}); max ({wake_hi[0]:.6g} {wake_hi[1]:.6g} {wake_hi[2]:.6g}); }}\n'
feats = ''.join(f'        {{ file "{n}.eMesh"; level {a.feat_level}; }}\n' for n in names)
rsurf = ''.join(f'        {n}\n        {{\n            level ({lv[0]} {lv[1]});\n            patchInfo {{ type wall; }}\n        }}\n' for n in names)
rregs = '' if a.mode == 'internal' else f'        wakeBox {{ mode inside; level {a.wake_level}; }}\n'
if a.wake_cyl:
    wx0, wx1, wr, wl = (float(v) for v in a.wake_cyl.split())
    cy, cz = (ac[1], ac[2]) if ac is not None else (0.5*(lo[1]+hi[1]), 0.5*(lo[2]+hi[2]))
    geom += f'    nearWake {{ type cylinder; point1 ({wx0:.6g} {cy:.6g} {cz:.6g}); point2 ({wx1:.6g} {cy:.6g} {cz:.6g}); radius {wr:.6g}; }}\n'
    rregs = f'        nearWake {{ mode inside; level {int(wl)}; }}\n' + rregs
if zone_file:
    geom = f'    {zname} {{ type triSurface; file "{zname}.stl"; }}\n' + geom
    feats = f'        {{ file "{zname}.eMesh"; level {zlev}; }}\n' + feats
    rsurf = (f'        {zname}\n        {{\n            level ({zlev} {zlev});\n            cellZone {zname};\n'
             f'            faceZone {zname};\n            mode inside;\n        }}\n') + rsurf
    rregs = f'        {zname} {{ mode inside; level {zlev}; }}\n' + rregs
layers = ''.join(f'        "{n}.*" {{ nSurfaceLayers {a.layers}; }}\n' for n in names)
open(f'{case}/system/snappyHexMeshDict', 'w').write(HDR.format('snappyHexMeshDict') + f'''castellatedMesh true;
snap            true;
addLayers       {'true' if a.layers else 'false'};

geometry
{{
{geom}}};

castellatedMeshControls
{{
    maxLocalCells 2000000;
    maxGlobalCells {int(a.max_cells)};
    minRefinementCells 10;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 3;
    features
    (
{feats}    );
    refinementSurfaces
    {{
{rsurf}    }}
    resolveFeatureAngle 30;
    refinementRegions
    {{
{rregs}    }}
    insidePoint ({inside[0]:.6g} {inside[1]:.6g} {inside[2]:.6g});
    allowFreeStandingZoneFaces {'false' if zone_file else 'true'};
}}

snapControls
{{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 50;
    nRelaxIter 5;
    nFeatureSnapIter 10;
    implicitFeatureSnap false;
    explicitFeatureSnap true;
    multiRegionFeatureSnap true;
}}

addLayersControls
{{
    relativeSizes true;
    layers
    {{
{layers}    }}
    expansionRatio 1.2;
    finalLayerThickness 0.5;
    minThickness 0.1;
    nGrow 0;
    featureAngle 130;
    slipFeatureAngle 30;
    nRelaxIter 3;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedianAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 50;
}}

meshQualityControls
{{
    maxNonOrtho 65;
    maxBoundarySkewness 20;
    maxInternalSkewness 4;
    maxConcave 80;
    minFlatness 0.5;
    minVol 1e-13;
    minTetQuality 1e-15;
    minArea -1;
    minTwist 0.02;
    minDeterminant 0.001;
    minFaceWeight 0.02;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
}}

mergeTolerance 1e-6;
''')

# minimal dictionaries so the mesh utilities run; the solver setup (cfd-spec-setup) replaces/extends them
stub = {'controlDict': 'application foamRun;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\n',
        'fvSchemes': 'ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n',
        'fvSolution': 'solvers {}\n'}
for k, v in stub.items():
    if not os.path.exists(f'{case}/system/{k}'):
        open(f'{case}/system/{k}', 'w').write(HDR.format(k) + v)
open(f'{case}/Allmesh', 'w').write('''#!/bin/bash
# CAD -> mesh. Run from anywhere. Stops on the first failure; checkMesh is the gate for the solver.
cd "${0%/*}" || exit 1
source /opt/openfoam13/etc/bashrc
set -e -o pipefail
rm -rf constant/polyMesh 0.orig_tmp log.surfaceCheck log.surfaceFeatures log.blockMesh log.snappyHexMesh log.checkMesh log.checkMesh.all
for f in constant/geometry/*.stl; do surfaceCheck "$f" >> log.surfaceCheck 2>&1; done
surfaceFeatures > log.surfaceFeatures 2>&1
blockMesh        > log.blockMesh 2>&1
snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
checkMesh > log.checkMesh 2>&1                                     # the gate
grep -q "Mesh OK" log.checkMesh
checkMesh -allGeometry -allTopology > log.checkMesh.all 2>&1 || true   # informational (concave cells etc.)
''')
os.chmod(f'{case}/Allmesh', 0o755)
nbg = nx*ny*nz
print(f'parts: {names}\nLref {L:.4g} m  part bbox {lo.round(4).tolist()} .. {hi.round(4).tolist()}')
print(f'domain x[{x0:.4g},{x1:.4g}] y[{y0:.4g},{y1:.4g}] z[{z0:.4g},{z1:.4g}]  background {nx}x{ny}x{nz} = {nbg:,} cells, dx={dx}')
print(f'finest surface cell {dx/2**lv[1]:.4g} m (level {lv[1]}); insidePoint {tuple(round(v,5) for v in inside)}')
if zone_file: print(f'rotating zone "{zname}": cellZone + faceZone, level {zlev} (cell {dx/2**zlev:.4g} m); '
                    'check its cell count in log.checkMesh (cellZones)')
if a.mode == 'external' and ac is None and abs(0.5*(lo[1]+hi[1]))+abs(0.5*(lo[2]+hi[2])) > 0.05*L:
    print('NOTE: domain centred on the part bbox, which is off-axis; for a rotor pass --axis-centre')
if a.mode == 'external': print(f'blockage {100*blockage:.1f}%' + (' (disc area)' if a.rotor_radius else ' (bbox)') + ('  <-- above 5%: enlarge --lat/--top' if blockage > 0.05 else ''))
