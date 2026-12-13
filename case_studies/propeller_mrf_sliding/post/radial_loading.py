#!/usr/bin/env pvpython
"""Spanwise thrust loading dT/dr (pressure part) from the propeller patch of a reconstructed case.
  pvpython radial_loading.py <case_dir> <out.json>
Face force = p*rho*Sf (OpenFOAM boundary normals point out of the fluid, i.e. into the blade).
Thrust T = -Fx. The total is compared by postprocess.py with the forces function object (pressure part).
Viscous part is not included here (wallShearStress not written): stated in the README."""
import json, sys
import numpy as np
from paraview.simple import *
from paraview import servermanager as sm
from vtk.numpy_interface import dataset_adapter as dsa

case, outp = sys.argv[1], sys.argv[2]
import glob, os
rdr = OpenFOAMReader(FileName=glob.glob(os.path.join(case, '*.foam'))[0])
rdr.MeshRegions = ['patch/propeller']; rdr.CellArrays = ['p']
rdr.UpdatePipelineInformation(); t = rdr.TimestepValues[-1] if rdr.TimestepValues else 0
m = MergeBlocks(Input=rdr)
n = GenerateSurfaceNormals(Input=ExtractSurface(Input=m)); n.ComputeCellNormals = 1; n.Splitting = 0
n.FlipNormals = 0; n.Consistency = 0
cs = CellSize(Input=n); cs.ComputeArea = 1
cc = CellCenters(Input=cs); cc.VertexCells = 1
cc.UpdatePipeline(t)
d = dsa.WrapDataObject(sm.Fetch(cc))
xyz = np.array(d.Points); p = np.array(d.PointData['p']); A = np.array(d.PointData['Area'])
N = np.array(d.PointData['Normals'])
# orient normals into the body: body centroid is the axis; for blade faces use sign check against a
# reference computed from the closed surface (sum of outward normals*area*x must equal +volume)
vol = np.sum(xyz[:, 0] * N[:, 0] * A)
sgn = 1.0 if vol < 0 else -1.0       # want normals pointing INTO the body (out of fluid) -> negative volume
Sf = sgn * N * A[:, None]
F = 1.2 * p[:, None] * Sf
r = np.hypot(xyz[:, 1], xyz[:, 2])
edges = np.linspace(0.035, 0.20, 23)
dTdr = []
for a, b in zip(edges[:-1], edges[1:]):
    s = (r >= a) & (r < b)
    dTdr.append(float(-F[s, 0].sum() / (b - a)))
res = dict(time=float(t), r=(0.5 * (edges[1:] + edges[:-1])).tolist(), dTdr_pressure=dTdr,
           T_pressure_total=float(-F[:, 0].sum()), T_pressure_hub=float(-F[r < 0.035, 0].sum()),
           body_volume_check=float(abs(vol)))
json.dump(res, open(outp, 'w'), indent=1)
print('T_pressure_total', res['T_pressure_total'], 'hub part', res['T_pressure_hub'], 'volume', res['body_volume_check'])
