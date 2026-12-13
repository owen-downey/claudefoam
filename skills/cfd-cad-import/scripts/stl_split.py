#!/usr/bin/env python3
"""Split an STL into separate files, one per `solid` block, or (--components) one per
disconnected piece of surface. Use on a user-supplied multi-body STL so each body can get its own
refinement level, patch name, or be dropped.

Usage: stl_split.py IN.stl OUTDIR [--components] [--prefix part_]
Output ASCII STL files OUTDIR/<prefix><n>.stl (n from 1). Prints bbox of every piece.
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stl_inspect import read_stl
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

args = [a for a in sys.argv[1:] if not a.startswith('--')]
inp, out = args[0], args[1]
prefix = sys.argv[sys.argv.index('--prefix')+1] if '--prefix' in sys.argv else 'part_'
os.makedirs(out, exist_ok=True)
pieces = []
for name, t in read_stl(inp):
    if '--components' in sys.argv:
        ext = np.ptp(t.reshape(-1, 3), axis=0).max()
        q = np.round(t.reshape(-1, 3)/(ext*1e-9)).astype(np.int64)
        _, idx = np.unique(q, axis=0, return_inverse=True); f = idx.reshape(-1, 3); nv = idx.max()+1
        g = coo_matrix((np.ones(3*len(f)), (np.r_[f[:, 0], f[:, 1], f[:, 2]], np.r_[f[:, 1], f[:, 2], f[:, 0]])), shape=(nv, nv))
        lab = connected_components(g, directed=False)[1][f[:, 0]]
        pieces += [(f'{name}#{k}', t[lab == k]) for k in np.unique(lab)]
    else:
        pieces.append((name, t))
for n, (name, t) in enumerate(pieces, 1):
    nm = f'{prefix}{n}'
    with open(f'{out}/{nm}.stl', 'w') as o:
        o.write(f'solid {nm}\n')
        for tri in t:
            nrm = np.cross(tri[1]-tri[0], tri[2]-tri[0]); nl = np.linalg.norm(nrm); nrm = nrm/nl if nl > 0 else nrm
            o.write(f' facet normal {nrm[0]:.6e} {nrm[1]:.6e} {nrm[2]:.6e}\n  outer loop\n')
            for v in tri: o.write(f'   vertex {v[0]:.9e} {v[1]:.9e} {v[2]:.9e}\n')
            o.write('  endloop\n endfacet\n')
        o.write(f'endsolid {nm}\n')
    print(f'{nm}.stl  (from "{name}")  {len(t)} tris  bbox {t.reshape(-1,3).min(0).round(5).tolist()} .. {t.reshape(-1,3).max(0).round(5).tolist()}')
