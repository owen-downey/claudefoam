#!/usr/bin/env python3
"""Health report for STL files (ASCII or binary, single- or multi-solid).

Usage: stl_inspect.py FILE.stl [FILE2.stl ...] [--json]

Per solid reports: triangles, bounding box, surface area, signed volume
(positive = outward normals), watertight / orientation-consistent flags,
connected components, degenerate triangles, edge-length range.
Exit status 1 if any solid is not a closed, consistently oriented surface.
"""
import sys, json, struct, re
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def read_stl(path):
    """-> list of (name, tris[n,3,3])"""
    raw = open(path, 'rb').read()
    head = raw[:5].lower()
    if head == b'solid' and b'facet' in raw[:2000].lower() or (head == b'solid' and b'endsolid' in raw[-200:].lower() and len(raw) % 50 != 4):
        txt = raw.decode('ascii', 'ignore')
        solids = []
        for m in re.finditer(r'solid\s*([^\n]*)\n(.*?)endsolid', txt, re.S | re.I):
            v = re.findall(r'vertex\s+(\S+)\s+(\S+)\s+(\S+)', m.group(2), re.I)
            a = np.array(v, dtype=float).reshape(-1, 3, 3)
            solids.append((m.group(1).strip() or path, a))
        return solids
    n = struct.unpack('<I', raw[80:84])[0]
    d = np.frombuffer(raw, dtype=np.dtype([('n', '<f4', 3), ('v', '<f4', (3, 3)), ('a', '<u2')]),
                      count=n, offset=84)
    return [(path, d['v'].astype(float))]


def analyse(name, t):
    r = {'name': name, 'triangles': int(len(t))}
    r['bbox_min'] = t.reshape(-1, 3).min(0).round(6).tolist()
    r['bbox_max'] = t.reshape(-1, 3).max(0).round(6).tolist()
    cr = np.cross(t[:, 1]-t[:, 0], t[:, 2]-t[:, 0])
    a2 = np.linalg.norm(cr, axis=1)
    r['area'] = float(a2.sum()/2)
    r['signed_volume'] = float(np.einsum('ij,ij->i', t[:, 0], np.cross(t[:, 1], t[:, 2])).sum()/6)
    ext = np.ptp(t.reshape(-1, 3), axis=0).max()
    r['degenerate_triangles'] = int((a2 < 1e-12*ext**2).sum())
    el = np.linalg.norm(np.concatenate([t[:, 1]-t[:, 0], t[:, 2]-t[:, 1], t[:, 0]-t[:, 2]]), axis=1)
    r['edge_len_min'] = float(el.min()); r['edge_len_max'] = float(el.max())
    # merge vertices on a grid much finer than the smallest edge
    tol = max(el.min()*1e-3, ext*1e-9)
    q = np.round(t.reshape(-1, 3)/tol).astype(np.int64)
    _, idx = np.unique(q, axis=0, return_inverse=True)
    f = idx.reshape(-1, 3)
    de = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])      # directed edges
    key = de[:, 0].astype(np.int64)*(idx.max()+1) + de[:, 1]
    rkey = de[:, 1].astype(np.int64)*(idx.max()+1) + de[:, 0]
    u, c = np.unique(key, return_counts=True)
    r['edges_used_more_than_once_same_direction'] = int((c > 1).sum())   # orientation clash / non-manifold
    undirected = np.minimum(key, rkey)
    _, cu = np.unique(undirected, return_counts=True)
    r['open_edges'] = int((cu == 1).sum())                              # holes / missing faces
    r['nonmanifold_edges'] = int((cu > 2).sum())
    nv = idx.max()+1
    g = coo_matrix((np.ones(len(de)), (de[:, 0], de[:, 1])), shape=(nv, nv))
    r['connected_components'] = int(connected_components(g, directed=False)[0])
    r['closed_and_consistent'] = (r['open_edges'] == 0 and r['nonmanifold_edges'] == 0
                                   and r['edges_used_more_than_once_same_direction'] == 0
                                   and r['degenerate_triangles'] == 0)
    r['normals_outward'] = r['signed_volume'] > 0
    return r


if __name__ == '__main__':
    files = [a for a in sys.argv[1:] if not a.startswith('--')]
    out, bad = [], False
    for p in files:
        for name, t in read_stl(p):
            r = analyse(name, t); r['file'] = p; out.append(r)
            bad |= not r['closed_and_consistent']
    if '--json' in sys.argv:
        print(json.dumps(out, indent=1))
    else:
        for r in out:
            sz = np.array(r['bbox_max'])-np.array(r['bbox_min'])
            print(f"{r['file']} [{r['name']}]: {r['triangles']} tris  size {sz.round(4).tolist()}  "
                  f"bbox {r['bbox_min']} .. {r['bbox_max']}")
            print(f"   area {r['area']:.5g}  volume {r['signed_volume']:.5g}"
                  f"{'' if r['normals_outward'] else '  (NEGATIVE: normals inward or open)'}  "
                  f"components {r['connected_components']}  open edges {r['open_edges']}  "
                  f"non-manifold {r['nonmanifold_edges']}  orientation clashes {r['edges_used_more_than_once_same_direction']}  "
                  f"degenerate {r['degenerate_triangles']}  edge len {r['edge_len_min']:.3g}..{r['edge_len_max']:.3g}")
            print("   ->", "OK (closed, consistent)" if r['closed_and_consistent'] else "NOT WATERTIGHT / INCONSISTENT")
    sys.exit(1 if bad else 0)
