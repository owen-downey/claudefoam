#!/usr/bin/env python3
"""Write system/blockMeshDict: channel with surface-mounted cube.
Usage: genMesh.py <refinement factor>. Cell counts scale with the factor;
the first-cell height at floor and cube faces stays fixed (wall functions)."""
import sys

f = float(sys.argv[1])
d = 0.003                                   # first cell at floor / cube [m]
X = [-0.3, -0.05, 0.05, 0.35, 0.9]
Y = [0.0, 0.1, 0.4]
Z = [-0.3, -0.05, 0.05, 0.3]

def n_(n): return max(2, 2*round(n*f/2))

def expansion(L, n, d0):
    """last/first cell size of a geometric series of n cells, first = d0"""
    lo, hi = 0.5, 2.0
    for _ in range(100):
        r = 0.5*(lo+hi)
        s = d0*n if abs(r-1) < 1e-9 else d0*(r**n-1)/(r-1)
        lo, hi = (r, hi) if s < L else (lo, r)
    return r**(n-1)

def two_sided(L, n):
    E = expansion(L/2, n//2, d)
    return f"((0.5 0.5 {E:.5g}) (0.5 0.5 {1/E:.5g}))"

nx = [n_(20), n_(20), n_(38), n_(22)]
gx = [f"{1/expansion(0.25, nx[0], d):.5g}", two_sided(0.1, nx[1])]
Ew = expansion(0.3, nx[2], d)
gx += [f"{Ew:.5g}", f"{expansion(0.55, nx[3], d*Ew):.5g}"]
ny = [n_(20), n_(20)]
gy = [two_sided(0.1, ny[0]), f"{expansion(0.3, ny[1], d):.5g}"]
nz = [n_(18), n_(20), n_(18)]
Es = expansion(0.25, nz[0], d)
gz = [f"{1/Es:.5g}", two_sided(0.1, nz[1]), f"{Es:.5g}"]

NX, NY, NZ = len(X), len(Y), len(Z)
def v(i, j, k): return i + NX*(j + NY*k)
verts = [f"    ({x} {y} {z})" for z in Z for y in Y for x in X]

CUBE = (1, 0, 1)
blocks, patches = [], {p: [] for p in
    ("inlet", "outlet", "floor", "cube", "top", "front", "back")}
for k in range(NZ-1):
    for j in range(NY-1):
        for i in range(NX-1):
            if (i, j, k) == CUBE: continue
            p = [v(i,j,k), v(i+1,j,k), v(i+1,j+1,k), v(i,j+1,k),
                 v(i,j,k+1), v(i+1,j,k+1), v(i+1,j+1,k+1), v(i,j+1,k+1)]
            blocks.append(f"    hex ({' '.join(map(str,p))}) ({nx[i]} {ny[j]} {nz[k]}) "
                          f"simpleGrading ({gx[i]} {gy[j]} {gz[k]})")
            faces = {(-1,0,0): (0,4,7,3), (1,0,0): (1,2,6,5),
                     (0,-1,0): (0,1,5,4), (0,1,0): (3,7,6,2),
                     (0,0,-1): (0,3,2,1), (0,0,1): (4,5,6,7)}
            for (di,dj,dk), loc in faces.items():
                a, b, c = i+di, j+dj, k+dk
                if (a, b, c) == CUBE: name = "cube"
                elif a < 0: name = "inlet"
                elif a >= NX-1: name = "outlet"
                elif b < 0: name = "floor"
                elif b >= NY-1: name = "top"
                elif c < 0: name = "back"
                elif c >= NZ-1: name = "front"
                else: continue
                patches[name].append("(" + " ".join(str(p[m]) for m in loc) + ")")

types = dict(inlet="patch", outlet="patch", floor="wall", cube="wall",
             top="symmetryPlane", front="symmetryPlane", back="symmetryPlane")
bnd = "\n".join(f"    {n}\n    {{\n        type {types[n]};\n        faces ({' '.join(fs)});\n    }}"
                for n, fs in patches.items())
with open("system/blockMeshDict", "w") as o:
    o.write("FoamFile { format ascii; class dictionary; object blockMeshDict; }\n"
            "convertToMeters 1;\nvertices\n(\n" + "\n".join(verts) + "\n);\n"
            "blocks\n(\n" + "\n".join(blocks) + "\n);\nboundary\n(\n" + bnd + "\n);\n")
