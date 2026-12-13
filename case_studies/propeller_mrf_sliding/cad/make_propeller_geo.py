#!/usr/bin/env python3
"""Write gmsh/OpenCASCADE .geo scripts for the test geometry and export STEP files.

Geometry (modelled in metres, exported to STEP in millimetres (gmsh's STEP unit), workspace convention: freestream along +x, rotation axis = x through the origin):
  propeller.step     3-blade propeller, D = 0.4 m, NACA 4415 sections, constant geometric pitch P/D = 1,
                     chord 0.060 m (r <= 0.04) tapering linearly to 0.041 m at the tip, quarter-chord on
                     the y-axis (no sweep/rake), ellipsoid-capped cylindrical spinner (R 0.035, L 0.161).
  rotatingZone.step  cylinder R = 0.24, x in [-0.12, 0.12]: the rotating cellZone / sliding interface.

Rotation sense: +omega about +x (right-hand rule). A blade on +y moves towards +z. Blade sections are
built so that this rotation pushes air towards +x (thrust on the propeller towards -x).
"""
import math, os, sys

OUT = os.path.dirname(os.path.abspath(__file__))
R_TIP, R_ROOT, PITCH = 0.20, 0.02, 0.40
HUB_R, HUB_HALF, CAP = 0.035, 0.035, 0.0455
NB = 3
ZONE_R, ZONE_X = 0.24, 0.12
STATIONS = [0.02, 0.035, 0.05, 0.075, 0.10, 0.125, 0.15, 0.17, 0.185, 0.20]
NPTS = 36  # points per airfoil side


def chord(r):
    return 0.060 if r <= 0.04 else 0.060 - 0.12 * (r - 0.04)


def naca4(m, p, t, n):
    """Upper surface TE->LE then lower LE->TE (blunt TE, standard -0.1015 coefficient)."""
    xs = [0.5 * (1 - math.cos(math.pi * i / n)) for i in range(n + 1)]  # 0..1
    up, lo = [], []
    for x in xs:
        yt = 5 * t * (0.2969 * math.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)
        if x < p:
            yc, dy = m / p**2 * (2 * p * x - x**2), 2 * m / p**2 * (p - x)
        else:
            yc, dy = m / (1 - p)**2 * ((1 - 2 * p) + 2 * p * x - x**2), 2 * m / (1 - p)**2 * (p - x)
        th = math.atan(dy)
        up.append((x - yt * math.sin(th), yc + yt * math.cos(th)))
        lo.append((x + yt * math.sin(th), yc - yt * math.cos(th)))
    return up[::-1], lo  # up: TE..LE, lo: LE..TE


def section(r):
    c = chord(r)
    beta = math.atan(PITCH / (2 * math.pi * r))
    cd = (math.sin(beta), -math.cos(beta))     # chord direction (x, z), LE -> TE
    ns = (-math.cos(beta), -math.sin(beta))    # suction-side normal (towards -x, upstream)
    up, lo = naca4(0.04, 0.4, 0.15, NPTS)

    def P(s, t):
        s0 = s - 0.25                         # quarter chord on the y-axis
        return (c * (s0 * cd[0] + t * ns[0]), r, c * (s0 * cd[1] + t * ns[1]))
    upper = [P(s, t) for s, t in up]           # TE_u .. LE
    lower = [P(s, t) for s, t in lo[1:]]       # (after LE) .. TE_l
    return upper + lower                        # TE_u -> LE -> TE_l, open at the blunt TE


def write_propeller(path):
    L = ['SetFactory("OpenCASCADE");', 'Geometry.Tolerance = 1e-7;', 'Geometry.OCCFixDegenerated = 1;',
         'Geometry.OCCFixSmallEdges = 1;', 'Geometry.OCCFixSmallFaces = 1;', 'Geometry.OCCSewFaces = 1;']
    # spinner: cylinder + two ellipsoid caps
    L += [f'Cylinder(1) = {{{-HUB_HALF}, 0, 0, {2*HUB_HALF}, 0, 0, {HUB_R}}};',
          f'Sphere(2) = {{{-HUB_HALF}, 0, 0, {HUB_R}}};',
          f'Dilate {{{{{-HUB_HALF}, 0, 0}}, {{{CAP/HUB_R}, 1, 1}}}} {{ Volume{{2}}; }}',
          f'Sphere(3) = {{{HUB_HALF}, 0, 0, {HUB_R}}};',
          f'Dilate {{{{{HUB_HALF}, 0, 0}}, {{{CAP/HUB_R}, 1, 1}}}} {{ Volume{{3}}; }}']
    pt, cv, wires = 1000, 1000, []
    for r in STATIONS:
        pts = section(r)
        ids = []
        for (x, y, z) in pts:
            L.append(f'Point({pt}) = {{{x:.9g}, {y:.9g}, {z:.9g}}};'); ids.append(pt); pt += 1
        L.append(f'Spline({cv}) = {{{", ".join(map(str, ids))}}};')
        L.append(f'Line({cv+1}) = {{{ids[-1]}, {ids[0]}}};')
        L.append(f'Wire({cv}) = {{{cv}, {cv+1}}};')
        wires.append(cv); cv += 2
    L.append(f'ThruSections(10) = {{{", ".join(map(str, wires))}}};')
    for k in range(1, NB):
        L.append(f'b{k}[] = Rotate {{{{1, 0, 0}}, {{0, 0, 0}}, {k}*2*Pi/{NB}}} {{ Duplicata {{ Volume{{10}}; }} }};')
    others = ', '.join(['2', '3', '10'] + [f'b{k}[0]' for k in range(1, NB)])
    L.append(f'BooleanUnion(100) = {{ Volume{{1}}; Delete; }}{{ Volume{{{others}}}; Delete; }};')
    # gmsh writes STEP in millimetres: model in metres, scale to mm before export (real CAD is usually mm)
    L.append('Dilate {{0, 0, 0}, 1000} { Volume{100}; }')
    L.append('Save "propeller.step";')
    open(path, 'w').write('\n'.join(L) + '\n')


def write_zone(path):
    L = ['SetFactory("OpenCASCADE");',
         f'Cylinder(1) = {{{-ZONE_X}, 0, 0, {2*ZONE_X}, 0, 0, {ZONE_R}}};',
         'Dilate {{0, 0, 0}, 1000} { Volume{1}; }',
         'Save "rotatingZone.step";']
    open(path, 'w').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    write_propeller(os.path.join(OUT, 'propeller.geo'))
    write_zone(os.path.join(OUT, 'rotatingZone.geo'))
    for r in STATIONS:
        b = math.degrees(math.atan(PITCH / (2 * math.pi * r)))
        print(f'r={r:.3f}  chord={chord(r):.4f}  beta={b:5.1f} deg')
