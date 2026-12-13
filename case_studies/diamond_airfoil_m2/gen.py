#!/usr/bin/env python3
"""Write all OpenFOAM dictionaries for the diamond wedge.
Usage: gen.py [mesh factor] [alpha deg] [nproc]"""
import math, sys
s     = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
alpha = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
nproc = int(sys.argv[3])   if len(sys.argv) > 3 else 6

def w(path, cls, body):
    obj = path.split('/')[-1]
    open(path, 'w').write(f"FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n\n{body}\n")

# ---- geometry (chord on the x axis, leading edge at the origin) ----
c, half, dz = 0.1, math.radians(15.0), 0.01
t  = 0.5*c*math.tan(half)               # half thickness
H  = 0.25                               # domain half height
hb = 0.004                              # near-wall block height
dy1 = 2.0e-6                            # first cell height (y+ ~ 1), same on all meshes
X    = [-0.05, 0.0, 0.05, 0.1, 0.18]    # inlet, LE, shoulder, TE, outlet
ysur = [0.0,   0.0, t,    0.0, 0.0]     # upper surface height at each station
nx   = [round(n*s) for n in (50, 110, 110, 90)]
nbl, nout = round(55*s), round(130*s)

def expansion(L, n, d1):
    """last/first cell ratio for n cells over length L with first cell d1"""
    lo, hi = 0.5, 2.0
    for _ in range(200):
        r = 0.5*(lo+hi)
        S = d1*n if abs(r-1) < 1e-12 else d1*(r**n - 1)/(r - 1)
        if S > L: hi = r
        else: lo = r
    return r**(n-1)

gbl   = expansion(hb, nbl, dy1)                  # wall grading on the body
gwake = expansion(hb, nbl, 5e-5)                 # relaxed at the outlet
gin   = 1.0                                      # uniform at the inlet
dlast = dy1*gbl
gout  = expansion(H - hb, nout, dlast)
G = [gin, gbl, gbl, gbl, gwake]                  # near-wall grading at each station

verts, index = [], {}
def v(x, y, z):
    key = (round(x, 9), round(y, 9), round(z, 9))
    if key not in index:
        index[key] = len(verts); verts.append(key)
    return index[key]
def quad(i, ylo0, ylo1, yhi0, yhi1):
    f = lambda z: [v(X[i], ylo0, z), v(X[i+1], ylo1, z), v(X[i+1], yhi1, z), v(X[i], yhi0, z)]
    return f(0) + f(dz)

xg = []
g = expansion(0.05, nx[0], 3e-4);  xg.append(f"{1/g:.6g}")
g = expansion(0.025, nx[1]//2, 2e-4); sym = f"((0.5 0.5 {g:.6g}) (0.5 0.5 {1/g:.6g}))"; xg += [sym, sym]
xg.append(f"{expansion(0.08, nx[3], 2e-4):.6g}")

blocks, patches = [], {k: [] for k in ('inlet', 'outlet', 'top', 'bottom', 'wedge', 'frontAndBack')}
def add(i, q, n, yl, yr):
    ex = " ".join([xg[i]]*4)
    blocks.append(f"    hex ({' '.join(map(str, q))}) ({nx[i]} {n} 1) edgeGrading "
                  f"({ex} {yl:.6g} {yr:.6g} {yr:.6g} {yl:.6g} 1 1 1 1)")
    patches['frontAndBack'] += [(q[0], q[3], q[2], q[1]), (q[4], q[5], q[6], q[7])]
    if i == 0: patches['inlet'].append((q[0], q[4], q[7], q[3]))
    if i == 3: patches['outlet'].append((q[1], q[2], q[6], q[5]))

for i in range(4):
    y0, y1 = ysur[i], ysur[i+1]
    qlf = quad(i, -H, -H, -y0-hb, -y1-hb)
    qlb = quad(i, -y0-hb, -y1-hb, -y0, -y1)
    qub = quad(i, y0, y1, y0+hb, y1+hb)
    quf = quad(i, y0+hb, y1+hb, H, H)
    add(i, qlf, nout, 1/gout, 1/gout)
    add(i, qlb, nbl, 1/G[i], 1/G[i+1])
    add(i, qub, nbl, G[i], G[i+1])
    add(i, quf, nout, gout, gout)
    patches['bottom'].append((qlf[0], qlf[1], qlf[5], qlf[4]))
    patches['top'].append((quf[3], quf[7], quf[6], quf[2]))
    if i in (1, 2):
        patches['wedge'].append((qub[0], qub[1], qub[5], qub[4]))
        patches['wedge'].append((qlb[3], qlb[7], qlb[6], qlb[2]))

def plist(name):
    typ = {'wedge': 'wall', 'frontAndBack': 'empty'}.get(name, 'patch')
    faces = " ".join("(" + " ".join(map(str, f)) + ")" for f in patches[name])
    return f"    {name} {{ type {typ}; faces ({faces}); }}"
w('system/blockMeshDict', 'dictionary',
  "convertToMeters 1;\nvertices\n(\n" + "\n".join(f"    ({x} {y} {z})" for x, y, z in verts) +
  "\n);\nblocks\n(\n" + "\n".join(blocks) + "\n);\nboundary\n(\n" +
  "\n".join(plist(n) for n in patches) + "\n);")

# ---- freestream ----
M, p, T, gam, W = 2.0, 101325.0, 300.0, 1.4, 28.96
R = 8314.46/W
Cp = gam*R/(gam-1)
U = M*math.sqrt(gam*R*T)
rho = p/(R*T)
mu = 1.458e-6*T**1.5/(T+110.4)
I, mutr = 0.005, 10.0
k = 1.5*(I*U)**2
om = rho*k/(mutr*mu)
a = math.radians(alpha)
Uv = f"({U*math.cos(a):.5f} {U*math.sin(a):.5f} 0)"

w('constant/physicalProperties', 'dictionary', f"""thermoType
{{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       sutherland;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}}
mixture
{{
    specie          {{ molWeight {W}; }}
    thermodynamics  {{ Cp {Cp:.4f}; hf 0; }}
    transport       {{ As 1.458e-06; Ts 110.4; }}
}}""")
w('constant/momentumTransport', 'dictionary', """simulationType RAS;
RAS
{
    model       kOmegaSST;
    turbulence  on;
}""")

# Must be set explicitly: the OpenFOAM 13 default (unityLewisEddyDiffusivity, Prt 1) applies
# alphat to grad(e), giving 1.4x too little turbulent conduction and adiabatic walls above T0
w('constant/thermophysicalTransport', 'dictionary', """RAS
{
    model       eddyDiffusivity;
    Prt         0.9;
}""")

# ---- fields ----
def field(name, cls, dims, internal, inlet, outlet, top, bottom, wall):
    w(f'0/{name}', cls, f"""dimensions      {dims};
internalField   uniform {internal};
boundaryField
{{
    inlet  {{ {inlet} }}
    outlet {{ {outlet} }}
    top    {{ {top} }}
    bottom {{ {bottom} }}
    wedge  {{ {wall} }}
    frontAndBack {{ type empty; }}
}}""")
zg = "type zeroGradient;"
fv = lambda x: f"type fixedValue; value uniform {x};"
calc = "type calculated; value uniform 0;"
low = lambda fixed: fv(fixed) if alpha > 0 else zg      # lower boundary is inflow if alpha > 0
field('U', 'volVectorField', '[0 1 -1 0 0 0 0]', Uv, fv(Uv), zg, zg, low(Uv), "type noSlip;")
field('p', 'volScalarField', '[1 -1 -2 0 0 0 0]', p, fv(p), zg, zg, low(p), zg)
field('T', 'volScalarField', '[0 0 0 1 0 0 0]', T, fv(T), zg, zg, low(T), zg)   # adiabatic wall
for name, dims, val, wall in (
        ('k', '[0 2 -2 0 0 0 0]', f"{k:.6g}", fv('1e-10')),
        ('omega', '[0 0 -1 0 0 0 0]', f"{om:.6g}", f"type omegaWallFunction; value uniform {om:.6g};")):
    io = f"type inletOutlet; inletValue uniform {val}; value uniform {val};"
    field(name, 'volScalarField', dims, val, fv(val), io, io, fv(val) if alpha > 0 else io, wall)
field('nut', 'volScalarField', '[0 2 -1 0 0 0 0]', 0, calc, calc, calc, calc,
      "type nutLowReWallFunction; value uniform 0;")
field('alphat', 'volScalarField', '[1 -1 -1 0 0 0 0]', 0, calc, calc, calc, calc,
      "type compressible::alphatWallFunction; value uniform 0;")

# ---- numerics ----
w('system/controlDict', 'dictionary', """application     foamRun;
solver          shockFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         4000;       // LTS pseudo-time: 1 per iteration
deltaT          1;
writeControl    timeStep;
writeInterval   1000;
purgeWrite      3;
writeFormat     binary;
writePrecision  10;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;""")
w('system/functions', 'dictionary', f"""wallT
{{
    type            surfaceFieldValue;
    libs            ("libfieldFunctionObjects.so");
    writeControl    timeStep;
    writeInterval   100;
    log             false;
    writeFields     false;
    select          patch;
    patch           wedge;
    operation       areaAverage;
    fields          (T);
}}

#includeFunc MachNo
#includeFunc yPlus
#includeFunc wallShearStress

forceCoeffs
{{
    type            forceCoeffs;
    libs            ("libforces.so");
    writeControl    timeStep;
    writeInterval   20;
    log             false;
    patches         (wedge);
    pRef            {p};
    rhoInf          {rho:.6f};
    magUInf         {U:.5f};
    lRef            {c};
    Aref            {c*dz};
    CofR            ({c/2} 0 0);
    dragDir         ({math.cos(a):.10f} {math.sin(a):.10f} 0);
    liftDir         ({-math.sin(a):.10f} {math.cos(a):.10f} 0);
    pitchAxis       (0 0 -1);
}}""")
w('system/fvSchemes', 'dictionary', """fluxScheme      Kurganov;
ddtSchemes      { default localEuler; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,k)      Gauss limitedLinear 1;
    div(phi,omega)  Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes     { default Gauss linear corrected; }
interpolationSchemes
{
    default             linear;
    reconstruct(rho)    upwind;
    reconstruct(U)      upwind;
    reconstruct(T)      upwind;
}
snGradSchemes   { default corrected; }
wallDist        { method meshWave; }""")
w('system/fvSolution', 'dictionary', """solvers
{
    "(rho|rhoU|rhoE).*" { solver diagonal; }
    "(U|e|k|omega).*"
    {
        solver      smoothSolver;
        smoother    symGaussSeidel;
        tolerance   1e-10;
        relTol      0.01;
    }
}
PIMPLE
{
    maxCo                   0.2;
    maxDeltaT               1e-4;
    rDeltaTSmoothingCoeff   0.1;
}""")
w('system/decomposeParDict', 'dictionary', f"numberOfSubdomains {nproc};\nmethod          scotch;")
print(f"s={s} alpha={alpha} M={M} U={U:.3f} rho={rho:.4f} Re_c={rho*U*c/mu:.3g} k={k:.4g} omega={om:.4g}")
