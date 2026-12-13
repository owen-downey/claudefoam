#!/usr/bin/env python3
"""Write all OpenFOAM dictionaries for the 15 deg ramp. Usage: gen.py [mesh refinement factor]"""
import math, sys
s = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0

def w(path, cls, body):
    obj = path.split('/')[-1]
    open(path, 'w').write(f"FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n\n{body}\n")

# ---- geometry / mesh ----
L1, L2, H, th, dz = 0.2, 0.2, 0.25, math.radians(15), 0.01
hr = L2*math.tan(th)
nx, nbl, nout = round(200*s), round(30*s), round(160*s)
hbl = 0.008                       # near-wall block height
dy1 = 1.0e-4                      # first cell height, kept fixed (wall functions)

def expansion(L, n, d1):
    """last/first cell ratio giving first cell d1 over length L with n cells"""
    lo, hi = 1.0 + 1e-9, 2.0
    for _ in range(200):
        r = 0.5*(lo+hi)
        if d1*(r**n - 1)/(r - 1) > L: hi = r
        else: lo = r
    return r**(n-1)

gbl = expansion(hbl, nbl, dy1)
pts = [(-L1,0),(0,0),(L2,hr),  (-L1,hbl),(0,hbl),(L2,hr+hbl),  (-L1,H),(0,H),(L2,H)]
verts = "\n".join(f"    ({x} {y} {z})" for z in (0,dz) for x,y in pts)
def hexa(a,b,c,d): return f"({a} {b} {c} {d} {a+9} {b+9} {c+9} {d+9})"
blocks = []
for i in (0,1):
    blocks.append(f"    hex {hexa(i,i+1,i+4,i+3)} ({nx} {nbl} 1) simpleGrading (1 {gbl:.6g} 1)")
    blocks.append(f"    hex {hexa(i+3,i+4,i+7,i+6)} ({nx} {nout} 1) simpleGrading (1 1 1)")
def face(a,b): return f"({a} {b} {b+9} {a+9})"
w('system/blockMeshDict','dictionary', f"""convertToMeters 1;
vertices
(
{verts}
);
blocks
(
{chr(10).join(blocks)}
);
boundary
(
    inlet  {{ type patch; faces ({face(0,3)} {face(3,6)}); }}
    outlet {{ type patch; faces ({face(2,5)} {face(5,8)}); }}
    top    {{ type patch; faces ({face(6,7)} {face(7,8)}); }}
    wall   {{ type wall;  faces ({face(0,1)} {face(1,2)}); }}
    frontAndBack
    {{
        type empty;
        faces
        (
            (0 1 4 3) (1 2 5 4) (3 4 7 6) (4 5 8 7)
            (9 10 13 12) (10 11 14 13) (12 13 16 15) (13 14 17 16)
        );
    }}
);""")

# ---- freestream ----
M, p, T, gam, W = 2.5, 101325.0, 300.0, 1.4, 28.96
R = 8314.46/W
Cp = gam*R/(gam-1)
U = M*math.sqrt(gam*R*T)
rho = p/(R*T)
mu = 1.458e-6*T**1.5/(T+110.4)
I, mutr = 0.005, 10.0
k = 1.5*(I*U)**2
om = rho*k/(mutr*mu)

w('constant/physicalProperties','dictionary', f"""thermoType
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
w('constant/momentumTransport','dictionary', """simulationType RAS;
RAS
{
    model       kOmegaSST;
    turbulence  on;
}""")

# ---- fields ----
def field(name, cls, dims, internal, inlet, outlet, top, wall):
    w(f'0/{name}', cls, f"""dimensions      {dims};
internalField   uniform {internal};
boundaryField
{{
    inlet  {{ {inlet} }}
    outlet {{ {outlet} }}
    top    {{ {top} }}
    wall   {{ {wall} }}
    frontAndBack {{ type empty; }}
}}""")
zg = "type zeroGradient;"
fv = lambda v: f"type fixedValue; value uniform {v};"
calc = "type calculated; value uniform 0;"
Uv = f"({U:.4f} 0 0)"
field('U','volVectorField','[0 1 -1 0 0 0 0]', Uv, fv(Uv), zg, zg, "type noSlip;")
field('p','volScalarField','[1 -1 -2 0 0 0 0]', p, fv(p), zg, zg, zg)
field('T','volScalarField','[0 0 0 1 0 0 0]', T, fv(T), zg, zg, zg)
for name,dims,val,wf in (('k','[0 2 -2 0 0 0 0]',f"{k:.6g}",'kqRWallFunction'),
                         ('omega','[0 0 -1 0 0 0 0]',f"{om:.6g}",'omegaWallFunction')):
    io = f"type inletOutlet; inletValue uniform {val}; value uniform {val};"
    field(name,'volScalarField',dims,val, fv(val), io, io, f"type {wf}; value uniform {val};")
field('nut','volScalarField','[0 2 -1 0 0 0 0]',0, calc, calc, calc, "type nutkWallFunction; value uniform 0;")
field('alphat','volScalarField','[1 -1 -1 0 0 0 0]',0, calc, calc, calc, "type compressible::alphatWallFunction; value uniform 0;")

# ---- numerics ----
w('system/controlDict','dictionary', """application     foamRun;
solver          shockFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         12000;      // LTS pseudo-time: 1 per iteration
deltaT          1;
writeControl    timeStep;
writeInterval   1000;
purgeWrite      3;
writeFormat     ascii;
writePrecision  8;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;""")
w('system/functions','dictionary', """#includeFunc MachNo
#includeFunc yPlus
#includeFunc wallShearStress

rampPressure
{
    type            surfaceFieldValue;
    libs            ("libfieldFunctionObjects.so");
    writeControl    timeStep;
    writeInterval   20;
    log             false;
    writeFields     false;
    select          patch;
    patch           wall;
    operation       areaAverage;
    fields          (p);
}
probes
{
    type            probes;
    libs            ("libsampling.so");
    writeControl    timeStep;
    writeInterval   20;
    fields          (p);
    probeLocations  ((0.1 0.0269 0.005) (0.18 0.0485 0.005) (0.1 0.06 0.005));
}""")
w('system/fvSchemes','dictionary', """fluxScheme      Kurganov;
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
    reconstruct(rho)    vanLeer;
    reconstruct(U)      vanLeerV;
    reconstruct(T)      vanLeer;
}
snGradSchemes   { default corrected; }
wallDist        { method meshWave; }""")
w('system/fvSolution','dictionary', """solvers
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
    maxCo                   0.5;
    maxDeltaT               1e-4;
    rDeltaTSmoothingCoeff   0.1;
}""")
print(f"M={M} U={U:.3f} rho={rho:.4f} mu={mu:.3e} k={k:.3f} omega={om:.4g} Re/m={rho*U/mu:.3g}")
w('system/decomposeParDict','dictionary', """numberOfSubdomains 4;
method          scotch;""")
