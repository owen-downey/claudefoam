#!/usr/bin/env python3
"""Generate the 2-D planar ramjet test case (half model, symmetry plane on the centreline).

ramjet_m2_diffuser_injection: same flow path and inlet as ../ramjet_m2_step_injection, fuel injection moved UPSTREAM.
  Fuel: CH4 from a row of spray bars in the subsonic diffuser, modelled as a volumetric
  massSource band (x = XB0..XB1, y = YB0..wall; outer ~42 % of the air -> local phi ~0.85),
  65 mm upstream of the dump step. The step face is a plain wall (no step-face injection).
  Cell zone 'combustor' = blocks downstream of the dump plane (used by zoneCombustion).
Sub-cases written:
  cold_shockFluid/  Stage A (only with 'A'/'all'; the inlet is unchanged, test 1 Stage A is reused)
  reacting/         Stage B1 - multicomponentFluid cold flow (chemistry off, fuel off)

Usage: gen.py [mesh refinement factor s (default 1)]
"""
import math, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theory import res as TH

s = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
which = sys.argv[2] if len(sys.argv) > 2 else 'B'     # all | A | B
HERE = os.path.dirname(os.path.abspath(__file__))

# ------------------------------------------------------------------ geometry
H0   = 0.05                     # capture half-height [m]
th   = math.radians(10.0)       # ramp deflection
xr   = TH['x_ramp_end']         # ramp ends where reflected shock hits (shock cancellation)
hth  = TH['h_throat']           # inlet throat half-height
Lup  = 0.02                     # upstream slip-wall block
Liso = 0.05                     # isolator (constant area)
Ldif = 0.20                     # subsonic diffuser
hd   = 0.05                     # diffuser exit half-height
hc   = 0.08                     # combustor half-height (dump step = hc-hd = 30 mm)
Lc   = 0.40                     # combustor length
dz   = 0.01                     # span of the 2-D slab [m]
x2, x3 = xr + Liso, xr + Liso + Ldif
x4 = x3 + Lc

# ------------------------------------------------------------------ mesh sizes
ny   = round(70*s)              # core blocks (0..h)
ny5  = round(40*s)              # step / recirculation block
n0, n1, n2, n3, n4 = (round(v*s) for v in (20, 100, 50, 160, 200))
dy1  = 4.0e-5                   # first cell at walls (wall functions, y+ ~ 30-100), fixed on all levels

def expansion(L, n, d1):
    """last/first ratio so that first cell = d1 over length L with n cells"""
    lo, hi = 1.0 + 1e-12, 3.0
    for _ in range(300):
        r = 0.5*(lo + hi)
        if d1*(r**n - 1)/(r - 1) > L: hi = r
        else: lo = r
    return r**(n - 1)

gy  = 1.0/expansion(H0, ny, dy1)                 # fine at top (wall / shear layer)
g5  = expansion(0.5*(hc - hd), ny5//2, dy1)      # fine at both ends of step block
gx4 = expansion(Lc, n4, 1.0e-3/s)                # combustor: fine at the step

P = [(-Lup, 0), (-Lup, H0), (0, 0), (0, H0), (xr, 0), (xr, hth), (x2, 0), (x2, hth),
     (x3, 0), (x3, hd), (x4, 0), (x4, hd), (x3, hc), (x4, hc)]
N = len(P)
verts = "\n".join(f"    ({x:.8g} {y:.8g} {z})" for z in (0, dz) for x, y in P)
def hexa(a, b, c, d): return f"({a} {b} {c} {d} {a+N} {b+N} {c+N} {d+N})"
def face(a, b): return f"({a} {b} {b+N} {a+N})"
blocks = [
    f"hex {hexa(0,2,3,1)} ({n0} {ny} 1) simpleGrading (1 {gy:.6g} 1)",
    f"hex {hexa(2,4,5,3)} ({n1} {ny} 1) simpleGrading (1 {gy:.6g} 1)",
    f"hex {hexa(4,6,7,5)} ({n2} {ny} 1) simpleGrading (1 {gy:.6g} 1)",
    f"hex {hexa(6,8,9,7)} ({n3} {ny} 1) simpleGrading (1 {gy:.6g} 1)",
    f"hex {hexa(8,10,11,9)} combustor ({n4} {ny} 1) simpleGrading ({gx4:.6g} {gy:.6g} 1)",
    f"hex {hexa(9,11,13,12)} combustor ({n4} {ny5} 1) simpleGrading ({gx4:.6g} ((0.5 0.5 {g5:.6g}) (0.5 0.5 {1/g5:.6g})) 1)",
]
emptyFaces = " ".join(f"({a} {b} {c} {d}) ({a+N} {b+N} {c+N} {d+N})" for a, b, c, d in
                      ((0,2,3,1),(2,4,5,3),(4,6,7,5),(6,8,9,7),(8,10,11,9),(9,11,13,12)))
blockMeshDict = f"""convertToMeters 1;
vertices
(
{verts}
);
blocks
(
    {chr(10).join('    '+b for b in blocks).strip()}
);
boundary
(
    inlet    {{ type patch;        faces ({face(0,1)}); }}
    slipTop  {{ type patch;        faces ({face(1,3)}); }}
    wall     {{ type wall;         faces ({face(3,5)} {face(5,7)} {face(7,9)} {face(9,12)} {face(12,13)}); }}
    outlet   {{ type patch;        faces ({face(10,11)} {face(11,13)}); }}
    symmetry {{ type symmetryPlane; faces ({face(0,2)} {face(2,4)} {face(4,6)} {face(6,8)} {face(8,10)}); }}
    frontAndBack {{ type empty; faces ({emptyFaces}); }}
);
"""

# ------------------------------------------------------------------ flow conditions
fs   = TH['freestream']
M0, Tinf, pinf, Uinf, rhoinf = fs['M'], fs['T'], fs['p'], fs['U'], fs['rho']
T0   = fs['T0']
pBack = 500.0e3                 # combustor exit static pressure (from design1d.py)
# Hot back pressure (reacting stages): re-matched after the upstream-injection run at 500 kPa unstarted the inlet
# (reacting_ifc_pb500_unstart). From that run: full burning needs ~6 % more exit p0 than the started state gave
# at 500 kPa. 440 kPa (reacting_ifc_pb440_marginal) still drove the shock to the isolator exit. Loss chain
# (isolator 0.955 x diffuser ~0.95 x dump/mixing ~0.91 x Rayleigh heating ~0.85) + exit mass-flow matching
# (T0 ~1380 K, M_exit ~0.7) -> ~370 kPa for a mid-diffuser terminal shock.
pBack_hot = 370.0e3
YO2, YN2 = 0.233, 0.767         # air (argon lumped into N2)
mdot_air = rhoinf*Uinf*H0*dz    # captured air [kg/s] through this slab
FAst = 16.043/(2*(31.999/YO2))  # stoich fuel/air mass ratio CH4-air: 1 CH4 : 2 O2
phi  = 0.35
mdot_f = phi*FAst*mdot_air      # fuel mass flow [kg/s] through this slab
mu   = 1.458e-6*Tinf**1.5/(Tinf + 110.4)
I, mutr = 0.005, 10.0
kin  = 1.5*(I*Uinf)**2
omin = rhoinf*kin/(mutr*mu)
# spray-bar injector band (massSource): sized from the test-1 cold B1 mass-flux profile at x = 0.285:
# air above y = 0.022 m is 41.7 % of the flow -> local phi in the fuelled stream tube ~0.84
XB0, XB1, YB0 = 0.280, 0.290, 0.022
kf, omf = 0.0, 1.0                # (unused: no fuel patch in test 2)
# 1-D subsonic state downstream of the initial terminal shock (start-up field)
init_sub = dict(p=480e3, U=100.0, T=530.0)
t_fuel0, t_fuel1 = 15000, 17000   # fuel ramp (LTS iterations): starts together with ignition + chemistry

design = dict(H0=H0, theta_deg=10, xr=xr, hth=hth, x_isolator_end=x2, x_diffuser_end=x3, x_outlet=x4,
              hd=hd, hc=hc, step=hc-hd, dz=dz, pBack=pBack, pBack_hot=pBack_hot, phi=phi, FAst=FAst,
              mdot_air=mdot_air, mdot_fuel=mdot_f, YO2=YO2, YN2=YN2, k_in=kin, omega_in=omin,
              dy1=dy1, refinement=s, t_fuel_on=[t_fuel0, t_fuel1],
              injector=dict(type='massSource band (spray-bar row)', x=[XB0, XB1], y=[YB0, 'wall'],
                            dist_upstream_of_step=x3 - 0.5*(XB0 + XB1), T_fuel=300.0),
              cells=(n0+n1+n2+n3+n4)*ny + n4*ny5)

# ------------------------------------------------------------------ writers
def w(path, cls, body, obj=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    obj = obj or os.path.basename(path)
    open(path, 'w').write(f"FoamFile\n{{\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n\n{body}\n")

def field(case, name, cls, dims, internal, bc, src=None):
    bc = {p: v for p, v in bc.items() if p != 'fuel'}      # test 2: no fuel patch
    patches = "\n".join(f"    {p:<12} {{ {v} }}" for p, v in bc.items())
    sources = f"\nsources\n{{\n    fuelBars {{ {src} }}\n}}" if src else ""
    w(f"{case}/0/{name}", cls, f"""dimensions      {dims};
internalField   uniform {internal};
boundaryField
{{
{patches}
    symmetry     {{ type symmetryPlane; }}
    frontAndBack {{ type empty; }}
}}{sources}""")

ufv = lambda v: f"type uniformFixedValue; uniformValue {v};"   # field value of the injected fuel

zg   = "type zeroGradient;"
fv   = lambda v: f"type fixedValue; value uniform {v};"
io   = lambda v: f"type inletOutlet; inletValue uniform {v}; value uniform {v};"
calc = "type calculated; value uniform 0;"
Uv   = f"({Uinf:.4f} 0 0)"

def common_fields(case, reacting):
    # velocity: fuel face = zero velocity (shockFluid / fuel-off), mass-flow ramp in reacting case
    if reacting:
        Ufuel = (f"type flowRateInletVelocity; massFlowRate table (({0} 0) ({t_fuel0} 0) ({t_fuel1} {mdot_f:.6g}) "
                 f"(1e9 {mdot_f:.6g})); rhoInlet 3.0; value uniform (0 0 0);")
    else:
        Ufuel = "type fixedValue; value uniform (0 0 0);"
    field(case, 'U', 'volVectorField', '[0 1 -1 0 0 0 0]', Uv, dict(
        inlet=fv(Uv), slipTop="type slip;", wall="type noSlip;", fuel=Ufuel,
        outlet="type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);"),
        src=ufv("(0 0 0)") if reacting else None)   # injected normal to the flow: no x-momentum
    field(case, 'p', 'volScalarField', '[1 -1 -2 0 0 0 0]', pinf, dict(
        inlet=fv(pinf), slipTop=zg, wall=zg, fuel=zg, outlet=fv(pBack)))
    field(case, 'T', 'volScalarField', '[0 0 0 1 0 0 0]', Tinf, dict(
        inlet=fv(Tinf), slipTop=zg, wall=zg, fuel=(io(300) if reacting else zg), outlet=io(T0)),
        src=ufv(300) if reacting else None)
    for name, dims, val, wf, vf in (('k', '[0 2 -2 0 0 0 0]', f"{kin:.6g}", 'kqRWallFunction', kf),
                                    ('omega', '[0 0 -1 0 0 0 0]', f"{omin:.6g}", 'omegaWallFunction', omf)):
        field(case, name, 'volScalarField', dims, val, dict(
            inlet=fv(val), slipTop=zg, wall=f"type {wf}; value uniform {val};",
            fuel=zg, outlet=io(val)), src="type internal;" if reacting else None)
    field(case, 'nut', 'volScalarField', '[0 2 -1 0 0 0 0]', 0, dict(
        inlet=calc, slipTop=calc, wall="type nutkWallFunction; value uniform 0;", fuel=calc, outlet=calc))
    field(case, 'alphat', 'volScalarField', '[1 -1 -1 0 0 0 0]', 0, dict(
        inlet=calc, slipTop=calc, wall="type compressible::alphatWallFunction; Prt 0.9; value uniform 0;",
        fuel=calc, outlet=calc))

def species(case):
    for sp, air, fuel in (('O2', YO2, 0), ('N2', YN2, 0), ('CH4', 0, 1), ('H2O', 0, 0), ('CO2', 0, 0)):
        field(case, sp, 'volScalarField', '[0 0 0 0 0 0 0]', air, dict(
            inlet=fv(air), slipTop=zg, wall=zg, fuel=io(fuel), outlet=io(air)), src=ufv(fuel))
    field(case, 'Ydefault', 'volScalarField', '[0 0 0 0 0 0 0]', 0, dict(
        inlet=fv(0), slipTop=zg, wall=zg, fuel=io(0), outlet=io(0)), src=ufv(0))

def setFieldsDict(case, reacting):
    w(f"{case}/system/setFieldsDict", 'dictionary', f"""// Start-up: subsonic 1-D state downstream of the isolator exit (initial terminal shock
// at the diffuser entrance; it then moves to its equilibrium position). Upstream: freestream.
defaultValues
{{
    U   {Uv};
    p   {pinf};
    T   {Tinf};
}}
zones
{{
    subsonic
    {{
        type box;
        box  ({x2:.6g} -1 -1) (10 1 1);
        values
        {{
            U   ({init_sub['U']} 0 0);
            p   {init_sub['p']};
            T   {init_sub['T']};
        }}
    }}
}}""")

def functions(solver_reacting):
    fo = f"""functions
{{
    #includeFunc MachNo
    """
    # plane-averaged monitors (every 50 iterations)
    mon = f"""
    mdot_inlet
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        writeFields     false;
        select          patch;
        patch           inlet;
        operation       sum;
        fields          (phi);
    }}
    mdot_outlet
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        writeFields     false;
        select          patch;
        patch           outlet;
        operation       sum;
        fields          (phi);
    }}
    fieldMax
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        writeControl    timeStep;
        writeInterval   50;
        log             false;
        writeFields     false;
        cellZone        all;
        operation       max;
        fields          (T p);
    }}
    fieldMin
    {{
        $fieldMax;
        operation       min;
    }}
"""
    return fo + mon + "}\n"

def controlDict(case, solver, endTime, writeInterval):
    w(f"{case}/system/controlDict", 'dictionary', f"""solver          {solver};
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {endTime};
deltaT          1;
writeControl    timeStep;
writeInterval   {writeInterval};
purgeWrite      4;
writeFormat     binary;
writePrecision  8;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
{functions(solver != 'shockFluid')}""")

def decompose(case, n=6):
    w(f"{case}/system/decomposeParDict", 'dictionary', f"numberOfSubdomains {n};\nmethod scotch;")

def momentum_transport(case):
    w(f"{case}/constant/momentumTransport", 'dictionary', "simulationType RAS;\nRAS\n{\n    model kOmegaSST;\n    turbulence on;\n}")

if which in ('all', 'A'):
    # =================================================================== Stage A: shockFluid
    A = os.path.join(HERE, 'cold_shockFluid')
    w(f"{A}/system/blockMeshDict", 'dictionary', blockMeshDict)
    gam, Wair = 1.4, 28.96
    Rair = 8314.46/Wair
    w(f"{A}/constant/physicalProperties", 'dictionary', f"""thermoType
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
        specie          {{ molWeight {Wair}; }}
        thermodynamics  {{ Cp {gam*Rair/(gam-1):.4f}; hf 0; }}
        transport       {{ As 1.458e-06; Ts 110.4; }}
    }}""")
    momentum_transport(A)
    w(f"{A}/constant/thermophysicalTransport", 'dictionary', "RAS\n{\n    model eddyDiffusivity;\n    Prt 0.9;\n}")
    common_fields(A, False)
    setFieldsDict(A, False)
    controlDict(A, 'shockFluid', 12000, 1000)
    decompose(A)
    w(f"{A}/system/fvSchemes", 'dictionary', """fluxScheme      Kurganov;
    ddtSchemes      { default localEuler; }
    gradSchemes     { default Gauss linear; }
    divSchemes
    {
        default         none;
        div(phi,k)      Gauss limitedLinear 1;
        div(phi,omega)  Gauss limitedLinear 1;
        div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    }
    laplacianSchemes { default Gauss linear corrected; }
    interpolationSchemes
    {
        default         linear;
        reconstruct(rho) upwind;
        reconstruct(U)  upwind;
        reconstruct(T)  upwind;
    }
    snGradSchemes   { default corrected; }
    wallDist        { method meshWave; }""")
    w(f"{A}/system/fvSolution", 'dictionary', """solvers
    {
        "(rho|rhoU|rhoE).*" { solver diagonal; }
        "(U|e|k|omega).*"
        {
            solver          smoothSolver;
            smoother        symGaussSeidel;
            tolerance       1e-10;
            relTol          0.01;
        }
    }
    PIMPLE
    {
        maxCo           0.2;
        maxDeltaT       1e-4;
        rDeltaTSmoothingCoeff 0.1;
    }""")

if which in ('all', 'B'):
    # =================================================================== Stage B/C: multicomponentFluid
    B = os.path.join(HERE, 'reacting')
    w(f"{B}/system/blockMeshDict", 'dictionary', blockMeshDict)
    # Thermo: JANAF + Sutherland for O2 H2O CH4 CO2 N2, copied from the OpenFOAM 13 tutorial
    # multiRegion/CHT/reverseBurner/constant/gas/physicalProperties (same species as the mechanism).
    rb = open('/opt/openfoam13/tutorials/multiRegion/CHT/reverseBurner/constant/gas/physicalProperties').read()
    rb = rb[rb.index('species'):rb.rindex('// ****')]
    w(f"{B}/constant/physicalProperties", 'dictionary', f"""// hePsiThermo: psi-based thermo needed for the transonic pressure formulation
    thermoType
    {{
        type            hePsiThermo;
        mixture         multicomponentMixture;
        transport       sutherland;
        thermo          janaf;
        equationOfState perfectGas;
        specie          specie;
        energy          sensibleEnthalpy;
    }}

    defaultSpecie N2;

    // species + JANAF/Sutherland data from tutorials/multiRegion/CHT/reverseBurner (OpenFOAM 13)
    {rb}""")
    # Westbrook & Dryer (1981) one-step CH4, set 3 -- copied verbatim from the OpenFOAM 13 tutorial
    rx = open('/opt/openfoam13/tutorials/multiRegion/CHT/reverseBurner/constant/gas/reactions').read()
    rx = rx[rx.index('-----'):]
    open(f"{B}/constant/reactions", 'w').write(
        "FoamFile\n{\n    format ascii;\n    class dictionary;\n    object reactions;\n}\n/*" + rx)
    w(f"{B}/constant/chemistryProperties", 'dictionary', """chemistryType
    {
        solver          EulerImplicit;
        }
        EulerImplicitCoeffs   // as tutorials/multiRegion/CHT/reverseBurner (ships this mechanism); seulex stalled on the ignition kernel
        {
            cTauChem        1;
    }
    chemistry       off;              // switched on in Allrun stage C
    initialChemicalTimeStep 1e-07;
    odeCoeffs
    {
        solver          seulex;
        absTol          1e-8;
        relTol          1e-1;
    }
    #include "reactions\"""")
    w(f"{B}/constant/combustionProperties", 'dictionary', """combustionModel EDC;
    EDCCoeffs
    {
        version v2005;
    }""")
    momentum_transport(B)
    w(f"{B}/constant/thermophysicalTransport", 'dictionary', """RAS
    {
        model           nonUnityLewisEddyDiffusivity;
        Prt             0.9;
        Sct             0.7;
    }""")
    # Fuel: spray-bar row in the diffuser = volumetric CH4 mass source, ramped in with the reacting stage
    w(f"{B}/constant/fvModels", 'dictionary', f"""fuelBars
{{
    type            massSource;
    cellZone
    {{
        type        box;
        box         ({XB0:.6g} {YB0:.6g} -1) ({XB1:.6g} 1 1);
    }}
    massFlowRate    table ((0 0) ({t_fuel0} 0) ({t_fuel1} {mdot_f:.6g}) (1e9 {mdot_f:.6g}));  // kg/s per {dz} m slab
}}""")
    common_fields(B, True)
    species(B)
    setFieldsDict(B, True)
    controlDict(B, 'multicomponentFluid', 6000, 500)
    decompose(B)
    w(f"{B}/system/fvSchemes", 'dictionary', """ddtSchemes      { default localEuler; }
    gradSchemes     { default Gauss linear; }
    divSchemes
    {
        default         none;
        div(phi,U)      Gauss upwind;
        div(phi,Yi_h)   Gauss upwind;
        div(phi,K)      Gauss upwind;
        div(phid,p)     Gauss upwind;
        div(phi,k)      Gauss upwind;
        div(phi,omega)  Gauss upwind;
        div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    }
    laplacianSchemes { default Gauss linear corrected; }
    interpolationSchemes { default linear; }
    snGradSchemes   { default corrected; }
    wallDist        { method meshWave; }""")
    w(f"{B}/system/fvSolution", 'dictionary', """solvers
    {
        "rho.*"     { solver diagonal; }
        "p.*"
        {
            solver          GAMG;
            smoother        GaussSeidel;
            tolerance       1e-8;
            relTol          0.01;
        }
        "(U|h|k|omega|Yi).*"
        {
            solver          PBiCGStab;
            preconditioner  DILU;
            tolerance       1e-8;
            relTol          0.1;
        }
    }
    PIMPLE
    {
        momentumPredictor   yes;
        transonic           yes;
        nOuterCorrectors    1;
        nCorrectors         2;
        nNonOrthogonalCorrectors 0;

        maxCo               0.5;
        maxDeltaT           1e-4;
        alphaTemp           0.05;
        rDeltaTSmoothingCoeff 0.1;
        rDeltaTDampingCoeff 0.5;
    }
    relaxationFactors
    {
        equations { ".*" 1; }
    }""")

json.dump(design, open(os.path.join(HERE, 'design.json'), 'w'), indent=2)
print(json.dumps(design, indent=2))
