#!/usr/bin/env python3
"""Post-processing for ramjet_m2_diffuser_injection (fuel spray bars upstream in the diffuser).

  postprocess.py quick  <case_dir> [time]   -> one-line status (shock position, recovery, mass balance)
  postprocess.py final                      -> all plots + metrics into results/

Reads foamToVTK output (cell data). The mesh is block-structured with vertical cell
columns, so cross-section (x-station) averages are column sums of cell values:
  mass flux  dm = rho*Ux*dy*dz
  p0 (mass-averaged), T0, Mach, species fluxes per column.
Total pressure is isentropic, p0 = p*(1+(g-1)/2 Ma^2)^(g/(g-1)), with the LOCAL gamma
from a^2 = g R T (a = |U|/Ma, R from the local species) -- not OpenFOAM's
totalPressureCompressible (which is p + rho|U|^2/2).
"""
import glob, json, math, os, re, subprocess, sys
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from theory import res as TH, oblique, normal, p0p, T0T
D = json.load(open(os.path.join(HERE, 'design.json')))
FS = TH['freestream']
RU = 8314.46
W = dict(O2=31.9988, H2O=18.0153, CH4=16.0428, CO2=44.01, N2=28.0134)
SP = list(W)

# ------------------------------------------------------------------ IO
def vtk_file(case, time=None):
    fs = glob.glob(os.path.join(case, 'VTK', '*.vtk'))
    if time is not None:
        fs = [f for f in fs if re.search(rf'_{time}\.vtk$', f)]
    if not fs:
        raise FileNotFoundError(f'no VTK in {case} for time {time}')
    return max(fs, key=lambda f: int(re.search(r'_(\d+)\.vtk$', f)[1]))

def to_vtk(case, time):
    """run foamToVTK for one time if not yet done"""
    try:
        return vtk_file(case, time)
    except FileNotFoundError:
        subprocess.run(f'. /opt/openfoam13/etc/bashrc && foamToVTK -time {time} -noFaceZones -noPointValues '
                       f'> log.foamToVTK.{time} 2>&1', shell=True, cwd=case, check=True, executable='/bin/bash')
        return vtk_file(case, time)

def load(case, time=None, path=None, mean=False):
    f = path or (vtk_file(case, time) if time is None else to_vtk(case, time))
    r = vtk.vtkUnstructuredGridReader(); r.SetFileName(f); r.ReadAllScalarsOn(); r.ReadAllVectorsOn(); r.Update()
    g = r.GetOutput()
    cd = g.GetCellData()
    F = {cd.GetArrayName(i): v2n(cd.GetArray(i)).copy() for i in range(cd.GetNumberOfArrays())}
    rms = {}
    if mean:   # iteration-averaged fields from fieldAverage: XMean -> X, keep rms of p and T
        for k in [k for k in F if k.endswith('Mean') and not k.endswith('Prime2Mean')]:
            F[k[:-4]] = F[k]
        for k in ('p', 'T'):
            if k + 'Prime2Mean' in F: rms[k] = np.sqrt(np.maximum(F[k + 'Prime2Mean'], 0))
    cc = vtk.vtkCellCenters(); cc.SetInputData(g); cc.Update()
    xyz = v2n(cc.GetOutput().GetPoints().GetData())
    cs = vtk.vtkCellSizeFilter(); cs.SetInputData(g); cs.ComputeVolumeOn(); cs.Update()
    vol = v2n(cs.GetOutput().GetCellData().GetArray('Volume'))
    nc = g.GetNumberOfCells()
    dx = np.empty(nc)
    for i in range(nc):
        b = g.GetCell(i).GetBounds(); dx[i] = b[1] - b[0]
    d = dict(x=xyz[:, 0], y=xyz[:, 1], vol=vol, dx=dx, dy=vol/(dx*D['dz']), grid=g, file=f,
             time=int(re.search(r'_(\d+)\.vtk$', f)[1]))
    d['p'], d['T'] = F['p'], F['T']
    d['U'] = F['U']; d['Ux'] = F['U'][:, 0]; d['Umag'] = np.linalg.norm(F['U'], axis=1)
    Y = {s: F[s] for s in SP if s in F}
    if Y:
        d['Y'] = Y
        d['R'] = RU*sum(Y[s]/W[s] for s in Y)
    else:
        d['R'] = np.full_like(d['p'], RU/28.96)
    d['rho'] = d['p']/(d['R']*d['T'])
    d['Ma'] = F['Ma'] if 'Ma' in F else None
    a = d['Umag']/np.maximum(d['Ma'], 1e-12)
    g_loc = a**2/(d['R']*d['T'])
    g_loc[d['Ma'] < 1e-3] = 1.4
    d['gamma'] = np.clip(g_loc, 1.1, 1.45)
    gm = d['gamma']
    d['p0'] = d['p']*(1 + 0.5*(gm - 1)*d['Ma']**2)**(gm/(gm - 1))
    d['T0'] = d['T']*(1 + 0.5*(gm - 1)*d['Ma']**2)
    d['rhoGrad'] = None
    d['mean'], d['rms'] = mean, rms
    return d

def columns(d):
    """group cells into vertical columns; returns sorted x and list of index arrays (bottom->top)"""
    key = np.round(d['x'], 7)
    xs, inv = np.unique(key, return_inverse=True)
    cols = [[] for _ in xs]
    for i, k in enumerate(inv):
        cols[k].append(i)
    cols = [np.array(c)[np.argsort(d['y'][c])] for c in cols]
    return xs, cols

def stations(d):
    """cross-section averages at every column"""
    xs, cols = columns(d)
    out = {k: np.zeros(len(xs)) for k in ('mdot', 'p0m', 'T0m', 'pA', 'Mam', 'Ma_cl', 'p_cl', 'p_wall', 'h', 'Tm')}
    sp_flux = {s: np.zeros(len(xs)) for s in d.get('Y', {})}
    for j, c in enumerate(cols):
        dm = d['rho'][c]*d['Ux'][c]*d['dy'][c]*D['dz']
        m = dm.sum()
        out['mdot'][j] = m
        out['p0m'][j] = (d['p0'][c]*dm).sum()/m
        out['T0m'][j] = (d['T0'][c]*dm).sum()/m
        out['Tm'][j] = (d['T'][c]*dm).sum()/m
        out['Mam'][j] = (d['Ma'][c]*dm).sum()/m
        out['pA'][j] = (d['p'][c]*d['dy'][c]).sum()/d['dy'][c].sum()
        out['Ma_cl'][j] = d['Ma'][c[0]]; out['p_cl'][j] = d['p'][c[0]]
        out['p_wall'][j] = d['p'][c[-1]]
        out['h'][j] = d['dy'][c].sum()
        for s in sp_flux:
            sp_flux[s][j] = (d['Y'][s][c]*dm).sum()
    out['x'] = xs
    out['spflux'] = sp_flux
    return out

def terminal_shock(st):
    """terminal shock system: start = first x downstream of the ramp end where the centreline
    pressure rises >15 % above the isolator plateau; end = first x where the mass-averaged
    Mach number falls below 1 (flow subsonic on average). Returns the end (used as 'shock position')."""
    x, Mm = st['x'], st['Mam']
    j0 = np.searchsorted(x, D['xr'] + 0.005)
    for j in range(j0 + 1, len(x)):
        if Mm[j-1] >= 1 > Mm[j]:
            return x[j-1] + (1 - Mm[j-1])*(x[j] - x[j-1])/(Mm[j] - Mm[j-1])
    return None

def shock_train_start(st):
    x, p = st['x'], st['p_cl']
    j0 = np.searchsorted(x, D['xr'] + 0.005); j1 = np.searchsorted(x, D['xr'] + 0.025)
    plateau = np.median(p[j0:j1])
    for j in range(j1, len(x)):
        if p[j] > 1.15*plateau:
            return float(x[j])
    return None

def at(st, key, x0):
    return float(np.interp(x0, st['x'], st[key]))

def summary(d, st):
    p0inf = FS['p0']
    xs = terminal_shock(st)
    s = dict(time=d['time'],
             mdot_inlet=float(st['mdot'][0]), mdot_outlet=float(st['mdot'][-1]),
             x_terminal_shock=xs, x_shock_train_start=shock_train_start(st),
             shock_frac_of_diffuser=(None if xs is None else (xs - D['x_isolator_end'])/(D['x_diffuser_end'] - D['x_isolator_end'])),
             rec_isolator_end=at(st, 'p0m', D['x_isolator_end'])/p0inf,
             rec_diffuser_exit=at(st, 'p0m', D['x_diffuser_end'] - 0.002)/p0inf,
             rec_outlet=float(st['p0m'][-1])/p0inf,
             Ma_isolator_end=at(st, 'Mam', D['x_isolator_end']),
             T_max=float(d['T'].max()), p_max=float(d['p'].max()),
             T0_outlet=float(st['T0m'][-1]), T_outlet=float(st['Tm'][-1]), Ma_outlet=float(st['Mam'][-1]))
    return s

# ------------------------------------------------------------------ shock-angle measurement
def shock_angles(d):
    """measure oblique shock (from ramp leading edge) and reflected shock angles from the p field:
    along horizontal lines, x where p crosses the mid-level between the two theoretical plateaus."""
    p_inf, p1, p2 = FS['p'], TH['p1'], TH['p2']
    xs, cols = columns(d)
    sel = xs < D['xr'] + 0.005
    X = xs[sel]
    res = {}
    for name, ylev, pmid, xlo, xhi in (('shock1', np.linspace(0.008, 0.035, 10), 0.5*(p_inf + p1), -0.01, 0.064),
                                       ('shock2', np.linspace(0.004, 0.022, 10), 0.5*(p1 + p2), 0.058, D['xr'])):
        pts = []
        for yl in ylev:
            prof = []
            for x, c in zip(xs, cols):
                if not (xlo <= x <= xhi):
                    continue
                yc = d['y'][c]
                if yl > yc.max():
                    continue
                prof.append((x, np.interp(yl, yc, d['p'][c])))
            prof = np.array(prof)
            for k in range(1, len(prof)):
                if (prof[k-1, 1] - pmid)*(prof[k, 1] - pmid) <= 0 and prof[k, 1] != prof[k-1, 1]:
                    xc = prof[k-1, 0] + (pmid - prof[k-1, 1])*(prof[k, 0] - prof[k-1, 0])/(prof[k, 1] - prof[k-1, 1])
                    pts.append((xc, yl)); break
        pts = np.array(pts)
        if len(pts) >= 3:
            slope = np.polyfit(pts[:, 1], pts[:, 0], 1)[0]     # dx/dy
            ang = math.degrees(math.atan(1/abs(slope)))
            res[name] = dict(angle_to_x_deg=ang, points=pts.tolist())
    return res

# ------------------------------------------------------------------ quick mode
def quick(case, time=None):
    d = load(case, time)
    st = stations(d)
    s = summary(d, st)
    print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in s.items()}))
    return d, st, s

# ------------------------------------------------------------------ final mode
def final():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.tri import Triangulation
    from matplotlib.patches import Rectangle
    OUT = os.path.join(HERE, 'results'); os.makedirs(OUT, exist_ok=True)
    C1, C2, C3, C4, GRAY, INK, INK2 = '#257de0', '#f47230', '#00b894', '#9b59b6', '#8c8c8c', '#191919', '#666666'
    plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': True, 'grid.color': '#e6e6e6',
                         'grid.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
                         'lines.linewidth': 2, 'figure.dpi': 140, 'savefig.bbox': 'tight'})
    T1 = os.path.join(HERE, '..', 'ramjet_m2_step_injection')                    # test 1 (step-face injection)
    A = os.path.join(T1, 'cold_shockFluid')                         # inlet unchanged: test-1 Stage A reused
    B = os.path.join(HERE, 'reacting')
    CC = os.path.join(HERE, 'reacting_ifc'); EE = os.path.join(HERE, 'reacting_edc')
    INJ = D['injector']; XB0, XB1 = INJ['x']; YB0 = INJ['y'][0]

    def latest(case):
        ts = [int(t) for t in os.listdir(case) if t.isdigit()] if os.path.isdir(case) else []
        return max(ts) if ts else None
    def avg_window(case):
        cd = open(os.path.join(case, 'system', 'controlDict')).read()
        return int(re.search(r'(?:startTime|timeStart)=(\d+)', cd)[1])
    def avg_iters(case, t):
        """iterations actually accumulated by fieldAverage (totalIter in uniform/fieldAverage*Properties)"""
        fs = glob.glob(os.path.join(case, str(t), 'uniform', 'fieldAverage*Properties'))
        if not fs: return None
        m = re.search(rb'totalIter\s+(\d+)', open(fs[0], 'rb').read())
        return int(m[1]) if m else None

    runs, labels, colors, AV, AVCHK = {}, {}, {}, {}, {}
    runs['A'] = load(A); labels['A'] = 'Cold, shockFluid (test 1 Stage A)'; colors['A'] = C1
    runs['B1'] = load(B, path=glob.glob(os.path.join(B, 'VTK_B1_cold', '*.vtk'))[0])
    labels['B1'] = 'Cold, multicomponentFluid (chem. off)'; colors['B1'] = C2
    for k, case, lab, col in (('C', CC, 'Infinitely-fast chemistry (zone: combustor)', C3),
                              ('E', EE, 'Finite-rate EDC + one-step CH₄', C4)):
        t = latest(case)
        if t is None or t <= 15000: continue
        avg = os.path.exists(os.path.join(case, str(t), 'TMean'))
        AV[k] = avg_window(case)
        n_acc = avg_iters(case, t) if avg else None
        AVCHK[k] = dict(stated_window=[AV[k], t], iterations_accumulated=n_acc,
                        valid=bool(avg and n_acc == t - AV[k]))
        if avg and not AVCHK[k]['valid']:
            AVCHK[k]['note'] = ('fieldAverage accumulated a different window than stated (OF13 ignores timeStart; '
                                'the keyword is startTime) -> averaged fields NOT used; final snapshot reported')
        runs[k] = load(case, t, mean=AVCHK[k]['valid']); labels[k] = lab; colors[k] = col
    ref1 = None   # test-1 IFC average (step-face injection) for comparison
    t1 = latest(os.path.join(T1, 'reacting_ifc'))
    if t1: ref1 = load(os.path.join(T1, 'reacting_ifc'), t1, mean=True)
    st = {k: stations(v) for k, v in runs.items()}
    summ = {k: summary(runs[k], st[k]) for k in runs}
    ang = {k: shock_angles(runs[k]) for k in ('A', 'B1')}
    st1 = stations(ref1) if ref1 else None
    RK = [k for k in ('C', 'E') if k in runs]

    G = [(-0.02, D['H0']), (0, D['H0']), (D['xr'], D['hth']), (D['x_isolator_end'], D['hth']),
         (D['x_diffuser_end'], D['hd']), (D['x_diffuser_end'], D['hc']), (D['x_outlet'], D['hc'])]
    def outline(ax, inj=True):
        ax.plot(*zip(*G), color=INK, lw=1.2)
        ax.plot([-0.02, D['x_outlet']], [0, 0], color=GRAY, lw=0.8, ls=':')
        if inj:
            ytop = np.interp(0.5*(XB0 + XB1), [D['x_isolator_end'], D['x_diffuser_end']], [D['hth'], D['hd']])
            ax.add_patch(Rectangle((XB0, YB0), XB1 - XB0, ytop - YB0, fill=False, ec=C2, lw=1.2, ls='-'))
    def tri(d):
        t = Triangulation(d['x'], d['y'])
        xm = d['x'][t.triangles].mean(axis=1); ym = d['y'][t.triangles].mean(axis=1)
        xe = np.array([p[0] for p in G])
        top = np.where(xm < D['x_diffuser_end'], np.interp(xm, xe[:5], [p[1] for p in G][:5]), D['hc'])
        ext = np.ptp(d['x'][t.triangles], axis=1)
        t.set_mask((ym > top + 1e-4) | (ext > 0.01))
        return t
    def contour(ax, d, f, cmap, label, vmin=None, vmax=None, levels=60):
        v = f if not isinstance(f, str) else d[f]
        cs = ax.tricontourf(tri(d), v, levels=np.linspace(vmin if vmin is not None else v.min(),
                                                          vmax if vmax is not None else v.max(), levels),
                            cmap=cmap, extend='both')
        outline(ax); ax.set_aspect('equal'); ax.grid(False)
        ax.set_xlim(-0.02, D['x_outlet']); ax.set_ylim(0, D['hc'] + 0.003)
        cb = plt.colorbar(cs, ax=ax, fraction=0.025, pad=0.01); cb.set_label(label)
        return cs
    def schlieren(d):
        g = d['grid']
        arr = vtk.util.numpy_support.numpy_to_vtk(d['rho'], deep=True); arr.SetName('rhoC')
        g.GetCellData().AddArray(arr)
        c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(g); c2p.Update()
        gf = vtk.vtkGradientFilter(); gf.SetInputData(c2p.GetOutput()); gf.SetInputArrayToProcess(0, 0, 0, 0, 'rhoC')
        gf.SetResultArrayName('grho'); gf.Update()
        p2c = vtk.vtkPointDataToCellData(); p2c.SetInputData(gf.GetOutput()); p2c.Update()
        gr = np.linalg.norm(v2n(p2c.GetOutput().GetCellData().GetArray('grho'))[:, :2], axis=1)
        return np.exp(-15*gr/np.percentile(gr, 99.5))
    def tag(k, d):
        return (f"average of iterations {AV[k]}–{d['time']}" if d.get('mean') else f"snapshot at iteration {d['time']}")
    def phi_local(d):
        Y = d['Y']; Z = Y['CH4'] + Y['CO2']*W['CH4']/W['CO2']        # fuel-mass-equivalent mixture fraction
        return Z/np.maximum(1 - Z, 1e-9)/D['FAst']

    # ---------- 1. Mach + schlieren
    for k, fn in (('B1', 'mach_schlieren_cold.png'), ('C', 'mach_schlieren_ifc.png'), ('E', 'mach_schlieren_edc.png')):
        if k not in runs: continue
        d = runs[k]
        fig, ax = plt.subplots(2, 1, figsize=(13, 5.2))
        contour(ax[0], d, 'Ma', 'Blues', 'Mach number', 0, 2.1)
        contour(ax[1], d, schlieren(d), 'Greys_r', 'numerical schlieren', 0, 1)
        xs = summ[k]['x_terminal_shock']
        for a in ax:
            if xs: a.axvline(xs, color=C2, lw=1, ls='--')
            a.set_ylabel('y [m]')
        ax[1].set_xlabel('x [m]')
        ax[0].set_title(f"{labels[k]}, {tag(k, d)}\n" + (f"dashed line: flow subsonic (mass-avg) from x = {xs:.3f} m; " if xs else '')
                        + "orange box = fuel spray-bar band", loc='left', fontsize=10)
        fig.savefig(os.path.join(OUT, fn)); plt.close(fig)

    # ---------- 2. inlet shocks (cold; unchanged inlet)
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
    for ax, k in zip(axs, ('A', 'B1')):
        d = runs[k]
        contour(ax, d, d['p']/1e3, 'Purples', 'p [kPa]', 80, 520)
        ax.set_xlim(-0.02, 0.26); ax.set_ylim(0, 0.052)
        xa = TH['x_shock1_centreline']
        ax.plot([0, xa], [D['H0'], 0], color=INK, lw=1, ls='--', label='theory (inviscid)')
        ax.plot([xa, D['xr']], [0, D['hth']], color=INK, lw=1, ls='--')
        for nm, mk in (('shock1', 'o'), ('shock2', 's')):
            if nm in ang[k]:
                P = np.array(ang[k][nm]['points'])
                ax.plot(P[:, 0], P[:, 1], mk, ms=5, mfc='white', mec=C2, mew=1.5,
                        label=f"CFD {nm}: {ang[k][nm]['angle_to_x_deg']:.1f}°")
        ax.set_title(labels[k], loc='left', fontsize=10); ax.set_xlabel('x [m]')
        ax.legend(loc='upper right', fontsize=8, framealpha=0.9)
    axs[0].set_ylabel('y [m]')
    fig.savefig(os.path.join(OUT, 'inlet_shocks_pressure.png')); plt.close(fig)

    # ---------- 3. total-pressure recovery
    fig, ax = plt.subplots(figsize=(9.5, 4.2))
    for k in ['A', 'B1'] + RK:
        ax.plot(st[k]['x'], st[k]['p0m']/FS['p0'], color=colors[k], label=labels[k])
    if st1 is not None:
        ax.plot(st1['x'], st1['p0m']/FS['p0'], color=GRAY, lw=1.2, ls='--', label='Infinitely-fast chem., test 1 (step-face fuel)')
    ax.axhline(TH['recovery_critical_ideal'], color=GRAY, ls=':', lw=1.2)
    ax.text(0.0, TH['recovery_critical_ideal'] + 0.008, f"ideal critical: {TH['recovery_critical_ideal']:.3f}", color=INK2, fontsize=8)
    for xv, nm in ((D['x_isolator_end'], 'isolator end'), (0.5*(XB0 + XB1), 'fuel bars'), (D['x_diffuser_end'], 'dump step')):
        ax.axvline(xv, color='#cccccc', lw=1); ax.text(xv + 0.004, 0.42, nm, color=INK2, fontsize=8, rotation=90)
    ax.set_ylim(0.4, 1.02); ax.set_xlabel('x [m]'); ax.set_ylabel('mass-averaged p₀ / p₀∞')
    ax.legend(fontsize=8, loc='lower right'); ax.set_title('Total-pressure recovery along the flow path', loc='left')
    fig.savefig(os.path.join(OUT, 'pressure_recovery_along_x.png')); plt.close(fig)

    # ---------- 4. temperature / local phi / CO2 maps per reacting run
    Tad1 = adiabatic_complete(1.0); Tad = adiabatic_complete(D['phi'])
    for k, fn in (('C', 'temperature_phi_co2_ifc.png'), ('E', 'temperature_phi_co2_edc.png')):
        if k not in runs: continue
        d = runs[k]
        fig, ax = plt.subplots(3, 1, figsize=(13, 7.4))
        contour(ax[0], d, 'T', 'Oranges', f"T [K]{' (averaged)' if d['mean'] else ''}", 250, 50*math.ceil(d['T'].max()/50), levels=80)
        contour(ax[1], d, phi_local(d), 'RdBu_r', 'local φ (element-based)', 0, 2)
        contour(ax[2], d, d['Y']['CO2'], 'Greys', 'Y CO₂', 0, 0.16)
        for a in ax: a.set_ylabel('y [m]'); a.set_xlim(D['x_isolator_end'] + 0.05, D['x_outlet'])
        ax[2].set_xlabel('x [m]')
        ax[0].set_title(f"{labels[k]}, {tag(k, d)}: temperature, local equivalence ratio, CO₂", loc='left', fontsize=10)
        fig.savefig(os.path.join(OUT, fn)); plt.close(fig)

    # ---------- 5. mass-averaged T0 along x
    fig, ax = plt.subplots(figsize=(9.5, 4.2))
    for k in RK:
        ax.plot(st[k]['x'], st[k]['T0m'], color=colors[k], label=f"T₀, {labels[k]}")
    if st1 is not None:
        ax.plot(st1['x'], st1['T0m'], color=GRAY, lw=1.2, ls='--', label='T₀, infinitely-fast chem., test 1 (step-face fuel)')
    ax.plot(st['B1']['x'], st['B1']['T0m'], color=C2, lw=1.2, label='T₀, cold')
    ax.axhline(Tad, color=GRAY, ls='--', lw=1.2)
    ax.text(0, Tad + 20, f'complete combustion at φ = {D["phi"]}: T₀ = {Tad:.0f} K', color=INK2, fontsize=8)
    ax.set_xlabel('x [m]'); ax.set_ylabel('temperature [K]'); ax.legend(fontsize=8, loc='center left')
    ax.set_title('Cross-section mass-averaged total temperature', loc='left')
    fig.savefig(os.path.join(OUT, 'temperature_along_x.png')); plt.close(fig)

    # ---------- 6. convergence
    def series(case, fo, col=1):
        out = []
        for f in sorted(glob.glob(os.path.join(case, 'postProcessing', fo, '*', '*.dat')),
                        key=lambda f: float(f.split(os.sep)[-2])):
            a = np.loadtxt(f, comments='#', ndmin=2)
            if a.size: out.append(a[:, [0, col]])
        if not out: return np.zeros((0, 2))
        a = np.vstack(out); _, i = np.unique(a[:, 0], return_index=True)
        return a[i]
    def win(a, t0=None, t1=None):
        m = np.ones(len(a), bool)
        if t0 is not None: m &= a[:, 0] > t0
        if t1 is not None: m &= a[:, 0] <= t1
        return a[m]
    t0f, t1f = D['t_fuel_on']
    fuel_rate = lambda t: np.interp(t, [t0f, t1f], [0, D['mdot_fuel']])
    hist = {}
    fig, ax = plt.subplots(1, 2, figsize=(13, 3.8))
    for k, case, t0, t1 in (('B1', B, None, 15000), ('C', CC, 15000, AV.get('C') and runs['C']['time']),
                            ('E', EE, 40000, AV.get('E') and runs['E']['time'])):
        if k not in runs: continue
        mi, mo, tm, pm = (win(series(case, f, c), t0, t1) for f, c in
                          (('mdot_inlet', 1), ('mdot_outlet', 1), ('fieldMax', 1), ('fieldMax', 2)))
        n = min(len(mi), len(mo))
        if n:
            ax[0].plot(mi[:n, 0], (mo[:n, 1] + mi[:n, 1] - fuel_rate(mi[:n, 0]))/(-mi[:n, 1]), color=colors[k], lw=1.2, label=labels[k])
        if len(tm): ax[1].plot(tm[:, 0], tm[:, 1], color=colors[k], lw=1.2, label=labels[k])
        hist[k] = dict(mo=mo, tm=tm, pm=pm)
    ax[1].axhline(Tad1, color=GRAY, ls='--', lw=1.2); ax[1].text(200, Tad1 + 40, 'stoichiometric T_ad (no dissociation)', color=INK2, fontsize=8)
    ax[0].set_ylabel('(ṁ_out − ṁ_in − ṁ_fuel) / ṁ_in'); ax[0].set_ylim(-0.6, 0.6)
    ax[1].set_ylabel('max T [K]')
    for a in ax: a.set_xlabel('iteration'); a.legend(fontsize=8)
    ax[0].set_title('Mass imbalance', loc='left'); ax[1].set_title('Peak temperature', loc='left')
    fig.savefig(os.path.join(OUT, 'convergence.png')); plt.close(fig)

    # ---------- metrics
    M = {'freestream': FS, 'design': D}
    M['theory'] = dict(beta1_deg=TH['shock1']['beta'], reflected_shock_angle_to_x_deg=TH['shock2']['beta'] - 10,
                       p1_over_pinf=TH['p1']/FS['p'], p2_over_pinf=TH['p2']/FS['p'], M_throat=TH['M_throat'],
                       recovery_critical_ideal=TH['recovery_critical_ideal'])
    M['measured_shock_angles'] = {k: {n: v['angle_to_x_deg'] for n, v in a.items()} for k, a in ang.items()}
    M['runs'] = {labels[k]: summ[k] for k in runs}

    def eta_exit(s_):
        f = s_['spflux']; cC = f['CO2'][-1]/W['CO2']; cF = f['CH4'][-1]/W['CH4']
        return float(cC/(cC + cF))
    def rz_stats(d):
        """step recirculation zone (x3 .. x3+0.12, y hd .. hc) and flame-holding indicators"""
        m = (d['x'] > D['x_diffuser_end']) & (d['x'] < D['x_diffuser_end'] + 0.12) & (d['y'] > D['hd'])
        w_ = d['vol'][m]; ph = phi_local(d)[m]
        up = d['x'] < D['x_diffuser_end']
        return dict(phi_median=float(np.median(ph)), phi_volavg=float(np.average(ph, weights=w_)),
                    T_volavg=float(np.average(d['T'][m], weights=w_)), T_max=float(d['T'][m].max()),
                    Y_CO2_volavg=float(np.average(d['Y']['CO2'][m], weights=w_)),
                    upstream_of_step_T_max=float(d['T'][up].max()), upstream_of_step_Y_CO2_max=float(d['Y']['CO2'][up].max()))
    def element_check(d):
        Y = d['Y']
        ZN2 = 1 - Y['N2']/D['YN2']
        ZC = (Y['CH4']/W['CH4'] + Y['CO2']/W['CO2'])*W['CH4']
        ZH = (4*Y['CH4']/W['CH4'] + 2*Y['H2O']/W['H2O'])/4*W['CH4']
        return dict(max_abs_ZC_minus_ZN2=float(np.abs(ZC - ZN2).max()), max_abs_ZH_minus_ZN2=float(np.abs(ZH - ZN2).max()),
                    Y_CO2_max=float(Y['CO2'].max()))
    def reacting_metrics(k, case):
        d, s_ = runs[k], st[k]
        snaps = []
        for fv in sorted(glob.glob(os.path.join(case, 'VTK', '*.vtk'))):
            tt = int(re.search(r'_(\d+)\.vtk$', fv)[1])
            if tt <= (AV[k] if d['mean'] else 0): continue
            ds = load(case, path=fv); ss = stations(ds); sm = summary(ds, ss)
            snaps.append(dict(iteration=tt, eta_exit=eta_exit(ss), x_terminal_shock=sm['x_terminal_shock'],
                              rec_isolator_end=sm['rec_isolator_end'], rec_diffuser_exit=sm['rec_diffuser_exit'],
                              rec_outlet=sm['rec_outlet'], T0_outlet=sm['T0_outlet'], T_max=sm['T_max'],
                              element_check=element_check(ds), recirculation_zone=rz_stats(ds)))
        h = hist.get(k, {})
        def ms(a): return (float(a[:, 1].mean()), float(a[:, 1].std())) if len(a) else (None, None)
        mo_w, tm_w, pm_w = (win(h[n], AV[k]) if n in h else np.zeros((0, 2)) for n in ('mo', 'tm', 'pm'))
        T0e = float(s_['T0m'][-1]); p0e = float(s_['p0m'][-1])
        jcol = columns(d)[1][-1]
        dm = d['rho'][jcol]*d['Ux'][jcol]*d['dy'][jcol]*D['dz']
        ge = float((d['gamma'][jcol]*dm).sum()/dm.sum()); Re = float((d['R'][jcol]*dm).sum()/dm.sum())
        mdot_e = D['mdot_air'] + D['mdot_fuel']
        Ve = math.sqrt(2*ge/(ge - 1)*Re*T0e*(1 - (FS['p']/p0e)**((ge - 1)/ge)))
        F_slab = mdot_e*Ve - D['mdot_air']*FS['U']
        return dict(
            averaging_check=AVCHK[k], fields='iteration-averaged (LTS pseudo-time)' if d['mean'] else 'final snapshot',
            combustion_efficiency_exit_plane=eta_exit(s_),
            T0_exit_massavg=T0e, T0_exit_complete_combustion=Tad,
            heat_release_fraction_from_T0=(T0e - FS['T0'])/(Tad - FS['T0']),
            T_max=float(d['T'].max()), T_ad_stoich_ref=Tad1,
            p0_exit_over_p0inf=p0e/FS['p0'],
            recirculation_zone=rz_stats(d), element_check=element_check(d),
            unsteadiness=dict(mdot_outlet_mean_std=ms(mo_w), T_max_mean_std=ms(tm_w), p_max_mean_std=ms(pm_w),
                              T_rms_max=float(d['rms']['T'].max()) if 'T' in d['rms'] else None),
            snapshots=snaps,
            ideal_nozzle=dict(note='INDICATIVE ONLY: 1-D isentropic nozzle from exit mass-averaged p0, T0 (averaged field), '
                                   'full expansion to p_inf, mdot = air + fuel by design; internal flow path only',
                              V_exit=Ve, specific_thrust_N_s_per_kg_air=F_slab/D['mdot_air'],
                              Isp_fuel_s=F_slab/(D['mdot_fuel']*9.80665)))
    for k, case in (('C', CC), ('E', EE)):
        if k in runs: M[{'C': 'infinitely_fast_chemistry', 'E': 'finite_rate_EDC'}[k]] = reacting_metrics(k, case)
    # flame-holding estimate from the burning (IFC, averaged) field: Zukoski-Marble / Damkohler
    if 'C' in runs:
        d = runs['C']; xs_, cols_ = columns(d)
        jl = int(np.argmin(np.abs(xs_ - (D['x_diffuser_end'] - 0.001))))
        cl = cols_[jl]; sel = d['y'][cl] > D['hd'] - 0.005
        U_lip = float(np.average(d['Ux'][cl][sel], weights=(d['rho']*d['dy'])[cl][sel]))
        T_lip = float(np.average(d['T'][cl][sel], weights=(d['rho']*d['dy'])[cl][sel]))
        # reattachment: first x downstream of the step where the outer-wall cell velocity turns positive
        # reattachment = downstream end of reversed flow in the outer-wall cell row (a corner vortex near the
        # step has positive Ux, so "first positive" is wrong); search the first 0.3 m behind the step
        neg = [float(xv) for xv, c in zip(xs_, cols_)
               if D['x_diffuser_end'] < xv < D['x_diffuser_end'] + 0.3 and d['Ux'][c[-1]] < 0]
        x_re = max(neg) if neg else None
        L_rz = (x_re - D['x_diffuser_end']) if x_re else None
        rz = rz_stats(d)
        p_rz = float(np.median(d['p'][(d['x'] > D['x_diffuser_end']) & (d['x'] < D['x_diffuser_end'] + 0.1) & (d['y'] > D['hd'])]))
        # laminar flame speed: Gulder (1984) CH4-air correlation, T and p exponents ~2 and -0.5 -- RECALLED, UNCHECKED
        ph = min(max(rz['phi_median'], 0.6), 1.4)
        SL0 = 0.422*ph**0.15*math.exp(-5.18*(ph - 1.075)**2)
        Tu = T_lip if T_lip < 900 else FS['T0']
        SL = SL0*(Tu/300.0)**2.0*(p_rz/101325.0)**-0.5
        alpha = 2.2e-5*(Tu/300.0)**1.7*(101325.0/p_rz)
        tau_chem = alpha/SL**2
        tau_res = L_rz/abs(U_lip) if L_rz else None
        M['flame_holding_estimate'] = dict(
            note='order-of-magnitude only: Gulder S_L correlation and property scalings recalled from memory (unchecked); '
                 'blowoff expected for Da = tau_res/tau_chem of order 1-10 (Zukoski-Marble use an empirical tau_chem)',
            from_field='infinitely-fast chemistry, averaged', U_lip=U_lip, T_lip=T_lip, x_reattach=x_re, L_rz=L_rz,
            p_rz=p_rz, phi_rz_median=rz['phi_median'], T_unburnt_used=Tu, S_L_estimate=SL, alpha_estimate=alpha,
            tau_chem=tau_chem, tau_res=tau_res, Damkohler=(tau_res/tau_chem if tau_res else None))
    # recorded attempts (outlet back pressure re-matching)
    M['attempts'] = {os.path.basename(dd): open(os.path.join(dd, 'NOTE.txt')).read().strip()
                     for dd in sorted(glob.glob(os.path.join(HERE, 'reacting_ifc_pb*')))}
    try:
        m1 = json.load(open(os.path.join(T1, 'results', 'metrics.json')))
        M['test1_step_face_injection_IFC'] = dict(
            combustion_efficiency_exit_plane=m1['reacting']['combustion_efficiency_exit_plane_C_in_CO2'],
            T0_exit=m1['reacting']['T0_combustor_exit_massavg'],
            x_terminal_shock=m1['runs']['C']['x_terminal_shock'], rec_diffuser_exit=m1['runs']['C']['rec_diffuser_exit'])
    except Exception as e:
        M['test1_step_face_injection_IFC'] = f'unavailable: {e}'
    json.dump(M, open(os.path.join(OUT, 'metrics.json'), 'w'), indent=2, default=float)
    print(json.dumps({k: M[k] for k in M if k not in ('design', 'freestream')}, indent=1, default=float)[:8000])

def adiabatic_complete(phi):
    """complete-combustion adiabatic T (CH4 + air -> CO2, H2O, O2, N2), JANAF from the case thermo file"""
    txt = open(os.path.join(HERE, 'reacting', 'constant', 'physicalProperties')).read()
    co = {}
    for s in SP:
        blk = txt[txt.index(f'\n{s}\n'):]
        hi = [float(v) for v in re.search(r'highCpCoeffs\s*\(([^)]*)\)', blk)[1].split()]
        lo = [float(v) for v in re.search(r'lowCpCoeffs\s*\(([^)]*)\)', blk)[1].split()]
        co[s] = (hi, lo)
    def h(s, T):   # J/kg, absolute (incl. formation)
        a = co[s][0] if T > 1000 else co[s][1]
        return RU/W[s]*T*(a[0] + a[1]*T/2 + a[2]*T**2/3 + a[3]*T**3/4 + a[4]*T**4/5 + a[5]/T)
    FA = phi*D['FAst']; ma = 1.0; mf = FA
    nf = mf/W['CH4']
    react = dict(O2=ma*D['YO2'], N2=ma*D['YN2'])
    prod = dict(CO2=nf*W['CO2'], H2O=2*nf*W['H2O'], O2=ma*D['YO2'] - 2*nf*W['O2'], N2=ma*D['YN2'])
    # air total enthalpy at T0 (stagnation); fuel at 300 K
    Hin = sum(m*h(s, FS['T0']) for s, m in react.items()) + mf*h('CH4', 300.0)
    lo_, hi_ = 300.0, 4000.0
    for _ in range(100):
        T = 0.5*(lo_ + hi_)
        if sum(m*h(s, T) for s, m in prod.items()) > Hin: hi_ = T
        else: lo_ = T
    return 0.5*(lo_ + hi_)

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'quick':
        quick(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else None)
    elif len(sys.argv) > 1 and sys.argv[1] == 'final':
        final()
    else:
        print(__doc__)
