#!/usr/bin/env python3
"""Post-processing for the ramjet test case.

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
    OUT = os.path.join(HERE, 'results'); os.makedirs(OUT, exist_ok=True)
    C1, C2, C3, GRAY, INK, INK2 = '#257de0', '#f47230', '#00b894', '#8c8c8c', '#191919', '#666666'
    plt.rcParams.update({'font.size': 10, 'axes.edgecolor': '#bbbbbb', 'axes.labelcolor': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'axes.grid': True, 'grid.color': '#e6e6e6',
                         'grid.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
                         'lines.linewidth': 2, 'figure.dpi': 140, 'savefig.bbox': 'tight'})
    A = os.path.join(HERE, 'cold_shockFluid'); B = os.path.join(HERE, 'reacting')
    CC = os.path.join(HERE, os.environ.get('CASE_C', 'reacting_ifc'))   # reacting run reported as 'C'
    runs = {}
    runs['A'] = load(A)                                    # latest cold shockFluid
    b1 = glob.glob(os.path.join(B, 'VTK_B1_cold', '*.vtk'))
    runs['B1'] = load(B, path=b1[0]) if b1 else load(B, int(os.environ.get('T_B1', 15000)))
    tC = sorted(int(t) for t in os.listdir(CC) if t.isdigit())[-1]
    avg = os.path.exists(os.path.join(CC, str(tC), 'TMean'))
    runs['C'] = load(CC, tC, mean=avg)      # iteration-averaged reacting field (fieldAverage window)
    AVG0 = int(os.environ.get('AVG0', 30000))
    labels = dict(A='Cold, shockFluid (density-based)', B1='Cold, multicomponentFluid (chem. off)',
                  C='Reacting, infinitely-fast chemistry')
    st = {k: stations(v) for k, v in runs.items()}
    summ = {k: summary(runs[k], st[k]) for k in runs}
    ang = {k: shock_angles(runs[k]) for k in ('A', 'B1')}

    # ---------- geometry outline helper
    G = [(-0.02, D['H0']), (0, D['H0']), (D['xr'], D['hth']), (D['x_isolator_end'], D['hth']),
         (D['x_diffuser_end'], D['hd']), (D['x_diffuser_end'], D['hc']), (D['x_outlet'], D['hc'])]
    def outline(ax):
        ax.plot(*zip(*G), color=INK, lw=1.2)
        ax.plot([-0.02, D['x_outlet']], [0, 0], color=GRAY, lw=0.8, ls=':')

    def tri(d):
        sel = np.ones(len(d['x']), bool)
        t = Triangulation(d['x'], d['y'])
        # mask triangles that span across the step corner (outside the fluid)
        xm = d['x'][t.triangles].mean(axis=1); ym = d['y'][t.triangles].mean(axis=1)
        def hwall(x):
            return np.interp(x, [p[0] for p in G if True][:5] + [D['x_outlet']],
                             [D['H0'], D['H0'], D['hth'], D['hth'], D['hd'], D['hc']])
        xe = np.array([p[0] for p in G])
        top = np.where(xm < D['x_diffuser_end'], np.interp(xm, xe[:5], [p[1] for p in G][:5]), D['hc'])
        ext = d['x'][t.triangles].ptp(axis=1)
        t.set_mask((ym > top + 1e-4) | (ext > 0.01))
        return t

    def contour(ax, d, f, cmap, label, vmin=None, vmax=None, levels=60):
        t = tri(d)
        v = f if not isinstance(f, str) else d[f]
        cs = ax.tricontourf(t, v, levels=np.linspace(vmin if vmin is not None else v.min(),
                                                     vmax if vmax is not None else v.max(), levels),
                            cmap=cmap, extend='both')
        outline(ax); ax.set_aspect('equal'); ax.grid(False)
        ax.set_xlim(-0.02, D['x_outlet']); ax.set_ylim(0, D['hc'] + 0.003)
        cb = plt.colorbar(cs, ax=ax, fraction=0.025, pad=0.01); cb.set_label(label)
        return cs

    def schlieren(d):
        """|grad rho| per cell via vtkGradientFilter on cell data -> numerical schlieren"""
        g = d['grid']
        arr = vtk.util.numpy_support.numpy_to_vtk(d['rho'], deep=True); arr.SetName('rhoC')
        g.GetCellData().AddArray(arr)
        c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(g); c2p.Update()
        gf = vtk.vtkGradientFilter(); gf.SetInputData(c2p.GetOutput()); gf.SetInputArrayToProcess(0, 0, 0, 0, 'rhoC')
        gf.SetResultArrayName('grho'); gf.Update()
        p2c = vtk.vtkPointDataToCellData(); p2c.SetInputData(gf.GetOutput()); p2c.Update()
        gr = np.linalg.norm(v2n(p2c.GetOutput().GetCellData().GetArray('grho'))[:, :2], axis=1)
        return np.exp(-15*gr/np.percentile(gr, 99.5))

    # ---------- 1. Mach + schlieren, cold (both solvers) and reacting
    for k, fn in (('A', 'mach_schlieren_cold_shockFluid.png'), ('B1', 'mach_schlieren_cold_multicomponentFluid.png'),
                  ('C', 'mach_schlieren_reacting.png')):
        d = runs[k]
        fig, ax = plt.subplots(2, 1, figsize=(13, 5.2))
        contour(ax[0], d, 'Ma', 'Blues', 'Mach number', 0, 2.1)
        contour(ax[1], d, schlieren(d), 'Greys_r', 'numerical schlieren exp(-15|∇ρ|/|∇ρ|₉₉.₅)', 0, 1)
        xs = summ[k]['x_terminal_shock']
        for a in ax:
            if xs: a.axvline(xs, color=C2, lw=1, ls='--')
            a.set_ylabel('y [m]')
        ax[1].set_xlabel('x [m]')
        it = (f"average of iterations {AVG0}–{d['time']}" if d.get('mean') else f"iteration {d['time']}")
        ax[0].set_title(f"{labels[k]}, {it}" +
                        (f"; flow subsonic (mass-avg) from x = {xs:.3f} m" if xs else ''), loc='left', fontsize=10)
        fig.savefig(os.path.join(OUT, fn)); plt.close(fig)

    # ---------- 2. inlet zoom: pressure field with theoretical shock lines + measured points
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
    for ax, k in zip(axs, ('A', 'B1')):
        d = runs[k]
        contour(ax, d, d['p']/1e3, 'Purples', 'p [kPa]', 80, 520)
        ax.set_xlim(-0.02, 0.26); ax.set_ylim(0, 0.052)
        b1, b2 = math.radians(TH['shock1']['beta']), math.radians(TH['shock2']['beta'] - 10)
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

    # ---------- 3. centreline/wall pressure vs theory (inlet), both cold solvers
    fig, ax = plt.subplots(figsize=(9, 4))
    for k, col in (('A', C1), ('B1', C2)):
        ax.plot(st[k]['x'], st[k]['p_cl']/FS['p'], color=col, label=f"{labels[k]} — centreline")
    ax.plot(st['A']['x'], st['A']['p_wall']/FS['p'], color=C1, lw=1, alpha=0.6, label=f"{labels['A']} — wall")
    xa = TH['x_shock1_centreline']
    ax.step([-0.02, xa, D['xr'] + 0.05], [1, TH['p2']/FS['p'], TH['p2']/FS['p']], where='post', color=GRAY,
            ls='--', lw=1.5, label='theory, centreline (oblique shock + reflection)')
    ax.set_xlim(-0.02, 0.36); ax.set_xlabel('x [m]'); ax.set_ylabel('p / p∞')
    ax.axvspan(D['x_isolator_end'], D['x_diffuser_end'], color='#f2f2f2', zorder=0)
    ax.text(D['x_isolator_end'] + 0.003, ax.get_ylim()[1]*0.95, 'diffuser', color=INK2, va='top', fontsize=8)
    ax.legend(fontsize=8, loc='lower right'); ax.set_title('Inlet / isolator / diffuser static pressure (cold)', loc='left')
    fig.savefig(os.path.join(OUT, 'pressure_centreline_cold.png')); plt.close(fig)

    # ---------- 4. total-pressure recovery along the flow path
    fig, ax = plt.subplots(figsize=(9, 4))
    for k, col in (('A', C1), ('B1', C2), ('C', C3)):
        ax.plot(st[k]['x'], st[k]['p0m']/FS['p0'], color=col, label=labels[k])
    ax.axhline(TH['recovery_after_oblique_shocks'], color=GRAY, ls='--', lw=1.2)
    ax.text(0.0, TH['recovery_after_oblique_shocks'] + 0.008, f"theory after 2 oblique shocks: {TH['recovery_after_oblique_shocks']:.3f}",
            color=INK2, fontsize=8)
    ax.axhline(TH['recovery_critical_ideal'], color=GRAY, ls=':', lw=1.2)
    ax.text(0.0, TH['recovery_critical_ideal'] - 0.03, f"ideal critical (normal shock at M={TH['M_throat']:.2f}): {TH['recovery_critical_ideal']:.3f}",
            color=INK2, fontsize=8)
    for xv, nm in ((D['x_isolator_end'], 'isolator end'), (D['x_diffuser_end'], 'dump step')):
        ax.axvline(xv, color='#cccccc', lw=1); ax.text(xv + 0.004, 0.42, nm, color=INK2, fontsize=8, rotation=90)
    ax.set_ylim(0.4, 1.02); ax.set_xlabel('x [m]'); ax.set_ylabel('mass-averaged p₀ / p₀∞')
    ax.legend(fontsize=8, loc='lower right'); ax.set_title('Total-pressure recovery along the flow path', loc='left')
    fig.savefig(os.path.join(OUT, 'pressure_recovery_along_x.png')); plt.close(fig)

    # ---------- 5. temperature (reacting) + species
    d = runs['C']
    fig, ax = plt.subplots(3, 1, figsize=(13, 7.4))
    contour(ax[0], d, 'T', 'Oranges', 'T [K] (iteration-averaged)', 250, 50*math.ceil(d['T'].max()/50), levels=80)
    contour(ax[1], d, d['Y']['CH4'], 'Greens', 'Y CH₄', 0, 0.2)
    contour(ax[2], d, d['Y']['CO2'], 'Greys', 'Y CO₂', 0, max(d['Y']['CO2'].max(), 1e-6))
    for a in ax: a.set_ylabel('y [m]'); a.set_xlim(D['x_isolator_end'] - 0.05, D['x_outlet'])
    ax[2].set_xlabel('x [m]')
    ax[0].set_title(f"Reacting run (infinitely-fast chemistry, mixed-is-burnt), average of iterations {AVG0}–{d['time']}: "
                    "temperature, fuel and product mass fractions", loc='left', fontsize=10)
    fig.savefig(os.path.join(OUT, 'temperature_species_reacting.png')); plt.close(fig)

    # ---------- 6. mass-averaged T0 / T along x
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.plot(st['C']['x'], st['C']['T0m'], color=C3, label='T₀, reacting IFC (mass-averaged, iteration-averaged field)')
    ax.plot(st['C']['x'], st['C']['Tm'], color=C3, lw=1, ls='--', label='T, reacting IFC (mass-averaged)')
    Tad = adiabatic_complete(D['phi'])
    ax.axhline(Tad, color=GRAY, ls='--', lw=1.2)
    ax.text(0, Tad + 20, f'complete combustion at φ = {D["phi"]}: T_ad = {Tad:.0f} K', color=INK2, fontsize=8)
    ax.plot(st['B1']['x'], st['B1']['T0m'], color=C2, label='T₀, cold (multicomponentFluid)')
    ax.axhline(FS['T0'], color=GRAY, ls=':', lw=1.2); ax.text(0, FS['T0'] + 20, 'freestream T₀ = 540 K', color=INK2, fontsize=8)
    ax.set_xlabel('x [m]'); ax.set_ylabel('temperature [K]'); ax.legend(fontsize=8, loc='center left')
    ax.set_title('Cross-section mass-averaged temperature', loc='left')
    fig.savefig(os.path.join(OUT, 'temperature_along_x.png')); plt.close(fig)

    # ---------- 7. convergence histories
    def series(case, fo, col=1):
        out = []
        for f in sorted(glob.glob(os.path.join(case, 'postProcessing', fo, '*', '*.dat')),
                        key=lambda f: float(f.split(os.sep)[-2])):
            a = np.loadtxt(f, comments='#', ndmin=2)
            if a.size: out.append(a[:, [0, col]])
        if not out: return np.zeros((0, 2))
        a = np.vstack(out); _, i = np.unique(a[:, 0], return_index=True)
        return a[i]
    fig, ax = plt.subplots(1, 2, figsize=(13, 3.8))
    def upto(a, t1=None, t0=None):
        m = np.ones(len(a), bool)
        if t1 is not None: m &= a[:, 0] <= t1
        if t0 is not None: m &= a[:, 0] > t0
        return a[m]
    mA = series(A, 'massFlow')            # shockFluid: one FO = net sum(phi) over inlet+outlet+fuel
    if len(mA): ax[0].plot(mA[:, 0], mA[:, 1]/D['mdot_air'], color=C1, label='shockFluid (cold)')
    tA = series(A, 'fieldMax')
    if len(tA): ax[1].plot(tA[:, 0], tA[:, 1], color=C1, label='shockFluid (cold)')
    # multicomponentFluid: cold B1 history from ../reacting (<= 15000), then the reacting run
    for case, col, nm, t0, t1 in ((B, C2, 'multicomponentFluid, cold (B1)', None, 15000),
                                  (CC, C3, 'multicomponentFluid, reacting (IFC)', 15000, None)):
        mi, mo, mf = (upto(series(case, f), t1, t0) for f in ('mdot_inlet', 'mdot_outlet', 'mdot_fuel'))
        if len(mi) and len(mo):
            n = min(len(mi), len(mo))
            fuel = np.interp(mi[:n, 0], mf[:, 0], mf[:, 1]) if len(mf) else 0
            ax[0].plot(mi[:n, 0], (mo[:n, 1] + mi[:n, 1] + fuel)/(-mi[:n, 1]), color=col, label=nm)
        tm = upto(series(case, 'fieldMax'), t1, t0)
        if len(tm): ax[1].plot(tm[:, 0], tm[:, 1], color=col, label=nm)
    ax[0].set_ylabel('(ṁ_out − ṁ_in) / ṁ_in'); ax[0].set_ylim(-0.6, 0.6); ax[0].set_xlabel('iteration')
    ax[1].set_ylabel('max T [K]'); ax[1].set_xlabel('iteration')
    ax[1].axhline(adiabatic_complete(1.0), color=GRAY, ls='--', lw=1.2)
    ax[1].text(200, adiabatic_complete(1.0) + 40, 'stoichiometric T_ad (no dissociation)', color=INK2, fontsize=8)
    for a in ax: a.legend(fontsize=8)
    ax[0].set_title('Mass imbalance', loc='left'); ax[1].set_title('Peak temperature', loc='left')
    fig.savefig(os.path.join(OUT, 'convergence.png')); plt.close(fig)

    # ---------- metrics
    M = {}
    M['freestream'] = FS
    M['theory'] = dict(beta1_deg=TH['shock1']['beta'], reflected_shock_angle_to_x_deg=TH['shock2']['beta'] - 10,
                       p1_over_pinf=TH['p1']/FS['p'], p2_over_pinf=TH['p2']/FS['p'], M_throat=TH['M_throat'],
                       recovery_after_oblique=TH['recovery_after_oblique_shocks'],
                       recovery_critical_ideal=TH['recovery_critical_ideal'])
    M['measured_shock_angles'] = {k: {n: v['angle_to_x_deg'] for n, v in a.items()} for k, a in ang.items()}
    # plateau pressures between shocks on the centreline / wall
    for k in ('A', 'B1'):
        s = st[k]
        M.setdefault('plateaus', {})[k] = dict(
            p_wall_ramp_mid_over_pinf=at(s, 'p_wall', 0.03)/FS['p'],
            p_cl_after_reflection_over_pinf=at(s, 'p_cl', D['xr'] + 0.02)/FS['p'],
            Ma_cl_isolator=at(s, 'Ma_cl', D['xr'] + 0.02))
    M['runs'] = summ
    # finite-rate attempt (EDC + Westbrook-Dryer one-step, heater-assisted ignition): blew out - recorded
    tE = sorted(int(t) for t in os.listdir(B) if t.isdigit())[-1]
    if tE > 15000:
        dE = load(B, tE); sE = stations(dE)
        M['finite_rate_EDC_attempt'] = dict(
            note='EDC v2005 + Westbrook-Dryer one-step CH4, 10 kW step-corner heater 15000-22000; flame blew out '
                 '~18500-19000 (see reacting/log.foamRun*); fields are a cold, unburnt fuel-air flow',
            iteration=dE['time'], T_max=float(dE['T'].max()), Y_CO2_max=float(dE['Y']['CO2'].max()),
            CH4_outlet_flux=float(sE['spflux']['CH4'][-1]), summary=summary(dE, sE))
    # combustion / propulsion metrics from the reacting run
    sC = st['C']; dC = runs['C']
    mf_in = D['mdot_fuel']
    def eta_exit(st_):
        f = st_['spflux']; cC = f['CO2'][-1]/W['CO2']; cF = f['CH4'][-1]/W['CH4']
        return float(cC/(cC + cF))
    eta_c = eta_exit(sC)
    # elemental balance (C, H, O) at outlet vs inflow (fuel + air)
    def el(flux):
        C = flux['CH4']/W['CH4'] + flux['CO2']/W['CO2']
        H = 4*flux['CH4']/W['CH4'] + 2*flux['H2O']/W['H2O']
        O = 2*flux['O2']/W['O2'] + 2*flux['CO2']/W['CO2'] + flux['H2O']/W['H2O']
        return C, H, O
    out = {s: float(sC['spflux'][s][-1]) for s in SP}
    Cin, Hin, Oin = mf_in/W['CH4'], 4*mf_in/W['CH4'], 2*D['mdot_air']*D['YO2']/W['O2']
    Co, Ho, Oo = el(out)
    sumY = sum(dC['Y'][s] for s in SP)
    # adiabatic flame temperature for complete combustion (one-step products, no dissociation)
    # at the global phi, air at T0 = 540 K, fuel at 300 K -- JANAF data of the case thermo
    Tad = adiabatic_complete(D['phi'])
    T0_out = float(sC['T0m'][-1])
    # ideal-nozzle thrust estimate from the combustor-exit state (1-D, isentropic, full expansion to p_inf)
    x_out = -1
    p0e = float(sC['p0m'][x_out]); T0e = T0_out
    jcol = columns(dC)[1][-1]
    dm = dC['rho'][jcol]*dC['Ux'][jcol]*dC['dy'][jcol]*D['dz']
    ge = float((dC['gamma'][jcol]*dm).sum()/dm.sum()); Re = float((dC['R'][jcol]*dm).sum()/dm.sum())
    mdot_e = float(sC['mdot'][-1])
    Ve = math.sqrt(2*ge/(ge - 1)*Re*T0e*(1 - (FS['p']/p0e)**((ge - 1)/ge)))
    F_slab = mdot_e*Ve - D['mdot_air']*FS['U']
    span_factor = 2/D['dz']          # half model, 0.01 m slab -> full 2-D model per metre span
    # unsteadiness over the averaging window (function-object histories)
    def win(a): return a[(a[:, 0] > AVG0) & (a[:, 0] <= dC['time'])] if len(a) else a
    mo_w, tm_w, pm_w = win(series(CC, 'mdot_outlet')), win(series(CC, 'fieldMax')), win(series(CC, 'fieldMax', 2))
    jo = columns(dC)[1][-1]
    unsteady = dict(window=[AVG0, dC['time']],
                    note='solution oscillates in LTS pseudo-time; reported fields are iteration averages over the window',
                    mdot_outlet_mean=float(mo_w[:, 1].mean()) if len(mo_w) else None,
                    mdot_outlet_std=float(mo_w[:, 1].std()) if len(mo_w) else None,
                    T_max_mean=float(tm_w[:, 1].mean()) if len(tm_w) else None,
                    T_max_std=float(tm_w[:, 1].std()) if len(tm_w) else None,
                    p_max_mean=float(pm_w[:, 1].mean()) if len(pm_w) else None,
                    p_max_std=float(pm_w[:, 1].std()) if len(pm_w) else None,
                    p_rms_outlet_column_mean=float(dC['rms']['p'][jo].mean()) if 'p' in dC['rms'] else None,
                    T_rms_max=float(dC['rms']['T'].max()) if 'T' in dC['rms'] else None)
    # combustion efficiency at the exit plane = carbon leaving as CO2 / all carbon leaving (ratio of fluxes
    # through one plane, so it does not rely on the unconverged in/out balance); spread over saved snapshots
    snaps = []
    for fv in sorted(glob.glob(os.path.join(CC, 'VTK', '*.vtk'))):
        tt = int(re.search(r'_(\d+)\.vtk$', fv)[1])
        if tt <= AVG0: continue
        ds = load(CC, path=fv); ss = stations(ds); sm = summary(ds, ss)
        snaps.append(dict(iteration=tt, eta_exit=eta_exit(ss), x_terminal_shock=sm['x_terminal_shock'],
                          rec_isolator_end=sm['rec_isolator_end'], rec_diffuser_exit=sm['rec_diffuser_exit'],
                          rec_outlet=sm['rec_outlet'], T0_outlet=sm['T0_outlet'], mdot_outlet=sm['mdot_outlet']))
    unsteady['snapshots'] = snaps
    M['reacting'] = dict(
        model='infinitelyFastChemistry (mixed-is-burnt), CH4 + 2 O2 -> CO2 + 2 H2O, unity turbulent Lewis number',
        unsteadiness=unsteady,
        iteration=dC['time'], mdot_air=D['mdot_air'], mdot_fuel=mf_in, phi_global=D['phi'],
        combustion_efficiency_exit_plane_C_in_CO2=eta_c,
        combustion_efficiency_note='mixing-limited (chemistry infinitely fast): fraction of exit carbon that is burnt; average field, snapshots in unsteadiness.snapshots',
        T_max=float(dC['T'].max()), T0_combustor_exit_massavg=T0_out, T_combustor_exit_massavg=float(sC['Tm'][-1]),
        T_ad_complete_combustion_ref=Tad,
        T0_rise_actual=T0_out - FS['T0'], T0_rise_complete=Tad - FS['T0'],
        heat_release_fraction_from_T0=(T0_out - FS['T0'])/(Tad - FS['T0']),
        convergence_status='UNCONVERGED / oscillating: exit-plane and thrust numbers are indicative only',
        element_balance_out_over_in=dict(C=Co/Cin, H=Ho/Hin, O=Oo/Oin,
            note='NOT closed: LTS pseudo-time run is not converged (fuel still accumulating in the step recirculation '
                 'zone); local element conservation verified separately (Z_C = Z_H = Z_N2 within 0.01)'),
        sumY_min=float(sumY.min()), sumY_max=float(sumY.max()),
        mass_balance_out_over_in=mdot_e/(D['mdot_air'] + mf_in),
        p0_combustor_exit_over_p0inf=p0e/FS['p0'], gamma_exit=ge, R_exit=Re,
        ideal_nozzle=dict(note='INDICATIVE ONLY (unconverged reacting field). 1-D isentropic nozzle from combustor-exit mass-averaged p0, T0, full expansion to p_inf; '
                               'internal flow path only (no external/cowl drag); not computed by CFD',
                          V_exit=Ve, net_thrust_N_per_m_span_full_model=F_slab*span_factor,
                          specific_thrust_N_s_per_kg_air=F_slab/D['mdot_air'],
                          Isp_fuel_s=F_slab/(mf_in*9.80665)))
    json.dump(M, open(os.path.join(OUT, 'metrics.json'), 'w'), indent=2, default=float)
    print(json.dumps(M, indent=2, default=float)[:6000])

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
