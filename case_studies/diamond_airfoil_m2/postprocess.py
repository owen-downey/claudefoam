#!/usr/bin/env python3
"""Plots, force coefficients and plausibility checks for one diamond-wedge case.
Needs VTK/ (foamToVTK -latestTime), postProcessing/ and the solver logs."""
import glob, json, math, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n
from theory import *

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
case = os.path.basename(here)
alpha = float(re.search(r'alpha=([\d.]+)', open('log.gen').read())[1])
out = 'results/alpha0' if case == 'diamond_airfoil_m2' else 'results'
os.makedirs(out, exist_ok=True)
th = shock_expansion(alpha)
BLUE, RED = '#2a78d6', '#e34948'
title = f'M = 2, 15° half-angle diamond, α = {alpha:g}°'

def read(path):
    r = vtk.vtkGenericDataObjectReader(); r.SetFileName(path)
    r.ReadAllScalarsOn(); r.ReadAllVectorsOn(); r.ReadAllFieldsOn(); r.Update()
    return r.GetOutput()
def latest(pat):
    return max(glob.glob(pat), key=lambda f: int(re.search(r'_(\d+)\.vtk$', f)[1]))
def save(fig, name):
    fig.tight_layout(); fig.savefig(f'{out}/{name}', dpi=170); plt.close(fig)

stem = os.path.basename(latest('VTK/*.vtk')).rsplit('_', 1)[0]
vol = read(latest(f'VTK/{stem}_*.vtk'))
cd = vol.GetCellData()
p, T, U = (v2n(cd.GetArray(n)).copy() for n in ('p', 'T', 'U'))
rho = p/(R*T)
T0 = T + (U**2).sum(1)/(2*CP)
for name, a in (('p_ratio', p/PINF), ('rho', rho), ('T0', T0)):
    arr = vtk.util.numpy_support.numpy_to_vtk(a, deep=True); arr.SetName(name); cd.AddArray(arr)
grad = vtk.vtkGradientFilter(); grad.SetInputData(vol)
grad.SetInputArrayToProcess(0, 0, 0, 1, 'rho'); grad.SetResultArrayName('gradRho'); grad.Update()
vol = grad.GetOutput()
gr = np.linalg.norm(v2n(vol.GetCellData().GetArray('gradRho'))[:, :2], axis=1)
arr = vtk.util.numpy_support.numpy_to_vtk(np.log10(1 + gr), deep=True); arr.SetName('schlieren')
vol.GetCellData().AddArray(arr)

c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(vol); c2p.Update()
plane = vtk.vtkPlane(); plane.SetOrigin(0, 0, 0.005); plane.SetNormal(0, 0, 1)
cut = vtk.vtkCutter(); cut.SetCutFunction(plane); cut.SetInputData(c2p.GetOutput())
tri = vtk.vtkTriangleFilter(); tri.SetInputConnection(cut.GetOutputPort()); tri.Update()
s = tri.GetOutput()
xy = v2n(s.GetPoints().GetData())[:, :2]
TR = Triangulation(xy[:, 0], xy[:, 1], v2n(s.GetPolys().GetConnectivityArray()).reshape(-1, 3))
fld = lambda n: v2n(s.GetPointData().GetArray(n))
body_x, body_y = [0, C/2, C, C/2], [0, THICK, 0, -THICK]

def contour(values, label, ttl, name, cmap, lines=True, vlim=None, overlay=False):
    fig, ax = plt.subplots(figsize=(8.5, 7.2))
    lo, hi = vlim or (values.min(), values.max())
    lv = np.linspace(lo, hi, 81)
    cf = ax.tricontourf(TR, np.clip(values, lo, hi), levels=lv, cmap=cmap)
    if lines:
        ax.tricontour(TR, values, levels=lv[::5], colors='k', linewidths=0.3, alpha=0.5)
    ax.fill(body_x, body_y, color='0.55', zorder=3)
    if overlay:
        for sign, side in ((1, 'upper'), (-1, 'lower')):
            ang = th[side]['shock_angle_x']
            if ang:
                x = np.array([0, 0.07])
                ax.plot(x, sign*x*math.tan(math.radians(ang)), '--', color=RED, lw=1,
                        label=f'{side} LE shock, theory {ang:.1f}°')
        ax.legend(loc='upper left', fontsize=8)
    ax.set(aspect='equal', xlim=(-0.05, 0.17), ylim=(-0.11, 0.11), xlabel='x [m]', ylabel='y [m]',
           title=f'{ttl}\n{title}')
    fig.colorbar(cf, ax=ax, label=label, shrink=0.8, format='%.3g')
    save(fig, name)

contour(fld('Ma'), 'Mach', 'Mach number', 'mach.png', 'viridis')
contour(fld('p_ratio'), 'p/p∞', 'Static pressure', 'pressure.png', 'magma')
contour(fld('T'), 'T [K]', 'Static temperature', 'temperature.png', 'inferno')
sch = fld('schlieren')
contour(sch, 'log10(1+|∇ρ|)', 'Shocks and expansions (numerical schlieren)', 'shocks_schlieren.png',
        'gray_r', lines=False, vlim=(0, np.percentile(sch, 99.3)), overlay=True)
contour(fld('T0'), 'T0 [K]', 'Total temperature (should be 540 K outside the wall layers)',
        'total_temperature.png', 'coolwarm', lines=False, vlim=(500, 580))

def probe(points):
    vp = vtk.vtkPoints()
    for x, y in points:
        vp.InsertNextPoint(x, y, 0.005)
    pd = vtk.vtkPolyData(); pd.SetPoints(vp)
    pf = vtk.vtkProbeFilter(); pf.SetInputData(pd); pf.SetSourceData(vol); pf.Update()
    o = pf.GetOutput().GetPointData()
    return {n: v2n(o.GetArray(n)).copy() for n in ('p', 'T', 'U', 'Ma', 'rho', 'vtkValidPointMask')
            if o.GetArray(n) is not None}

# streamlines
gx, gy = np.linspace(-0.03, 0.15, 361), np.linspace(-0.07, 0.07, 281)
X, Y = np.meshgrid(gx, gy)
q = probe(np.c_[X.ravel(), Y.ravel()])
inside = (np.abs(Y) < np.where((X > 0) & (X < C), THICK*(1 - np.abs(X - C/2)/(C/2)), -1))
ux, uy = (np.where(inside, np.nan, q['U'][:, i].reshape(X.shape)) for i in (0, 1))
fig, ax = plt.subplots(figsize=(10, 7))
sp = ax.streamplot(gx, gy, ux, uy, color=np.hypot(ux, uy), density=1.6, linewidth=0.8, cmap='viridis')
ax.fill(body_x, body_y, color='0.55', zorder=3)
ax.set(aspect='equal', xlabel='x [m]', ylabel='y [m]', title=f'Streamlines\n{title}')
fig.colorbar(sp.lines, ax=ax, label='|U| [m/s]', shrink=0.75)
save(fig, 'streamlines.png')

# ---- leading-edge shock angle from the pressure jump ----
shock = {}
for sign, side in ((1, 'upper'), (-1, 'lower')):
    ang = th[side]['shock_angle_x']
    if not ang:
        continue
    ys, xs = [], []
    for y in np.linspace(0.025, 0.062, 8):
        xc = y/math.tan(math.radians(ang))
        x = np.linspace(xc - 0.012, xc + 0.012, 961)
        pl = probe(np.c_[x, np.full_like(x, sign*y)])['p']/PINF
        mid = 0.5*(1 + th[side]['front']['p'])
        xs.append(x[np.argmax(pl > mid)]); ys.append(y)
    shock[side] = math.degrees(math.atan(1/np.polyfit(ys, xs, 1)[0]))

# ---- surface quantities ----
w = read(latest('VTK/wedge/wedge_*.vtk'))
cc = vtk.vtkCellCenters(); cc.SetInputData(w); cc.Update()
cs = vtk.vtkCellSizeFilter(); cs.SetInputData(w); cs.Update()
pts = v2n(cc.GetOutput().GetPoints().GetData())
area = v2n(cs.GetOutput().GetCellData().GetArray('Area'))
wc = w.GetCellData()
pw, Tw, yp, tau = (v2n(wc.GetArray(n)) for n in ('p', 'T', 'yPlus', 'wallShearStress'))
surf = {}
forces = {'pressure': np.zeros(3), 'viscous': np.zeros(3)}     # Fx, Fy, nose-up moment
for sign, side in ((1, 'upper'), (-1, 'lower')):
    m = np.where(sign*pts[:, 1] > 0)[0]
    m = m[np.argsort(pts[m, 0])]
    x = pts[m, 0]
    front = x < C/2
    nx_ = np.where(front, -math.sin(HALF), math.sin(HALF))
    ny_ = np.full_like(x, sign*math.cos(HALF))
    tx = np.full_like(x, math.cos(HALF))
    ty = sign*np.where(front, math.sin(HALF), -math.sin(HALF))
    shear = -(tau[m, 0]*tx + tau[m, 1]*ty)         # positive = attached (downstream)
    for key, Fx, Fy in (('pressure', -(pw[m] - PINF)*nx_*area[m], -(pw[m] - PINF)*ny_*area[m]),
                        ('viscous', -tau[m, 0]*area[m], -tau[m, 1]*area[m])):
        forces[key] += [Fx.sum(), Fy.sum(), -((x - C/2)*Fy - pts[m, 1]*Fx).sum()]
    dist = np.where(front, x, C/2 + (x - C/2))/math.cos(HALF)
    cf_ref = np.array([vd2(d, th[side]['front' if f else 'rear']) for d, f in zip(dist, front)])
    qe = np.array([th[side]['front' if f else 'rear']['q'] for f in front])
    surf[side] = dict(x=x, p=pw[m]/PINF, cp=(pw[m] - PINF)/QINF, T=Tw[m], yp=yp[m],
                      cf=shear/qe, cf_ref=cf_ref, shear=shear)

a = math.radians(alpha)
def coeffs(F):
    return dict(Cd=(F[0]*math.cos(a) + F[1]*math.sin(a))/(QINF*C*DZ),
                Cl=(-F[0]*math.sin(a) + F[1]*math.cos(a))/(QINF*C*DZ),
                Cm=F[2]/(QINF*C*C*DZ))
cp_part, cv_part = coeffs(forces['pressure']), coeffs(forces['viscous'])

hist = {}
for f in sorted(glob.glob('postProcessing/forceCoeffs/*/*.dat'), key=lambda f: float(f.split('/')[-2])):
    head = [ln for ln in open(f) if ln.startswith('#')][-1][1:].split()
    for row in np.loadtxt(f, ndmin=2):
        hist[int(row[0])] = dict(zip(head, row))
it = np.array(sorted(hist))
H = {k: np.array([hist[i][k] for i in it]) for k in ('Cd', 'Cl', 'Cm')}
tail = it > it[-1] - 4000
final = {k: float(H[k][-1]) for k in H}
drift = {k: float(np.ptp(H[k][tail])) for k in H}

def surface_plot(key, ylabel, name, ttl, theory_key=None, invert=False, ref_key=None):
    fig, ax = plt.subplots(figsize=(9, 5))
    for side, col in (('upper', BLUE), ('lower', RED)):
        d = surf[side]
        ls = '-' if side == 'upper' or alpha else (0, (4, 3))
        ax.plot(d['x']/C, d[key], color=col, lw=1.8, ls=ls, label=f'{side}, CFD')
        if theory_key:
            f, r = th[side]['front'][theory_key], th[side]['rear'][theory_key]
            ax.plot([0, .5, .5, 1], [f, f, r, r], ':', color=col, lw=1.5, label=f'{side}, theory')
        if ref_key:
            ax.plot(d['x']/C, d[ref_key], ':', color=col, lw=1.5, label=f'{side}, van Driest II')
    if invert:
        ax.invert_yaxis()
    ax.set(xlabel='x/c', ylabel=ylabel, title=f'{ttl}\n{title}', xlim=(0, 1))
    ax.grid(alpha=0.25); ax.legend(ncol=2, fontsize=8)
    return fig, ax

fig, ax = surface_plot('cp', 'Cp', 'surface_cp.png', 'Surface pressure coefficient', 'cp', invert=True)
save(fig, 'surface_cp.png')
fig, ax = surface_plot('p', 'p/p∞', '', 'Surface pressure', 'p'); save(fig, 'surface_pressure.png')
fig, ax = surface_plot('T', 'wall temperature [K]', '', 'Adiabatic wall temperature (dotted: recovery temperature)', 'Tr')
ax.set_ylim(400, 580); save(fig, 'surface_temperature.png')
fig, ax = surface_plot('cf', 'Cf (local edge dynamic pressure)', '', 'Skin friction', ref_key='cf_ref')
ax.set_ylim(min(-0.001, min(surf[s_]['cf'].min() for s_ in surf)), 0.008); save(fig, 'skin_friction.png')
fig, ax = surface_plot('yp', 'y+', '', 'First-cell y+'); save(fig, 'yplus.png')

for side in surf:
    d = surf[side]
    np.savetxt(f'{out}/surface_{side}.csv', np.c_[d['x'], d['p'], d['cp'], d['T'], d['cf'], d['cf_ref'], d['yp']],
               delimiter=',', comments='', fmt='%.6g',
               header='x_m,p_over_pinf,Cp,Twall_K,Cf_edge,Cf_vanDriestII,yPlus')

# ---- boundary layer profiles, van Driest transformed ----
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
loglaw = {}
for side, face, xs_, col, ls in (('upper', 'front', 0.3, BLUE, '-'), ('upper', 'rear', 0.8, BLUE, '--'),
                                 ('lower', 'front', 0.3, RED, '-'), ('lower', 'rear', 0.8, RED, '--')):
    sign = 1 if side == 'upper' else -1
    d = surf[side]
    x0 = xs_*C
    y0 = sign*THICK*(1 - abs(x0 - C/2)/(C/2))
    ang = HALF if face == 'front' else -HALF
    n = np.array([-math.sin(ang), sign*math.cos(ang)]); t = np.array([math.cos(ang), sign*math.sin(ang)])
    dn = np.r_[np.geomspace(1.2e-6, 3e-3, 500)]
    q = probe(np.c_[x0 + n[0]*dn, y0 + n[1]*dn])
    ok = q['vtkValidPointMask'] > 0          # drop samples that fall just inside the body
    dn, q = dn[ok], {key_: val_[ok] for key_, val_ in q.items()}
    ut = q['U'][:, :2] @ t
    tw_ = np.interp(x0, d['x'], d['shear']); Twl = np.interp(x0, d['x'], d['T'])
    rw = np.interp(x0, d['x'], d['p'])*PINF/(R*Twl)
    utau = math.sqrt(abs(tw_)/rw)
    uvd = np.r_[0, np.cumsum(0.5*(np.sqrt(q['rho'][1:]/rw) + np.sqrt(q['rho'][:-1]/rw))*np.diff(ut))]
    uvd += ut[0]*math.sqrt(q['rho'][0]/rw)
    yplus = dn*rw*utau/mu(Twl)
    band = (yplus > 40) & (yplus < 150)
    loglaw[f'{side}_{face}'] = float(np.mean(uvd[band]/utau - (np.log(yplus[band])/0.41 + 5.0)))
    a1.semilogx(yplus, uvd/utau, color=col, ls=ls, label=f'{side} {face}, x/c={xs_}')
    a2.plot(ut/np.nanmax(ut), dn*1000, color=col, ls=ls)
yy = np.geomspace(1, 500, 100)
a1.semilogx(yy[yy < 12], yy[yy < 12], 'k:', lw=1)
a1.semilogx(yy[yy > 20], np.log(yy[yy > 20])/0.41 + 5.0, 'k:', lw=1, label='law of the wall')
a1.set(xlabel='y+', ylabel='u+ (van Driest transformed)', xlim=(1, 1500), ylim=(0, 32))
a1.legend(fontsize=8); a1.grid(alpha=0.25)
a2.set(xlabel='u / u_max', ylabel='wall-normal distance [mm]', ylim=(0, 2.5)); a2.grid(alpha=0.25)
fig.suptitle(f'Boundary-layer profiles — {title}')
save(fig, 'boundary_layer.png')

# ---- convergence ----
res = {}
for log in ('log.foamRun.stage1', 'log.foamRun'):
    t_ = 0
    for ln in open(log):
        if ln.startswith('Time = '):
            t_ = int(ln.split()[2].rstrip('s'))
        m = re.search(r'Solving for (Ux|Uy|e|k|omega), Initial residual = ([\d.e+-]+)', ln)
        if m:
            res.setdefault(m[1], {})[t_] = float(m[2])
fig, axs = plt.subplots(3, 1, figsize=(9, 9), sharex=True)
for n, d in res.items():
    k_ = sorted(d); axs[0].semilogy(k_, [d[i] for i in k_], lw=0.7, label=n)
axs[0].set(ylabel='initial residual', title=f'Convergence (second order after iteration 4000)\n{title}')
axs[0].legend(ncol=5, fontsize=8)
for ax, key, th_v in ((axs[1], 'Cd', th['Cd_wave'] + th['Cd_friction']), (axs[2], 'Cl', th['Cl'])):
    ax.plot(it, H[key], color=BLUE); ax.axhline(th_v, color='0.4', ls=':', label='theory estimate')
    span = max(0.02, 0.15*abs(final[key])); ax.set_ylim(final[key] - span, final[key] + span)
    ax.set_ylabel(key); ax.legend(fontsize=8)
for ax in axs:
    ax.grid(alpha=0.25)
axs[2].set_xlabel('LTS iteration')
save(fig, 'convergence.png')

wt = {}
for f in sorted(glob.glob('postProcessing/wallT/*/*.dat'), key=lambda f: float(f.split('/')[-2])):
    for r_ in np.loadtxt(f, ndmin=2):
        wt[int(r_[0])] = r_[1]
wi = np.array(sorted(wt)); wv = np.array([wt[i] for i in wi])
fig, ax = plt.subplots(figsize=(9, 4.5))
ax.plot(wi, wv, color=BLUE)
ax.set(xlabel='LTS iteration', ylabel='area-averaged wall T [K]', ylim=(440, 580), title=f'Wall temperature history\n{title}')
ax.grid(alpha=0.25)
save(fig, 'wall_temperature_history.png')
wallT_drift = float(np.ptp(wv[wi > wi[-1] - 4000]))

# ---- global checks ----
flux, gross = 0.0, 0.0
for name in ('inlet', 'outlet', 'top', 'bottom'):
    b = read(latest(f'VTK/{name}/{name}_*.vtk'))
    nf = vtk.vtkPolyDataNormals()
    sf = vtk.vtkCellSizeFilter(); sf.SetInputData(b); sf.Update()
    A = v2n(sf.GetOutput().GetCellData().GetArray('Area'))
    bc = b.GetCellData()
    bp, bT, bU = (v2n(bc.GetArray(n)) for n in ('p', 'T', 'U'))
    nrm = {'inlet': (-1, 0), 'outlet': (1, 0), 'top': (0, 1), 'bottom': (0, -1)}[name]
    md = bp/(R*bT)*(bU[:, 0]*nrm[0] + bU[:, 1]*nrm[1])*A
    flux += md.sum(); gross += np.abs(md).sum()
# total temperature away from the wall layers and wake
cent = vtk.vtkCellCenters(); cent.SetInputData(vol); cent.Update()
XY = v2n(cent.GetOutput().GetPoints().GetData())
ysurf = np.where((XY[:, 0] > 0) & (XY[:, 0] < C), THICK*(1 - np.abs(XY[:, 0] - C/2)/(C/2)), 0)
outer = (np.abs(XY[:, 1]) - ysurf > 0.006) | (XY[:, 0] < -0.002)
t0o = T0[outer]
asym = None
if alpha == 0:
    asym = float(np.max(np.abs(surf['upper']['p'] - surf['lower']['p'])))

summary = dict(
    case=case, alpha=alpha, cells=vol.GetNumberOfCells(), iterations=int(it[-1]),
    wallT_drift_last4000=wallT_drift, forceCoeffs=final, pressure_part=cp_part, viscous_part=cv_part, drift_last4000=drift,
    theory=dict(Cl=th['Cl'], Cd_wave=th['Cd_wave'], Cd_friction_est=th['Cd_friction'], Cm=th['Cm']),
    shock_angle_cfd=shock, shock_angle_theory={k: th[k]['shock_angle_x'] for k in shock},
    faces={f'{sd}_{fc}': dict(
        p_cfd=float(np.mean(surf[sd]['p'][sel])), p_th=th[sd][fc]['p'],
        T_cfd=float(np.mean(surf[sd]['T'][sel])), Tr=th[sd][fc]['Tr'],
        cf_ratio=float(np.mean(surf[sd]['cf'][sel]/surf[sd]['cf_ref'][sel])),
        loglaw_offset=loglaw[f'{sd}_{fc}'])
        for sd in surf for fc, (lo, hi) in (('front', (0.15, 0.45)), ('rear', (0.6, 0.9)))
        for sel in [(surf[sd]['x'] > lo*C) & (surf[sd]['x'] < hi*C)]},
    yPlus_max=float(max(surf[s_]['yp'].max() for s_ in surf)),
    yPlus_mean=float(np.mean([surf[s_]['yp'].mean() for s_ in surf])),
    separated={s_: ([float(surf[s_]['x'][surf[s_]['shear'] < 0].min()/C),
                     float(surf[s_]['x'][surf[s_]['shear'] < 0].max()/C)]
                    if (surf[s_]['shear'] < 0).any() else None) for s_ in surf},
    min_shear_Pa={s_: float(surf[s_]['shear'].min()) for s_ in surf},
    mass_imbalance_pct=float(100*abs(flux)/(gross/2)),
    T0_outer=dict(p01=float(np.percentile(t0o, 0.1)), p999=float(np.percentile(t0o, 99.9)),
                  min=float(t0o.min()), max=float(t0o.max())),
    field_range=dict(p_ratio=[float(p.min()/PINF), float(p.max()/PINF)], T=[float(T.min()), float(T.max())]),
    surface_asymmetry_p=asym,
    final_residuals={n: d[max(d)] for n, d in res.items()})
json.dump(summary, open(f'{out}/summary.json', 'w'), indent=2)
print(json.dumps(summary, indent=2))
