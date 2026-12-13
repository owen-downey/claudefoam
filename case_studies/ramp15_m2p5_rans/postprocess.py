#!/usr/bin/env python3
"""Mach contours, shock pressure ratio, wall pressure and convergence for the 15 deg ramp.
Reads VTK/ (foamToVTK -latestTime) and the solver logs in the current case directory."""
import glob, json, math, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from scipy.optimize import brentq
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
case = os.path.basename(here)
os.makedirs('results', exist_ok=True)
M1, pinf, th, g = 2.5, 101325.0, math.radians(15), 1.4

# ---- inviscid oblique-shock theory (weak solution) ----
def theta_of(b):
    return math.atan(2/math.tan(b)*(M1**2*math.sin(b)**2 - 1)/(M1**2*(g + math.cos(2*b)) + 2))
beta = brentq(lambda b: theta_of(b) - th, math.asin(1/M1) + 1e-6, math.radians(64))
Mn1 = M1*math.sin(beta)
pr_th = 1 + 2*g/(g+1)*(Mn1**2 - 1)
Mn2 = math.sqrt((1 + 0.5*(g-1)*Mn1**2)/(g*Mn1**2 - 0.5*(g-1)))
M2_th = Mn2/math.sin(beta - th)

def read(path):
    r = vtk.vtkDataSetReader() if False else vtk.vtkGenericDataObjectReader()
    r.SetFileName(path)
    r.ReadAllScalarsOn(); r.ReadAllVectorsOn(); r.ReadAllFieldsOn()
    r.Update()
    return r.GetOutput()

def latest(pattern):
    return max(glob.glob(pattern), key=lambda f: int(re.search(r'_(\d+)\.vtk$', f)[1]))

vol = read(latest(f'VTK/{case}_*.vtk'))
c2p = vtk.vtkCellDataToPointData(); c2p.SetInputData(vol); c2p.Update()
pvol = c2p.GetOutput()

# mid-plane slice for contours
plane = vtk.vtkPlane(); plane.SetOrigin(0, 0, 0.005); plane.SetNormal(0, 0, 1)
cut = vtk.vtkCutter(); cut.SetCutFunction(plane); cut.SetInputData(pvol)
tri = vtk.vtkTriangleFilter(); tri.SetInputConnection(cut.GetOutputPort()); tri.Update()
s = tri.GetOutput()
xy = v2n(s.GetPoints().GetData())[:, :2]
conn = v2n(s.GetPolys().GetConnectivityArray()).reshape(-1, 3)
T = Triangulation(xy[:, 0], xy[:, 1], conn)
field = lambda n: v2n(s.GetPointData().GetArray(n))

def contour(name, values, label, fname, cmap):
    fig, ax = plt.subplots(figsize=(10, 6.2))
    levels = np.linspace(values.min(), values.max(), 61)
    cf = ax.tricontourf(T, values, levels=levels, cmap=cmap)
    ax.tricontour(T, values, levels=levels[::4], colors='k', linewidths=0.35, alpha=0.5)
    x = np.array([0, min(0.2, 0.25/math.tan(beta))])
    ax.plot(x, x*math.tan(beta), 'w--', lw=1.2,
            label=f'inviscid shock, β = {math.degrees(beta):.2f}°')
    ax.fill([0, 0.2, 0.2], [0, 0, 0.2*math.tan(th)], color='0.6')
    ax.set(aspect='equal', xlim=(-0.2, 0.2), ylim=(0, 0.25), xlabel='x [m]', ylabel='y [m]',
           title=name)
    ax.legend(loc='upper left', facecolor='0.4', labelcolor='w')
    fig.colorbar(cf, ax=ax, label=label, shrink=0.85, format='%.2f')
    fig.tight_layout(); fig.savefig(f'results/{fname}', dpi=180); plt.close(fig)

contour('Mach number, M∞ = 2.5, 15° ramp, k-ω SST', field('Ma'), 'Mach', 'mach_contours.png', 'viridis')
contour('Static pressure ratio p/p∞', field('p')/pinf, 'p/p∞', 'pressure_contours.png', 'magma')

# ---- probe lines through the shock, outside the boundary layer ----
def probe(points):
    vp = vtk.vtkPoints()
    for x, y in points:
        vp.InsertNextPoint(x, y, 0.005)
    pd = vtk.vtkPolyData(); pd.SetPoints(vp)
    pf = vtk.vtkProbeFilter(); pf.SetInputData(pd); pf.SetSourceData(vol); pf.Update()
    o = pf.GetOutput().GetPointData()
    return v2n(o.GetArray('p')).copy(), v2n(o.GetArray('Ma')).copy()

ys, xs, ratios, m1s, m2s = [], [], [], [], []
for y in np.arange(0.04, 0.1201, 0.01):
    xc = y/math.tan(beta)
    x = np.linspace(xc - 0.04, xc + 0.04, 1601)
    p, Ma = probe([(xi, y) for xi in x])
    up = (x > xc - 0.035) & (x < xc - 0.015)
    dn = (x > xc + 0.015) & (x < xc + 0.035)
    p1, p2 = np.median(p[up]), np.median(p[dn])
    mid = 0.5*(p1 + p2)
    i = np.argmax((p > mid) & (x > xc - 0.015))
    ys.append(y); xs.append(x[i]); ratios.append(p2/p1)
    m1s.append(np.median(Ma[up])); m2s.append(np.median(Ma[dn]))
    if abs(y - 0.07) < 1e-6:
        line = (x, p/pinf, y)
slope = np.polyfit(ys, xs, 1)[0]
beta_cfd = math.degrees(math.atan(1/slope))
pr_line, M1_cfd, M2_cfd = np.mean(ratios), np.mean(m1s), np.mean(m2s)

fig, ax = plt.subplots(figsize=(8, 4.5))
ax.plot(line[0], line[1], color='#2a78d6', lw=2, label='CFD')
ax.axhline(1, color='0.5', ls=':', lw=1)
ax.axhline(pr_th, color='0.3', ls='--', lw=1, label=f'theory p2/p1 = {pr_th:.3f}')
ax.set(xlabel='x [m]', ylabel='p/p∞', title=f'Pressure across the shock at y = {line[2]:.2f} m')
ax.grid(alpha=0.25); ax.legend()
fig.tight_layout(); fig.savefig('results/shock_pressure_jump.png', dpi=180); plt.close(fig)

# ---- wall quantities ----
w = read(latest('VTK/wall/wall_*.vtk'))
cc = vtk.vtkCellCenters(); cc.SetInputData(w); cc.Update()
c = v2n(cc.GetOutput().GetPoints().GetData())
cd = w.GetCellData()
o = np.argsort(c[:, 0])
xw, yw = c[o, 0], c[o, 1]
pw = v2n(cd.GetArray('p'))[o]
yp = v2n(cd.GetArray('yPlus'))[o]
tau = v2n(cd.GetArray('wallShearStress'))[o]
# streamwise (wall-tangent) shear; OpenFOAM's sign is negative for attached flow
ang = np.where(xw > 0, th, 0.0)
tt = -(tau[:, 0]*np.cos(ang) + tau[:, 1]*np.sin(ang))
sel = (xw > 0.08) & (xw < 0.18)
pr_wall = pw[sel].mean()/pinf
p_up = pw[(xw > -0.08) & (xw < -0.03)].mean()/pinf
sep = xw[(tt < 0) & (xw > -0.15)]
rise = (xw > -0.05) & (xw < 0.08)
x_at = lambda f: float(xw[rise][np.argmax(pw[rise]/pinf > 1 + f*(pr_wall - 1))])

np.savetxt('results/wall_pressure.csv',
           np.c_[xw, yw, pw, pw/pinf, (pw/pinf - 1)/(0.5*g*M1**2), yp, tt],
           delimiter=',', comments='', fmt='%.6g',
           header='x_m,y_m,p_Pa,p_over_pinf,Cp,yPlus,tau_streamwise')

fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 7), sharex=True, height_ratios=[2.3, 1])
a1.plot([-0.2, 0, 0, 0.2], [1, 1, pr_th, pr_th], '--', color='0.35', lw=1.2, label='inviscid theory')
a1.plot(xw, pw/pinf, color='#2a78d6', lw=2, label='CFD, k-ω SST')
a1.set(ylabel='p_wall / p∞', title='Wall pressure profile (ramp corner at x = 0)')
a1.grid(alpha=0.25); a1.legend()
a2.plot(xw, yp, color='#2a78d6', lw=1.5)
a2.set(xlabel='x [m]', ylabel='y+', xlim=(-0.2, 0.2), ylim=(0, np.percentile(yp, 99)*1.25))
a2.grid(alpha=0.25)
fig.tight_layout(); fig.savefig('results/wall_pressure.png', dpi=180); plt.close(fig)

# ---- convergence history ----
res = {}
for log in ('log.foamRun.stage1', 'log.foamRun'):
    t = 0
    for ln in open(log):
        if ln.startswith('Time = '):
            t = int(ln.split()[2].rstrip('s'))
        m = re.search(r'Solving for (Ux|Uy|e|k|omega), Initial residual = ([\d.e+-]+)', ln)
        if m:
            res.setdefault(m[1], {})[t] = float(m[2])
hist = {}
for f in sorted(glob.glob('postProcessing/rampPressure/*/*.dat'), key=lambda f: int(f.split('/')[-2])):
    for t, v in np.loadtxt(f, ndmin=2):
        hist[int(t)] = v
ht = np.array(sorted(hist)); hv = np.array([hist[t] for t in ht])
tail = hv[ht > ht[-1] - 3000]
drift = float(np.ptp(tail)/tail.mean()*100)

fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
for n, d in res.items():
    t = sorted(d); a1.semilogy(t, [d[i] for i in t], lw=0.8, label=n)
a1.set(ylabel='initial residual', title='Convergence (second order from iteration 4000)')
a1.legend(ncol=5); a1.grid(alpha=0.25)
a2.plot(ht, hv/1000, color='#2a78d6')
a2.set(xlabel='LTS iteration', ylabel='area-avg wall p [kPa]', ylim=(150, 190))
a2.grid(alpha=0.25)
fig.tight_layout(); fig.savefig('results/convergence.png', dpi=180); plt.close(fig)

summary = dict(
    case=case, cells=vol.GetNumberOfCells(), iterations=int(ht[-1]),
    theory=dict(beta_deg=math.degrees(beta), p2_p1=pr_th, M2=M2_th),
    cfd=dict(p2_p1_wall=float(pr_wall), p2_p1_across_shock=float(pr_line), beta_deg=beta_cfd,
             M1_ahead_of_shock=float(M1_cfd), M2=float(M2_cfd), p_upstream_wall=float(p_up),
             p2_Pa=float(pr_wall*pinf), peak_wall_p_ratio=float(pw[xw > 0].max()/pinf),
             x_10pct_rise=x_at(0.1), x_90pct_rise=x_at(0.9),
             yPlus_min=float(yp.min()), yPlus_mean=float(yp.mean()), yPlus_max=float(yp.max()),
             separated_x=[float(sep.min()), float(sep.max())] if sep.size else None,
             wall_p_variation_last3000_pct=drift),
    final_residuals={n: d[max(d)] for n, d in res.items()})
json.dump(summary, open('results/summary.json', 'w'), indent=2)
print(json.dumps(summary, indent=2))
