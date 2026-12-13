#!/usr/bin/env python3
"""Post-process a cube_in_channel case.
  postprocess.py <caseDir>            quick pass: numbers + checks -> results/metrics.json
  postprocess.py <caseDir> --final    also the PNG plots (contours, streamlines)
  postprocess.py --compare d1 d2 ...  mesh-level table
Add --clean to delete the VTK/ export afterwards (saves disk)."""
import sys, os, re, json, glob, shutil, subprocess
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy as v2n

RHO, U0, A_REF, H = 1.2, 10.0, 0.01, 0.1
A_IN = 0.4*0.6


def num_rows(path):
    rows = []
    for ln in open(path):
        if ln.startswith('#') or not ln.strip(): continue
        rows.append([float(t) for t in re.findall(r'[-+]?\d[\d.]*(?:[eE][-+]?\d+)?', ln.replace('(', ' ').replace(')', ' '))])
    return np.array(rows)


def latest(pattern):
    return sorted(glob.glob(pattern), key=lambda p: int(re.findall(r'/(\d+)/', p)[0]))[-1]


def residuals(log):
    res, cur = {}, 0
    for ln in open(log):
        m = re.match(r'Time = (\d+)s', ln)
        if m: cur = int(m.group(1)); continue
        m = re.search(r'Solving for (\w+), Initial residual = ([\d.eE+-]+)', ln)
        if m and cur: res.setdefault(m.group(1), {})[cur] = float(m.group(2))
    return res


def read(path):
    r = vtk.vtkGenericDataObjectReader(); r.SetFileName(path); r.Update()
    return r.GetOutput()


def patch_stats(case, name, t):
    """area, area-avg p, flux Q, flux-weighted total pressure for an x-normal patch"""
    pd = read(f'{case}/VTK/{name}/{name}_{t}.vtk')
    cs = vtk.vtkCellSizeFilter(); cs.SetInputData(pd); cs.ComputeAreaOn(); cs.Update()
    o = cs.GetOutput(); cd = o.GetCellData()
    a = v2n(cd.GetArray('Area')); U = v2n(cd.GetArray('U')); p = v2n(cd.GetArray('p'))
    ux = np.abs(U[:, 0]); p0 = p + 0.5*(U**2).sum(1)
    return dict(area=a.sum(), p=(p*a).sum()/a.sum(), Q=(ux*a).sum(),
                p0=(p0*ux*a).sum()/(ux*a).sum(), mom=(ux**2*a).sum(), umean=(ux*a).sum()/a.sum())


def probe_grid(internal, xs, ys, zs):
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
    pts = vtk.vtkPoints()
    for x, y, z in zip(X.ravel(), Y.ravel(), Z.ravel()): pts.InsertNextPoint(x, y, z)
    poly = vtk.vtkPolyData(); poly.SetPoints(pts)
    pf = vtk.vtkProbeFilter(); pf.SetInputData(poly); pf.SetSourceData(internal); pf.Update()
    o = pf.GetOutput()
    ok = v2n(o.GetPointData().GetArray('vtkValidPointMask')).astype(bool)
    out = {n: v2n(o.GetPointData().GetArray(n)) for n in ('U', 'p', 'k')}
    shp = X.shape
    return ({k: v.reshape(shp + v.shape[1:]) for k, v in out.items()}, ok.reshape(shp))


def quick(case):
    case = os.path.abspath(case); name = os.path.basename(case)
    res = {'case': name}
    if not glob.glob(f'{case}/VTK/*.vtk'):
        subprocess.run(['bash', '-c', "source /opt/openfoam13/etc/bashrc; cd '%s'; foamToVTK -latestTime "
                        "-fields '(U p k omega nut yPlus)' > log.foamToVTK 2>&1" % case], check=True)
    t = max(int(re.findall(r'_(\d+)\.vtk', f)[0]) for f in glob.glob(f'{case}/VTK/*_*.vtk'))
    res['time'] = t
    res['cells'] = int(re.search(r'cells:\s+(\d+)', open(f'{case}/log.checkMesh').read()).group(1))
    res['checkMesh_ok'] = 'Mesh OK' in open(f'{case}/log.checkMesh').read()

    fc = num_rows(latest(f'{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'))
    it, cd, cl = fc[:, 0], fc[:, 2], fc[:, 3]
    for n in (100, 200):
        s = it > it.max()-n
        res[f'Cd_mean_last{n}'] = cd[s].mean(); res[f'Cd_std_last{n}'] = cd[s].std()
        res[f'Cd_min_last{n}'] = cd[s].min(); res[f'Cd_max_last{n}'] = cd[s].max()
        res[f'Cl_mean_last{n}'] = cl[s].mean()
    res['Cd_final'] = cd[-1]
    # forces.dat columns: t, pressure(3), viscous(3), moments(6); total = pressure + viscous
    def tot(path, rows):
        f = num_rows(latest(path))[rows]
        return f[:, 1:4]+f[:, 4:7], f[:, 1:4], f[:, 4:7]
    f = num_rows(latest(f'{case}/postProcessing/forcesCube/*/forces.dat'))
    s = f[:, 0] > f[:, 0].max()-200
    T, P, V = tot(f'{case}/postProcessing/forcesCube/*/forces.dat', s)
    res['Fx_cube_N'] = T[:, 0].mean(); res['Fx_pressure_N'] = P[:, 0].mean(); res['Fx_viscous_N'] = V[:, 0].mean()
    res['Fx_cube_N_std'] = T[:, 0].std()
    res['Fy_cube_N'] = T[:, 1].mean(); res['Fz_cube_N_mean'] = T[:, 2].mean()
    res['Fz_cube_N_rms'] = float(np.sqrt((T[:, 2]**2).mean()))
    res['Fz_cube_N_final'] = T[-1, 2]
    Tf, _, _ = tot(f'{case}/postProcessing/forcesFloor/*/forces.dat', slice(None))
    res['Fx_floor_N'] = Tf[-40:, 0].mean()   # last 200 its (5-it output)
    res['Cd_from_force'] = res['Fx_cube_N']/(0.5*RHO*U0**2*A_REF)

    i, o = patch_stats(case, 'inlet', t), patch_stats(case, 'outlet', t)
    res['dp_static_Pa'] = RHO*(i['p']-o['p'])
    res['dp_total_Pa'] = RHO*(i['p0']-o['p0'])
    res['massflow_in_m3s'] = i['Q']; res['massflow_out_m3s'] = o['Q']
    res['mass_imbalance_pct'] = 100*(o['Q']-i['Q'])/i['Q']
    # x-momentum balance on the whole domain: sum of wall forces vs pressure+momentum change
    lhs = RHO*((i['p']-o['p'])*A_IN + (i['mom']-o['mom']))
    Tc, _, _ = tot(f'{case}/postProcessing/forcesCube/*/forces.dat', slice(None))
    res['momentum_balance_N'] = dict(inlet_minus_outlet_final_fields=lhs,
        cube_plus_floor_final_iteration=Tc[-1, 0]+Tf[-1, 0], cube_plus_floor_mean_last200=res['Fx_cube_N']+res['Fx_floor_N'])

    yp = open(latest(f'{case}/postProcessing/yPlus/*/yPlus.dat')).read().splitlines()
    last = [l.split() for l in yp if not l.startswith('#')][-2:]
    res['yPlus_last'] = {l[1]: dict(min=float(l[2]), max=float(l[3]), avg=float(l[4])) for l in last}

    # near-floor Ux on z=0 -> separation / reattachment locations
    internal = read(f'{case}/VTK/{name}_{t}.vtk')
    xs = np.linspace(-0.3, 0.9, 2401)
    d, ok = probe_grid(internal, xs, [0.0015], [1e-6])
    ux = d['U'][:, 0, 0, 0]; ok = ok[:, 0, 0]
    def crossings(a, b, sign):
        idx = [k for k in range(len(xs)-1) if ok[k] and ok[k+1] and xs[k] >= a and xs[k+1] <= b
               and ux[k]*ux[k+1] < 0 and np.sign(ux[k+1]-ux[k]) == sign]
        return [round(float(xs[k] - ux[k]*(xs[k+1]-xs[k])/(ux[k+1]-ux[k])), 4) for k in idx]
    res['upstream_floor_separation_x'] = crossings(-0.3, -0.05, -1)
    res['wake_reattachment_x'] = crossings(0.05, 0.9, +1)
    if res['wake_reattachment_x']:
        res['wake_Lr_over_H_from_rear_face'] = (res['wake_reattachment_x'][0]-0.05)/H
    # roof recirculation: Ux 1.5 mm above roof on z=0
    d, ok = probe_grid(internal, np.linspace(-0.05, 0.05, 201), [0.1015], [1e-6])
    uxr = d['U'][:, 0, 0, 0]
    res['roof_reverse_flow_fraction'] = float((uxr < 0).mean())
    os.makedirs(f'{case}/results', exist_ok=True)
    json.dump(res, open(f'{case}/results/metrics.json', 'w'), indent=1)
    return res, case, t, internal


def final(case, t, internal, res):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    name = os.path.basename(case)
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})

    # 1. convergence
    r = residuals(f'{case}/log.foamRun')
    fc = num_rows(latest(f'{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'))
    fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    for k, c in zip(['Ux', 'Uy', 'Uz', 'p', 'k', 'omega'],
                    ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b']):
        it = sorted(r[k]); ax[0].semilogy(it, [r[k][i] for i in it], label=k, color=c, lw=1.2)
    ax[0].set_ylabel('initial residual'); ax[0].legend(ncol=6, frameon=False, loc='upper right')
    ax[0].set_title(f'{name}: convergence history (SIMPLE, kOmegaSST)')
    ax[1].plot(fc[:, 0], fc[:, 2], color='#1f77b4', lw=1.2, label='Cd')
    m = fc[:, 0] > fc[:, 0].max()-100
    ax[1].hlines(fc[m, 2].mean(), fc[m, 0].min(), fc[m, 0].max(), color='k', lw=2,
                 label=f"mean of last 100 its = {fc[m, 2].mean():.3f}")
    ax[1].set_ylabel('Cd (A=H², U=10 m/s)'); ax[1].set_xlabel('iteration'); ax[1].legend(frameon=False)
    ax[1].set_ylim(0, 1.9)
    fig.tight_layout(); fig.savefig(f'{case}/results/convergence.png', dpi=150); plt.close(fig)

    # 2. symmetry plane z=0: p contour + streamlines
    def plane_z(x0, x1, y1, dx):
        xs = np.arange(x0, x1+dx/2, dx); ys = np.arange(0, y1+dx/2, dx)
        d, ok = probe_grid(internal, xs, ys, [1e-6])
        return xs, ys, d['U'][:, :, 0, :].transpose(1, 0, 2), d['p'][:, :, 0].T*RHO, ok[:, :, 0].T
    fig, axs = plt.subplots(2, 1, figsize=(10, 8), gridspec_kw={'height_ratios': [0.45, 1]}, constrained_layout=True)
    for a, (x0, x1, y1, dx, dens) in zip(axs, [(-0.3, 0.9, 0.4, 0.002, 1.6), (-0.15, 0.45, 0.2, 0.001, 2.6)]):
        xs, ys, U, p, ok = plane_z(x0, x1, y1, dx)
        p = np.where(ok, p, np.nan)
        lim = 0.6*np.nanmax(np.abs(p))
        cf = a.contourf(xs, ys, p, levels=np.linspace(-lim, lim, 25), cmap='RdBu_r', extend='both')
        ux = np.where(ok, U[:, :, 0], 0); uy = np.where(ok, U[:, :, 1], 0)
        a.streamplot(xs, ys, ux, uy, color='k', linewidth=0.6, density=dens, arrowsize=0.7)
        a.add_patch(Rectangle((-0.05, 0), 0.1, 0.1, fc='0.6', ec='k', zorder=5))
        a.set_aspect('equal'); a.set_ylabel('y [m]')
    fig.colorbar(cf, ax=list(axs), label='static p  [Pa, gauge]', pad=0.01, shrink=0.8)
    axs[1].set_xlabel('x [m]')
    axs[0].set_title('Symmetry plane z = 0: pressure and streamlines (top: full domain, bottom: zoom)')
    fig.savefig(f'{case}/results/centerplane_pressure_streamlines.png', dpi=150); plt.close(fig)

    # 3. y = 0.05 m plane: |U|
    dx = 0.002
    xs = np.arange(-0.3, 0.9+dx/2, dx); zs = np.arange(-0.3, 0.3+dx/2, dx)
    d, ok = probe_grid(internal, xs, [0.05], zs)
    mag = np.linalg.norm(d['U'][:, 0, :, :], axis=-1).T; okp = ok[:, 0, :].T
    mag = np.where(okp, mag, np.nan)
    fig, ax = plt.subplots(2, 1, figsize=(10, 7.5), gridspec_kw={'height_ratios': [0.5, 1]}, constrained_layout=True)
    for a, (x0, x1, z1) in zip(ax, [(-0.3, 0.9, 0.3), (-0.15, 0.45, 0.2)]):
        cf = a.contourf(xs, zs, mag, levels=np.linspace(0, 1.3*U0, 27), cmap='viridis', extend='max')
        a.add_patch(Rectangle((-0.05, -0.05), 0.1, 0.1, fc='0.7', ec='k', zorder=5))
        a.set_xlim(x0, x1); a.set_ylim(-z1, z1); a.set_aspect('equal'); a.set_ylabel('z [m]')
    fig.colorbar(cf, ax=list(ax), label='|U| [m/s]', pad=0.01, shrink=0.8)
    ax[1].set_xlabel('x [m]')
    ax[0].set_title('Horizontal slice y = 0.05 m (mid-cube height): velocity magnitude')
    fig.savefig(f'{case}/results/slice_y0p05_velocity.png', dpi=150); plt.close(fig)


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == '--compare':
        keys = ['cells', 'Cd_mean_last100', 'Cd_std_last100', 'Fx_cube_N', 'dp_static_Pa', 'dp_total_Pa',
                'wake_Lr_over_H_from_rear_face']
        rs = [json.load(open(f'{c}/results/metrics.json')) for c in a[1:]]
        print(f"{'case':26s}" + ''.join(f'{k[:18]:>20s}' for k in keys))
        for r in rs: print(f"{r['case']:26s}" + ''.join(f'{r.get(k, float("nan")):20.4g}' for k in keys))
        sys.exit()
    res, case, t, internal = quick(a[0])
    print(json.dumps(res, indent=1))
    if '--final' in a: final(case, t, internal, res)
    if '--clean' in a: shutil.rmtree(f'{case}/VTK')
