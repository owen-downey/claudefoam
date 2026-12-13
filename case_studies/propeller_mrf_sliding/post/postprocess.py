#!/usr/bin/env python3
"""Quick post-processing pass for propeller_mrf_sliding (cfd-post-arbitrary step 1-2, 4).

Reads the function-object histories that each stage actually wrote, computes propeller metrics,
runs plausibility checks against the BEMT/actuator-disc reference and writes:
  results/convergence_mrf.png, results/forces_sliding.png, results/metrics.json
Usage: postprocess.py            (from anywhere)
Conventions: thrust T = -Fx (freestream +x, thrust towards -x); shaft torque Q = -Mx (fluid moment on the
rotor opposes +omega about +x); power P = Q*omega; KT = T/(rho n^2 D^4); KQ = Q/(rho n^2 D^5);
eta = J KT / (2 pi KQ). Forces are integrated by the forces FO with rhoInf = 1.2 kg/m^3.
"""
import glob, json, math, os, re, subprocess, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, 'results'); os.makedirs(RES, exist_ok=True)
UINF, RPM, D, RHO = 10.0, 2000.0, 0.4, 1.2
N = RPM / 60; OMEGA = 2 * math.pi * N; J = UINF / (N * D)
C1, C2, C3, INK, INK2, GRID = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e5e5e5'
plt.rcParams.update({'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.spines.top': False,
                     'axes.spines.right': False, 'font.size': 10, 'lines.linewidth': 2, 'figure.dpi': 130})


def nums(line):
    return [float(v) for v in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', line)]


def read_dat(case, fo, fname):
    """Concatenate postProcessing/<fo>/<t>/<fname> over restart directories, later restarts win."""
    rows = []
    dirs = sorted(glob.glob(f'{case}/postProcessing/{fo}/*'), key=lambda p: float(os.path.basename(p)))
    for d in dirs:
        f = f'{d}/{fname}'
        if not os.path.exists(f): continue
        r = [nums(l) for l in open(f) if l.strip() and not l.startswith('#')]
        r = [x for x in r if x]
        if r:
            t0 = r[0][0]
            rows = [x for x in rows if x[0] < t0] + r
    return np.array(rows)


def forces(case):
    a = read_dat(case, 'forcesProp', 'forces.dat')
    if a.size == 0: return None
    t = a[:, 0]; Fp, Fv, Mp, Mv = a[:, 1:4], a[:, 4:7], a[:, 7:10], a[:, 10:13]
    F, M = Fp + Fv, Mp + Mv
    return dict(t=t, T=-F[:, 0], Q=-M[:, 0], Tp=-Fp[:, 0], Tv=-Fv[:, 0], Fy=F[:, 1], Fz=F[:, 2])


def flows(case):
    out = {}
    for nm in ('flowInlet', 'flowOutlet'):
        a = read_dat(case, nm, 'surfaceFieldValue.dat')
        out[nm] = a
    return out


def residuals(log):
    res = {}
    it = 0
    if not os.path.exists(log): return res, 0
    for l in open(log):
        if l.startswith('Time ='): it += 1
        m = re.search(r'Solving for (\w+), Initial residual = ([\d.eE+-]+)', l)
        if m:
            k = m.group(1)
            res.setdefault(k, {})
            res[k].setdefault(it, float(m.group(2)))  # first solve of the iteration
    return res, it


def coeffs(T, Q):
    KT, KQ = T / (RHO * N**2 * D**4), Q / (RHO * N**2 * D**5)
    return KT, KQ, J * KT / (2 * math.pi * KQ) if KQ > 0 else float('nan')


def window_stats(x, frac):
    n = max(1, int(len(x) * frac)); w = x[-n:]
    return float(w.mean()), float(w.std()), float(w.min()), float(w.max())


bemt = json.load(open(f'{ROOT}/post/bemt.json')) if os.path.exists(f'{ROOT}/post/bemt.json') else None
metrics = {'operating_point': dict(Uinf=UINF, rpm=RPM, D=D, rho=RHO, J=J, tip_speed=OMEGA * D / 2,
                                   tip_mach=math.hypot(OMEGA * D / 2, UINF) / 343.0,
                                   Re_c075=math.hypot(OMEGA * 0.15, UINF) * 0.0468 / 1.5e-5)}
checks = []

# ---------------- stage 1: MRF ----------------
mrf = f'{ROOT}/mrf'
f = forces(mrf)
if f is not None:
    res, nit = residuals(f'{mrf}/log.foamRun')
    T, s_T, Tlo, Thi = window_stats(f['T'], 0.1); Q, s_Q, Qlo, Qhi = window_stats(f['Q'], 0.1)
    KT, KQ, eta = coeffs(T, Q)
    fl = flows(mrf)
    qin = fl['flowInlet'][-1, 1] if fl['flowInlet'].size else float('nan')
    qout = fl['flowOutlet'][-1, 1] if fl['flowOutlet'].size else float('nan')
    m = dict(iterations=int(f['t'][-1]), thrust_N=T, thrust_std_last10pct=s_T, thrust_range=[Tlo, Thi],
             torque_Nm=Q, torque_std_last10pct=s_Q, power_W=Q * OMEGA, KT=KT, KQ=KQ, eta=eta,
             thrust_pressure_part=float(f['Tp'][-1]), thrust_viscous_part=float(f['Tv'][-1]),
             side_force_N=[float(f['Fy'][-1]), float(f['Fz'][-1])],
             inlet_flow_m3s=qin, outlet_flow_m3s=qout,
             mass_imbalance_pct=100 * (qin + qout) / abs(qin) if qin == qin else None,
             final_initial_residuals={k: v[max(v)] for k, v in res.items()},
             model='MRF frozen rotor (steady, absolute-velocity formulation), kOmegaSST + wall functions',
             confidence='indicative')
    metrics['mrf'] = m
    # convergence figure: residuals | thrust | torque (separate y-axes = separate panels)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    cols = {'Ux': C1, 'p': C2, 'k': C3, 'omega': '#6a4ce2'}
    for k, c in cols.items():
        if k in res:
            ks = sorted(res[k]); ax[0].semilogy(ks, [res[k][i] for i in ks], color=c, lw=1.2, label=k)
    ax[0].set_xlabel('iteration'); ax[0].set_ylabel('initial residual'); ax[0].legend(frameon=False, ncol=2)
    ax[0].set_title('MRF residuals', loc='left', color=INK)
    ax[1].plot(f['t'], f['T'], color=C1)
    if bemt: ax[1].axhline(bemt['T'], color=INK2, ls='--', lw=1); ax[1].text(f['t'][0], bemt['T'], ' BEMT estimate', color=INK2, va='bottom', fontsize=8)
    ax[1].set_ylim(min(0, np.percentile(f['T'], 2)), 1.3 * max(np.percentile(f['T'], 98), bemt['T'] if bemt else 0))
    ax[1].set_xlabel('iteration'); ax[1].set_ylabel('thrust T [N]'); ax[1].set_title('Thrust (-Fx)', loc='left', color=INK)
    ax[2].plot(f['t'], f['Q'], color=C2)
    if bemt: ax[2].axhline(bemt['Q'], color=INK2, ls='--', lw=1); ax[2].text(f['t'][0], bemt['Q'], ' BEMT estimate', color=INK2, va='bottom', fontsize=8)
    ax[2].set_ylim(min(0, np.percentile(f['Q'], 2)), 1.3 * max(np.percentile(f['Q'], 98), bemt['Q'] if bemt else 0))
    ax[2].set_xlabel('iteration'); ax[2].set_ylabel('shaft torque Q [N m]'); ax[2].set_title('Torque (-Mx)', loc='left', color=INK)
    fig.suptitle(f'Stage 1 - steady MRF (frozen rotor): final T = {T:.2f} N, Q = {Q:.3f} N m, eta = {eta:.2f}',
                 x=0.01, ha='left', color=INK)
    fig.tight_layout(); fig.savefig(f'{RES}/convergence_mrf.png'); plt.close(fig)

# ---------------- stage 2: sliding mesh ----------------
sl = f'{ROOT}/sliding'
f = forces(sl)
if f is not None and len(f['t']) > 10:
    deg = f['t'] * RPM / 60 * 360
    rev = 1 / N
    last = f['t'] > f['t'][-1] - rev + 1e-9            # last whole revolution
    T, Q = float(f['T'][last].mean()), float(f['Q'][last].mean())
    KT, KQ, eta = coeffs(T, Q)
    # revolution-by-revolution means (periodicity / settling check)
    revmeans = []
    for k in range(int(f['t'][-1] / rev + 1e-6)):
        sel = (f['t'] > k * rev) & (f['t'] <= (k + 1) * rev + 1e-12)
        if sel.sum() > 10: revmeans.append([k + 1, float(f['T'][sel].mean()), float(f['Q'][sel].mean())])
    # blade-passing content in the last revolution
    x = f['T'][last] - T
    spec = np.abs(np.fft.rfft(x)); fr = np.fft.rfftfreq(len(x), d=np.median(np.diff(f['t'][last])))
    fdom = float(fr[1 + np.argmax(spec[1:])]) if len(spec) > 2 else float('nan')
    fl = flows(sl)
    qin = fl['flowInlet'][-1, 1] if fl['flowInlet'].size else float('nan')
    qout = fl['flowOutlet'][-1, 1] if fl['flowOutlet'].size else float('nan')
    metrics['sliding'] = dict(
        time_s=float(f['t'][-1]), revolutions=float(f['t'][-1] / rev), steps=len(f['t']),
        thrust_N_lastrev_mean=T, thrust_N_lastrev_std=float(f['T'][last].std()),
        thrust_N_lastrev_range=[float(f['T'][last].min()), float(f['T'][last].max())],
        torque_Nm_lastrev_mean=Q, torque_Nm_lastrev_std=float(f['Q'][last].std()),
        power_W=Q * OMEGA, KT=KT, KQ=KQ, eta=eta, per_revolution_means_T_Q=revmeans,
        dominant_thrust_fluctuation_Hz=fdom, blade_passing_Hz=3 * N,
        side_force_lastrev_mean_N=[float(f['Fy'][last].mean()), float(f['Fz'][last].mean())],
        inlet_flow_m3s=qin, outlet_flow_m3s=qout,
        mass_imbalance_pct=100 * (qin + qout) / abs(qin) if qin == qin else None,
        model='transient sliding mesh (solidBody rotation + nonConformal couple), 1 deg/step, Euler, kOmegaSST + wall functions',
        confidence='indicative')
    fig, ax = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)
    ax[0].plot(deg / 360, f['T'], color=C1, lw=1.2)
    ax[1].plot(deg / 360, f['Q'], color=C2, lw=1.2)
    if 'mrf' in metrics:
        ax[0].axhline(metrics['mrf']['thrust_N'], color=INK2, ls='--', lw=1)
        ax[0].text(0.02, metrics['mrf']['thrust_N'], 'MRF steady', color=INK2, va='bottom', fontsize=8)
        ax[1].axhline(metrics['mrf']['torque_Nm'], color=INK2, ls='--', lw=1)
        ax[1].text(0.02, metrics['mrf']['torque_Nm'], 'MRF steady', color=INK2, va='bottom', fontsize=8)
    for a_ in ax: a_.axvspan(deg[last][0] / 360, deg[-1] / 360, color='#f2f2f2', zorder=0)
    ax[0].text(deg[last][0] / 360, ax[0].get_ylim()[1], ' averaging window', color=INK2, va='top', fontsize=8)
    ax[0].set_ylabel('thrust T [N]'); ax[1].set_ylabel('shaft torque Q [N m]'); ax[1].set_xlabel('rotor revolutions')
    fig.suptitle(f'Stage 2 - sliding mesh (transient): last-revolution mean T = {T:.2f} N, Q = {Q:.3f} N m',
                 x=0.01, ha='left', color=INK)
    fig.tight_layout(); fig.savefig(f'{RES}/forces_sliding.png'); plt.close(fig)

# ---------------- spanwise loading (MRF, pressure part) vs BEMT ----------------
rl = f'{ROOT}/post/radial_mrf.json'
if os.path.exists(rl) and bemt and 'mrf' in metrics:
    R = json.load(open(rl))
    metrics['mrf']['radial_loading_pressure_integral_N'] = R['T_pressure_total']
    checks.append(dict(stage='mrf', check='surface-integrated pressure thrust matches forces FO (< 0.5 %)',
                       ok=bool(abs(R['T_pressure_total'] / metrics['mrf']['thrust_pressure_part'] - 1) < 0.005),
                       value=[R['T_pressure_total'], metrics['mrf']['thrust_pressure_part']]))
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    ax.plot(np.array(R['r']) / 0.2, R['dTdr_pressure'], color=C1, marker='o', ms=4, label='CFD, MRF (pressure part)')
    ax.plot(np.array(bemt['r'][:-1]) / 0.2, bemt['dTdr'][:-1], color=C2, label='BEMT (model polar; tip element r/R>0.99 omitted)')
    ax.axhline(0, color=INK2, lw=0.8)
    ax.set_xlabel('r / R'); ax.set_ylabel('dT/dr [N/m]  (3 blades)')
    ax.legend(frameon=False, loc='upper left')
    ax.set_title('Spanwise thrust loading, steady MRF vs blade-element momentum theory', loc='left', color=INK)
    fig.tight_layout(); fig.savefig(f'{RES}/radial_thrust_loading.png'); plt.close(fig)

# ---------------- plausibility checks ----------------
if bemt:
    metrics['bemt_reference'] = {k: bemt[k] for k in ['T', 'Q', 'P', 'KT', 'KQ', 'eta', 'CT_disc', 'eta_ideal',
                                                      'U_far_wake']}
for st in ('mrf', 'sliding'):
    if st not in metrics: continue
    m = metrics[st]
    T = m.get('thrust_N', m.get('thrust_N_lastrev_mean')); Q = m.get('torque_Nm', m.get('torque_Nm_lastrev_mean'))
    CT = T / (0.5 * RHO * UINF**2 * math.pi * (D / 2)**2)
    eta_ideal = 2 / (1 + math.sqrt(1 + CT)) if CT > -1 else float('nan')
    checks.append(dict(stage=st, check='thrust positive (propeller pushes air to +x)', ok=bool(T > 0), value=T))
    checks.append(dict(stage=st, check='torque positive (fluid opposes +omega)', ok=bool(Q > 0), value=Q))
    checks.append(dict(stage=st, check='eta below actuator-disc ideal efficiency', ok=bool(m['eta'] < eta_ideal),
                       value=[m['eta'], eta_ideal]))
    if m.get('mass_imbalance_pct') is not None:
        checks.append(dict(stage=st, check='inlet/outlet volume balance < 0.1 %', ok=bool(abs(m['mass_imbalance_pct']) < 0.1),
                           value=m['mass_imbalance_pct']))
    if bemt:
        checks.append(dict(stage=st, check='thrust within +-35 % of BEMT (model polar, indicative)',
                           ok=bool(abs(T / bemt['T'] - 1) < 0.35), value=T / bemt['T']))
        checks.append(dict(stage=st, check='torque within +-35 % of BEMT (model polar, indicative)',
                           ok=bool(abs(Q / bemt['Q'] - 1) < 0.35), value=Q / bemt['Q']))
    sf = m.get('side_force_N', m.get('side_force_lastrev_mean_N'))
    checks.append(dict(stage=st, check='net side force small vs thrust (3-fold symmetry) < 5 %',
                       ok=bool(math.hypot(*sf) < 0.05 * abs(T)), value=math.hypot(*sf) / abs(T)))
if 'mrf' in metrics and 'sliding' in metrics:
    r = metrics['sliding']['thrust_N_lastrev_mean'] / metrics['mrf']['thrust_N']
    checks.append(dict(stage='both', check='sliding-mesh mean thrust within 10 % of MRF', ok=bool(abs(r - 1) < 0.1), value=r))
metrics['checks'] = checks
json.dump(metrics, open(f'{RES}/metrics.json', 'w'), indent=1, default=float)
for c in checks: print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['stage']:8s} {c['check']}: {c['value']}")
for st in ('mrf', 'sliding'):
    if st in metrics:
        print(st, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in metrics[st].items()
                   if k in ('thrust_N', 'torque_Nm', 'thrust_N_lastrev_mean', 'torque_Nm_lastrev_mean', 'power_W', 'KT', 'KQ', 'eta', 'mass_imbalance_pct', 'iterations', 'revolutions')})
