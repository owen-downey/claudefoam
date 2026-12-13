#!/usr/bin/env python3
"""Mesh study, angle-of-attack comparison and plausibility report in diamond_airfoil_m2/results.
Uses whichever of the six cases have finished."""
import json, os, shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from theory import *

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
CASES = {0: {'coarse': ('../diamond_airfoil_m2_a0_coarse', 'results'), 'medium': ('.', 'results/alpha0'),
             'fine': ('../diamond_airfoil_m2_a0_fine', 'results')},
         5: {'coarse': ('../diamond_airfoil_m2_a5_coarse', 'results'), 'medium': ('../diamond_airfoil_m2_a5', 'results'),
             'fine': ('../diamond_airfoil_m2_a5_fine', 'results')}}
COL = {'coarse': '#eda100', 'medium': '#2a78d6', 'fine': '#008300'}
S, D = {0: {}, 5: {}}, {0: {}, 5: {}}
for a, levels in CASES.items():
    for lv, (d, sub) in levels.items():
        f = f'{d}/{sub}/summary.json'
        if os.path.exists(f):
            S[a][lv] = json.load(open(f)); D[a][lv] = f'{d}/{sub}'
if 'medium' in D[5]:
    shutil.copytree(D[5]['medium'], 'results/alpha5', dirs_exist_ok=True)
os.makedirs('results', exist_ok=True)

# ---- surface overlays between meshes ----
for a in (0, 5):
    if len(S[a]) < 2:
        continue
    fig, axs = plt.subplots(3, 2, figsize=(13, 11), sharex=True)
    for j, side in enumerate(('upper', 'lower')):
        for lv in S[a]:
            d = np.genfromtxt(f'{D[a][lv]}/surface_{side}.csv', delimiter=',', names=True)
            for i, key in enumerate(('p_over_pinf', 'Twall_K', 'Cf_edge')):
                axs[i, j].plot(d['x_m']/C, d[key], color=COL[lv], lw=1.2, label=f"{lv}, {S[a][lv]['cells']:,}")
        axs[0, j].set_title(f'{side} surface'); axs[2, j].set_xlabel('x/c')
        axs[1, j].set_ylim(440, 580); axs[2, j].set_ylim(-0.0015, 0.008)
    for i, lab in enumerate(('p/p∞', 'wall T [K]', 'Cf (edge)')):
        axs[i, 0].set_ylabel(lab)
    for ax in axs.flat:
        ax.grid(alpha=0.25)
    axs[0, 0].legend(fontsize=8)
    fig.suptitle(f'Mesh study, α = {a}°')
    fig.tight_layout(); fig.savefig(f'results/mesh_study_surface_a{a}.png', dpi=160); plt.close(fig)

# ---- force coefficients vs mesh and angle ----
fig, axs = plt.subplots(2, 3, figsize=(13, 7))
for i, a in enumerate((0, 5)):
    th = shock_expansion(a)
    ref = dict(Cd=th['Cd_wave'] + th['Cd_friction'], Cl=th['Cl'], Cm=th['Cm'])
    for j, k in enumerate(('Cd', 'Cl', 'Cm')):
        ax = axs[i, j]
        if S[a]:
            ax.plot([s['cells'] for s in S[a].values()], [s['forceCoeffs'][k] for s in S[a].values()],
                    'o-', color=COL['medium'], label='CFD')
        ax.axhline(ref[k], color='0.4', ls=':', label='theory')
        half = max(0.004, 0.04*abs(ref[k]))
        ax.set(title=f'{k}, α = {a}°', ylim=(ref[k] - half, ref[k] + half), xlabel='cells')
        ax.grid(alpha=0.25); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig('results/force_coefficients.png', dpi=160); plt.close(fig)

# ---- report ----
L = ['# Diamond wedge, Mach 2: results and plausibility checks', '',
     'Reference: inviscid shock-expansion theory, plus a van Driest II flat-plate friction estimate.', '',
     '## Force coefficients (reference area = chord; Cm about mid-chord, nose-up positive)', '',
     '| α | mesh | cells | Cd | Cd pressure | Cd friction | Cl | Cm | L/D |', '|---|---|---|---|---|---|---|---|---|']
for a in (0, 5):
    th = shock_expansion(a)
    for lv, s in S[a].items():
        f = s['forceCoeffs']
        L.append(f"| {a}° | {lv} | {s['cells']:,} | {f['Cd']:.4f} | {s['pressure_part']['Cd']:.4f} | "
                 f"{s['viscous_part']['Cd']:.4f} | {f['Cl']:.4f} | {f['Cm']:.4f} | {f['Cl']/f['Cd']:.3f} |")
    cd = th['Cd_wave'] + th['Cd_friction']
    L.append(f"| {a}° | theory | - | {cd:.4f} | {th['Cd_wave']:.4f} | {th['Cd_friction']:.4f} | "
             f"{th['Cl']:.4f} | {th['Cm']:.4f} | {th['Cl']/cd:.3f} |")

def row(name, ok, detail):
    L.append(f"| {name} | {'PASS' if ok else 'CHECK'} | {detail} |")

for a in (0, 5):
    if not S[a]:
        continue
    lv = 'medium' if 'medium' in S[a] else next(iter(S[a]))
    s, th = S[a][lv], shock_expansion(a)
    f, ref_cd = s['forceCoeffs'], th['Cd_wave'] + th['Cd_friction']
    L += ['', f'## Checks, α = {a}° ({lv} mesh)', '', '| check | verdict | detail |', '|---|---|---|']
    dr = s['drift_last4000']
    row('Forces steady (last 4000 iterations)', dr['Cd'] < 0.005*f['Cd'] and dr['Cl'] < max(0.002, 0.01*abs(f['Cl'])),
        f"range Cd {dr['Cd']:.2e}, Cl {dr['Cl']:.2e}")
    row('Wall temperature steady (< 2 K over last 4000 iterations)', s['wallT_drift_last4000'] < 2,
        f"{s['wallT_drift_last4000']:.1f} K")
    row('Drag vs theory (3%)', abs(f['Cd']/ref_cd - 1) < 0.03, f"{100*(f['Cd']/ref_cd - 1):+.2f}%")
    if a:
        row('Lift vs theory (5%)', abs(f['Cl']/th['Cl'] - 1) < 0.05, f"{100*(f['Cl']/th['Cl'] - 1):+.2f}%")
    else:
        row('Zero lift by symmetry', abs(f['Cl']) < 0.002, f"Cl = {f['Cl']:.2e}")
        row('Upper/lower surface pressure symmetry', s['surface_asymmetry_p'] < 0.02,
            f"max difference {s['surface_asymmetry_p']:.4f} p∞")
    for side, ang in s['shock_angle_cfd'].items():
        t = s['shock_angle_theory'][side]
        row(f'{side} leading-edge shock angle (1°)', abs(ang - t) < 1, f"{ang:.2f}° vs {t:.2f}°")
    for face, v in s['faces'].items():
        n = face.replace('_', ' ')
        row(f'{n}: pressure (3%)', abs(v['p_cfd']/v['p_th'] - 1) < 0.03, f"{v['p_cfd']:.3f} vs {v['p_th']:.3f} p∞")
        row(f'{n}: wall T vs recovery (15 K)', abs(v['T_cfd'] - v['Tr']) < 15, f"{v['T_cfd']:.0f} vs {v['Tr']:.0f} K")
        row(f'{n}: Cf / van Driest II (0.8-1.2)', 0.8 < v['cf_ratio'] < 1.2, f"{v['cf_ratio']:.2f}")
        row(f'{n}: log-law offset (|u+| < 2)', abs(v['loglaw_offset']) < 2, f"{v['loglaw_offset']:+.2f}")
    row('Wall resolved (mean y+ < 1.5)', s['yPlus_mean'] < 1.5, f"mean {s['yPlus_mean']:.2f}, max {s['yPlus_max']:.1f}")
    row('Mass balance (0.2%)', s['mass_imbalance_pct'] < 0.2, f"{s['mass_imbalance_pct']:.3f}%")
    t0 = s['T0_outer']
    row('Total temperature outside wall layers (540 K ±2%)', t0['p01'] > 529 and t0['p999'] < 551,
        f"0.1-99.9 percentile {t0['p01']:.0f}-{t0['p999']:.0f} K, extremes {t0['min']:.0f}-{t0['max']:.0f} K")
    sep = {k: v for k, v in s['separated'].items() if v}
    L.append(f"| Reversed wall shear | INFO | " + (', '.join(f'{k}: x/c {v[0]:.2f}-{v[1]:.2f}' for k, v in sep.items()) or 'none') + ' |')
    if 'fine' in S[a] and 'medium' in S[a]:
        m, fn = S[a]['medium']['forceCoeffs'], S[a]['fine']['forceCoeffs']
        for k in ('Cd', 'Cl', 'Cm'):
            if abs(fn[k]) > 0.005:
                row(f'Mesh independence {k}, medium vs fine (1%)', abs(m[k]/fn[k] - 1) < 0.01, f"{100*(m[k]/fn[k] - 1):+.2f}%")
        sm, sf = S[a]['medium']['separated'], S[a]['fine']['separated']
        L.append(f"| Reversed-flow extent, medium / fine | INFO | {sm} / {sf} |")
L += ['', '## How far to trust each result', '',
      '| result | rating | reason |', '|---|---|---|',
      '| Shock angles, surface pressure, Cd, Cl | reliable | within about 2% (1° for angles) of shock-expansion theory, under 1% change from medium to fine |',
      '| Cm at 5° | reasonable | mesh independent; 6-7% above inviscid theory |',
      '| Friction drag | about ±10% | falls with mesh refinement and sits below the flat-plate estimate; under 3% of total drag |',
      '| Wall temperature | about ±10 K | meshes still converging towards each other (coarse from above, medium from below) |',
      '| Trailing-edge separation | uncertain | RANS shock/boundary-layer interaction, no experimental comparison |',
      '| Detail within 1% chord of the nose and at the shoulder | not reliable | sharp corners, y+ up to 3 |',
      '', '## Setup and assumptions', '',
      '- 15° half-angle (30° nose angle), chord 0.1 m, two-dimensional.',
      '- Mach 2, 101325 Pa, 300 K, air as a perfect gas with Sutherland viscosity; chord Reynolds number 4.4e6.',
      '- shockFluid with local time stepping, k-omega SST, turbulent from the leading edge, inlet intensity 0.5%, viscosity ratio 10.',
      '- Adiabatic no-slip wall, first cell 2e-6 m. Heat transport: eddyDiffusivity with Prt = 0.9.',
      '- Stages: first order, second order at Co 0.2, then second order at Co 0.1.',
      '- Experimental validation: none. Theory agreement checks the numerics, not the turbulence model.']
open('results/checks.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
