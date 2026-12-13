#!/usr/bin/env python3
"""Blade-element momentum theory (BEMT) reference for the propeller_mrf_sliding propeller.

Independent plausibility check for the CFD thrust/torque (cfd-post-arbitrary step 2). Same geometry as
cad/make_propeller_geo.py. Section polar is a simple model, NOT measured data (labelled 'indicative'):
  NACA 4415 at Re ~1e5:  Cl = a0 (alpha - alpha0), a0 = 0.9*2*pi /rad, alpha0 = -4.0 deg, |Cl| <= 1.2
                         Cd = 0.015 + 0.01*(Cl - 0.4)^2     (rough low-Re polar; uncheckd, from memory)
Prandtl tip and hub loss factors. Prints and writes JSON with T, Q, P, KT, KQ, eta, CT, ideal-efficiency.
Usage: bemt.py [--uinf 10] [--rpm 2000] [--json out.json]
"""
import argparse, json, math
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--uinf', type=float, default=10.0); ap.add_argument('--rpm', type=float, default=2000.0)
ap.add_argument('--rho', type=float, default=1.2); ap.add_argument('--json')
a = ap.parse_args()

B, R, RH, PITCH = 3, 0.20, 0.035, 0.40
D = 2 * R
chord = lambda r: np.where(r <= 0.04, 0.060, 0.060 - 0.12 * (r - 0.04))
beta = lambda r: np.arctan(PITCH / (2 * np.pi * r))
A0, ALPHA0, CLMAX = 0.9 * 2 * np.pi, np.radians(-4.0), 1.2


def polar(alpha):
    cl = np.clip(A0 * (alpha - ALPHA0), -CLMAX, CLMAX)
    return cl, 0.015 + 0.01 * (cl - 0.4) ** 2


def bemt(V, rpm, n_el=60):
    Om = rpm * 2 * np.pi / 60
    rr = np.linspace(RH, R, n_el + 1); r = 0.5 * (rr[1:] + rr[:-1]); dr = np.diff(rr)
    T = Q = 0.0
    dT, dQ = np.zeros_like(r), np.zeros_like(r)
    for i, ri in enumerate(r):
        c, b = float(chord(ri)), beta(ri)
        sig = B * c / (2 * np.pi * ri)
        ax, at = 0.1, 0.01
        for _ in range(500):
            phi = math.atan2(V * (1 + ax), Om * ri * (1 - at))
            cl, cd = polar(b - phi)
            ft = B / 2 * (R - ri) / (ri * math.sin(phi)); fh = B / 2 * (ri - RH) / (RH * math.sin(phi))
            F = (2 / math.pi) ** 2 * math.acos(min(1, math.exp(-ft))) * math.acos(min(1, math.exp(-fh)))
            F = max(F, 1e-3)
            cn = cl * math.cos(phi) - cd * math.sin(phi); ct = cl * math.sin(phi) + cd * math.cos(phi)
            k1 = sig * cn / (4 * F * math.sin(phi) ** 2); k2 = sig * ct / (4 * F * math.sin(phi) * math.cos(phi))
            ax_n, at_n = min(k1 / (1 - k1), 1.0) if k1 < 0.5 else 1.0, k2 / (1 + k2)   # cap a<=1 where F->0 at the tip
            if abs(ax_n - ax) < 1e-8 and abs(at_n - at) < 1e-8: break
            ax, at = 0.5 * ax + 0.5 * ax_n, 0.5 * at + 0.5 * at_n
        W2 = (V * (1 + ax)) ** 2 + (Om * ri * (1 - at)) ** 2
        dT[i] = 0.5 * a.rho * W2 * B * c * cn * dr[i]
        dQ[i] = 0.5 * a.rho * W2 * B * c * ct * ri * dr[i]
    T, Q = dT.sum(), dQ.sum()
    n = rpm / 60
    KT, KQ = T / (a.rho * n**2 * D**4), Q / (a.rho * n**2 * D**5)
    J = V / (n * D)
    P = Q * Om
    eta = T * V / P if P > 0 else float('nan')
    Adisc = np.pi * R**2
    CT_disc = T / (0.5 * a.rho * V**2 * Adisc)
    eta_ideal = 2 / (1 + math.sqrt(1 + CT_disc))           # actuator-disc (Froude) upper bound
    v_induced = 0.5 * V * (math.sqrt(1 + CT_disc) - 1)      # axial induced velocity at the disc
    return dict(T=T, Q=Q, P=P, KT=KT, KQ=KQ, J=J, eta=eta, CT_disc=CT_disc, eta_ideal=eta_ideal,
                v_induced_disc=v_induced, U_far_wake=V + 2 * v_induced, tip_speed=Om * R,
                tip_mach=math.hypot(Om * R, V) / 343.0,
                r=r.tolist(), dTdr=(dT / dr).tolist(), dQdr=(dQ / dr).tolist())


res = bemt(a.uinf, a.rpm)
print('BEMT (indicative, model polar):')
for k in ['J', 'T', 'Q', 'P', 'KT', 'KQ', 'eta', 'CT_disc', 'eta_ideal', 'v_induced_disc', 'U_far_wake',
          'tip_speed', 'tip_mach']:
    print(f'  {k:15s} {res[k]:.4g}')
if a.json:
    json.dump(res, open(a.json, 'w'), indent=1)
