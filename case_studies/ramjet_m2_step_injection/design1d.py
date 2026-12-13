#!/usr/bin/env python3
"""1-D cycle model: throat -> diffuser (terminal normal shock at area As) -> dump -> Rayleigh heating -> exit p4.
Used only to choose back pressure p4 and diffuser area ratio. Crude: single gamma per section."""
import math
from theory import *
r = res
hth, hd, hc = r["h_throat"], 0.050, 0.080
p0th = r['freestream']['p0']*r['recovery_after_oblique_shocks']; T0 = 540.0
mdot = r['freestream']['rho']*r['freestream']['U']*H0     # kg/s per m span (half model)
def ray_T0(M, g): return (g+1)*M*M*(2+(g-1)*M*M)/(1+g*M*M)**2
def ray_p(M, g):  return (g+1)/(1+g*M*M)
def state(As, tau, g_h=1.32):
    """terminal shock at area As; heat addition T0 ratio tau; returns p4, M3, M4, rec"""
    Ast1 = hth/AAs(r['M_throat'])
    Ms = M_from_AAs(As/Ast1, True)
    p0r = normal(Ms)[3]; p03 = p0th*p0r
    Ast2 = Ast1/p0r
    Md = M_from_AAs(hd/Ast2, False)
    pd = p03/p0p(Md); Td = T0/T0T(Md); ud = Md*math.sqrt(g*R*Td)
    # dump: pd*hc + mdot*ud = pc*hc + mdot*uc, with uc from continuity rho_c uc hc = mdot
    # iterate on Mc
    lo, hi = 1e-4, 0.99
    def F(Mc):
        Tc = T0/T0T(Mc); uc = Mc*math.sqrt(g*R*Tc); pc = mdot*R*Tc/(uc*hc)
        return pd*hc + mdot*ud - (pc*hc + mdot*uc)
    for _ in range(200):
        m = 0.5*(lo+hi)
        if F(lo)*F(m) <= 0: hi = m
        else: lo = m
    Mc = 0.5*(lo+hi); Tc = T0/T0T(Mc); pc = mdot*R*Tc/(Mc*math.sqrt(g*R*Tc)*hc)
    p0c = pc*p0p(Mc)
    # Rayleigh: T0 ratio tau, crude gamma g_h
    gg = g if tau == 1 else g_h
    t = ray_T0(Mc, gg)*tau
    if t > 1: return dict(Ms=Ms, choke=True)
    lo, hi = Mc, 1.0
    for _ in range(200):
        m = 0.5*(lo+hi)
        if ray_T0(m, gg) > t: hi = m
        else: lo = m
    M4 = 0.5*(lo+hi); p4 = pc*ray_p(M4, gg)/ray_p(Mc, gg)
    return dict(Ms=Ms, rec=p03/r['freestream']['p0'], Md=Md, Mc=Mc, pc=pc, M4=M4, p4=p4,
                p04=p4*p0p(M4, gg), choke=False)
print(f"mdot_air (half model, per m span) = {mdot:.3f} kg/s/m")
for tau in (1.0, 2.0, 2.5, 2.8, 3.2):
    print(f"--- T0 ratio {tau}")
    for f in (0.0, 0.25, 0.5, 0.75, 1.0):
        As = hth + f*(hd-hth)
        s = state(As, tau)
        if s['choke']: print(f"  shock at {f:.2f} of diffuser: thermal choke"); continue
        print(f"  shock at {f:.2f}: Ms={s['Ms']:.3f} rec={s['rec']:.3f} Md={s['Md']:.3f} Mc={s['Mc']:.3f} M4={s['M4']:.3f} p4={s['p4']/1e3:.1f} kPa")
