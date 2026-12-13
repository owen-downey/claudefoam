#!/usr/bin/env python3
"""1-D / oblique-shock theory for the ramjet test case (gamma=1.4 air, cold).
Used to (a) size the inlet geometry, (b) give reference values for shock verification,
(c) choose the combustor back pressure."""
import math, json, sys
g = 1.4; R = 287.05
M0, T0s, p0s = 2.0, 300.0, 101325.0

def T0T(M, g=g): return 1 + 0.5*(g-1)*M*M
def p0p(M, g=g): return T0T(M, g)**(g/(g-1))
def beta_weak(M, th, g=g):
    """weak oblique-shock angle (rad) for deflection th (rad)"""
    f = lambda b: math.tan(th) - 2/math.tan(b)*(M*M*math.sin(b)**2-1)/(M*M*(g+math.cos(2*b))+2)
    lo, hi = math.asin(1/M)+1e-9, math.radians(65)
    for _ in range(200):
        mid = 0.5*(lo+hi)
        if f(lo)*f(mid) <= 0: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)
def normal(Mn, g=g):
    """returns M2n, p2/p1, T2/T1, p02/p01"""
    M2n = math.sqrt((1+0.5*(g-1)*Mn*Mn)/(g*Mn*Mn-0.5*(g-1)))
    pr = 1 + 2*g/(g+1)*(Mn*Mn-1)
    rr = (g+1)*Mn*Mn/((g-1)*Mn*Mn+2)
    Tr = pr/rr
    p0r = (pr*p0p(M2n))/p0p(Mn) if False else rr**(g/(g-1))*(1/pr)**(1/(g-1))
    return M2n, pr, Tr, p0r
def oblique(M, th, g=g):
    b = beta_weak(M, th, g)
    M2n, pr, Tr, p0r = normal(M*math.sin(b), g)
    M2 = M2n/math.sin(b-th)
    return dict(beta=math.degrees(b), M2=M2, p_ratio=pr, T_ratio=Tr, p0_ratio=p0r)
def AAs(M, g=g): return (1/M)*((2/(g+1))*T0T(M, g))**((g+1)/(2*(g-1)))
def M_from_AAs(a, sup, g=g):
    lo, hi = (1.0, 10.0) if sup else (1e-6, 1.0)
    for _ in range(200):
        m = 0.5*(lo+hi)
        if (AAs(m, g) > a) == sup: hi = m
        else: lo = m
    return 0.5*(lo+hi)

th = math.radians(10.0)
H0 = 0.05
s1 = oblique(M0, th)
s2 = oblique(s1['M2'], th)
b1 = math.radians(s1['beta']); b2 = math.radians(s2['beta'])
xa = H0/math.tan(b1)                                  # shock 1 hits centreline
# reflected shock: y = (x-xa)*tan(b2-th) ; ramp: y = H0 - x*tan(th)
xr = (H0 + xa*math.tan(b2-th))/(math.tan(b2-th)+math.tan(th))
hth = H0 - xr*math.tan(th)
p1 = p0s*s1['p_ratio']; p2 = p1*s2['p_ratio']
T1 = T0s*s1['T_ratio']; T2 = T1*s2['T_ratio']
p0inf = p0s*p0p(M0); T0 = T0s*T0T(M0)
rec_th = s1['p0_ratio']*s2['p0_ratio']
res = dict(freestream=dict(M=M0, T=T0s, p=p0s, U=M0*math.sqrt(g*R*T0s), rho=p0s/(R*T0s),
                           p0=p0inf, T0=T0),
           shock1=s1, shock2=s2, x_shock1_centreline=xa, x_ramp_end=xr, h_throat=hth,
           capture_ratio=hth/H0, p1=p1, T1=T1, p2=p2, T2=T2, M_throat=s2['M2'],
           recovery_after_oblique_shocks=rec_th)
# normal shock at throat Mach (critical inlet) -> ideal max recovery
ns = normal(s2['M2'])
res['recovery_critical_ideal'] = rec_th*ns[3]
res['M_after_normal_at_throat'] = ns[0]
if __name__ == '__main__':
    print(json.dumps(res, indent=2))
