"""Inviscid shock-expansion theory and a van Driest II friction estimate for the diamond."""
import math

GAM, W = 1.4, 28.96
R = 8314.46/W
CP = GAM*R/(GAM - 1)
M1, PINF, TINF = 2.0, 101325.0, 300.0
UINF = M1*math.sqrt(GAM*R*TINF)
QINF = 0.5*GAM*PINF*M1**2
C, HALF, DZ = 0.1, math.radians(15.0), 0.01
THICK = 0.5*C*math.tan(HALF)
T0 = TINF*(1 + 0.2*M1**2)

def mu(T):
    return 1.458e-6*T**1.5/(T + 110.4)

def bisect(f, lo, hi):
    flo = f(lo)
    for _ in range(100):
        m = 0.5*(lo + hi)
        if (f(m) > 0) == (flo > 0): lo = m
        else: hi = m
    return 0.5*(lo + hi)

def oblique(M, theta):
    """weak oblique shock: (shock angle, p2/p1, M2)"""
    f = lambda b: math.atan(2/math.tan(b)*(M*M*math.sin(b)**2 - 1)/(M*M*(GAM + math.cos(2*b)) + 2)) - theta
    bmax = max((math.asin(1/M) + i*(math.pi/2 - math.asin(1/M))/2000 for i in range(2000)), key=f)
    assert f(bmax) > 0, 'shock would detach'
    beta = bisect(f, math.asin(1/M) + 1e-9, bmax)
    mn1 = M*math.sin(beta)
    pr = 1 + 2*GAM/(GAM + 1)*(mn1**2 - 1)
    mn2 = math.sqrt((1 + 0.2*mn1**2)/(GAM*mn1**2 - 0.2))
    return beta, pr, mn2/math.sin(beta - theta)

def nu(M):
    k = math.sqrt((GAM + 1)/(GAM - 1))
    s = math.sqrt(M*M - 1)
    return k*math.atan(s/k) - math.atan(s)

def expand(M, theta):
    """Prandtl-Meyer expansion through theta: (p2/p1, M2)"""
    M2 = bisect(lambda m: nu(m) - nu(M) - theta, M, 20.0)
    return ((1 + 0.2*M*M)/(1 + 0.2*M2*M2))**3.5, M2

def state(p, M):
    Te = T0/(1 + 0.2*M*M)
    return dict(p=p, M=M, Te=Te, cp=(p*PINF - PINF)/QINF, Tr=Te*(1 + 0.89*0.2*M*M),
                q=0.7*p*PINF*M*M, U=M*math.sqrt(GAM*R*Te))

def vd2(x, e):
    """van Driest II turbulent flat-plate Cf (edge based), adiabatic wall, turbulent from x = 0"""
    m = 0.89*0.2*e['M']**2
    Fc = m/math.asin(math.sqrt(m/(1 + m)))**2
    Tw = e['Te']*(1 + m)
    rho = e['p']*PINF/(R*e['Te'])
    Re = mu(e['Te'])/mu(Tw)/Fc*rho*e['U']*max(x, 1e-4)/mu(e['Te'])
    return 0.0592*Re**-0.2/Fc

def shock_expansion(alpha_deg):
    a = math.radians(alpha_deg)
    res = {}
    Fx = Fy = Mz = Dfx = Dfy = 0.0
    for sign, side in ((1, 'upper'), (-1, 'lower')):
        theta = HALF - sign*a                 # compression angle of the front face
        shock = None
        if theta > 1e-9:
            beta, pr, M2 = oblique(M1, theta)
            shock = math.degrees(beta + sign*a)   # magnitude measured from the x axis
        else:
            pr, M2 = expand(M1, -theta)
        pr2, M3 = expand(M2, 2*HALF)
        front, rear = state(pr, M2), state(pr*pr2, M3)
        res[side] = dict(front=front, rear=rear, shock_angle_x=shock)
        L = 0.5*C/math.cos(HALF)
        for x0, y0, x1, y1, e, s0 in ((0, 0, C/2, sign*THICK, front, 0.0),
                                      (C/2, sign*THICK, C, 0, rear, L)):
            tx, ty = (x1 - x0)/L, (y1 - y0)/L
            nx, ny = -sign*ty, sign*tx
            fx, fy = -(e['p'] - 1)*PINF*nx*L*DZ, -(e['p'] - 1)*PINF*ny*L*DZ
            Fx += fx; Fy += fy
            Mz += (0.5*(x0 + x1) - C/2)*fy - 0.5*(y0 + y1)*fx
            n = 200
            ff = sum(vd2(s0 + (i + 0.5)*L/n, e) for i in range(n))*L/n*e['q']*DZ
            Dfx += ff*tx; Dfy += ff*ty
    D = lambda fx, fy: (fx*math.cos(a) + fy*math.sin(a))/(QINF*C*DZ)
    res['Cd_wave'] = D(Fx, Fy)
    res['Cd_friction'] = D(Dfx, Dfy)
    res['Cl'] = (-Fx*math.sin(a) + Fy*math.cos(a))/(QINF*C*DZ)
    res['Cm'] = -Mz/(QINF*C*C*DZ)
    return res
