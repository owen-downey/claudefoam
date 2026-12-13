#!/usr/bin/env python3
"""Exact inviscid solution for a supersonic flow turned by a wedge/ramp (oblique shock).

For a calorically perfect gas, a straight ramp of angle theta in a uniform stream of Mach M1
produces a straight attached oblique shock at angle beta, given by the theta-beta-M relation

    tan(theta) = 2 cot(beta) (M1^2 sin^2 beta - 1) / (M1^2 (gamma + cos 2 beta) + 2),

with uniform states on either side. The jump across the shock is the normal-shock
(Rankine-Hugoniot) jump of the normal Mach number Mn1 = M1 sin(beta).
Reference: Anderson, Modern Compressible Flow, 3rd ed., ch. 4; NACA Report 1135 (1953).

Usage:  python3 theory.py [M1] [theta_deg] [gamma]       (defaults: 2.5 15 1.4)
"""
import math
import sys


def beta_weak(M1, theta, gamma=1.4):
    """Weak-shock angle [rad] for deflection theta [rad], by bisection on the theta-beta-M relation.

    theta(beta) rises monotonically from 0 at the Mach angle to its maximum at beta_max, so the
    weak root is bracketed by [mu, beta_max]; beta_max is located first by golden-section search.
    """
    def deflection(b):
        num = 2.0 / math.tan(b) * (M1**2 * math.sin(b)**2 - 1.0)
        den = M1**2 * (gamma + math.cos(2.0 * b)) + 2.0
        return math.atan(num / den)

    mu = math.asin(1.0 / M1)
    lo, hi = mu, 0.5 * math.pi
    g = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(200):                        # golden section for beta_max
        b1, b2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if deflection(b1) < deflection(b2):
            lo = b1
        else:
            hi = b2
    b_max = 0.5 * (lo + hi)
    if theta > deflection(b_max):
        raise ValueError(f"theta = {math.degrees(theta):.2f} deg exceeds theta_max = "
                         f"{math.degrees(deflection(b_max)):.2f} deg: the shock detaches")
    lo, hi = mu, b_max
    for _ in range(200):                        # bisection for the weak root
        mid = 0.5 * (lo + hi)
        if deflection(mid) < theta:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def oblique_shock(M1, theta_deg, gamma=1.4):
    """Return the post-shock state ratios for the weak attached oblique shock."""
    theta = math.radians(theta_deg)
    beta = beta_weak(M1, theta, gamma)
    Mn1 = M1 * math.sin(beta)
    p21 = 1.0 + 2.0 * gamma / (gamma + 1.0) * (Mn1**2 - 1.0)
    rho21 = (gamma + 1.0) * Mn1**2 / ((gamma - 1.0) * Mn1**2 + 2.0)
    T21 = p21 / rho21
    Mn2 = math.sqrt((1.0 + 0.5 * (gamma - 1.0) * Mn1**2) / (gamma * Mn1**2 - 0.5 * (gamma - 1.0)))
    M2 = Mn2 / math.sin(beta - theta)
    # stagnation-pressure ratio across the shock (entropy rise)
    p0_21 = p21 * ((1.0 + 0.5 * (gamma - 1.0) * M2**2) / (1.0 + 0.5 * (gamma - 1.0) * M1**2)) \
        ** (gamma / (gamma - 1.0))
    return {
        "M1": M1, "theta_deg": theta_deg, "gamma": gamma,
        "beta_deg": math.degrees(beta), "Mn1": Mn1,
        "p2_p1": p21, "rho2_rho1": rho21, "T2_T1": T21, "M2": M2, "p02_p01": p0_21,
    }


if __name__ == "__main__":
    args = [float(a) for a in sys.argv[1:]]
    M1, theta, gamma = (args + [2.5, 15.0, 1.4][len(args):])[:3]
    for key, val in oblique_shock(M1, theta, gamma).items():
        print(f"{key:10s} {val:.6f}")
