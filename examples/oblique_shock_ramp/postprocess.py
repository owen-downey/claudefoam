#!/usr/bin/env python3
"""Verify the oblique-shock ramp solution against the exact inviscid solution.

Reads the latest ASCII time directory of a case (p, T, Ma, phi, cell centres and volumes),
computes the deliverables and error norms, checks them against acceptance tolerances and
writes results/metrics.json plus figures.

Usage:  python3 postprocess.py [case_dir] [--no-plots]
Exit status 1 if any acceptance check fails, so Allrun and CI fail loudly.
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

from theory import oblique_shock

M1_NOMINAL, GAMMA, P_INF = 2.5, 1.4, 101325.0

# Acceptance tolerances for the default mesh (study/README.md explains the choice).
TOL = {
    "beta_deg_abs": 0.10,         # shock angle [deg]
    "p2_p1_rel": 1e-3,            # ramp-wall pressure plateau
    "T2_T1_rel": 1e-3,            # post-shock temperature
    "M2_rel": 1e-3,               # post-shock Mach number
    "M1_rel": 1e-4,               # freestream undisturbed upstream of the corner
    "mass_imbalance_rel": 1e-3,   # outflow = inflow (2nd-order limiters leave ~3e-4 of
                                  # outlet-flux "chatter" at steady state: study/README.md)
}


# ----------------------------------------------------------------------------- I/O
def read_internal(path):
    """internalField of an ASCII OpenFOAM vol field -> ndarray (N,) or (N, 3)."""
    txt = Path(path).read_text()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", txt)
    if m is None:
        raise ValueError(f"{path}: no nonuniform internalField (writeFormat must be ascii)")
    n, start = int(m.group(2)), m.end()
    body = txt[start:txt.index("\n)", start)]
    if m.group(1) == "vector":
        return np.array(body.replace("(", " ").replace(")", " ").split(), float).reshape(n, 3)
    return np.array(body.split(), float)


def read_patch_values(path, patch, n_faces):
    """Face values of one patch from the boundaryField of an ASCII scalar field file.

    Handles both 'value nonuniform List<scalar> N (...)' and 'value uniform X' (written when all
    faces are equal, e.g. after reconstructPar); the search is confined to the patch's own block.
    """
    txt = Path(path).read_text()
    blk = txt[txt.index("boundaryField"):]
    blk = blk[re.search(rf"\n\s*{patch}\s*\n\s*\{{", blk).end():]
    blk = blk[:re.search(r"\n\s*\}", blk).start()]
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", blk)
    if m:
        vals = np.array(blk[m.end():blk.index(")", m.end())].split(), float)
    else:
        u = re.search(r"value\s+uniform\s+([-\d.eE+]+)\s*;", blk)
        if u is None:
            raise ValueError(f"{path}: no value entry for patch {patch}")
        vals = np.full(n_faces, float(u.group(1)))
    if vals.size != n_faces:
        raise ValueError(f"{path}: patch {patch} has {vals.size} values, expected {n_faces}")
    return vals


def read_geometry(case):
    """Geometry and cell counts from the variables at the top of system/blockMeshDict."""
    txt = (Path(case) / "system/blockMeshDict").read_text()
    get = lambda k: float(re.search(rf"^{k}\s+([-\d.eE+]+);", txt, re.M).group(1))
    return {k: get(k) for k in ("x0", "L", "yR", "H", "dz", "nU", "nR", "ny")}


def latest_time(case):
    times = [d for d in Path(case).iterdir()
             if d.is_dir() and re.fullmatch(r"[0-9.eE+-]+", d.name) and float(d.name) > 0]
    if not times:
        raise FileNotFoundError(f"{case}: no solution time directory")
    return max(times, key=lambda d: float(d.name))


# ----------------------------------------------------------------------------- metrics
def compute_metrics(case=".", time_dir=None):
    case = Path(case)
    g = read_geometry(case)
    nU, nR, ny = int(g["nU"]), int(g["nR"]), int(g["ny"])
    h = -g["x0"] / nU
    theta_deg = math.degrees(math.atan2(g["yR"], g["L"]))
    t = Path(time_dir) if time_dir else latest_time(case)

    # Cell centres/volumes from the analysed time (writeCellCentres/Volumes write at every write)
    geo = t if (t / "C").exists() else next(d for d in sorted(case.iterdir()) if (d / "C").exists())
    C, V = read_internal(geo / "C"), read_internal(geo / "Vc")
    p, T, Ma = read_internal(t / "p"), read_internal(t / "T"), read_internal(t / "Ma")
    x, y = C[:, 0], C[:, 1]
    if p.size != (nU + nR) * ny:
        raise ValueError("cell count does not match blockMeshDict")

    # Freestream measured in the approach region (x < 0) and the exact solution
    up = x < 0
    p1, T1 = np.average(p[up], weights=V[up]), np.average(T[up], weights=V[up])
    M1 = float(np.average(Ma[up], weights=V[up]))
    ex = oblique_shock(M1_NOMINAL, theta_deg, GAMMA)
    tb = math.tan(math.radians(ex["beta_deg"]))
    cb = math.cos(math.radians(ex["beta_deg"]))

    # Global L1 error of p against the exact piecewise-constant field, normalised by the jump.
    # For a captured shock, L1 = (smeared width x shock length)/area, so the equivalent
    # smeared width in cells is a mesh-independent property of the scheme.
    behind = (x > 0) & (y < x * tb)
    dp = (ex["p2_p1"] - 1.0) * P_INF
    p_exact = np.where(behind, P_INF + dp, P_INF)
    area = V.sum() / g["dz"]
    L1_p = float(np.sum(np.abs(p - p_exact) * V) / (V.sum() * dp))
    smear_cells = L1_p * area / (g["L"] / cb) / h

    # Ramp-wall row: first cell layer of block 2 (blockMesh ordering: i + nR*j)
    xr = x[nU * ny:].reshape(ny, nR)
    yr = y[nU * ny:].reshape(ny, nR)
    pr = p[nU * ny:].reshape(ny, nR) / p1
    if not np.all(yr[0] < yr[1]):
        raise ValueError("unexpected cell ordering: row 0 is not the wall row")
    xw, pw = xr[0], pr[0]
    p21 = float(pw[xw > 0.5 * g["L"]].mean())         # plateau over the downstream half

    # Uniform post-shock region (downstream half, > 8 cells below the shock) for T2 and M2
    region2 = behind & (x > 0.5 * g["L"]) & ((x * tb - y) * cb > 8 * h)
    T21 = float(np.average(T[region2], weights=V[region2]) / T1)
    M2 = float(np.average(Ma[region2], weights=V[region2]))

    # Shock angle: in each ramp column the uppermost crossing of (p1 + p2)/2, interpolated
    # linearly; straight-line fit through the crossings for x in [L/4, L] (clear of the corner).
    pmid = 0.5 * (1.0 + ex["p2_p1"])
    xs, ys = [], []
    for i in np.nonzero(xr[0] >= 0.25 * g["L"])[0]:
        col = pr[:, i]
        jt = np.nonzero((col[:-1] >= pmid) & (col[1:] < pmid))[0]
        if len(jt):
            j = jt[-1]
            f = (col[j] - pmid) / (col[j] - col[j + 1])
            xs.append(xr[j, i])
            ys.append(yr[j, i] + f * (yr[j + 1, i] - yr[j, i]))
    slope, icpt = np.polyfit(xs, ys, 1)
    beta = math.degrees(math.atan(slope))

    # Mass conservation through the boundaries (phi is the face mass flux in shockFluid)
    m_in = -read_patch_values(t / "phi", "inlet", ny).sum()
    m_out = read_patch_values(t / "phi", "outlet", ny).sum()

    err = {
        "beta_deg_abs": abs(beta - ex["beta_deg"]),
        "p2_p1_rel": abs(p21 / ex["p2_p1"] - 1),
        "T2_T1_rel": abs(T21 / ex["T2_T1"] - 1),
        "M2_rel": abs(M2 / ex["M2"] - 1),
        "M1_rel": abs(M1 / M1_NOMINAL - 1),
        "mass_imbalance_rel": abs(m_out / m_in - 1),
    }
    return {
        "case": case.resolve().name, "iterations": float(t.name), "cells": int(p.size),
        "n": nU, "h_mm": 1e3 * h,
        "exact": ex,
        "cfd": {"beta_deg": beta, "shock_origin_x_mm": float(-1e3 * icpt / slope),
                "p2_p1": p21, "T2_T1": T21, "M2": M2, "M1": M1},
        "errors": err,
        "L1_p": L1_p, "shock_smear_cells": float(smear_cells),
        "checks": {k: {"value": v, "tol": TOL[k], "pass": bool(v <= TOL[k])} for k, v in err.items()},
        "_fields": {"x": xr, "y": yr, "p": pr, "xw": xw, "pw": pw, "xs": np.array(xs),
                    "ys": np.array(ys), "xu": x[:nU * ny].reshape(ny, nU),
                    "yu": y[:nU * ny].reshape(ny, nU), "pu": p[:nU * ny].reshape(ny, nU) / p1},
    }


# ----------------------------------------------------------------------------- figures
def plot(m, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    f, ex = m["_fields"], m["exact"]
    tb = math.tan(math.radians(ex["beta_deg"]))
    L = f["xw"].max() + 0.5 * m["h_mm"] * 1e-3

    # 1) pressure field with the exact shock line
    fig, ax = plt.subplots(figsize=(7.2, 5.0), dpi=150)
    X = np.hstack([f["xu"], f["x"]]) * 1e3
    Y = np.hstack([f["yu"], f["y"]]) * 1e3
    P = np.hstack([f["pu"], f["p"]])
    cs = ax.pcolormesh(X, Y, P, shading="gouraud", cmap="viridis", vmin=1.0, vmax=ex["p2_p1"])
    ax.plot([0, L * 1e3], [0, L * tb * 1e3], "w--", lw=1.2,
            label=fr"exact shock, $\beta$ = {ex['beta_deg']:.2f}°")
    ax.plot(f["xs"] * 1e3, f["ys"] * 1e3, ".", ms=2.5, color="tab:red",
            label=fr"CFD p = (p$_1$+p$_2$)/2 locus, $\beta$ = {m['cfd']['beta_deg']:.2f}°")
    ax.fill_between([X.min(), 0, L * 1e3], [0, 0, L * math.tan(math.radians(ex['theta_deg'])) * 1e3],
                    -5, color="0.75", lw=0)
    ax.set(xlabel="x [mm]", ylabel="y [mm]", aspect="equal", ylim=(-2, Y.max()),
           xlim=(X.min(), L * 1e3),
           title=f"Mach {ex['M1']:g} over a {ex['theta_deg']:.0f}° ramp: converged p/p$_\\infty$ "
                 f"({m['cells']:,} cells)")
    ax.legend(loc="upper left", fontsize=8, framealpha=0.9)
    fig.colorbar(cs, ax=ax, label=r"p / p$_\infty$", shrink=0.8)
    fig.tight_layout()
    fig.savefig(outdir / "pressure_field.png")
    plt.close(fig)

    # 2) ramp-wall pressure vs exact
    fig, ax = plt.subplots(figsize=(6.4, 3.6), dpi=150)
    ax.plot(f["xw"] * 1e3, f["pw"], "-", color="tab:blue", lw=1.5, label="CFD, wall cell row")
    ax.hlines(ex["p2_p1"], 0, L * 1e3, colors="k", linestyles="--", lw=1,
              label=f"exact p$_2$/p$_1$ = {ex['p2_p1']:.4f}")
    ax.axvspan(0.5 * L * 1e3, L * 1e3, color="tab:green", alpha=0.08,
               label=f"plateau average: {m['cfd']['p2_p1']:.4f}")
    ax.set(xlabel="x [mm]", ylabel=r"p$_{wall}$ / p$_\infty$", xlim=(0, L * 1e3),
           title="Ramp-wall pressure vs the exact plateau")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(outdir / "wall_pressure.png")
    plt.close(fig)


# ----------------------------------------------------------------------------- report
def report(m):
    ex, cfd, err = m["exact"], m["cfd"], m["errors"]
    rows = [("shock angle beta [deg]", ex["beta_deg"], cfd["beta_deg"], "beta_deg_abs", "abs"),
            ("p2/p1", ex["p2_p1"], cfd["p2_p1"], "p2_p1_rel", "rel"),
            ("T2/T1", ex["T2_T1"], cfd["T2_T1"], "T2_T1_rel", "rel"),
            ("M2", ex["M2"], cfd["M2"], "M2_rel", "rel"),
            ("M1 (upstream of corner)", M1_NOMINAL, cfd["M1"], "M1_rel", "rel")]
    print(f"{m['case']}: {m['cells']} cells, h = {m['h_mm']:.3f} mm, {m['iterations']:.0f} iterations")
    print(f"{'quantity':26s}{'exact':>10s}{'CFD':>10s}{'error':>11s}{'tol':>9s}  check")
    for name, e, c, k, kind in rows:
        ch = m["checks"][k]
        s = f"{ch['value']:.2e}" if kind == "rel" else f"{ch['value']:.3f}"
        print(f"{name:26s}{e:10.4f}{c:10.4f}{s:>11s}{ch['tol']:9.0e}  {'PASS' if ch['pass'] else 'FAIL'}")
    ch = m["checks"]["mass_imbalance_rel"]
    print(f"{'mass imbalance out/in - 1':26s}{'':20s}{ch['value']:11.2e}{ch['tol']:9.0e}  "
          f"{'PASS' if ch['pass'] else 'FAIL'}")
    print(f"L1(p) error {m['L1_p']:.3e}  (= shock smeared over {m['shock_smear_cells']:.2f} cells)")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    case = Path(args[0] if args else ".")
    m = compute_metrics(case)
    report(m)
    out = case / "results"
    out.mkdir(exist_ok=True)
    (out / "metrics.json").write_text(json.dumps({k: v for k, v in m.items() if k != "_fields"},
                                                 indent=2) + "\n")
    if "--no-plots" not in sys.argv:
        plot(m, out)
    sys.exit(0 if all(c["pass"] for c in m["checks"].values()) else 1)


if __name__ == "__main__":
    main()
