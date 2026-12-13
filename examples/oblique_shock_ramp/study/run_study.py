#!/usr/bin/env python3
"""Accuracy/speed optimisation study for the oblique-shock ramp example.

Optimisation problem (see study/README.md):
    minimise   wall-clock time of the run
    subject to every deliverable error <= its tolerance (postprocess.TOL), with the iterative
               error <= 0.1 x tolerance (converged), over the design space
               flux x limiter x Courant number x mesh resolution n x iterations x MPI ranks
               x start-up strategy.

Stages (each writes results/<stage>.json and is skipped if that file exists; --force reruns):
  A  stability screen : 2 fluxes x 6 limiters x 5 Courant numbers at n = 12
  B  mesh study       : errors vs n for every stable scheme -> n_min(scheme), observed order
  K  cost benchmark   : serial cost per cell-iteration of every scheme
  C  branch and bound : joint (n, Co) sweep around n_min, for every scheme whose optimistic
                        time bound beats the best time found so far
  D  serial timing    : the best two (n, Co) settings of every scheme, 3 repeats each
  E  accelerators     : MPI ranks, mesh sequencing (mapFields), first-order start, on the winner
  R  refinement       : winner's Co in 0.01 steps, iterations to 10-iteration resolution
  S  supplement       : re-check stage-C pruning with the worst observed better-than-1/Co gain
  F  confirmation     : the shipped Allrun, timed 5 times

Stages A-C only count iterations (deterministic), so they run 6 cases at a time. Stages D-F
measure wall-clock time and run one case at a time on an otherwise idle machine.

Usage:  python3 study/run_study.py [--force STAGE ...] [--jobs N]
"""
import argparse
import json
import math
import os
import shutil
import statistics
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from caselib import (CASE, HERE, compute_metrics, foam_set, history, make_variant, mesh, prune,
                     save, set_scheme, sh, solve, summarise)

RUNS = HERE / "runs"
RES = HERE / "results"
LIMITERS = ["upwind", "Minmod", "vanAlbada", "vanLeer", "MUSCL", "limitedLinear 1"]
FLUXES = ["Kurganov", "Tadmor"]
COS_A = [0.1, 0.2, 0.3, 0.4, 0.5]


def tag(lim, flux):
    return f"{flux}-{lim.replace(' ', '')}"


def run_history(name, n, lim, flux, co, iters, write):
    """Mesh + solve one variant, return (summary, history); prune its time directories."""
    c = make_variant(RUNS / name, n=n, limiter=lim, flux=flux, maxCo=co, iters=iters, write=write)
    mesh(c)
    solve(c)
    h = history(c)
    prune(c)
    return summarise(h), h


def parallel(fn, items, jobs):
    with ThreadPoolExecutor(jobs) as ex:
        return list(ex.map(fn, items))


def iters_for(n, co, minimum=6000):
    """Run length: ~2.5x the observed k_conv ~ 25 n / Co, and at least `minimum`."""
    return int(max(minimum, math.ceil(60 * n / co / 250) * 250))


# ------------------------------------------------------------------------------------- stage A
def stage_a(jobs):
    items = [(lim, flux, co) for flux in FLUXES for lim in LIMITERS for co in COS_A]

    def go(it):
        lim, flux, co = it
        s, _ = run_history(f"A_{tag(lim, flux)}_co{co}", 12, lim, flux, co, 6000, 250)
        print(f"A {tag(lim, flux):26s} Co {co}: {status(s)}", flush=True)
        return {"limiter": lim, "flux": flux, "co": co, **s}
    return parallel(go, items, jobs)


def status(s):
    if s.get("diverged"):
        return "diverged"
    e = s["errors"]
    return (f"{'feasible' if s['feasible'] else 'converged' if s['converged'] else 'unsteady'}"
            f" k={s['k_conv']} L1={s['L1_p']:.3e} dT={e['T2_T1_rel']:.1e} dM={e['M2_rel']:.1e}"
            f" db={e['beta_deg_abs']:.3f}")


def stable_schemes(A):
    """Every scheme that does not diverge at all Courant numbers at n = 12, with the Courant number
    used for its mesh study: the largest steady Co <= 0.2 for limiters (the largest steady Co for
    upwind). A scheme steady at no Co on n = 12 is still carried forward at Co 0.1 (its most
    stable setting), since steadiness can change with resolution."""
    out = {}
    for flux in FLUXES:
        for lim in LIMITERS:
            rs = [r for r in A if r["limiter"] == lim and r["flux"] == flux]
            if all(r.get("diverged") for r in rs):
                continue
            ok = [r["co"] for r in rs if not r.get("diverged") and r["converged"]]
            if lim == "upwind":
                out[(lim, flux)] = max(ok) if ok else min(COS_A)
            else:
                low = [c for c in ok if c <= 0.2]
                out[(lim, flux)] = max(low) if low else min(ok) if ok else min(COS_A)
    return out


# ------------------------------------------------------------------------------------- stage B
N_B2 = [10, 12, 14, 16, 18, 20, 24]
N_B1 = [20, 32, 40, 44, 48, 56]
N_FINE = [28, 32, 40]


def stage_b(A, jobs):
    st = stable_schemes(A)
    items = []
    for (lim, flux), co in st.items():
        for n in (N_B1 if lim == "upwind" else N_B2):
            items.append((lim, flux, co, n))
    # finer meshes (observed order of accuracy, GCI) for the two most accurate Kurganov limiters
    # (order-of-accuracy demonstration only: the two lowest-L1 limiters that are steady at Co 0.2)
    best = sorted((r for r in A if r["flux"] == "Kurganov" and r["limiter"] != "upwind"
                   and not r.get("diverged") and r["converged"] and r["co"] == 0.2),
                  key=lambda r: r["L1_p"])[:2]
    for r in best:
        for n in N_FINE:
            items.append((r["limiter"], "Kurganov", r["co"], n))
    items.sort(key=lambda it: -it[3])          # largest first: better load balance

    def go(it):
        lim, flux, co, n = it
        s, _ = run_history(f"B_{tag(lim, flux)}_n{n}", n, lim, flux, co, iters_for(n, co), 250)
        print(f"B {tag(lim, flux):26s} n {n:2d} Co {co}: {status(s)}", flush=True)
        return {"limiter": lim, "flux": flux, "co": co, **s}
    return parallel(go, items, jobs)


def n_min(B, lim, flux):
    """Smallest n on the grid that is feasible and stays feasible on every finer grid level."""
    rows = sorted((r for r in B if r["limiter"] == lim and r["flux"] == flux), key=lambda r: r["n"])
    best = None
    for r in reversed(rows):
        if r.get("diverged") or not r["feasible"]:
            break
        best = r["n"]
    return best


# ------------------------------------------------------------------------------------- stage C
COS_C = [0.1, 0.15, 0.2, 0.25, 0.3, 0.4]
COS_C_UPWIND = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7]


def stage_k(A, repeats=3, n=16, iters=600, skip=100):
    """Serial cost per cell-iteration of every scheme (machine otherwise idle): the solver's own
    ExecutionTime between iterations `skip` and `iters`, so start-up and I/O are excluded."""
    out = []
    for flux in FLUXES:
        for lim in LIMITERS:
            vals = []
            for _ in range(repeats):
                c = make_variant(RUNS / "K_cost", n=n, limiter=lim, flux=flux, maxCo=0.1, iters=iters)
                mesh(c)
                solve(c)
                et = [float(ln.split()[2]) for ln in (c / "log.foamRun").read_text().splitlines()
                      if ln.startswith("ExecutionTime")]
                vals.append((et[iters - 1] - et[skip - 1]) / (iters - skip) / (63 * n * n) * 1e6)
            row = {"limiter": lim, "flux": flux, "us_per_cell_iter": statistics.median(vals),
                   "samples": vals}
            print(f"K {tag(lim, flux):26s} {row['us_per_cell_iter']:.3f} us/cell/iteration", flush=True)
            out.append(row)
    return out


def co_max(A, lim, flux):
    """Largest Courant number at which the scheme did not diverge in stage A."""
    return max(r["co"] for r in A if r["limiter"] == lim and r["flux"] == flux and not r.get("diverged"))


def stage_c(A, B, K, jobs):
    """Branch and bound over schemes, joint (n, Co) sweep for each scheme that survives.

    For TVD limiters accuracy depends on Co (limiter chatter grows with Co) while iterations fall
    roughly as 1/Co, so n and Co are swept together (n_min - 1 ... n_min + 4) for a swept scheme.
    First-order upwind converges to machine precision: its converged solution, hence n_min, does
    not depend on Co, so only Co is swept.

    Schemes are visited in order of their stage-B time estimate. A scheme is swept only if an
    optimistic lower bound on its time beats the best time found so far:
        cost(scheme) x cells(n_min) x (k_B - 250) x Co_B / Co_max
    i.e. its smallest feasible mesh, its stage-B iteration count less the write interval, and a
    perfect 1/Co reduction up to the largest Co at which it did not diverge in stage A.
    """
    cost = {(r["limiter"], r["flux"]): r["us_per_cell_iter"] * 1e-6 for r in K}
    schemes = []
    for lim, flux in sorted({(r["limiter"], r["flux"]) for r in B}):
        n0 = n_min(B, lim, flux)
        if n0 is None:
            continue
        rb = next(r for r in B if r["limiter"] == lim and r["flux"] == flux and r["n"] == n0)
        est = cost[(lim, flux)] * rb["cells"] * rb["k_conv"]
        bound = cost[(lim, flux)] * rb["cells"] * (rb["k_conv"] - 250) * rb["co"] / co_max(A, lim, flux)
        schemes.append({"limiter": lim, "flux": flux, "n_min": n0, "est_s": est, "bound_s": bound})
    schemes.sort(key=lambda s: s["est_s"])

    rows, decisions, best = [], [], float("inf")
    for s in schemes:
        lim, flux, n0 = s["limiter"], s["flux"], s["n_min"]
        if s["bound_s"] >= best:
            decisions.append({**s, "swept": False, "best_at_decision_s": best})
            print(f"C prune {tag(lim, flux)}: bound {s['bound_s']:.2f} s >= best {best:.2f} s", flush=True)
            continue
        decisions.append({**s, "swept": True, "best_at_decision_s": best})
        if lim == "upwind":
            items = [(lim, flux, n0, co) for co in COS_C_UPWIND]
        else:
            items = [(lim, flux, n, co) for n in (n0 - 1, n0, n0 + 1, n0 + 2, n0 + 4) for co in COS_C]
        items.sort(key=lambda it: -it[2] ** 3 / it[3])

        def go(it):
            lim_, flux_, n, co = it
            sm, h = run_history(f"C_{tag(lim_, flux_)}_n{n}_co{co}", n, lim_, flux_, co,
                                iters_for(n, co, 4000), 100)
            print(f"C {tag(lim_, flux_):26s} n {n:2d} Co {co}: {status(sm)}", flush=True)
            return {"limiter": lim_, "flux": flux_, "co": co, **sm,
                    "history": [{"k": m["iterations"], "errors": m.get("errors"),
                                 "L1_p": m.get("L1_p")} for m in h]}
        new = parallel(go, items, jobs)
        rows += new
        for r in new:
            if not r.get("diverged") and r["feasible"] and r["k_conv"]:
                best = min(best, cost[(lim, flux)] * r["cells"] * r["k_conv"])
        print(f"C best estimated solver time after {tag(lim, flux)}: {best:.2f} s", flush=True)
    return {"rows": rows, "decisions": decisions}


def candidates(C, per_scheme=2):
    """Per swept scheme, the feasible (n, Co) settings with the lowest work cells x iterations."""
    out = {}
    for r in C["rows"]:
        if r.get("diverged") or not r["feasible"] or r["k_conv"] is None:
            continue
        out.setdefault((r["limiter"], r["flux"]), []).append(r)
    return {k: sorted(v, key=lambda r: r["cells"] * r["k_conv"])[:per_scheme] for k, v in out.items()}


# ------------------------------------------------------------------------------------- stage D
def timed_case(name, n, lim, flux, co, iters, np_=1):
    """Fresh case, run exactly `iters` iterations writing only the end; return (seconds, metrics)."""
    c = make_variant(RUNS / name, n=n, limiter=lim, flux=flux, maxCo=co, iters=iters)
    mesh(c)
    wall = solve(c, np_)
    m = compute_metrics(c)
    m.pop("_fields")
    return wall, m, c


def stage_d(C, repeats=3):
    """Serial wall-clock time of the best two (n, Co) settings of every scheme, each run for
    exactly its k_conv iterations from a fresh start (deterministic, so the final state is the one
    stage C verified); the final checks are re-verified on the timed run."""
    out = []
    for (lim, flux), rows in sorted(candidates(C).items()):
        for r in rows:
            walls = []
            for _ in range(repeats):
                wall, m, c = timed_case(f"D_{tag(lim, flux)}", r["n"], lim, flux, r["co"],
                                        int(r["k_conv"]))
                walls.append(wall)
            ok = all(ch["pass"] for ch in m["checks"].values())
            print(f"D {tag(lim, flux):26s} n {r['n']} Co {r['co']} k {r['k_conv']:.0f}: "
                  f"{statistics.median(walls):.2f} s (range {min(walls):.2f}-{max(walls):.2f}) "
                  f"checks {'PASS' if ok else 'FAIL'}", flush=True)
            out.append({"limiter": lim, "flux": flux, "n": r["n"], "co": r["co"], "k": r["k_conv"],
                        "cells": m["cells"], "walls": walls, "median": statistics.median(walls),
                        "checks_pass": ok, "errors": m["errors"], "L1_p": m["L1_p"]})
            shutil.rmtree(c)
    return out


# ------------------------------------------------------------------------------------- stage E
def first_feasible_k(case, start=0):
    """Iterations (after `start`) at which a continued run first stays feasible and converged."""
    s = summarise(history(case), tail_iters=1000)
    return None if s.get("diverged") or not s["feasible"] else s["k_conv"] - start


def stage_e(D, cores, repeats=3):
    w = min((d for d in D if d["checks_pass"]), key=lambda d: d["median"])
    lim, flux, n, co, k = w["limiter"], w["flux"], w["n"], w["co"], int(w["k"])
    out = {"winner": w, "mpi": [], "mesh_sequencing": [], "upwind_start": []}

    # E1: MPI ranks (decomposePar + mpirun + reconstructPar all counted)
    for np_ in [p for p in (1, 2, 3, 4, 6) if p <= cores]:
        walls = []
        for _ in range(repeats):
            c = make_variant(RUNS / "E_mpi", n=n, limiter=lim, flux=flux, maxCo=co, iters=k)
            mesh(c)
            t0 = time.perf_counter()
            ok = not math.isnan(solve(c, np_))
            walls.append(time.perf_counter() - t0)
        m = compute_metrics(c)
        ok = ok and all(ch["pass"] for ch in m["checks"].values())
        print(f"E mpi np {np_}: {statistics.median(walls):.2f} s checks {'PASS' if ok else 'FAIL'}",
              flush=True)
        out["mpi"].append({"np": np_, "walls": walls, "median": statistics.median(walls),
                           "checks_pass": ok})

    # E2: mesh sequencing: converge on n/2, map to n, continue
    nc = max(6, n // 2)
    for k1 in (int(25 * nc / co), int(50 * nc / co)):
        coarse = make_variant(RUNS / "E_seq_coarse", n=nc, limiter=lim, flux=flux, maxCo=co, iters=k1)
        mesh(coarse)
        fine = make_variant(RUNS / "E_seq_fine", n=n, limiter=lim, flux=flux, maxCo=co,
                            iters=iters_for(n, co, 4000), write=50)
        mesh(fine)
        t0 = time.perf_counter()
        solve(coarse)
        sh(["mapFields", str(coarse), "-consistent", "-sourceTime", "latestTime"], fine, "log.mapFields")
        t_pre = time.perf_counter() - t0
        solve(fine)
        k2 = first_feasible_k(fine)
        row = {"n_coarse": nc, "k1": k1, "t_coarse_and_map": t_pre, "k2": k2}
        if k2 is not None:
            # time the fine continuation for exactly k2 iterations
            foam_set(fine, "endTime", max(k2, 1), "system/controlDict")
            foam_set(fine, "writeInterval", max(k2, 1), "system/controlDict")
            prune(fine, keep_last=False)
            mesh(fine)
            sh(["mapFields", str(coarse), "-consistent", "-sourceTime", "latestTime"], fine,
               "log.mapFields")
            row["t_fine"] = solve(fine)
            row["total"] = t_pre + row["t_fine"]
            row["checks_pass"] = all(ch["pass"] for ch in compute_metrics(fine)["checks"].values())
        print(f"E mesh sequencing n {nc}->{n}, k1 {k1}: {row}", flush=True)
        out["mesh_sequencing"].append(row)

    # E3: first-order (upwind, Co 0.5) start, then switch to the winning scheme
    for k1 in (250, 500, 1000):
        c = make_variant(RUNS / "E_up", n=n, limiter="upwind", flux=flux, maxCo=0.5, iters=k1)
        mesh(c)
        t0 = time.perf_counter()
        solve(c)
        t1 = time.perf_counter() - t0
        set_scheme(c, lim, flux, co)
        foam_set(c, "startFrom", "latestTime", "system/controlDict")
        foam_set(c, "endTime", k1 + iters_for(n, co, 4000), "system/controlDict")
        foam_set(c, "writeInterval", 50, "system/controlDict")
        solve(c, log="log.foamRun.stage2")
        k2 = first_feasible_k(c, start=k1)
        row = {"k1": k1, "t_upwind": t1, "k2": k2}
        if k2 is not None:
            c = make_variant(RUNS / "E_up", n=n, limiter="upwind", flux=flux, maxCo=0.5, iters=k1)
            mesh(c)
            t0 = time.perf_counter()
            solve(c)
            set_scheme(c, lim, flux, co)
            foam_set(c, "startFrom", "latestTime", "system/controlDict")
            foam_set(c, "endTime", k1 + max(k2, 1), "system/controlDict")
            foam_set(c, "writeInterval", k1 + max(k2, 1), "system/controlDict")
            solve(c, log="log.foamRun.stage2")
            row["total"] = time.perf_counter() - t0
            row["checks_pass"] = all(ch["pass"] for ch in compute_metrics(c)["checks"].values())
        print(f"E upwind start k1 {k1}: {row}", flush=True)
        out["upwind_start"].append(row)

    # E4: smoothing of the local time step (fixed at 1 = none in the case)
    out["rDeltaT_smoothing"] = []
    for coeff in (1.0, 0.1, 0.02):
        c = make_variant(RUNS / f"E_smooth{coeff}", n=n, limiter=lim, flux=flux, maxCo=co,
                         iters=iters_for(n, co, 4000), write=100)
        foam_set(c, "PIMPLE/rDeltaTSmoothingCoeff", coeff, "system/fvSolution")
        mesh(c)
        solve(c)
        s = summarise(history(c))
        prune(c)
        row = {"coeff": coeff, "k_conv": s.get("k_conv"), "feasible": s.get("feasible"),
               "L1_p": s.get("L1_p")}
        print(f"E rDeltaT smoothing {coeff}: {row}", flush=True)
        out["rDeltaT_smoothing"].append(row)
    return out


# ------------------------------------------------------------------------------------- stage R
def stage_r(E, jobs):
    """Refine the winner: Courant number in 0.01 steps between the winner's Co and the next
    (unsteady) grid value, and iterations-to-convergence to 10-iteration resolution."""
    w = E["winner"]
    lim, flux, n = w["limiter"], w["flux"], w["n"]
    cos = [round(w["co"] + 0.01 * i, 2) for i in range(0, 5)]

    def go(co):
        s, h = run_history(f"R_{tag(lim, flux)}_n{n}_co{co}", n, lim, flux, co,
                           iters_for(n, co, 4000), 10)
        print(f"R {tag(lim, flux):26s} n {n} Co {co}: {status(s)}", flush=True)
        return {"limiter": lim, "flux": flux, "co": co, **s,
                "history": [{"k": m["iterations"], "errors": m.get("errors"), "L1_p": m.get("L1_p")}
                            for m in h]}
    rows = parallel(go, cos, jobs)
    ok = [r for r in rows if not r.get("diverged") and r["feasible"] and r["k_conv"]]
    best = min(ok, key=lambda r: r["k_conv"])
    walls = []
    for _ in range(3):
        wall, m, c = timed_case("R_timed", n, lim, flux, best["co"], int(best["k_conv"]))
        walls.append(wall)
    shutil.rmtree(c)
    out = {"rows": rows, "best": {"limiter": lim, "flux": flux, "n": n, "co": best["co"],
                                  "k": best["k_conv"], "walls": walls,
                                  "median": statistics.median(walls),
                                  "checks_pass": all(ch["pass"] for ch in m["checks"].values())}}
    print(f"R best: Co {best['co']} k {best['k_conv']:.0f}: {out['best']['median']:.2f} s", flush=True)
    return out


# ------------------------------------------------------------------------------------- stage S
def stage_s(C, R, K, jobs):
    """Supplement to the branch and bound. Stage C assumed iterations fall at most as 1/Co; the
    sweeps show up to a factor g better (worst observed pair). Every pruned bound is divided by g,
    and any scheme whose corrected bound beats the winner's measured time is swept and timed."""
    g = 1.0
    by = {}
    for r in C["rows"]:
        if not r.get("diverged") and r["feasible"] and r["k_conv"]:
            by.setdefault((r["limiter"], r["flux"], r["n"]), {})[r["co"]] = r["k_conv"]
    for d in by.values():
        for a in d:
            for b in d:
                if b > a:
                    g = max(g, d[a] * a / (d[b] * b))
    best = R["best"]["median"]
    out = {"g": g, "winner_measured_s": best, "decisions": [], "rows": [], "timed": []}
    cost = {(k["limiter"], k["flux"]): k["us_per_cell_iter"] * 1e-6 for k in K}
    for dcs in C["decisions"]:
        if dcs["swept"]:
            continue
        corrected = dcs["bound_s"] / g
        sweep = corrected < best
        out["decisions"].append({**dcs, "corrected_bound_s": corrected, "swept_in_S": sweep})
        print(f"S {tag(dcs['limiter'], dcs['flux'])}: bound {dcs['bound_s']:.2f} / g {g:.2f} = "
              f"{corrected:.2f} s vs winner {best:.2f} s -> {'sweep' if sweep else 'pruned'}", flush=True)
        if not sweep:
            continue
        lim, flux, n0 = dcs["limiter"], dcs["flux"], dcs["n_min"]
        items = [(n, co) for n in (n0 - 1, n0, n0 + 1, n0 + 2, n0 + 4) for co in COS_C]

        def go(it):
            n, co = it
            sm, _ = run_history(f"S_{tag(lim, flux)}_n{n}_co{co}", n, lim, flux, co,
                                iters_for(n, co, 4000), 100)
            print(f"S {tag(lim, flux):26s} n {n:2d} Co {co}: {status(sm)}", flush=True)
            return {"limiter": lim, "flux": flux, "co": co, **sm}
        rows = parallel(go, items, jobs)
        out["rows"] += rows
        ok = sorted((r for r in rows if not r.get("diverged") and r["feasible"] and r["k_conv"]),
                    key=lambda r: r["cells"] * r["k_conv"])[:2]
        for r in ok:
            walls = []
            for _ in range(3):
                wall, m, c = timed_case("S_timed", r["n"], lim, flux, r["co"], int(r["k_conv"]))
                walls.append(wall)
            shutil.rmtree(c)
            row = {"limiter": lim, "flux": flux, "n": r["n"], "co": r["co"], "k": r["k_conv"],
                   "walls": walls, "median": statistics.median(walls),
                   "est_s": cost[(lim, flux)] * r["cells"] * r["k_conv"]}
            print(f"S timed {tag(lim, flux)} n {r['n']} Co {r['co']} k {r['k_conv']:.0f}: "
                  f"{row['median']:.2f} s", flush=True)
            out["timed"].append(row)
    return out


# ------------------------------------------------------------------------------------- stage F
def stage_f(repeats=5):
    """Time the shipped Allrun end to end (mesh, checkMesh, solve, verification, figures)."""
    tmp = RUNS / "F_allrun"
    if tmp.exists():
        shutil.rmtree(tmp)
    shutil.copytree(CASE, tmp, ignore=shutil.ignore_patterns("study", "results", "log.*",
                                                             "[1-9]*", "polyMesh", "__pycache__"))
    rows = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        rc = subprocess.run(["./Allrun"], cwd=tmp, capture_output=True, text=True).returncode
        rows.append({"rc": rc, "total": time.perf_counter() - t0})
        print(f"F Allrun: exit {rc}, {rows[-1]['total']:.2f} s", flush=True)
    # Breakdown: the same steps as Allrun, timed one by one
    np_ = int(subprocess.run(["foamDictionary", "-entry", "numberOfSubdomains", "-value",
                              "system/decomposeParDict"], cwd=tmp, capture_output=True,
                             text=True).stdout)
    steps = {"Allclean": ["./Allclean"], "blockMesh": ["blockMesh"], "checkMesh": ["checkMesh"],
             "decomposePar": ["decomposePar", "-force"],
             f"foamRun ({np_} MPI ranks)": ["mpirun", "-np", str(np_), "foamRun", "-parallel"],
             "reconstructPar": ["reconstructPar"],
             "postprocess.py": ["python3", "postprocess.py", "."]}
    parts = {}
    for name, cmd in steps.items():
        t0 = time.perf_counter()
        subprocess.run(cmd, cwd=tmp, capture_output=True)
        parts[name] = time.perf_counter() - t0
    print(f"F breakdown: {parts}", flush=True)
    m = json.loads((tmp / "results/metrics.json").read_text())
    return {"runs": rows, "median_total": statistics.median(r["total"] for r in rows),
            "breakdown": parts, "metrics": m}


# ------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", nargs="*", default=[], help="stages to rerun (A..F)")
    ap.add_argument("--jobs", type=int, default=6, help="concurrent cases in stages A-C")
    ap.add_argument("--stop-after", default="F", help="last stage to run")
    a = ap.parse_args()
    RUNS.mkdir(exist_ok=True)
    cores = int(subprocess.run("lscpu -p=core | grep -v '^#' | sort -u | wc -l", shell=True,
                               capture_output=True, text=True).stdout)

    def stage(name, fn):
        f = RES / f"{name}.json"
        if f.exists() and name not in a.force:
            return json.loads(f.read_text())
        t0 = time.time()
        r = fn()
        save(r, f)
        print(f"== stage {name} done in {time.time() - t0:.0f} s", flush=True)
        return r

    order = "ABCDERF"[:"ABCDERF".index(a.stop_after.upper()) + 1]
    A = stage("A", lambda: stage_a(a.jobs))
    B = stage("B", lambda: stage_b(A, a.jobs)) if "B" in order else None
    K = stage("K", lambda: stage_k(A)) if "C" in order else None
    C = stage("C", lambda: stage_c(A, B, K, a.jobs)) if "C" in order else None
    D = stage("D", lambda: stage_d(C)) if "D" in order else None
    E = stage("E", lambda: stage_e(D, cores)) if "E" in order else None
    R = stage("R", lambda: stage_r(E, a.jobs)) if "R" in order else None
    if "R" in order:
        stage("S", lambda: stage_s(C, R, K, a.jobs))
    if "F" in order:
        stage("F", stage_f)
    env = {"cpu": subprocess.run("lscpu | grep 'Model name'", shell=True, capture_output=True,
                                 text=True).stdout.split(":")[-1].strip(),
           "physical_cores": cores, "openfoam": os.environ.get("WM_PROJECT_VERSION")}
    save(env, RES / "environment.json")


if __name__ == "__main__":
    main()
