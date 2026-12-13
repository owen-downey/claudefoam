"""Helpers for the parameter study: clone the example case with modified settings, run, time, analyse.

Every variant is a copy of the shipped example case with settings changed by `foamDictionary`
(the same way Allrun sets the resolution), so the study tests exactly the files in the case.
"""
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASE = HERE.parent
sys.path.insert(0, str(CASE))
from postprocess import TOL, compute_metrics  # noqa: E402

# Vector form of each limiter for reconstruct(U)
LIMITER_V = {"upwind": "upwind", "Minmod": "MinmodV", "vanAlbada": "vanAlbadaV",
             "vanLeer": "vanLeerV", "MUSCL": "MUSCLV", "limitedLinear 1": "limitedLinearV 1"}

# Deliverables and their absolute tolerances (relative tolerances scaled by the exact values)
DELIVERABLES = ("beta_deg", "p2_p1", "T2_T1", "M2")


def abs_tol(exact):
    return {"beta_deg": TOL["beta_deg_abs"], "p2_p1": TOL["p2_p1_rel"] * exact["p2_p1"],
            "T2_T1": TOL["T2_T1_rel"] * exact["T2_T1"], "M2": TOL["M2_rel"] * exact["M2"]}


def sh(cmd, case, log=None):
    with open(Path(case) / log, "w") if log else open("/dev/null", "w") as out:
        return subprocess.run(cmd, cwd=case, stdout=out, stderr=subprocess.STDOUT).returncode


def foam_set(case, entry, value, dictionary):
    r = sh(["foamDictionary", "-entry", entry, "-set", str(value), dictionary], case)
    if r:
        raise RuntimeError(f"foamDictionary failed: {entry} in {case}/{dictionary}")


def set_scheme(case, limiter, flux="Kurganov", maxCo=0.2):
    foam_set(case, "fluxScheme", flux, "system/fvSchemes")
    for f in ("rho", "T"):
        foam_set(case, f"interpolationSchemes/reconstruct({f})", limiter, "system/fvSchemes")
    foam_set(case, "interpolationSchemes/reconstruct(U)", LIMITER_V[limiter], "system/fvSchemes")
    foam_set(case, "PIMPLE/maxCo", maxCo, "system/fvSolution")


def make_variant(dest, n=20, limiter="limitedLinear 1", flux="Kurganov", maxCo=0.2,
                 iters=1000, write=None):
    """Copy the example case to dest with resolution n, scheme, Courant number and run length."""
    dest = Path(dest)
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    for item in ("0", "constant", "system"):
        shutil.copytree(CASE / item, dest / item)
    shutil.rmtree(dest / "constant/polyMesh", ignore_errors=True)
    for k, v in (("nU", n), ("nR", 8 * n), ("ny", 7 * n)):
        foam_set(dest, k, v, "system/blockMeshDict")
    set_scheme(dest, limiter, flux, maxCo)
    foam_set(dest, "endTime", iters, "system/controlDict")
    foam_set(dest, "writeInterval", write or iters, "system/controlDict")
    return dest


def mesh(case):
    if sh(["blockMesh"], case, "log.blockMesh"):
        raise RuntimeError(f"blockMesh failed in {case}")


def solve(case, np_=1, log="log.foamRun"):
    """Run foamRun (serial or MPI). Returns wall-clock seconds (nan if the run failed)."""
    case = Path(case)
    cmd = ["foamRun"]
    if np_ > 1:
        (case / "system/decomposeParDict").write_text(
            "FoamFile { format ascii; class dictionary; object decomposeParDict; }\n"
            f"numberOfSubdomains {np_};\nmethod scotch;\n")
        sh(["decomposePar", "-force"], case, "log.decomposePar")
        cmd = ["mpirun", "-np", str(np_), "foamRun", "-parallel"]
    t0 = time.perf_counter()
    rc = sh(cmd, case, log)
    wall = time.perf_counter() - t0
    if np_ > 1 and rc == 0:
        sh(["reconstructPar"], case, "log.reconstructPar")
        for p in case.glob("processor*"):
            shutil.rmtree(p)
    return wall if rc == 0 else float("nan")


def times(case):
    return sorted((d for d in Path(case).iterdir()
                   if d.is_dir() and re.fullmatch(r"[0-9.eE+-]+", d.name) and float(d.name) > 0),
                  key=lambda d: float(d.name))


def history(case):
    """Metrics at every written time, for iterative-convergence analysis."""
    out = []
    for t in times(case):
        try:
            m = compute_metrics(case, t)
            m.pop("_fields")
            out.append(m)
        except Exception as exc:  # diverged: NaN fields, no shock found, ...
            out.append({"iterations": float(t.name), "error": str(exc)[:200]})
    return out


def prune(case, keep_last=True):
    """Delete written time directories (all but the last) and the mesh, to save disk."""
    ts = times(case)
    for t in ts[:-1] if keep_last else ts:
        shutil.rmtree(t)
    shutil.rmtree(Path(case) / "constant/polyMesh", ignore_errors=True)


def summarise(h, tail_iters=2000):
    """Classify one run from its history.

    converged : every deliverable stays within 0.1 x tolerance of its final value over the last
                `tail_iters` iterations, and the mass imbalance passes its check at every write
                (iterative error an order of magnitude below the accuracy target)
    k_conv    : first written iteration from which every later write satisfies the same 0.1 x
                tolerance band around the final value AND every acceptance check passes
    feasible  : converged and all acceptance checks pass at the final iteration
    """
    ok = [m for m in h if "cfd" in m]
    if not ok or len(ok) < len(h):
        return {"diverged": True}
    f = ok[-1]
    band = {k: 0.1 * v for k, v in abs_tol(f["exact"]).items()}
    within = lambda m: all(abs(m["cfd"][k] - f["cfd"][k]) <= band[k] for k in DELIVERABLES)
    tail = [m for m in ok if m["iterations"] > f["iterations"] - tail_iters]
    mass_ok = all(m["errors"]["mass_imbalance_rel"] <= TOL["mass_imbalance_rel"] for m in tail)
    converged = all(within(m) for m in tail) and mass_ok
    k_conv = None
    for m in reversed(ok):
        if not (within(m) and all(c["pass"] for c in m["checks"].values())):
            break
        k_conv = m["iterations"]
    feasible = converged and all(c["pass"] for c in f["checks"].values())
    return {
        "diverged": False, "converged": converged, "feasible": feasible,
        "k_conv": k_conv if converged else None, "iterations": f["iterations"],
        "cells": f["cells"], "n": f["n"], "L1_p": f["L1_p"],
        "smear_cells": f["shock_smear_cells"], "errors": f["errors"],
        "tail_range": {k: max(m["cfd"][k] for m in tail) - min(m["cfd"][k] for m in tail)
                       for k in DELIVERABLES},
        "max_mass_imbalance_tail": max(m["errors"]["mass_imbalance_rel"] for m in tail),
    }


def save(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=1, default=float) + "\n")
