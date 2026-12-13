#!/usr/bin/env python3
"""Figures and Markdown tables from the study results (study/results/*.json).

Usage:  python3 study/plot_study.py      -> study/results/fig_*.png, study/results/tables.md
"""
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
import numpy as np  # noqa: E402

RES = Path(__file__).resolve().parent / "results"
TOL = {"beta_deg_abs": 0.10, "p2_p1_rel": 1e-3, "T2_T1_rel": 1e-3, "M2_rel": 1e-3}
LABEL = {"beta_deg_abs": r"shock angle $\beta$", "p2_p1_rel": r"$p_2/p_1$",
         "T2_T1_rel": r"$T_2/T_1$", "M2_rel": r"$M_2$"}

# Categorical slots in fixed order (reference palette) + a marker per scheme as secondary encoding
LIMITERS = ["upwind", "Minmod", "vanAlbada", "vanLeer", "MUSCL", "limitedLinear 1"]
COLOR = dict(zip(LIMITERS, ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]))
MARK = dict(zip(LIMITERS, ["o", "s", "^", "D", "v", "P"]))
STATUS = {"feasible": "#0aac23", "converged": "#fbb315", "unsteady": "#f18a59", "diverged": "#dc3c3d"}
INK, INK2 = "#191919", "#666666"

plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
                     "lines.linewidth": 2, "legend.frameon": False, "savefig.dpi": 160})


def load(name):
    f = RES / f"{name}.json"
    return json.loads(f.read_text()) if f.exists() else None


def state(r):
    if r.get("diverged"):
        return "diverged"
    return "feasible" if r["feasible"] else "converged" if r["converged"] else "unsteady"


def name(lim, flux="Kurganov"):
    return lim if flux == "Kurganov" else f"{lim} (Tadmor)"


# ----------------------------------------------------------------------------------- figures
def fig_stability(A):
    rows = [(f, l) for f in ("Kurganov", "Tadmor") for l in LIMITERS]
    cos = sorted({r["co"] for r in A})
    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    sym = {"feasible": "✓", "converged": "○", "unsteady": "~", "diverged": "✕"}
    for i, (f, l) in enumerate(rows):
        for j, co in enumerate(cos):
            r = next(r for r in A if r["flux"] == f and r["limiter"] == l and r["co"] == co)
            s = state(r)
            ax.add_patch(plt.Rectangle((j + 0.04, i + 0.04), 0.92, 0.92, color=STATUS[s], lw=0))
            ax.text(j + 0.5, i + 0.5, sym[s], ha="center", va="center", color=INK, fontsize=10)
    ax.set(xlim=(0, len(cos)), ylim=(len(rows), 0), xticks=np.arange(len(cos)) + 0.5,
           xticklabels=[f"{c:g}" for c in cos], yticks=np.arange(len(rows)) + 0.5,
           yticklabels=[f"{l}  ({f})" for f, l in rows], xlabel="maxCo (local time stepping)")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=STATUS[k]) for k in STATUS]
    ax.legend(handles, ["✓ converged, meets tolerances", "○ converged, outside tolerances",
                        "~ not steady after 6000 it", "✕ diverged"],
              loc="upper center", bbox_to_anchor=(0.4, -0.12), ncol=2, fontsize=8)
    fig.suptitle("Stage A: stability screen, n = 12 (9 072 cells), 6000 iterations",
                 x=0.02, ha="left", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(RES / "fig_stability.png")
    plt.close(fig)


def fig_mesh(B):
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6), sharex=True)
    for ax, key in zip(axs.flat, TOL):
        for lim in LIMITERS:
            rs = sorted((r for r in B if r["limiter"] == lim and r["flux"] == "Kurganov"
                         and not r.get("diverged")), key=lambda r: r["n"])
            if rs:
                ax.loglog([r["n"] for r in rs], [r["errors"][key] / TOL[key] for r in rs],
                          marker=MARK[lim], ms=4, lw=1.5, color=COLOR[lim], label=lim)
        ax.axhline(1, color=INK, lw=1, ls="--")
        ax.text(0.99, 1.0, "tolerance", transform=ax.get_yaxis_transform(), ha="right",
                va="bottom", color=INK2, fontsize=7.5)
        ax.set_title(f"error in {LABEL[key]}", loc="left", color=INK, fontsize=9)
        ax.grid(True, which="major")
        ax.set_xticks([10, 14, 20, 28, 40, 56])
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for ax in axs[1]:
        ax.set_xlabel("n (cells per 25 mm); h = 25 mm / n")
    for ax in axs[:, 0]:
        ax.set_ylabel("error / tolerance")
    hs, ls = axs[0, 0].get_legend_handles_labels()
    fig.legend(hs, ls, loc="lower center", ncol=6, fontsize=7.5)
    fig.suptitle("Stage B: converged error vs mesh resolution (Kurganov flux)", x=0.02, ha="left",
                 color=INK)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(RES / "fig_mesh_convergence.png")
    plt.close(fig)


def fig_l1(B):
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    fits = {}
    for lim in LIMITERS:
        rs = sorted((r for r in B if r["limiter"] == lim and r["flux"] == "Kurganov"
                     and not r.get("diverged")), key=lambda r: r["n"])
        if len(rs) < 2:
            continue
        h = np.array([25.0 / r["n"] for r in rs])
        e = np.array([r["L1_p"] for r in rs])
        p = np.polyfit(np.log(h), np.log(e), 1)[0]
        fits[lim] = p
        ax.loglog(h, e, marker=MARK[lim], ms=4, lw=1.5, color=COLOR[lim], label=f"{lim} (slope {p:.2f})")
    hh = np.array([0.6, 2.6])
    ax.loglog(hh, 3.5e-3 * hh, color=INK2, lw=1, ls=":", label="slope 1 (first order)")
    ax.set(xlabel="cell size h [mm]", ylabel=r"$\|p - p_{exact}\|_{L1}$ / ($p_2 - p_1$)")
    ax.grid(True, which="major")
    ax.legend(fontsize=7)
    ax.set_title("Global pressure error vs cell size (Kurganov flux)", loc="left", color=INK)
    fig.tight_layout()
    fig.savefig(RES / "fig_L1_order.png")
    plt.close(fig)
    return fits


def fig_timing(D, winner, R=None):
    rows = sorted(D + ([dict(R["best"], cells=None)] if R else []), key=lambda d: d["median"])
    best = {}
    for d in rows:
        best.setdefault((d["limiter"], d["flux"]), d)
    rows = sorted(best.values(), key=lambda d: d["median"], reverse=True)
    fig, ax = plt.subplots(figsize=(6.4, 0.42 * len(rows) + 1.2))
    y = np.arange(len(rows))
    med = [d["median"] for d in rows]
    lo = [d["median"] - min(d["walls"]) for d in rows]
    hi = [max(d["walls"]) - d["median"] for d in rows]
    cols = [COLOR[d["limiter"]] for d in rows]
    ax.barh(y, med, height=0.6, color=cols, xerr=[lo, hi], ecolor=INK2, capsize=2)
    for yi, d in zip(y, rows):
        ax.text(d["median"] + max(hi) + 0.02 * max(med), yi,
                f"{d['median']:.1f} s  (n = {d['n']}, Co {d['co']:g}, {d['k']:.0f} it)",
                va="center", fontsize=7.5, color=INK)
    ax.set(yticks=y, yticklabels=[name(d["limiter"], d["flux"]) for d in rows],
           xlabel="serial solver wall-clock time [s] (median of 3, whiskers = range)",
           xlim=(0, max(med) * 1.6))
    ax.grid(True, axis="x")
    fig.suptitle("Fastest setting of each scheme that meets every tolerance (serial)",
                 x=0.02, ha="left", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(RES / "fig_timing.png")
    plt.close(fig)


def fig_pareto(B, K, D, R):
    """Accuracy-time frontier over every converged stage-B run. Time = cells x iterations x the
    measured serial cost of the scheme (stage K), checked against the stage-D measurements."""
    cost = {(k["limiter"], k["flux"]): k["us_per_cell_iter"] * 1e-6 for k in K}
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    for lim in LIMITERS:
        for flux in ("Kurganov", "Tadmor"):
            rs = sorted((r for r in B if r["limiter"] == lim and r["flux"] == flux
                         and not r.get("diverged") and r["converged"] and r.get("k_conv")),
                        key=lambda r: r["n"])
            if not rs:
                continue
            x = [cost[(lim, flux)] * r["cells"] * r["k_conv"] for r in rs]
            y = [r["L1_p"] for r in rs]
            ls = "-" if flux == "Kurganov" else ":"
            ax.plot(x, y, ls, color=COLOR[lim], lw=1.2, label=name(lim, flux))
            for xi, yi, r in zip(x, y, rs):
                ax.plot(xi, yi, MARK[lim], ms=5, color=COLOR[lim])
    w = R["best"]
    ax.scatter(w["median"], R["rows"][[r["co"] for r in R["rows"]].index(w["co"])]["L1_p"], s=160,
               facecolor="none", edgecolor=INK, lw=1.2, zorder=5)
    ax.annotate(f"shipped setting\n(n = {w['n']}, Co {w['co']:g}, measured)",
                (w["median"], R["rows"][[r["co"] for r in R["rows"]].index(w["co"])]["L1_p"]),
                xytext=(0.02, 0.62), textcoords="axes fraction", fontsize=7.5, color=INK,
                arrowprops={"arrowstyle": "-", "color": INK2, "lw": 0.8})
    ax.set(xscale="log", yscale="log", xlabel="serial solver time [s]  (cells x iterations x measured cost)",
           ylabel=r"global error $\|p - p_{exact}\|_{L1}$ / ($p_2 - p_1$)")
    ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks([3, 10, 30, 100, 300, 1000])
    ax.grid(True, which="major")
    ax.legend(fontsize=7, ncol=4, loc="upper center", bbox_to_anchor=(0.45, -0.14))
    ax.set_title("Accuracy vs run time: every mesh-study run that meets all tolerances\n"
                 "(solid = Kurganov flux, dotted = Tadmor flux)", loc="left", color=INK, fontsize=9)
    fig.tight_layout()
    fig.savefig(RES / "fig_pareto.png")
    plt.close(fig)


def fig_iterations(R):
    w = R["best"]
    r = next(r for r in R["rows"] if r["co"] == w["co"])
    h = [m for m in r["history"] if m["errors"]]
    k = np.array([m["k"] for m in h])
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    for key, lim in zip(TOL, ["upwind", "Minmod", "vanAlbada", "vanLeer"]):
        ax.semilogy(k, [m["errors"][key] / TOL[key] for m in h], color=COLOR[lim], lw=1.5,
                    label=LABEL[key])
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.axvline(w["k"], color=INK2, lw=1, ls=":")
    ax.text(w["k"] + 40, 30, f"endTime = {w['k']:.0f}", fontsize=8, color=INK)
    ax.set(xlabel="iteration (local time stepping)", ylabel="error / tolerance", ylim=(1e-2, 1e2),
           xlim=(0, 3000))
    ax.grid(True)
    ax.legend(fontsize=8, ncol=2, loc="lower left")
    ax.set_title(f"Iterative convergence of the shipped setting ({name(w['limiter'])}, "
                 f"n = {w['n']}, Co {w['co']:g})", loc="left", color=INK, fontsize=9)
    fig.tight_layout()
    fig.savefig(RES / "fig_iterations.png")
    plt.close(fig)


# ----------------------------------------------------------------------------------- tables
def tables(A, B, C, D, E, F, fits):
    out = []
    if B:
        out.append("### Stage B: smallest feasible n per scheme\n")
        out.append("| scheme | Co | n_min | cells | L1 at n_min | observed L1 order |")
        out.append("|---|---|---|---|---|---|")
        for lim, flux in sorted({(r["limiter"], r["flux"]) for r in B}):
            rs = sorted((r for r in B if r["limiter"] == lim and r["flux"] == flux), key=lambda r: r["n"])
            nmin = None
            for r in reversed(rs):
                if r.get("diverged") or not r["feasible"]:
                    break
                nmin = r
            o = f"{fits[lim]:.2f}" if flux == "Kurganov" and lim in fits else "–"
            out.append(f"| {name(lim, flux)} | {rs[0]['co']:g} | {nmin['n'] if nmin else '> ' + str(rs[-1]['n'])} | "
                       f"{nmin['cells'] if nmin else '–'} | {nmin['L1_p']:.2e} | {o} |" if nmin else
                       f"| {name(lim, flux)} | {rs[0]['co']:g} | > {rs[-1]['n']} | – | – | {o} |")
    if C:
        out.append("\n### Stage C: branch and bound over schemes\n")
        out.append("| scheme | n_min | stage-B time estimate [s] | optimistic bound [s] | best so far [s] | decision |")
        out.append("|---|---|---|---|---|---|")
        for d in C["decisions"]:
            b = "–" if d["best_at_decision_s"] == float("inf") else f"{d['best_at_decision_s']:.2f}"
            out.append(f"| {name(d['limiter'], d['flux'])} | {d['n_min']} | {d['est_s']:.2f} | "
                       f"{d['bound_s']:.2f} | {b} | {'swept' if d['swept'] else 'pruned'} |")
        C = C["rows"]
        out.append("\n### Stage C: work (cells × iterations, millions) for feasible (n, Co); – = infeasible or unsteady\n")
        for lim, flux in sorted({(r["limiter"], r["flux"]) for r in C}):
            rs = [r for r in C if r["limiter"] == lim and r["flux"] == flux]
            ns = sorted({r["n"] for r in rs})
            cs = sorted({r["co"] for r in rs})
            out.append(f"**{name(lim, flux)}**\n")
            out.append("| n \\ Co | " + " | ".join(f"{c:g}" for c in cs) + " |")
            out.append("|---|" + "---|" * len(cs))
            for n in ns:
                cells = []
                for c in cs:
                    r = next((r for r in rs if r["n"] == n and r["co"] == c), None)
                    ok = r and not r.get("diverged") and r["feasible"] and r["k_conv"]
                    cells.append(f"{r['cells'] * r['k_conv'] / 1e6:.1f}" if ok else "–")
                out.append(f"| {n} | " + " | ".join(cells) + " |")
            out.append("")
    if D:
        out.append("### Stage D: serial wall-clock time (median of 3)\n")
        out.append("| scheme | n | Co | iterations | cells | time [s] | range [s] | L1 | all checks |")
        out.append("|---|---|---|---|---|---|---|---|---|")
        for d in sorted(D, key=lambda d: d["median"]):
            out.append(f"| {name(d['limiter'], d['flux'])} | {d['n']} | {d['co']:g} | {d['k']:.0f} | "
                       f"{d['cells']} | {d['median']:.2f} | {min(d['walls']):.2f}–{max(d['walls']):.2f} | "
                       f"{d['L1_p']:.2e} | {'pass' if d['checks_pass'] else 'FAIL'} |")
    if E:
        out.append("\n### Stage E: accelerators on the selected setting\n")
        out.append("| strategy | time [s] | checks |")
        out.append("|---|---|---|")
        for r in E["mpi"]:
            out.append(f"| MPI, {r['np']} rank(s) (incl. decompose/reconstruct) | {r['median']:.2f} | "
                       f"{'pass' if r['checks_pass'] else 'FAIL'} |")
        for r in E["mesh_sequencing"]:
            t = f"{r['total']:.2f}" if "total" in r else "did not converge"
            out.append(f"| mesh sequencing n {r['n_coarse']} → {E['winner']['n']} ({r['k1']} coarse it + "
                       f"{r['k2']} fine it) | {t} | {'pass' if r.get('checks_pass') else '–'} |")
        for r in E["upwind_start"]:
            t = f"{r['total']:.2f}" if "total" in r else "did not converge"
            out.append(f"| upwind start ({r['k1']} it) then switch (+{r['k2']} it) | {t} | "
                       f"{'pass' if r.get('checks_pass') else '–'} |")
        for r in E.get("rDeltaT_smoothing", []):
            out.append(f"| rDeltaTSmoothingCoeff {r['coeff']:g}: k_conv = {r['k_conv']} | – | "
                       f"{'pass' if r['feasible'] else 'FAIL'} |")
    if F:
        out.append("\n### Stage F: shipped Allrun, end to end\n")
        out.append("| run | " + " | ".join(str(i + 1) for i in range(len(F["runs"]))) + " | median |")
        out.append("|---|" + "---|" * (len(F["runs"]) + 1))
        out.append("| wall-clock [s] | " + " | ".join(f"{r['total']:.2f}" for r in F["runs"]) +
                   f" | {F['median_total']:.2f} |")
        out.append("\nBreakdown: " + ", ".join(f"{k} {v:.2f} s" for k, v in F["breakdown"].items()))
    (RES / "tables.md").write_text("\n".join(out) + "\n")


def main():
    A, B, C, D, E, F, K, R = (load(s) for s in "ABCDEFKR")
    fits = {}
    if A:
        fig_stability(A)
    if B:
        fig_mesh(B)
        fits = fig_l1(B)
    winner = E["winner"] if E else (min((d for d in D if d["checks_pass"]), key=lambda d: d["median"])
                                    if D else None)
    if D:
        fig_timing(D, winner, R)
    if B and K and R:
        fig_pareto(B, K, D, R)
    if R:
        fig_iterations(R)
    tables(A, B, C, D, E, F, fits)
    print((RES / "tables.md").read_text())


if __name__ == "__main__":
    main()
