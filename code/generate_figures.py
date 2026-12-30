"""Generate publication-grade figures for the half-line p-Laplacian paper.

Zero SciPy dependency: uses pure NumPy/mpmath solvers from common.py and Matplotlib.
"""

import math
import os
import sys
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    PSineTable,
    airy_constants_50,
    eval_eigenpair_on_grid,
    solve_eigenvalue_p,
)


OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")


def setup_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.titlesize": 10,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
    })


def make_fig1():
    ps = np.linspace(1.25, 4.0, 17)
    rat_D = []
    rat_N = []
    for p in ps:
        tab = PSineTable(float(p))
        L_hl = 10.0
        l1d = solve_eigenvalue_p(float(p), lambda x: x, L_hl, mode_k=1, bc="D", table=tab)
        l2d = solve_eigenvalue_p(float(p), lambda x: x, L_hl, mode_k=2, bc="D", table=tab)
        l1n = solve_eigenvalue_p(float(p), lambda x: x, L_hl, mode_k=1, bc="N", table=tab)
        l2n = solve_eigenvalue_p(float(p), lambda x: x, L_hl, mode_k=2, bc="N", table=tab)
        rat_D.append(l2d / l1d)
        rat_N.append(l2n / l1n)

    ac = airy_constants_50()
    r2_D = float(ac["ratio_D"])
    r2_N = float(ac["ratio_N"])

    # Panel (b): finite-interval [0, 3.5] linear ratio vs c
    cs = np.linspace(0.0, 4.0, 17)
    L_fin = 3.5
    curves = {}
    hl_limits = {}
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            vals = []
            for c in cs:
                V_c = lambda x, cc=float(c): cc * x
                l1 = solve_eigenvalue_p(p, V_c, L_fin, mode_k=1, bc=bc, table=tab)
                l2 = solve_eigenvalue_p(p, V_c, L_fin, mode_k=2, bc=bc, table=tab)
                vals.append(l2 / l1)
            curves[(p, bc)] = vals
            l1_h = solve_eigenvalue_p(p, lambda x: x, 11.0, mode_k=1, bc=bc, table=tab)
            l2_h = solve_eigenvalue_p(p, lambda x: x, 11.0, mode_k=2, bc=bc, table=tab)
            hl_limits[(p, bc)] = l2_h / l1_h

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Okabe-Ito colors
    col_N = "#0072B2"
    col_D = "#D55E00"
    col_G = "#009E73"

    # Panel (a)
    ax1.plot(ps, rat_N, color=col_N, lw=2.0, label=r"Neumann $u'(0)=0$")
    ax1.plot(ps, rat_D, color=col_D, lw=2.0, label=r"Dirichlet $u(0)=0$")
    ax1.scatter([2.0], [r2_N], s=55, facecolor="white", edgecolor=col_N, lw=1.8, zorder=5)
    ax1.scatter([2.0], [r2_D], s=55, facecolor="white", edgecolor=col_D, lw=1.8, zorder=5)
    ax1.annotate(
        rf"$|a'_2|/|a'_1| = {r2_N:.5f}$",
        xy=(2.0, r2_N), xytext=(1.32, 3.92),
        arrowprops=dict(arrowstyle="->", color=col_N, lw=1.0),
        color=col_N, fontsize=8.5,
    )
    ax1.annotate(
        rf"$|a_2|/|a_1| = {r2_D:.5f}$",
        xy=(2.0, r2_D), xytext=(2.25, r2_D + 0.48),
        arrowprops=dict(arrowstyle="->", color=col_D, lw=1.0),
        color=col_D, fontsize=8.5,
    )
    ax1.set_xlabel(r"Exponent $p$")
    ax1.set_ylabel(r"Linear benchmark $\lambda_{2,p}(x)/\lambda_{1,p}(x)$")
    ax1.set_title(r"(a) Computed linear benchmarks vs. $p$")
    ax1.set_xlim(1.2, 4.05)
    ax1.set_ylim(1.3, 6.75)
    ax1.grid(alpha=0.25, lw=0.6)
    ax1.legend(frameon=False, loc="upper left")

    # Panel (b)
    styles = {
        (1.5, "N"): (col_G, "-", r"$p=1.5$ (N)"),
        (2.0, "N"): (col_N, "-", r"$p=2.0$ (N)"),
        (2.5, "N"): ("#56B4E9", "-", r"$p=2.5$ (N)"),
        (1.5, "D"): (col_G, "--", r"$p=1.5$ (D)"),
        (2.0, "D"): (col_D, "--", r"$p=2.0$ (D)"),
        (2.5, "D"): ("#E69F00", "--", r"$p=2.5$ (D)"),
    }
    for key in [(1.5, "N"), (2.0, "N"), (2.5, "N"), (1.5, "D"), (2.0, "D"), (2.5, "D")]:
        c_col, ls, lbl = styles[key]
        ax2.plot(cs, curves[key], color=c_col, ls=ls, lw=1.7, label=lbl)
        ax2.axhline(hl_limits[key], color=c_col, ls=":", lw=0.9, alpha=0.7)

    ax2.set_xlabel(r"Linear slope $c$ on $[0, 3.5]$ ($Q(x) = cx$)")
    ax2.set_ylabel(r"Truncated ratio $\lambda_{2,p}^D(cx;[0,3.5])/\lambda_{1,p}^D(cx;[0,3.5])$")
    ax2.set_title(r"(b) Monotone truncation descent to half-line limit")
    ax2.set_xlim(0.0, 4.0)
    ax2.grid(alpha=0.25, lw=0.6)
    ax2.legend(frameon=False, ncol=2, loc="upper right")

    fig.savefig(os.path.join(OUT_DIR, "fig1_airy_and_truncation.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, "fig1_airy_and_truncation.pdf"))
    plt.close(fig)


def make_fig2():
    # Panel (a): Real computed F crossings & secant/knee exclusion on [0, 4], p=2, bc=D
    p_demo = 2.0
    L_demo = 4.0
    V_demo = lambda x: 0.2 * x + 3.0 * max(0.0, x - 2.6)
    tab2 = PSineTable(p_demo)
    l1 = solve_eigenvalue_p(p_demo, V_demo, L_demo, mode_k=1, bc="D", table=tab2)
    l2 = solve_eigenvalue_p(p_demo, V_demo, L_demo, mode_k=2, bc="D", table=tab2)
    xs, u1, _, _ = eval_eigenpair_on_grid(p_demo, V_demo, l1, L_demo, bc="D", table=tab2)
    _, u2, _, _ = eval_eigenpair_on_grid(p_demo, V_demo, l2, L_demo, bc="D", table=tab2)
    F = (u2 ** 2) / l2 - (u1 ** 2) / l1

    crossings = []
    for i in range(1, len(xs) - 2):
        if F[i] * F[i + 1] <= 0.0 and (F[i] != 0.0 or F[i + 1] != 0.0):
            t = abs(F[i]) / (abs(F[i]) + abs(F[i + 1]))
            crossings.append(float(xs[i] + t * (xs[i + 1] - xs[i])))
    a_c, b_c = crossings[0], crossings[1]
    print(f"Fig 2(a) crossings: a_c={a_c:.7f}, b_c={b_c:.7f}")
    s_c = (V_demo(b_c) - V_demo(a_c)) / (b_c - a_c)
    d_c = V_demo(a_c) - s_c * a_c

    V_arr = np.array([V_demo(float(x)) for x in xs])
    L_arr = s_c * xs + d_c

    # Panel (b): Excess R(V)/R(x) - 1 across convex vs non-convex/shifted cases at p in {1.5, 2.0, 2.5}, D and N
    cases = [
        (r"$V(x)=x^2$", lambda x: x * x, 10.0),
        (r"$V(x)=(x-1)_+$", lambda x: max(0.0, x - 1.0), 12.0),
        (r"$V(x)=\cosh x - 1$", lambda x: math.cosh(min(x, 20.0)) - 1.0, 5.0),
        (r"$V(x)=\sqrt{x}$ (concave)", lambda x: math.sqrt(x), 12.0),
        (r"$V(x)=5+x$ ($V(0)>0$)", lambda x: 5.0 + x, 10.0),
    ]
    p_list = [1.5, 2.0, 2.5]
    excess_D = {c[0]: [] for c in cases}
    excess_N = {c[0]: [] for c in cases}
    for p in p_list:
        tab = PSineTable(p)
        l1d_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=1, bc="D", table=tab)
        l2d_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=2, bc="D", table=tab)
        rd_0 = l2d_0 / l1d_0
        l1n_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=1, bc="N", table=tab)
        l2n_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=2, bc="N", table=tab)
        rn_0 = l2n_0 / l1n_0
        for cname, cfn, L_u in cases:
            l1d = solve_eigenvalue_p(p, cfn, L_u, mode_k=1, bc="D", table=tab)
            l2d = solve_eigenvalue_p(p, cfn, L_u, mode_k=2, bc="D", table=tab)
            excess_D[cname].append((l2d / l1d) / rd_0 - 1.0)
            l1n = solve_eigenvalue_p(p, cfn, L_u, mode_k=1, bc="N", table=tab)
            l2n = solve_eigenvalue_p(p, cfn, L_u, mode_k=2, bc="N", table=tab)
            excess_N[cname].append((l2n / l1n) / rn_0 - 1.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), constrained_layout=True)

    # Panel (a)
    ax1.axvspan(0.0, a_c, color="#009E73", alpha=0.14, label=r"$F \geq 0$ (flanks)")
    ax1.axvspan(a_c, b_c, color="#CC79A7", alpha=0.14, label=r"$F < 0$ (middle)")
    ax1.axvspan(b_c, L_demo, color="#009E73", alpha=0.14)
    ax1.plot(xs, V_arr, color="#0072B2", lw=2.2, label=r"Convex knee $V(x)$")
    ax1.plot(xs, L_arr, color="#D55E00", ls="--", lw=1.7, label=r"Secant $L_{\mathrm{sec}}(x)=sx+d$")
    ax1.scatter([a_c, b_c], [V_demo(a_c), V_demo(b_c)], color="#D55E00", s=38, zorder=5)
    ax1.axvline(a_c, color="0.45", ls=":", lw=1.0)
    ax1.axvline(b_c, color="0.45", ls=":", lw=1.0)
    ax1.text(0.5 * a_c, 4.85, "$+$", ha="center", va="center", fontsize=11, color="#006B4E", fontweight="bold")
    ax1.text(0.5 * (a_c + b_c), 4.85, "$-$", ha="center", va="center", fontsize=11, color="#8E3B6B", fontweight="bold")
    ax1.text(0.5 * (b_c + L_demo), 4.85, "$+$", ha="center", va="center", fontsize=11, color="#006B4E", fontweight="bold")
    ax1.annotate(rf"$a = {a_c:.3f}$", xy=(a_c, V_demo(a_c)), xytext=(a_c + 0.35, V_demo(a_c) + 0.95),
                 arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9), fontsize=8.5)
    ax1.annotate(rf"$b = {b_c:.3f}$", xy=(b_c, V_demo(b_c)), xytext=(b_c - 1.1, V_demo(b_c) + 1.05),
                 arrowprops=dict(arrowstyle="->", color="0.3", lw=0.9), fontsize=8.5)
    ax1.axhline(0.0, color="0.3", lw=0.7)
    ax1.set_xlabel(r"Position $x \in [0, 4]$")
    ax1.set_ylabel(r"Potential / Secant height")
    ax1.set_title(r"(a) Secant alignment $(V - L_{\mathrm{sec}})F \geq 0$ ($p=2$, D)")
    ax1.set_xlim(0.0, L_demo)
    ax1.set_ylim(-0.6, 5.4)
    ax1.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.08, 0.90), fontsize=7.8)

    # Panel (b)
    y_pos = np.arange(len(cases))
    bar_h = 0.24
    # Plot p=2.0 and p=1.5/2.5 markers for Neumann (clear contrast) and Dirichlet
    vals_2_D = [excess_D[c[0]][1] for c in cases]
    vals_2_N = [excess_N[c[0]][1] for c in cases]
    cols_D = ["#D55E00" if v >= 0 else "#CC79A7" for v in vals_2_D]
    cols_N = ["#0072B2" if v >= 0 else "#999999" for v in vals_2_N]

    ax2.barh(y_pos + 0.14, vals_2_N, height=bar_h, color=cols_N, alpha=0.88, label=r"$p=2.0$, Neumann")
    ax2.barh(y_pos - 0.14, vals_2_D, height=bar_h, color=cols_D, alpha=0.88, label=r"$p=2.0$, Dirichlet")
    # Overlay p=1.5 and p=2.5 as open markers for Neumann
    vals_15_N = [excess_N[c[0]][0] for c in cases]
    vals_25_N = [excess_N[c[0]][2] for c in cases]
    ax2.scatter(vals_15_N, y_pos + 0.14, marker="o", s=26, facecolor="white", edgecolor="black", zorder=5, label=r"$p=1.5$ (N)")
    ax2.scatter(vals_25_N, y_pos + 0.14, marker="s", s=24, facecolor="white", edgecolor="black", zorder=5, label=r"$p=2.5$ (N)")

    ax2.axvline(0.0, color="black", lw=1.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([c[0] for c in cases])
    ax2.invert_yaxis()
    ax2.set_xlabel(r"Relative excess $R_{p}(V)/R_{p}(x) - 1$")
    ax2.set_title(r"(b) Convex excess vs. boundary violations")
    ax2.grid(axis="x", alpha=0.25, lw=0.6)
    ax2.legend(frameon=False, loc="lower right", fontsize=7.6)

    fig.savefig(os.path.join(OUT_DIR, "fig2_secant_and_convex.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, "fig2_secant_and_convex.pdf"))
    plt.close(fig)


def main():
    t0 = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    setup_style()
    make_fig1()
    make_fig2()
    print(f"Generated fig1 and fig2 in {OUT_DIR} in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
