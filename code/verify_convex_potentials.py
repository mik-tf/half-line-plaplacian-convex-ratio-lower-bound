"""Verify strict lower bound across nonlinear increasing convex potentials (including knees
and flat shelves), secant sign alignment (V - L_sec)*F >= 0, and strict variational excess.
"""

import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    PSineTable,
    brent_root,
    eval_eigenpair_on_grid,
    simpson_integral,
    solve_eigenvalue_p,
)


def potentials():
    return [
        ("V(x) = x (linear baseline)", lambda x: x),
        ("V(x) = x^2", lambda x: x * x),
        ("V(x) = x^3", lambda x: x * x * x),
        ("V(x) = max(0, x - 1) (flat shelf)", lambda x: max(0.0, x - 1.0)),
        ("V(x) = 0.2*x + 2*max(0, x - 0.8)", lambda x: 0.2 * x + 2.0 * max(0.0, x - 0.8)),
        ("V(x) = 0.5*x + max(0, x-0.6) + max(0, x-1.5)", lambda x: 0.5 * x + max(0.0, x - 0.6) + max(0.0, x - 1.5)),
        ("V(x) = cosh(x) - 1", lambda x: math.cosh(min(x, 20.0)) - 1.0),
        ("V(x) = exp(x) - 1", lambda x: math.exp(min(x, 20.0)) - 1.0),
    ]


def main():
    t0 = time.time()
    print("=== 1. Half-Line Convex Ratio Excess Across p in {1.5, 2.0, 2.5} and BCs D, N ===")
    L_hl = 10.0
    pots = potentials()
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            l1_lin = solve_eigenvalue_p(p, lambda x: x, L_hl, mode_k=1, bc=bc, table=tab)
            l2_lin = solve_eigenvalue_p(p, lambda x: x, L_hl, mode_k=2, bc=bc, table=tab)
            r_lin = l2_lin / l1_lin
            print(f"\n  [p={p:.1f}, bc={bc}] Linear half-line benchmark (L={L_hl}): lam1={l1_lin:.8f}, lam2={l2_lin:.8f}, R={r_lin:.8f} (6dp={r_lin:.6f})")
            for name, V_fn in pots[1:]:
                if "shelf" in name or "0.2*x" in name:
                    L_use = 12.0
                elif "cosh" in name or "exp" in name:
                    L_use = 5.0
                else:
                    L_use = L_hl
                l1 = solve_eigenvalue_p(p, V_fn, L_use, mode_k=1, bc=bc, table=tab)
                l2 = solve_eigenvalue_p(p, V_fn, L_use, mode_k=2, bc=bc, table=tab)
                rat = l2 / l1
                excess = rat - r_lin
                assert excess > 1e-4, f"Expected strict excess > 0 for {name} at p={p}, bc={bc}, got {excess}"
                print(f"    {name:46s}: lam1={l1:8.5f}, lam2={l2:8.5f}, R={rat:8.6f}, R-R_lin=+{excess:.6f}")

    print("\n=== 2. Secant / Knee Alignment Check and Strict Positivity Regime ===")
    L_sec = 4.0
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            # First: evaluate pointwise residual alignment on eigenfunctions of V_knee(x) = max(0, x - 1)
            # (Note: for V_knee alone, int(xF) may be negative, so pointwise (V-L_sec)*F >= 0 holds
            # while positivity of int(V*F) requires int(x*F) >= 0 as in Lemma 2.)
            V_knee = lambda x: max(0.0, x - 1.0)
            l1 = solve_eigenvalue_p(p, V_knee, L_sec, mode_k=1, bc=bc, table=tab)
            l2 = solve_eigenvalue_p(p, V_knee, L_sec, mode_k=2, bc=bc, table=tab)
            xs, u1, _, _ = eval_eigenpair_on_grid(p, V_knee, l1, L_sec, bc=bc, table=tab)
            _, u2, _, _ = eval_eigenpair_on_grid(p, V_knee, l2, L_sec, bc=bc, table=tab)
            F = (np.abs(u2) ** p) / l2 - (np.abs(u1) ** p) / l1
            int_F = simpson_integral(F, xs)
            int_xF = simpson_integral(xs * F, xs)
            crossings = []
            for i in range(1, len(xs) - 2):
                if F[i] * F[i + 1] <= 0.0 and (F[i] != 0.0 or F[i + 1] != 0.0):
                    t = abs(F[i]) / (abs(F[i]) + abs(F[i + 1]))
                    crossings.append(float(xs[i] + t * (xs[i + 1] - xs[i])))
            assert int_F < 0.0
            assert 1 <= len(crossings) <= 2, f"Unexpected crossing count {crossings}"
            if len(crossings) == 2:
                a, b = crossings[0], crossings[1]
            elif F[1] < 0.0:
                a, b = 0.0, crossings[0]
            else:
                a, b = crossings[0], L_sec
            if b < L_sec - 1e-6:
                s = (V_knee(b) - V_knee(a)) / (b - a)
                d = V_knee(a) - s * a
                V_arr = np.array([V_knee(float(x)) for x in xs])
                L_arr = s * xs + d
                min_prod = float(np.min((V_arr - L_arr) * F))
                assert s >= -1e-12 and d <= 1e-12, f"Secant slope/intercept failed: s={s}, d={d}"
                assert min_prod >= -1e-8, f"Pointwise (V-L)*F < 0: {min_prod}"
                int_VF = simpson_integral(V_arr * F, xs)
                print(
                    f"  [Knee pointwise] p={p:.1f} bc={bc}: crossings={[round(z,4) for z in crossings]} "
                    f"| s={s:.4f}>=0, d={d:.4f}<=0, min((V-L)F)={min_prod:.2e}, int(xF)={int_xF:.5f}, int(VF)={int_VF:.5f}"
                )

            # Second: test full Lemma 2 / secant_strict hypotheses in the int(x*F) >= 0 regime
            # (using shifted background Q_bg(x) = 8 + 2*x so int(F) < 0 and int(x*F) > 0, paired with convex V_knee)
            Q_bg = lambda x: 8.0 + 2.0 * x
            l1_q = solve_eigenvalue_p(p, Q_bg, L_sec, mode_k=1, bc=bc, table=tab)
            l2_q = solve_eigenvalue_p(p, Q_bg, L_sec, mode_k=2, bc=bc, table=tab)
            xs_q, u1_q, _, _ = eval_eigenpair_on_grid(p, Q_bg, l1_q, L_sec, bc=bc, table=tab)
            _, u2_q, _, _ = eval_eigenpair_on_grid(p, Q_bg, l2_q, L_sec, bc=bc, table=tab)
            F_q = (np.abs(u2_q) ** p) / l2_q - (np.abs(u1_q) ** p) / l1_q
            int_Fq = simpson_integral(F_q, xs_q)
            int_xFq = simpson_integral(xs_q * F_q, xs_q)
            assert int_Fq < 0.0 and int_xFq > 0.0, f"Expected int_xFq > 0, got {int_xFq}"
            cr_q = []
            for i in range(1, len(xs_q) - 2):
                if F_q[i] * F_q[i + 1] <= 0.0 and (F_q[i] != 0.0 or F_q[i + 1] != 0.0):
                    t = abs(F_q[i]) / (abs(F_q[i]) + abs(F_q[i + 1]))
                    cr_q.append(float(xs_q[i] + t * (xs_q[i + 1] - xs_q[i])))
            aq, bq = (cr_q[0], cr_q[1]) if len(cr_q) == 2 else (0.0, cr_q[0])
            sq = (V_knee(bq) - V_knee(aq)) / (bq - aq)
            dq = V_knee(aq) - sq * aq
            Vq_arr = np.array([V_knee(float(x)) for x in xs_q])
            min_pq = float(np.min((Vq_arr - (sq * xs_q + dq)) * F_q))
            int_VFq = simpson_integral(Vq_arr * F_q, xs_q)
            assert min_pq >= -1e-8 and int_VFq > 0.0, f"Lemma 2 strict positivity failed: {int_VFq}"
            print(
                f"  [Lemma 2 full]   p={p:.1f} bc={bc}: a={aq:.4f}, b={bq:.4f} | int(F)={int_Fq:.4f}<0, "
                f"int(xF)={int_xFq:.4f}>0, min((V-L)F)={min_pq:.2e}, int(VF)={int_VFq:.4f}>0"
            )

    print("\nALL CONVEX POTENTIAL & SECANT CHECKS PASSED")


if __name__ == "__main__":
    main()
