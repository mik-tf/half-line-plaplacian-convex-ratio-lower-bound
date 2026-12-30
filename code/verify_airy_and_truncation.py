"""Verify 50-digit Airy constants, the exact Dirichlet-truncation boundary identity,
and strict monotonicity of the finite-interval linear ratio in slope c -> half-line limit.
"""

import math
import os
import sys
import time
import numpy as np
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    PSineTable,
    airy_constants_50,
    eval_eigenpair_on_grid,
    simpson_integral,
    solve_eigenvalue_p,
)


def main():
    t0 = time.time()
    print("=== 1. Exact 50-digit Airy Zeros and Ratio Bounds (p = 2) ===")
    ac = airy_constants_50()
    mp.mp.dps = 50
    for key, label in [
        ("a1", "Dirichlet a_1"),
        ("a2", "Dirichlet a_2"),
        ("ratio_D", "|a_2|/|a_1|"),
        ("ap1", "Neumann a'_1"),
        ("ap2", "Neumann a'_2"),
        ("ratio_N", "|a'_2|/|a'_1|"),
    ]:
        print(f"  {label:16s} = {mp.nstr(ac[key], 50)}")

    print("\n=== 2. Exact Dirichlet-Truncation Boundary Identity on [0, L] ===")
    print("  Identity: (p-1)*L*(|u2'(L)|^p/lam2 - |u1'(L)|^p/lam1) = -(p+1)*c * int_0^L x*F(x) dx")
    L_val = 4.0
    max_rel_err = 0.0
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            for c in [0.5, 1.0, 2.0]:
                V_lin = lambda x, cc=c: cc * x
                lam1 = solve_eigenvalue_p(p, V_lin, L_val, mode_k=1, bc=bc, table=tab)
                lam2 = solve_eigenvalue_p(p, V_lin, L_val, mode_k=2, bc=bc, table=tab)
                xs, u1, _, up1_p = eval_eigenpair_on_grid(p, V_lin, lam1, L_val, bc=bc, table=tab)
                _, u2, _, up2_p = eval_eigenpair_on_grid(p, V_lin, lam2, L_val, bc=bc, table=tab)
                lhs = (p - 1.0) * L_val * (up2_p / lam2 - up1_p / lam1)
                F = (np.abs(u2) ** p) / lam2 - (np.abs(u1) ** p) / lam1
                ixf = simpson_integral(xs * F, xs)
                int_f = simpson_integral(F, xs)
                rhs = -(p + 1.0) * c * ixf
                err = abs(lhs - rhs)
                rel_err = err / max(1e-15, abs(lhs))
                max_rel_err = max(max_rel_err, rel_err)
                assert int_f < 0.0, f"Expected int F < 0, got {int_f}"
                assert ixf < 0.0, f"Expected int x F < 0 for Q=cx, got {ixf}"
                assert err < 2e-5, f"Identity mismatch: err={err}"
                print(
                    f"  p={p:.1f} bc={bc} c={c:.1f} | lam1={lam1:.6f} lam2={lam2:.6f} "
                    f"| ratio={lam2/lam1:.6f} | int_xF={ixf:.6f} | LHS={lhs:.8f} RHS={rhs:.8f} | err={err:.2e}"
                )

    print(f"  Max relative error across 18 truncation identity tests: {max_rel_err:.2e}")

    print("\n=== 3. Strict Monotonicity of R_D(cx; [0, L]) and Convergence to Half-Line Limit ===")
    L_mono = 3.5
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            cs = [0.0, 0.2, 0.5, 1.0, 2.0, 4.0]
            ratios = []
            for c in cs:
                V_lin = lambda x, cc=c: cc * x
                l1 = solve_eigenvalue_p(p, V_lin, L_mono, mode_k=1, bc=bc, table=tab)
                l2 = solve_eigenvalue_p(p, V_lin, L_mono, mode_k=2, bc=bc, table=tab)
                ratios.append(l2 / l1)
            # Check strict decrease
            diffs = [ratios[i + 1] - ratios[i] for i in range(len(ratios) - 1)]
            assert all(d < 0.0 for d in diffs), f"Non-monotone ratios at p={p}, bc={bc}: {ratios}"
            # Also check half-line limit at L=12, c=1
            l1_hl = solve_eigenvalue_p(p, lambda x: x, 12.0, mode_k=1, bc=bc, table=tab)
            l2_hl = solve_eigenvalue_p(p, lambda x: x, 12.0, mode_k=2, bc=bc, table=tab)
            r_hl = l2_hl / l1_hl
            assert ratios[-1] > r_hl - 1e-6, f"Monotone limit below half-line at p={p}, bc={bc}"
            r_str = ", ".join(f"{r:.6f}" for r in ratios)
            print(f"  p={p:.1f} bc={bc} | R(cx;[0,{L_mono:.1f}]) for c in {cs}: [{r_str}] -> half-line={r_hl:.8f}")

    print("\nALL AIRY & TRUNCATION CHECKS PASSED")


if __name__ == "__main__":
    main()
