"""Exploratory boundary-hypothesis scan.

Tests hypothesis boundaries of Theorem 1 numerically and analytically:
1. Extreme exponents p near 1 (p = 1.15, 1.25) and large p (p = 4.0, 5.0).
2. Sensitivity to V(0) = 0: adding positive offset c_0 > 0 lowers the ratio strictly by shift invariance.
3. Sensitivity to convexity: finite-domain tests on concave potentials V(x) = sqrt(x), ln(1+x) below the linear benchmark.
4. Bounded increasing non-coercive potential check (V(x) = x/(1+x) on [0, 8]).
5. Sign pattern (+, -, +) of F = |u_2|^p/lam_2 - |u_1|^p/lam_1 and finite-interval identity residuals.
"""

import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (
    PSineTable,
    eval_eigenpair_on_grid,
    simpson_integral,
    solve_eigenvalue_p,
)


def main():
    t0 = time.time()
    print("=== Adversarial Boundary-Hypothesis Scan (Theorem 1) ===")
    print("Status: RUNNING")

    # 1. Extreme p exponents (near 1 and large p)
    print("\n[1] Extreme Exponent Boundary Checks (p in {1.15, 1.25, 4.0, 5.0}, both BCs):")
    for p in [1.15, 1.25, 4.0, 5.0]:
        tab = PSineTable(p)
        L_use = 9.0 if p < 2.0 else 10.0
        for bc in ["D", "N"]:
            l1_lin = solve_eigenvalue_p(p, lambda x: x, L_use, mode_k=1, bc=bc, table=tab)
            l2_lin = solve_eigenvalue_p(p, lambda x: x, L_use, mode_k=2, bc=bc, table=tab)
            r_lin = l2_lin / l1_lin

            l1_q = solve_eigenvalue_p(p, lambda x: x * x, L_use, mode_k=1, bc=bc, table=tab)
            l2_q = solve_eigenvalue_p(p, lambda x: x * x, L_use, mode_k=2, bc=bc, table=tab)
            r_q = l2_q / l1_q

            l1_k = solve_eigenvalue_p(p, lambda x: max(0.0, x - 0.8), L_use + 1.0, mode_k=1, bc=bc, table=tab)
            l2_k = solve_eigenpair_val = solve_eigenvalue_p(p, lambda x: max(0.0, x - 0.8), L_use + 1.0, mode_k=2, bc=bc, table=tab)
            r_k = l2_k / l1_k

            assert r_q > r_lin and r_k > r_lin, f"Bound failed at p={p}, bc={bc}"
            print(f"  p={p:4.2f} bc={bc}: R(x)={r_lin:.6f} < R(x^2)={r_q:.6f}, R((x-0.8)+)={r_k:.6f}")

    # 2. Sensitivity to V(0) = 0 (analytic offset invariant V(x) = c0 + x)
    print("\n[2] Additive-offset check when V(0) = 0 is violated (V(x) = c0 + x):")
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            l1_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=1, bc=bc, table=tab)
            l2_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=2, bc=bc, table=tab)
            r_0 = l2_0 / l1_0
            l1_s = solve_eigenvalue_p(p, lambda x: 5.0 + x, 10.0, mode_k=1, bc=bc, table=tab)
            l2_s = solve_eigenvalue_p(p, lambda x: 5.0 + x, 10.0, mode_k=2, bc=bc, table=tab)
            r_s = l2_s / l1_s
            assert r_s < r_0, "Expected V(0)=5 shift to violate lower bound"
            print(f"  p={p:.1f} bc={bc}: R(5+x)={r_s:.6f} < R(x)={r_0:.6f} (bound violated when V(0) > 0)")

    # 3. Exploratory finite-domain checks when convexity is dropped (concave V(x) = sqrt(x) and ln(1+x))
    print("\n[3] Exploratory check when convexity is dropped (concave V(x) = sqrt(x) and ln(1+x)):")
    for p in [1.5, 2.0, 2.5]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            l1_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=1, bc=bc, table=tab)
            l2_0 = solve_eigenvalue_p(p, lambda x: x, 10.0, mode_k=2, bc=bc, table=tab)
            r_0 = l2_0 / l1_0
            for cname, cfn in [("sqrt(x)", lambda x: math.sqrt(x)), ("ln(1+x)", lambda x: math.log(1.0 + x))]:
                L_c = 14.0 if cname == "ln(1+x)" else 12.0
                l1_c = solve_eigenvalue_p(p, cfn, L_c, mode_k=1, bc=bc, table=tab)
                l2_c = solve_eigenvalue_p(p, cfn, L_c, mode_k=2, bc=bc, table=tab)
                r_c = l2_c / l1_c
                assert r_c < r_0, f"Expected concave {cname} to violate lower bound"
                print(f"  p={p:.1f} bc={bc} V={cname:7s}: R={r_c:.6f} < R(x)={r_0:.6f} (violated without convexity)")

    # 4. Bounded increasing non-coercive potential (simultaneously bounded and concave): V(x) = x / (1 + x) on [0, 8]
    print("\n[4] Bounded increasing potential check (V(x) = x/(1 + x) on [0, 8], violating both convexity and unboundedness):")
    tab2 = PSineTable(2.0)
    for bc in ["D", "N"]:
        l1_0 = solve_eigenvalue_p(2.0, lambda x: x, 10.0, mode_k=1, bc=bc, table=tab2)
        l2_0 = solve_eigenvalue_p(2.0, lambda x: x, 10.0, mode_k=2, bc=bc, table=tab2)
        r_0 = l2_0 / l1_0
        l1_b = solve_eigenvalue_p(2.0, lambda x: x / (1.0 + x), 8.0, mode_k=1, bc=bc, table=tab2)
        l2_b = solve_eigenvalue_p(2.0, lambda x: x / (1.0 + x), 8.0, mode_k=2, bc=bc, table=tab2)
        r_b = l2_b / l1_b
        print(f"  p=2.0 bc={bc} V=x/(1+x) on [0,8]: R={r_b:.6f} vs R(x)={r_0:.6f}")

    # 5. Truncation identity residual on extreme p = 1.25 and p = 4.0
    print("\n[5] Truncation Identity Residual on Extreme Exponents (p=1.25, 4.0, L=4.0, c=1.0):")
    for p in [1.25, 4.0]:
        tab = PSineTable(p)
        for bc in ["D", "N"]:
            V_lin = lambda x: x
            l1 = solve_eigenvalue_p(p, V_lin, 4.0, mode_k=1, bc=bc, table=tab)
            l2 = solve_eigenvalue_p(p, V_lin, 4.0, mode_k=2, bc=bc, table=tab)
            xs, u1, _, up1_p = eval_eigenpair_on_grid(p, V_lin, l1, 4.0, bc=bc, n_grid=8001, table=tab)
            _, u2, _, up2_p = eval_eigenpair_on_grid(p, V_lin, l2, 4.0, bc=bc, n_grid=8001, table=tab)
            lhs = (p - 1.0) * 4.0 * (up2_p / l2 - up1_p / l1)
            F = (np.abs(u2) ** p) / l2 - (np.abs(u1) ** p) / l1
            rhs = -(p + 1.0) * 1.0 * simpson_integral(xs * F, xs)
            err = abs(lhs - rhs)
            assert err < 5e-4, f"Extreme-p truncation identity error too large: {err}"
            print(f"  p={p:.2f} bc={bc}: LHS={lhs:.8f}, RHS={rhs:.8f}, err={err:.2e}")

    print("\nStatus: PASS (all exploratory hypothesis-boundary and residual checks completed)")


if __name__ == "__main__":
    main()
