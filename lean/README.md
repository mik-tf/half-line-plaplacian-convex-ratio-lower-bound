# Lean 4 Verification (`HalfLinePLaplacian`)

This Lean 4 project (Mathlib `v4.36.0`) formalizes the three structural core arguments of the finite-interval truncation proof:

1. `HalfLinePLaplacian.right_flank_required`: proves that $\int_0^L F < 0$ and $\int_0^L x F \ge 0$ exclude any single-crossing sign pattern $(x - a) F(x) \le 0$ on $[0, L]$ (including the boundary case $a = 0$), forcing a positive right flank.
2. `HalfLinePLaplacian.secant_strict`: proves that for any continuous nondecreasing convex potential $V$ on $[0, L]$ with $V(0) = 0$ and any two-crossing difference $F$ with $\int_0^L F < 0$ and $\int_0^L x F \ge 0$, the secant $L_{\mathrm{sec}}(x) = s x + d$ through $(a, V(a))$ and $(b, V(b))$ satisfies $s \ge 0$, $d \le 0$, $(V - L_{\mathrm{sec}}) F \ge 0$ pointwise on $[0, L]$, and $\int_0^L V F > 0$ whenever $V$ differs from $L_{\mathrm{sec}}$ at a point with $F \ne 0$.
3. `HalfLinePLaplacian.wall_contradiction`: derives a contradiction from the scaled Dirichlet-truncation identity $(p - 1) L (|s_2|^p / \lambda_2 - |s_1|^p / \lambda_1) = -(p + 1) c I_{xF}$ when $p > 1$, $L > 0$, $c \ge 0$, $I_{xF} \ge 0$, and $|s_2|^p / \lambda_2 > |s_1|^p / \lambda_1$.

## Files

- `Challenge.lean`: compact statement-only boundary (`sorry` placeholders, Mathlib imports only, zero forbidden constructs) checked against the compiled proof library by `lean-challenge-check`.
- `HalfLinePLaplacian/Core.lean`: complete zero-`sorry` proofs of all three theorems.
- `AxiomsCheck.lean`: `#print axioms` audit confirming only standard Lean axioms (`[propext, Classical.choice, Quot.sound]`).

## Build and check

```bash
lake exe cache get
lake build
lake env lean AxiomsCheck.lean
lake env leanchecker HalfLinePLaplacian
```
