# Sharp Half-Line Eigenvalue Ratio Lower Bounds for Increasing Convex Potentials with V(0) = 0 Under Both Left Boundaries

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25822366.svg)](https://doi.org/10.5281/zenodo.25822366)

Archived at [doi:10.5281/zenodo.25822366](https://doi.org/10.5281/zenodo.25822366).

For every $1 < p < \infty$ and every nondecreasing convex potential $V : [0, \infty) \to [0, \infty)$ with $V(0) = 0$ and $\lim_{x \to \infty} V(x) = \infty$, the first two eigenvalues $0 < \lambda_{1,p}(V) < \lambda_{2,p}(V)$ of the half-line $p$-Laplacian problem $-\bigl(|u'|^{p-2}u'\bigr)' + V(x)|u|^{p-2}u = \lambda |u|^{p-2}u$ under either Dirichlet $u(0) = 0$ or Neumann $u'(0) = 0$ satisfy the sharp global lower bound $\lambda_{2,p}(V)/\lambda_{1,p}(V) \ge \lambda_{2,p}(x)/\lambda_{1,p}(x)$, with equality if and only if $V(x) = cx$ ($c > 0$).

## Main results

- **Sharp half-line lower bound and uniqueness (Theorem 1).** Across all $1 < p < \infty$ and both left boundary conditions (Dirichlet $u(0) = 0$ and Neumann $u'(0) = 0$), linear potentials $V(x) = cx$ ($c > 0$) uniquely minimize the fundamental eigenvalue ratio $\lambda_{2,p}(V)/\lambda_{1,p}(V)$ among all nondecreasing convex potentials satisfying $V(0) = 0$ and $V(\infty) = \infty$. At $p = 2$, the sharp minima are the exact Airy ratios $|a_2|/|a_1| = 1.74840104686512817015\dots$ (Dirichlet) and $|a'_2|/|a'_1| = 3.18828032051225960672\dots$ (Neumann).
- **Finite-interval Dirichlet truncation identity (Lemma 3).** Truncating to $[0, L]$ with $u(L) = 0$ along $Q(x) = cx$ yields $(p - 1)L(|u_2'(L)|^p/\lambda_2 - |u_1'(L)|^p/\lambda_1) = -(p + 1)c\int_0^L x F\,dx$, proving strict decrease of the linear truncation ratio toward the half-line benchmark.
- **Secant/knee exclusion and half-line rigidity (Lemmas 2 and 5).** Any constrained minimizing point of the finite-interval strip satisfies $\int_0^L x F \ge 0$, forcing a positive right flank and excluding nonlinear convex potentials (including flat shelves and corners), while uniform convexity in $L^p$ and nodal-piece bounds upgrade the limit $L \to \infty$ to equality rigidity.

An additive offset $V(x) + c_0$ ($c_0 > 0$) lowers the ratio strictly by shift invariance, while finite-domain numerical checks indicate that concave potentials such as $\sqrt{x}$ and $\ln(1 + x)$ can fall below the linear benchmark. Higher eigenvalue ratios and multi-dimensional domains lie outside the scope of this research paper.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `half-line-plaplacian-convex-ratio-lower-bound.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 project on Mathlib v4.36.0 (`lean/Challenge.lean` + `lean/HalfLinePLaplacian/Core.lean`) |
| `code/` | pure-Python (`numpy` + `mpmath` + `matplotlib`) verification, boundary-scan, and figure scripts |
| `figures/` | the two figures, as PDF and PNG |
| `results/` | archived check outputs, Lean build log, and file checksums |
| `PROVENANCE.md` | how the paper was made and what has not been done |

## Verification

```
pip install -r code/requirements.txt
make check      # Airy constants, truncation identity, convex tests, boundary scan
make figures    # redraws both figures
make pdf        # builds paper and intro PDFs via mdtexpdf
make lean       # needs elan; fetches the Mathlib cache and builds Lean 4 proofs
```

The Lean 4 implementation (`lean/HalfLinePLaplacian/Core.lean`, matching `lean/Challenge.lean`) builds cleanly (`lake build`, 6,896 jobs, exit 0) with zero `sorry` placeholders in `Core.lean`, zero `native_decide`, and standard axioms (`[propext, Classical.choice, Quot.sound]`) verified via `AxiomsCheck.lean`, `lake env leanchecker HalfLinePLaplacian.Core`, and `lean-challenge-check` against `lean/Challenge.lean`. It proves the three structural truncation pillars (`right_flank_required`, `secant_strict`, and `wall_contradiction`), while the ODE angle flow, Riccati comparison, and half-line passage are proved analytically in the research paper. The numerical scripts test finite-precision identities, convex potentials, and exploratory hypothesis-boundary counterexamples and are not part of any proof.

## Cite as

Michaël Perreault, *Sharp Half-Line Eigenvalue Ratio Lower Bounds for Increasing Convex Potentials with V(0) = 0 Under Both Left Boundaries*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The accompanying code and Lean project are licensed under the MIT License (`LICENSE`).
