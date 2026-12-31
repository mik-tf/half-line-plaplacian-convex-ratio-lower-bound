---
title: "The straight ramp wins: sharp half-line eigenvalue ratios for convex potentials starting at zero"
description: "A plain-language introduction to the paper: among all nondecreasing convex potentials starting at zero on a half-line, the simple linear ramp minimizes the ratio of the second vibration energy to the first."
author: "Michaël Perreault"
date: "2026-12-31"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "The straight ramp wins"
---

**Abstract.** A quantum particle or nonlinear vibrating medium trapped on a half-line against a rising wall has a sequence of pure standing modes, with ground energy $\lambda_1$ and first excited energy $\lambda_2$. How small can the ratio $\lambda_2/\lambda_1$ be when the confining potential $V(x)$ starts at zero, increases, and curves upward (convexity)? Intuition suggests that steeper potentials compress the ground state faster than the excited state, pushing the ratio up, whereas a straight ramp $V(x) = cx$ should be the tightest possible balance. This note explains why that intuition holds across the entire family of $p$-Laplacian operators ($1 < p < \infty$) and for both pinned (Dirichlet) and free (Neumann) edges at the origin, giving the exact Airy ratios $1.74840\dots$ and $3.18828\dots$ in the classical linear case $p = 2$. It accompanies a research paper that contains the complete proofs.

**Keywords.** $p$-Laplacian; eigenvalue ratio; convex potential; half-line; Airy function.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822366](https://doi.org/10.5281/zenodo.25822366). This text is licensed under CC BY 4.0.*

# Confinement on a half-line {#sec.halfline}

Imagine a stretched string or quantum particle living on the half-line $x \ge 0$, pushed back from infinity by a potential wall $V(x)$ that starts at $V(0) = 0$, never decreases, and climbs without bound as $x$ grows. At the left edge $x = 0$, there are two natural ways to end the system: either pin the wave to zero (Dirichlet condition $u(0) = 0$, like a clamped string) or leave the slope flat (Neumann condition $u'(0) = 0$, like a free sliding ring).

In both settings, the lowest vibration mode $u_1$ has no interior zeros and energy $\lambda_1$, while the second mode $u_2$ crosses zero once and has energy $\lambda_2 > \lambda_1$. In quantum mechanics and nonlinear spectral theory ($p$-Laplacian equations), the dimensionless ratio $\lambda_2/\lambda_1$ measures the relative spacing of the lowest energy levels. When $p = 2$ and the potential is a straight ramp $V(x) = x$, the equation reduces to Airy's classical differential equation, whose decaying solutions yield exact ratios $|a_2|/|a_1| \approx 1.74840$ (Dirichlet) and $|a'_2|/|a'_1| \approx 3.18828$ (Neumann).

# Why bounded intervals fall short and how a truncated wall fixes it {#sec.wall}

A natural way to compare an arbitrary convex potential $V(x)$ against the straight ramp $cx$ is to work on a finite interval $[0, L]$ first and then send $L \to \infty$. On a finite interval with a free (Neumann) right end $u'(L) = 0$, however, the boundary derivative at $x = L$ vanishes, removing the right-wall barrier; for example, with $u'(0) = 0$ and $c = 0$, $\lambda_1 = 0$ makes the ratio diverge, whereas with $u(0) = 0$ the linear barrier is lost.

The proof resolves this by imposing a **Dirichlet truncation** $u(L) = 0$ at the artificial right endpoint $x = L$ along the linear edge $Q = cx$ of the comparison family $Q(x) = t V(x) + c x$ (building on finite-interval ratio, gap, and comparison techniques from [AB89a; AB89b; Lav94; CH11; CH26; Per26]). Under Dirichlet truncation, an exact boundary energy identity connects the derivative ratio of the two modes at $x = L$ to the integral $-\int_0^L x F(x)\,dx$, where $F = |u_2|^p/\lambda_2 - |u_1|^p/\lambda_1$. Because the second mode oscillates more strongly near the right wall, $|u_2'(L)|^p/\lambda_2$ would exceed $|u_1'(L)|^p/\lambda_1$ if $\int_0^L x F \ge 0$, creating an immediate sign contradiction. Consequently, the ratio for a straight ramp $cx$ decreases strictly as the slope $c$ increases, approaching the half-line benchmark from above.

![(a) Computed finite-domain linear benchmarks $\lambda_{2,p}^{\mathrm{bc}}(x)/\lambda_{1,p}^{\mathrm{bc}}(x)$ ($L = 10$) for Neumann and Dirichlet left boundaries across $1.25 \le p \le 4.0$, marking the exact $p = 2$ Airy values. (b) Monotone descent of the Dirichlet-truncated ratio $R^{\mathrm{bc},\mathrm{D}}(cx; (0, 3.5))$ in slope $c$ toward the half-line benchmarks.](../figures/fig1_airy_and_truncation.png){width=90%}

<!-- audio-description
Figure 1 shows two side-by-side panels. Panel (a) plots the computed half-line linear eigenvalue ratio benchmark against exponent p from 1.25 to 4.0 for Neumann (solid blue curve) and Dirichlet (solid orange curve) left boundaries, with open circular markers highlighting the exact p = 2 Airy values 3.18828 (Neumann) and 1.74840 (Dirichlet). Panel (b) plots the finite-interval Dirichlet-truncated ratio on [0, 3.5] for linear potentials cx as slope c increases from 0 to 4, showing six monotonically decreasing curves for p = 1.5, 2.0, 2.5 under both boundary conditions approaching their dotted horizontal half-line benchmarks.
-->

Figure 1 illustrates the computed $p$-dependence of the half-line linear minima and this monotone descent on the truncated interval $[0, 3.5]$. Once linear potentials are locked above the half-line limit on every finite interval $[0, L]$, any nonlinear convex potential is excluded by a chord argument: drawing the straight secant line $L_{\mathrm{sec}}(x) = sx + d$ through the two crossings $a < b$ of $F$ guarantees $s \ge 0$, $d \le 0$, and pointwise alignment $(V - L_{\mathrm{sec}})F \ge 0$ across flat shelves and sharp knees alike (allowing the degenerate case $a = 0$ for Neumann left boundaries).

# The main result {#sec.result}

The accompanying research paper proves the following sharp bound.

> *For every $1 < p < \infty$, either Dirichlet $u(0) = 0$ or Neumann $u'(0) = 0$ boundary conditions at the origin, and every nondecreasing convex potential $V : [0, \infty) \to [0, \infty)$ with $V(0) = 0$ and $V(\infty) = \infty$, the ratio $\lambda_{2,p}(V)/\lambda_{1,p}(V)$ is at least $\lambda_{2,p}(x)/\lambda_{1,p}(x)$, with equality if and only if $V(x) = cx$ ($c > 0$).*

# Scope {#sec.scope}

Both structural assumptions on the potential, $V(0) = 0$ and convexity, matter for the lower bound: an additive shift $V(x) + c_0$ ($c_0 > 0$) lowers the ratio strictly via $(\lambda_2 + c_0)/(\lambda_1 + c_0) < \lambda_2/\lambda_1$, and finite-domain numerical checks provide strong evidence that concave potentials such as $\sqrt{x}$ and $\ln(1 + x)$ fall substantially below the linear benchmark. Higher eigenvalue ratios $\lambda_{k,p}/\lambda_{1,p}$ for $k \ge 3$ and multi-dimensional radial or domain problems lie outside the scope of this work.

# How the work is checked {#sec.check}

All analytic steps are written out in the accompanying research paper. The three finite-interval algebraic and measure-theoretic truncation pillars (the mandatory right-flank lemma, the secant and knee exclusion theorem, and the truncated-wall contradiction) are proved in Lean 4 on Mathlib using only standard axioms, and independent pure-Python computations cross-check the 50-digit Airy ratios, the boundary identity across $p \in \{1.5, 2.0, 2.5\}$, convex test potentials including flat shelves and knees, and exploratory hypothesis-boundary examples.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mark S. Ashbaugh and Rafael D. Benguria, whose comparison framework for Schrödinger eigenvalue ratios and gaps [AB89a; AB89b], together with Richard Lavine's convex-potential secant and linear-endpoint identity [Lav94], informs the finite-interval truncation argument used in this work.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Sharp Half-Line Eigenvalue Ratio Lower Bounds for Increasing Convex Potentials with V(0) = 0 Under Both Left Boundaries*, Michaël Perreault. Research paper, version 1.0, 2026-12-30 (in the same archive as this text). It contains the full statements, proofs, Lean 4 formalization, verification scripts, and figures.

# References {#sec.refs .unnumbered}

- **[AB89a]** M. S. Ashbaugh, R. D. Benguria, *Optimal bounds for ratios of eigenvalues of one-dimensional Schrödinger operators with Dirichlet boundary conditions and positive potentials*, Comm. Math. Phys. **124** (1989), 403-415, doi:10.1007/BF01219657.
- **[AB89b]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), 419-424, doi:10.1090/S0002-9939-1989-0942630-X.
- **[CH11]** D.-Y. Chen, M.-J. Huang, *Dirichlet operators with convex potentials on the half-line*, Acta Math. Hungar. **130** (2011), 195-201, doi:10.1007/s10474-010-0009-7.
- **[CH26]** R. Chen, D. Hauer, *Fundamental Gaps for the Dirichlet p-Laplacian on Convex Domains*, preprint, 2026, arXiv:2608.13443.
- **[Lav94]** R. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), 815-821, doi:10.2307/2160281.
- **[Per26]** M. Perreault, *Sharp Conical Lower Bounds and Large-p Asymptotics for the Fundamental Eigenvalue Ratio of One-Dimensional p-Laplacian Confining Convex Wells*, version 1.0, 2026, doi:10.5281/zenodo.25774980.
