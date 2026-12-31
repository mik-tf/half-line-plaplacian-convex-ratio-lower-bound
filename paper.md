---
title: "Sharp Half-Line Eigenvalue Ratio Lower Bounds for Increasing Convex Potentials with V(0) = 0 Under Both Left Boundaries"
description: "For 1 < p < infinity and nondecreasing convex V on [0, infinity) with V(0) = 0 and V(infinity) = infinity, the ratio lambda_{2,p}(V)/lambda_{1,p}(V) under Dirichlet u(0) = 0 or Neumann u'(0) = 0 is minimized uniquely by V(x) = cx, yielding |a_2|/|a_1| and |a'_2|/|a'_1| at p = 2."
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
header_title: "Half-line p-Laplacian eigenvalue ratios"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $1 < p < \infty$ and let $V : [0, \infty) \to [0, \infty)$ be nondecreasing and convex with $V(0) = 0$ and $\lim_{x \to \infty} V(x) = \infty$. We prove that the ratio of the first two eigenvalues $0 < \lambda_{1,p}(V) < \lambda_{2,p}(V)$ of the half-line $p$-Laplacian problem $-\bigl(|u'|^{p-2}u'\bigr)' + V(x)|u|^{p-2}u = \lambda |u|^{p-2}u$ on $(0, \infty)$, under either Dirichlet $u(0) = 0$ or Neumann $u'(0) = 0$ left boundary conditions, satisfies $\lambda_{2,p}(V)/\lambda_{1,p}(V) \ge \lambda_{2,p}(x)/\lambda_{1,p}(x)$, with equality if and only if $V(x) = c x$ for some $c > 0$. At $p = 2$, the sharp linear minima are the exact Airy zero ratios $|a_2|/|a_1| = 1.74840104686512817015\dots$ (Dirichlet) and $|a'_2|/|a'_1| = 3.18828032051225960672\dots$ (Neumann). Unlike bounded-interval free-endpoint problems, imposing a Dirichlet truncation $u(L) = 0$ on $[0, L]$ along the linear edge $Q = cx$ of the comparison family $Q = tV + cx$ yields the exact scaled boundary identity $(p-1)L(|u'_2(L)|^p/\lambda_2 - |u'_1(L)|^p/\lambda_1) = -(p+1)c\int_0^L x (|u_2|^p/\lambda_2 - |u_1|^p/\lambda_1)\,dx$. Combined with regular $p$-angle flow, logarithmic-flux lobe comparison, secant exclusion across flat shelves and sharp knees, and $L \to \infty$ uniform-convexity rigidity, this closes the half-line extremum and uniqueness across all $1 < p < \infty$ and both left boundaries.

**Keywords.** $p$-Laplacian, eigenvalue ratio, convex potential, half-line Sturm-Liouville, Airy zeros, Dirichlet truncation.

**MSC 2020.** 34L15 (primary); 34B24, 35P15, 49R05 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25822366](https://doi.org/10.5281/zenodo.25822366). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## Problem and main theorem {#sec.question}

Let $1 < p < \infty$, and let $V : [0, \infty) \to [0, \infty)$ satisfy the standing hypothesis:

> **$(H_V)$** $V : [0, \infty) \to [0, \infty)$ is nondecreasing and convex on $[0, \infty)$, with $V(0) = 0$ and $\lim_{x \to \infty} V(x) = \infty$.

Note that $(H_V)$ permits flat shelves ($V \equiv 0$ on an initial interval $[0, x_0]$) and arbitrary corners or knees, and requires no smoothness beyond the Lipschitz continuity on compact sets implied by convexity. We consider the half-line $p$-Laplacian eigenvalue problem
$$-\bigl(\phi_p(u')\bigr)' + V(x)\phi_p(u) = \lambda \phi_p(u) \qquad \text{on } (0, \infty), \tag{1}$$
where $\phi_p(t) = |t|^{p-2}t$ for $t \ne 0$ and $\phi_p(0) = 0$, paired with either the Dirichlet left boundary condition
$$u(0) = 0 \qquad (\mathrm{bc} = \mathrm{D}) \tag{2}$$
or the Neumann left boundary condition
$$u'(0) = 0 \qquad (\mathrm{bc} = \mathrm{N}). \tag{3}$$

Let $W_V = \{u \in W^{1,p}(0, \infty) : \int_0^\infty V(x)|u(x)|^p\,dx < \infty\}$ equipped with the norm $\|u\|_{W_V}^p = \int_0^\infty \bigl(|u'|^p + (1 + V(x))|u|^p\bigr)\,dx$. Set $W_{V,\mathrm{D}} = \{u \in W_V : u(0) = 0\}$ and $W_{V,\mathrm{N}} = W_V$. Because $V(x) \to \infty$ as $x \to \infty$, the embedding $W_{V,\mathrm{bc}} \hookrightarrow L^p(0, \infty)$ is compact for both $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$. Consequently, the variational spectrum of (1) admits a strictly positive ground-state eigenvalue
$$\lambda_{1,p}^{\mathrm{bc}}(V) = \inf_{u \in W_{V,\mathrm{bc}} \setminus \{0\}} \frac{\int_0^\infty \bigl(|u'|^p + V(x)|u|^p\bigr)\,dx}{\int_0^\infty |u|^p\,dx} > 0$$
and a second variational eigenvalue $\lambda_{2,p}^{\mathrm{bc}}(V) > \lambda_{1,p}^{\mathrm{bc}}(V)$ defined by the standard Ljusternik-Schnirelmann minimax over symmetric compact subsets of Krasnoselskii genus at least $2$ in the unit $L^p$-sphere $S_V = \{u \in W_{V,\mathrm{bc}} : \|u\|_{L^p(0,\infty)} = 1\}$:
$$\lambda_{2,p}^{\mathrm{bc}}(V) = \inf_{\substack{K \subset S_V \text{ compact symmetric} \\ \gamma(K) \ge 2}} \max_{u \in K} \int_0^\infty \bigl(|u'|^p + V(x)|u|^p\bigr)\,dx.$$
Let $J(u) = \int_0^\infty (|u'|^p + V|u|^p)\,dx$ on $S_V$, and define analogously $S_0(0, L; \mathrm{bc}) = \{u \in W_0(0, L; \mathrm{bc}) : \|u\|_{L^p(0, L)} = 1\}$ on any finite interval $[0, L]$ (where $W_0(0, L; \mathrm{bc})$ imposes left condition $\mathrm{bc}$ at $0$ and Dirichlet $u(L) = 0$ at $L$). In Section \ref{sec.angle}, an explicit five-step odd-evaluation argument identifies the second Ljusternik-Schnirelmann eigenvalue on every $[0, L]$ with the unique one-node shooting mode and nodal-piece minimax, and Section \ref{sec.halfline} passes this characterization to $(0, \infty)$ as $L \to \infty$. For homogeneous potentials $V(x) = c x^m$ ($c > 0$, $m > 0$), the rescaling $x \mapsto c^{1/(p+m)} x$ multiplies both eigenvalues proportionally, so $\lambda_{2,p}^{\mathrm{bc}}(c x^m)/\lambda_{1,p}^{\mathrm{bc}}(c x^m)$ is independent of $c > 0$, and in particular $\lambda_{2,p}^{\mathrm{bc}}(cx)/\lambda_{1,p}^{\mathrm{bc}}(cx)$ is independent of $c > 0$ ($m = 1$).

```{=latex}
\begin{theorem}[Sharp half-line convex ratio bound]\label{thm:main}
```

Let $1 < p < \infty$, let $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$, and let $V : [0, \infty) \to [0, \infty)$ satisfy $(H_V)$. Then the first two eigenvalues of (1) satisfy
$$\frac{\lambda_{2,p}^{\mathrm{bc}}(V)}{\lambda_{1,p}^{\mathrm{bc}}(V)} \ge \frac{\lambda_{2,p}^{\mathrm{bc}}(x)}{\lambda_{1,p}^{\mathrm{bc}}(x)}, \tag{4}$$
with equality if and only if $V(x) = c x$ for some $c > 0$. At $p = 2$, the sharp lower bounds are given explicitly by the negative zeros $a_2 < a_1 < 0$ of the Airy function $\mathrm{Ai}$ and $a'_2 < a'_1 < 0$ of its derivative $\mathrm{Ai}'$:
$$\begin{aligned}
\frac{\lambda_{2,2}^{\mathrm{D}}(x)}{\lambda_{1,2}^{\mathrm{D}}(x)} &= \frac{|a_2|}{|a_1|} = 1.74840104686512817015\dots, \\
\frac{\lambda_{2,2}^{\mathrm{N}}(x)}{\lambda_{1,2}^{\mathrm{N}}(x)} &= \frac{|a'_2|}{|a'_1|} = 3.18828032051225960672\dots
\end{aligned} \tag{5}$$

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
-->

For $p = 2$ and $V(x) = x$, equation (1) becomes $-u'' + x u = \lambda u$, whose unique $L^2(0,\infty)$ solution up to scalar multiples is the shifted Airy function $u(x) = \mathrm{Ai}(x - \lambda)$. Thus the Dirichlet eigenvalues are $\lambda_{k,2}^{\mathrm{D}}(x) = |a_k|$ and the Neumann eigenvalues are $\lambda_{k,2}^{\mathrm{N}}(x) = |a'_k|$, giving (5) directly.

## Context and relation to prior work {#sec.prior}

Classical Sturm-Liouville eigenvalue comparison on bounded intervals begins with Ashbaugh and Benguria [AB89a; AB89b], who established sharp ratio and gap bounds for single-well and nonnegative potentials, followed by Horváth and Kiss [HK06] via Prüfer-angle monotonicity and Benguria and Linde [BL06] via higher-dimensional Riccati and Wronskian estimates. On finite intervals $[0, L]$, two proof-level antecedents are particularly close to our argument: Lavine [Lav94, Lemmas 3.2-3.3, eqs. (3.3) and (3.6)] proved the $p = 2$ convex-potential eigenvalue gap bound using the exact secant decomposition across eigenfunction-density crossings and the linear-potential Pohozaev endpoint identity (which, upon dividing by $\lambda_i$ and subtracting, yields the $p = 2$ specialization of our identity (11)), while Huang [Hua99, Lemma 4.2] adapted an endpoint multiplier identity and secant comparison to ratios of vibrating strings. More recently, Chen and Hauer [CH26] proved the sharp one-dimensional convex-potential gap bound $\Gamma_p(I_D, V) \ge (p - 1)(2^p - 1)(\pi_p / D)^p$ on bounded intervals $(-D/2, D/2)$ for all $1 < p < \infty$, reducing to affine potentials via the one-dimensional comparison principle [CH26, eq. (2.1)] adapted from Andrews, Clutterbuck, and Hauer [ACH21, Theorem 1.2], while showing that $p = 2$ is exceptional in higher dimensions because the zero-potential infimum $\inf_{\Omega} \mathrm{diam}(\Omega)^p \Gamma_p(\Omega, 0)$ over bounded convex domains vanishes for $1 < p < 2$ and $N \ge 2$ (and [CH26] treats differences $\lambda_2 - \lambda_1$ rather than dimensionless ratios). On the half-line, Chen and Huang [CH11] proved monotonicity of the $p = 2$ Dirichlet eigenvalue **gap** for convex potentials, without treating the ratio $\lambda_2/\lambda_1$, nonlinear $p \ne 2$, or Neumann left data. On the full real line $\mathbb{R}$, sharp conical lower bounds for confining convex wells were studied recently in [Per26], where even reflection around $x = 0$ mixes the Dirichlet and Neumann half-line parity sectors rather than bounding consecutive modes $(1, 2)$ within a single left boundary condition.

The direct obstruction to passing from bounded intervals to $(0, \infty)$ under a **Neumann** (free) right boundary condition $u'(L) = 0$ is that the boundary derivative $|u_i'(L)|^p$ vanishes identically at $x = L$, removing the linear-potential right-wall barrier; for example, at $p = 2$ with $Q(x) = cx$ and Neumann left data $u'(0) = 0$, $\lambda_1^{\mathrm{N},\mathrm{N}}(0) = 0$ causes the ratio to diverge as $c \to 0^+$, while for Dirichlet left data $u(0) = 0$ one starts at $R^{\mathrm{D},\mathrm{N}}(0; [0, L]) = 9$ and loses the strictly positive endpoint barrier against convex perturbations. The central idea of the present paper is therefore to truncate $[0, \infty)$ with a **Dirichlet** condition $u(L) = 0$ at $x = L$ along the two-parameter comparison family $Q_{t,c}(x) = t V(x) + cx$ ($t \in [0, 1]$, $c \ge 0$). Under Dirichlet right truncation, the all-$p$ scaled boundary identity (Lemma 3) forces $\lambda_{2,p}^{\mathrm{bc},\mathrm{D}}(cx; [0, L])/\lambda_{1,p}^{\mathrm{bc},\mathrm{D}}(cx; [0, L])$ to decrease strictly in $c$ toward the half-line linear benchmark, creating an impenetrable right-wall barrier that prevents finite-interval minimizers from degenerating to $t = 0$.

# Finite-interval truncation machinery {#sec.truncation}

Fix $L > 0$, $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$, and a nonnegative bounded measurable potential $Q \in L^\infty(0, L)$ with $Q \ge 0$ a.e. (later specialized to $Q_{t,c} = t V + c x$). Consider the finite-interval $p$-Laplacian eigenvalue problem
$$-\bigl(\phi_p(u')\bigr)' + Q(x)\phi_p(u) = \lambda \phi_p(u) \quad \text{on } (0, L), \qquad u(L) = 0, \tag{6}$$
with left boundary condition $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$. Let $W_0(0, L; \mathrm{bc})$ denote $\{u \in W^{1,p}(0, L) : u(0) = u(L) = 0\}$ for $\mathrm{bc} = \mathrm{D}$, and $\{u \in W^{1,p}(0, L) : u(L) = 0\}$ for $\mathrm{bc} = \mathrm{N}$.

## Regular $p$-angle flow, variations, and lobe comparison {#sec.angle}

Let $S_p : \mathbb{R} \to [-1, 1]$ be the unit $p$-sine function solving
$$-\bigl(\phi_p(S_p')\bigr)' = (p - 1)\phi_p(S_p), \qquad S_p(0) = 0, \qquad S_p'(0) = 1.$$
Multiplying by $S_p'$ and integrating yields the identity $|S_p(\theta)|^p + |S_p'(\theta)|^p = 1$ for all $\theta \in \mathbb{R}$, with half-period $\pi_p = 2\int_0^1 (1 - t^p)^{-1/p}\,dt = 2\pi / (p\sin(\pi/p))$ and $S_p'(\pi_p/2) = 0$. Writing $u(x) = r(x) S_p(\theta(x))$ and $u'(x) = r(x) S_p'(\theta(x))$ with $r(x) > 0$, equation (6) transforms into the coupled first-order system
$$\begin{aligned}
\theta'(x) &= 1 + \left(\frac{\lambda - Q(x)}{p - 1} - 1\right)|S_p(\theta(x))|^p, \\
\frac{r'(x)}{r(x)} &= \left(1 + \frac{Q(x) - \lambda}{p - 1}\right) S_p'(\theta(x))\phi_p(S_p(\theta(x))).
\end{aligned} \tag{7}$$
Notice that $|S_p(\theta)|^p$ is $C^1$ everywhere on $\mathbb{R}$ for every $1 < p < \infty$, because $\frac{d}{d\theta}|S_p(\theta)|^p = p \phi_p(S_p(\theta)) S_p'(\theta)$ is continuous even across zeros of $S_p$ and $S_p'$. Thus the angle flow (7) is regular across turning points where $u' = 0$.

```{=latex}
\begin{lemma}[Simplicity, directional variation, and $+, -, +$ crossing pattern]\label{lem:angle}
```

For every nonnegative $Q \in L^\infty(0, L)$ ($Q \ge 0$ a.e.) and $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$, the first two eigenvalues satisfy $0 < \lambda_1 < \lambda_2$ (with $\lambda_1^{\mathrm{bc},\mathrm{D}}(Q) \ge \lambda_1^{\mathrm{N},\mathrm{D}}(0) = (p - 1)(\pi_p / (2L))^p > 0$), are simple, and correspond to eigenfunctions $u_1, u_2 \in C^1([0, L])$ with $\phi_p(u_i') \in W^{1,\infty}(0, L)$ such that $u_1 > 0$ on $(0, L)$, $u_2$ has a unique zero $z_0 \in (0, L)$ with $u_2 > 0$ on $(0, z_0)$ and $u_2 < 0$ on $(z_0, L)$, and $u_2'(L) > 0 > u_1'(L)$. Normalize $\int_0^L |u_i|^p\,dx = 1$ ($i = 1, 2$) and define
$$F(x) = \frac{|u_2(x)|^p}{\lambda_2} - \frac{|u_1(x)|^p}{\lambda_1}. \tag{8}$$
Then $\int_0^L F(x)\,dx = \frac{1}{\lambda_2} - \frac{1}{\lambda_1} < 0$, and for every perturbation $h \in L^\infty(0, L)$ the directional derivative of the logarithmic eigenvalue ratio $R(Q) = \lambda_2(Q)/\lambda_1(Q)$ exists and satisfies
$$\left.\frac{d}{d\varepsilon}\log R(Q + \varepsilon h)\right|_{\varepsilon=0} = \int_0^L h(x) F(x)\,dx. \tag{9}$$
Moreover, $u_2/u_1$ is strictly decreasing on $(0, L)$, and there exist $0 \le a < b \le L$ such that $F \ge 0$ on $(0, a) \cup [b, L]$ and $F < 0$ on $(a, b)$ (allowing degenerate flanks $a = 0$, where $F(0) < 0$ can occur for $\mathrm{bc} = \mathrm{N}$, or $b = L$).

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.angle
label: PROVED
-->

*Proof of Lemma \ref{lem:angle}.* Set $\theta_0 = 0$ for $\mathrm{bc} = \mathrm{D}$ and $\theta_0 = \pi_p/2$ for $\mathrm{bc} = \mathrm{N}$. By (7) and Gronwall's lemma for $L^1$ coefficients, $\theta(x; \lambda, Q)$ is continuously differentiable in $(\lambda, Q)$ with $\partial_\lambda \theta(L) = \bigl((p - 1) r(L)^p\bigr)^{-1} \int_0^L |u(x)|^p\,dx > 0$ (verified immediately below by integrating with factor $r(x)^p$). The Dirichlet-right condition $u(L) = 0$ holds if and only if $\theta(L; \lambda, Q) = k \pi_p$ for an integer $k \ge 1$. Simplicity follows immediately from uniqueness of the initial-value problem for (7) up to scalar scaling of $r(0)$, and $\lambda_1 \ge \lambda_1^{\mathrm{N},\mathrm{D}}(0) = (p - 1)(\pi_p / (2L))^p > 0$ whenever $Q \ge 0$ because $S_p(\pi_p(L - x)/(2L))$ attains the $Q = 0$ Neumann-Dirichlet ground state.

To identify the shooting levels $\mu_1 < \mu_2$ ($k = 1, 2$) with the variational eigenvalues $\lambda_1, \lambda_2$ on $S_0(0, L; \mathrm{bc})$, notice first that $u_1 > 0$ on $(0, L)$ matches the variational ground state $\lambda_1 = \mu_1$ (by Picone's inequality against any admissible $v \in W_0(0, L; \mathrm{bc})$). For $k = 2$, proceed in five steps: (1) shooting gives an $L^p$-normalized eigenfunction $u_2$ at $\mu_2$ with a unique interior zero $z_0 \in (0, L)$ and $u_2'(z_0) < 0$; (2) its normalized nodal restrictions $v_1 = u_2 \mathbf{1}_{[0, z_0]}/\|u_2 \mathbf{1}_{[0, z_0]}\|_{L^p}$ (solving (6) on $[0, z_0]$ with left condition $\mathrm{bc}$ at $0$ and Dirichlet $v_1(z_0) = 0$, i.e. Neumann-Dirichlet for $\mathrm{bc} = \mathrm{N}$ and Dirichlet-Dirichlet for $\mathrm{bc} = \mathrm{D}$) and $v_2 = u_2 \mathbf{1}_{[z_0, L]}/\|u_2 \mathbf{1}_{[z_0, L]}\|_{L^p}$ (solving Dirichlet-Dirichlet on $[z_0, L]$) have constant signs and therefore attain the respective ground-state eigenvalues $\lambda_1^{\mathrm{bc},\mathrm{D}}(Q; [0, z_0]) = \mu_2 = \lambda_1^{\mathrm{D},\mathrm{D}}(Q; [z_0, L])$; (3) their $L^p$-unit sphere $K_0 = \{(\alpha v_1 + \beta v_2)/\|\alpha v_1 + \beta v_2\|_{L^p} : \alpha^2 + \beta^2 = 1\} \subset S_0(0, L; \mathrm{bc})$ is compact, symmetric, and homeomorphic to $S^1$, so $\gamma(K_0) = 2$ and $\int_0^L (|w'|^p + Q|w|^p)\,dx = \mu_2$ for all $w \in K_0$ (since $v_1, v_2$ have disjoint interiors), giving $\lambda_2 \le \mu_2$; (4) conversely, for any compact symmetric $K \subset S_0(0, L; \mathrm{bc})$ with $\gamma(K) \ge 2$, the point evaluation $u \mapsto u(z_0)$ is odd and continuous on $K$ (by $W^{1,p}(0, L) \hookrightarrow C([0, L])$), so Borsuk-Ulam genus monotonicity forces some $u_* \in K$ with $u_*(z_0) = 0$ (otherwise $\gamma(K) \le \gamma(\mathbb{R} \setminus \{0\}) = 1$); (5) splitting $u_* = u_* \mathbf{1}_{[0, z_0]} + u_* \mathbf{1}_{[z_0, L]}$, each nonzero piece belongs to $W_0(0, z_0; \mathrm{bc})$ or $W_0^{1,p}(z_0, L)$, so $\max_{u \in K} \int_0^L (|u'|^p + Q|u|^p)\,dx \ge \min(\lambda_1^{\mathrm{bc},\mathrm{D}}(Q; [0, z_0]), \lambda_1^{\mathrm{D},\mathrm{D}}(Q; [z_0, L])) = \mu_2$, yielding $\lambda_2 = \mu_2$. (For any $z \in (0, L)$, repeating step (3) with the normalized ground states of $[0, z]$ and $[z, L]$ extended by zero yields $\lambda_2 \le \max(\lambda_1^{\mathrm{bc},\mathrm{D}}(Q; [0, z]), \lambda_1^{\mathrm{D},\mathrm{D}}(Q; [z, L]))$, and equality at $z = z_0$ establishes $\lambda_2 = \inf_{z \in (0, L)} \max(\lambda_1^{\mathrm{bc},\mathrm{D}}(Q; [0, z]), \lambda_1^{\mathrm{D},\mathrm{D}}(Q; [z, L]))$.)

To prove (9), fix $k \in \{1, 2\}$ and differentiate $\theta(x; \lambda + \varepsilon \dot\lambda, Q + \varepsilon h)$ at $\varepsilon = 0$. Writing $\dot\theta = \partial_\varepsilon \theta$, equation (7) gives
$$\dot\theta'(x) - \left[p \phi_p(S_p(\theta)) S_p'(\theta) \left(\frac{\lambda - Q}{p - 1} - 1\right)\right]\dot\theta(x) = \frac{\dot\lambda - h(x)}{p - 1}|S_p(\theta(x))|^p, \qquad \dot\theta(0) = 0.$$
Comparing the bracketed coefficient with $r'/r$ in (7), we see that the integrating factor is precisely $r(x)^p$ because $(r^p)'/r^p = p r'/r$. Multiplying by $(p - 1) r(x)^p$ and integrating from $0$ to $L$, the condition $\dot\theta(L) = 0$ (from $\theta(L; \lambda, Q) = k \pi_p$) yields $\int_0^L (\dot\lambda - h(x)) |u_k(x)|^p\,dx = 0$. Since $\int_0^L |u_k|^p\,dx = 1$, this gives $\dot\lambda_k = \int_0^L h |u_k|^p\,dx$, and dividing by $\lambda_k$ and subtracting $k = 1$ from $k = 2$ proves (9).

Next, on any interval where $u_i \ne 0$, the logarithmic flux $z_i = \phi_p(u_i'/u_i)$ satisfies the Riccati equation
$$z_i'(x) = Q(x) - \lambda_i - (p - 1)|z_i(x)|^{p/(p-1)}. \tag{10}$$
Consider the difference $w = z_2 - z_1$ on $(0, z_0)$ where $u_1 > 0$ and $u_2 > 0$. Subtracting (10) for $i = 1$ from $i = 2$ gives
$$w'(x) + A(x) w(x) = -(\lambda_2 - \lambda_1) < 0, \qquad A(x) = (p - 1)\frac{|z_2|^{q} - |z_1|^{q}}{z_2 - z_1}, \quad q = \frac{p}{p - 1},$$
with $A(x) = p |z_1|^{q-2} z_1$ if $z_2 = z_1$. For $\mathrm{bc} = \mathrm{N}$, $z_2(0) = z_1(0) = 0$ so $w(0) = 0$, and the integrating factor $I(x) = \exp(\int_0^x A(s)\,ds) > 0$ immediately yields $w(x) < 0$ for all $x \in (0, z_0)$. For $\mathrm{bc} = \mathrm{D}$, integrating $\phi_p(u_i')' = (Q - \lambda_i)\phi_p(u_i)$ near $x = 0$ gives $u_i(\delta) = c_i \delta + O(\delta^{p+1})$ ($c_i > 0$), so $z_i(\delta) = \delta^{1-p}(1 + O(\delta^p))$ and $A(\delta) = p/\delta + O(\delta^{p-1})$. Hence the integrating factor from a reference point $x_1 \in (0, z_0)$ satisfies $\exp(-\int_\delta^{x_1} A(s)\,ds) = O(\delta^p)$, while $w(\delta) = O(\delta)$, so $\exp(-\int_\delta^{x_1} A)\,w(\delta) \to 0$ as $\delta \to 0^+$. Thus $w(x) < 0$ on $(0, z_0)$ for both left boundaries, which means $u_2'/u_2 < u_1'/u_1$ and therefore $u_2/u_1$ decreases strictly on $(0, z_0)$ (and trivially continues decreasing across $z_0$ onto $(z_0, L)$ where $u_2 < 0 < u_1$).

On the final lobe $(z_0, L)$, integrate backwards from $x = L$, where $u_i(L - \delta) = d_i \delta + O(\delta^{p+1})$ ($d_1, |d_2| > 0$ with $u_2 < 0 < u_1$ on $(z_0, L)$), giving $z_i(L - \delta) = -\delta^{1-p}(1 + O(\delta^p))$ and $A(L - \delta) = -p/\delta + O(\delta^{p-1})$. Rewriting the Riccati difference equation as $-w'(x) - A(x)w(x) = \lambda_2 - \lambda_1 > 0$ and multiplying by the integrating factor $E(x) = \exp\bigl(\int_{x_2}^x A(s)\,ds\bigr) > 0$ for a fixed $x_2 \in (z_0, L)$ yields $(E(x)(-w(x)))' = (\lambda_2 - \lambda_1)E(x)$. Since $\int_{x_2}^{L-\delta} A(s)\,ds = p\log\delta + O(1)$, we have $E(L - \delta) = O(\delta^p)$ while $w(L - \delta) = z_2(L - \delta) - z_1(L - \delta) = O(\delta)$. Integrating over $[x, L - \delta]$ and letting $\delta \to 0^+$ kills the boundary term $E(L - \delta)w(L - \delta) = O(\delta^{p+1}) \to 0$, leaving
$$E(x) w(x) = (\lambda_2 - \lambda_1) \int_x^L E(s)\,ds > 0 \qquad \text{for all } x \in (z_0, L).$$
Thus $w(x) > 0$, meaning $|u_2|'/|u_2| = u_2'/u_2 > u_1'/u_1$, so $|u_2|/u_1$ increases strictly on $(z_0, L)$ and $u_2/u_1$ continues to decrease strictly. In particular, $|u_2|/u_1$ is strictly decreasing on $(0, z_0)$ and strictly increasing on $(z_0, L)$. Since $\lambda_2 > \lambda_1$, the sign of $F(x)$ is the sign of $|u_2(x)|/u_1(x) - (\lambda_2/\lambda_1)^{1/p}$, which can cross zero at most once on $(0, z_0)$ (from $+$ to $-$, with $F(0) < 0$ possible in the Neumann case when $u_2(0)^p/\lambda_2 \le u_1(0)^p/\lambda_1$, yielding $a = 0$) and at most once on $(z_0, L)$ (from $-$ to $+$). Because $\int_0^L F < 0$, $F$ cannot be identically nonnegative on $(0, L)$, yielding $0 \le a < b \le L$ with $F \ge 0$ on $(0, a) \cup [b, L]$ and $F < 0$ on $(a, b)$. $\square$

## Secant and knee exclusion {#sec.secant}

```{=latex}
\begin{lemma}[Mandatory right flank and secant exclusion]\label{lem:secant}
```

Let $L > 0$, let $V \in C([0, L])$ be nondecreasing and convex with $V(0) = 0$, and let $F \in C([0, L])$ satisfy $\int_0^L F(x)\,dx < 0$, $\int_0^L x F(x)\,dx \ge 0$, and the crossing pattern $0 \le a < b \le L$ with $F \ge 0$ on $(0, a) \cup [b, L]$ and $F < 0$ on $(a, b)$. Then:
1. A strictly positive right flank is mandatory ($b < L$ and $\int_b^L F > 0$); in particular, no single-crossing pattern $(x - a)F(x) \le 0$ on $[0, L]$ ($a \in [0, L]$) is possible.
2. Defining the secant $L_{\mathrm{sec}}(x) = s x + d$ through $(a, V(a))$ and $(b, V(b))$ by $s = (V(b) - V(a))/(b - a)$ and $d = V(a) - s a$, we have $s \ge 0$, $d \le 0$, pointwise alignment $(V(x) - L_{\mathrm{sec}}(x))F(x) \ge 0$ for all $x \in [0, L]$, and $\int_0^L V(x)F(x)\,dx \ge 0$. Moreover, if $V$ differs from $L_{\mathrm{sec}}$ at any point $x_0 \in [0, L]$ where $F(x_0) \ne 0$, then $\int_0^L V(x)F(x)\,dx > 0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.secant
label: PROVED
-->

*Proof of Lemma \ref{lem:secant}.* For (1), if $b = L$ (or more generally if $(x - a)F(x) \le 0$ for all $x \in [0, L]$), then integrating $a F(x) - x F(x) \ge 0$ gives $\int_0^L x F(x)\,dx \le a \int_0^L F(x)\,dx$. If $a > 0$, then $\int_0^L F < 0$ yields $\int_0^L x F < 0$, a contradiction. If $a = 0$, then $0 \le \int_0^L x F \le 0$ forces $\int_0^L (-x F) = 0$; since $-x F \ge 0$ and continuous on $[0, L]$, we get $x F(x) = 0$ for all $x \in [0, L]$, so $F = 0$ on $(0, L]$ and $\int_0^L F = 0$, contradicting $\int_0^L F < 0$. Hence $b < L$.

For (2), monotonicity of $V$ gives $s \ge 0$. By convexity of $V$ on $[0, L]$, the secant lies above $V$ on $[a, b]$ (where $F \le 0$) and below $V$ on $[0, a] \cup [b, L]$ (where $F \ge 0$ on $(0, a) \cup [b, L]$). At $x = 0$: if $a = 0$ then $d = V(0) - s \cdot 0 = 0$ and $V(0) - L_{\mathrm{sec}}(0) = 0$ directly (so $(V(0) - L_{\mathrm{sec}}(0))F(0) = 0$ even if $F(0) < 0$), whereas if $a > 0$ continuity gives $F(0) \ge 0$ and convexity gives $d = L_{\mathrm{sec}}(0) \le V(0) = 0$. Therefore $(V(x) - L_{\mathrm{sec}}(x))F(x) \ge 0$ everywhere on $[0, L]$. Expanding
$$\int_0^L V(x) F(x)\,dx = \int_0^L \bigl(V(x) - s x - d\bigr) F(x)\,dx + s \int_0^L x F(x)\,dx + d \int_0^L F(x)\,dx,$$
every term on the right is nonnegative since $s \ge 0$, $\int_0^L x F \ge 0$, $d \le 0$, and $\int_0^L F < 0$. If $V(x_0) \ne L_{\mathrm{sec}}(x_0)$ and $F(x_0) \ne 0$ at some $x_0 \in [0, L]$, then $(V(x_0) - L_{\mathrm{sec}}(x_0))F(x_0) > 0$, and continuity on $[0, L]$ makes the residual integral strictly positive, yielding $\int_0^L V F > 0$. $\square$

Note that Lemma \ref{lem:secant} covers flat shelves ($V \equiv 0$ on $[0, x_0]$), corners, and the degenerate Neumann flank $a = 0$ under the open-left condition on $(0, a)$, even when a knee falls directly on $a$ or $b$; when $V$ and $F$ come from Lemma \ref{lem:angle}, every zero of $F$ in $(0, L)$ lies in $\{a, b\}$, so any nonlinearity of $V$ on $[0, L]$ immediately gives $\int_0^L V F > 0$.

Figure 1 illustrates pointwise secant alignment on $[0, 4]$ for a convex potential with a sharp knee, together with the relative excess of representative convex potentials over the linear benchmark and the boundary-violation examples when $V(0) > 0$ or convexity is dropped.

![(a) Real computed crossings $a = 0.166$ and $b = 2.801$ of $F = u_2^2/\lambda_2 - u_1^2/\lambda_1$ on $0 \le x \le 4$ ($p = 2$, Dirichlet) for $V(x) = 0.2x + 3(x - 2.6)_+$, showing pointwise secant alignment $(V - L_{\mathrm{sec}})F \ge 0$ across $+, -, +$ regions (here $\int_0^4 x F \approx -0.944 < 0$, illustrating pointwise alignment rather than the $\int_0^L xF \ge 0$ contradiction regime). (b) Relative ratio excess $R_p(V)/R_p(x) - 1$ for $p = 2.0$ under both Neumann and Dirichlet boundaries (bars), with Neumann markers at $p = 1.5$ (circles) and $p = 2.5$ (squares).](figures/fig2_secant_and_convex.png){width=96%}

<!-- audio-description
Figure 1 shows two side-by-side panels illustrating secant alignment and representative ratio excesses versus boundary violations. Panel (a) plots the convex knee potential $V(x) = 0.2x + 3(x - 2.6)_+$ (solid blue curve) and its secant line $L_{\mathrm{sec}}(x) = sx + d$ (dashed orange line) against position $x \in [0, 4]$ at $p = 2$ with Dirichlet boundary condition, marking the two computed crossings $a = 0.166$ and $b = 2.801$ over shaded regions indicating where $F = u_2^2/\lambda_2 - u_1^2/\lambda_1$ is positive on the left and right flanks ($+$, green) and negative in the middle ($-$, pink), so $(V - L_{\mathrm{sec}})F \ge 0$ pointwise. Panel (b) is a horizontal bar chart of relative excess $R_p(V)/R_p(x) - 1$: strictly positive values for three admissible convex potentials ($x^2$, $(x - 1)_+$, $\cosh x - 1$) and negative values for two hypothesis-violating potentials ($\sqrt{x}$ concave, and $5 + x$ with $V(0) > 0$), displaying $p = 2.0$ bars for both Neumann and Dirichlet together with Neumann markers at $p = 1.5$ (circles) and $p = 2.5$ (squares).
-->

In Figure 1, convexity places $V$ below its secant across the middle negative lobe of $F$ and above it on both flanks, while Panel (b) confirms strict separation above the linear benchmark for representative convex potentials.

## Dirichlet-truncation identity and finite-interval wall {#sec.wall}

```{=latex}
\begin{lemma}[Dirichlet-truncation identity and linear slope monotonicity]\label{lem:wall}
```

Let $1 < p < \infty$, $L > 0$, $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$, and $c \ge 0$. For $Q(x) = cx$ on $[0, L]$, let $u_1, u_2$ be the $L^p$-normalized first two eigenfunctions of (6) with eigenvalues $\lambda_1 < \lambda_2$. Then
$$(p - 1)L\left(\frac{|u_2'(L)|^p}{\lambda_2} - \frac{|u_1'(L)|^p}{\lambda_1}\right) = -(p + 1)c \int_0^L x F(x)\,dx. \tag{11}$$
Consequently, $\int_0^L x F(x)\,dx < 0$ for every $c \ge 0$, and the linear ratio $R^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) = \lambda_{2,p}^{\mathrm{bc},\mathrm{D}}(cx; [0, L])/\lambda_{1,p}^{\mathrm{bc},\mathrm{D}}(cx; [0, L])$ is strictly decreasing in $c \in [0, \infty)$ toward the half-line ratio $\lambda_{2,p}^{\mathrm{bc}}(x)/\lambda_{1,p}^{\mathrm{bc}}(x)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.wall
label: PROVED
-->

*Proof of Lemma \ref{lem:wall}.* Define the Pohozaev-type energy density
$$E_i(x) = (p - 1)|u_i'(x)|^p + (\lambda_i - c x)|u_i(x)|^p.$$
Because $u_i \in C^1([0, L])$ and $\phi_p(u_i') \in W^{1,\infty}(0, L)$ solves $-(\phi_p(u_i'))' = (\lambda_i - cx)\phi_p(u_i)$, differentiating $|u_i'|^p = |\phi_p(u_i')|^{q}$ ($q = p/(p-1)$) gives
$$\frac{d}{dx}|u_i'|^p = \frac{d}{dx}|\phi_p(u_i')|^q = q \phi_q(\phi_p(u_i')) (\phi_p(u_i'))' = \frac{p}{p-1} u_i' (cx - \lambda_i)\phi_p(u_i) = \frac{1}{p-1}(cx - \lambda_i)\frac{d}{dx}|u_i|^p.$$
Multiplying by $(p - 1)$ cancels the denominator:
$$\frac{d}{dx}\Bigl((p - 1)|u_i'|^p + (\lambda_i - cx)|u_i|^p\Bigr) = -c|u_i|^p.$$
Integrating $(x E_i(x))' = E_i(x) - c x |u_i(x)|^p$ over $[0, L]$ and using $u_i(L) = 0$ together with the variational identity $\int_0^L \bigl(|u_i'|^p + c x |u_i|^p\bigr)\,dx = \lambda_i \int_0^L |u_i|^p\,dx = \lambda_i$ gives
$$(p - 1)L|u_i'(L)|^p = \int_0^L \Bigl((p - 1)|u_i'|^p + \lambda_i |u_i|^p - 2 c x |u_i|^p\Bigr)\,dx = p \lambda_i - (p + 1)c \int_0^L x |u_i|^p\,dx.$$
Dividing by $\lambda_i$ and subtracting $i = 1$ from $i = 2$ cancels $p - p = 0$ and yields (11).

Now suppose $\int_0^L x F(x)\,dx \ge 0$ for some $c \ge 0$. By Lemma \ref{lem:secant}(1), $b < L$ and $F \ge 0$ on $[b, L]$. Since $F(z_0) = -|u_1(z_0)|^p/\lambda_1 < 0$, we have $b \in (z_0, L)$, so $|u_2(b)|^p/\lambda_2 = |u_1(b)|^p/\lambda_1$ and strict monotonicity of $|u_2|/u_1$ on $(z_0, L)$ (Lemma \ref{lem:angle}) forces
$$\lim_{x \to L^-} \frac{|u_2(x)|^p / \lambda_2}{|u_1(x)|^p / \lambda_1} = \frac{|u_2'(L)|^p / \lambda_2}{|u_1'(L)|^p / \lambda_1} > \frac{|u_2(b)|^p / \lambda_2}{|u_1(b)|^p / \lambda_1} = 1.$$
Hence $|u_2'(L)|^p/\lambda_2 > |u_1'(L)|^p/\lambda_1$. Together with $p > 1$, $L > 0$, $c \ge 0$, and $\int_0^L x F \ge 0$, identity (11) yields an immediate sign contradiction ($0 < \mathrm{LHS} = \mathrm{RHS} \le 0$). Therefore $\int_0^L x F < 0$ for every $c \ge 0$. By (9) with $h(x) = x$, $\frac{d}{dc}\log R^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) = \int_0^L x F\,dx < 0$. Finally, the rescaling $y = c^{1/(p+1)} x$ shows $R^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) = R^{\mathrm{bc},\mathrm{D}}(y; [0, c^{1/(p+1)}L])$, which converges monotonically down to $\lambda_{2,p}^{\mathrm{bc}}(x)/\lambda_{1,p}^{\mathrm{bc}}(x)$ as $c \to \infty$ (by Lemma 5 below). $\square$

Table 1 displays the $c = 1.0$ slice of the 18 finite-domain shooting checks of (11) across $p \in \{1.5, 2.0, 2.5\}$, $c \in \{0.5, 1.0, 2.0\}$, and both left boundary conditions on $[0, 4]$, with maximum absolute discrepancy at most $1.17 \times 10^{-9}$ at $p = 2$ and at most $5.44 \times 10^{-6}$ at $p \ne 2$ (all numerical entries rounded finite-domain shooting approximations, not certified continuum enclosures).

| $p$ | BC | $c$ | $\lambda_1$ | $\lambda_2$ | $\mathrm{LHS}$ of (11) | $\mathrm{RHS}$ of (11) | $|\mathrm{LHS}-\mathrm{RHS}|$ |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| $1.5$ | D | $1.0$ | $2.348764$ | $3.899543$ | $0.213086$ | $0.213084$ | $1.75\times 10^{-6}$ |
| $1.5$ | N | $1.0$ | $1.257708$ | $3.134112$ | $0.091717$ | $0.091716$ | $1.09\times 10^{-6}$ |
| $2.0$ | D | $1.0$ | $2.355495$ | $4.532418$ | $0.534522$ | $0.534522$ | $3.33\times 10^{-10}$ |
| $2.0$ | N | $1.0$ | $1.019339$ | $3.366791$ | $0.275087$ | $0.275087$ | $9.89\times 10^{-11}$ |
| $2.5$ | D | $1.0$ | $2.298942$ | $5.089048$ | $0.913790$ | $0.913787$ | $2.23\times 10^{-6}$ |
| $2.5$ | N | $1.0$ | $0.831222$ | $3.481163$ | $0.460121$ | $0.460121$ | $1.44\times 10^{-7}$ |

: Finite-domain numerical check of the Dirichlet-truncation boundary identity (11) on $[0, 4]$ at $c = 1.0$.

Figure 2 plots computed linear ratio benchmarks across $p \in [1.25, 4.0]$ alongside the monotone descent of $R^{\mathrm{bc},\mathrm{D}}(cx; [0, 3.5])$ in $c$.

![(a) Computed finite-domain linear benchmarks $\lambda_{2,p}^{\mathrm{bc}}(x)/\lambda_{1,p}^{\mathrm{bc}}(x)$ ($L = 10$) for Neumann and Dirichlet left boundaries across $1.25 \le p \le 4.0$, marking the exact $p = 2$ Airy values $|a'_2|/|a'_1| \approx 3.18828$ and $|a_2|/|a_1| \approx 1.74840$. (b) Monotone decrease of the Dirichlet-truncated ratio $R^{\mathrm{bc},\mathrm{D}}(cx; (0, 3.5))$ in slope $c$ toward the half-line benchmarks.](figures/fig1_airy_and_truncation.png){width=96%}

<!-- audio-description
Figure 2 presents two side-by-side panels on the linear half-line benchmarks and finite-interval truncation monotonicity. Panel (a) graphs the computed linear eigenvalue ratios $\lambda_{2,p}^{\mathrm{bc}}(x)/\lambda_{1,p}^{\mathrm{bc}}(x)$ for $1.25 \le p \le 4.0$ ($L = 10$), with upper curve for Neumann and lower curve for Dirichlet, marking the exact $p = 2$ Airy ratios $|a'_2|/|a'_1| \approx 3.18828$ and $|a_2|/|a_1| \approx 1.74840$. Panel (b) plots the Dirichlet-truncated linear ratio $R^{\mathrm{bc},\mathrm{D}}(cx; (0, 3.5))$ against slope $c$, showing strict monotone decrease toward the horizontal half-line benchmarks for both boundary conditions.
-->

Figure 2(b) illustrates the monotone descent of the linear Dirichlet-truncated ratio down toward its half-line limit; this monotonicity provides the impenetrable right-wall barrier needed in the finite-interval strip argument below.

```{=latex}
\begin{lemma}[Finite-interval inequality on truncated intervals]\label{lem:finite}
```

For every $L > 0$, $1 < p < \infty$, $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$, and every $V$ satisfying $(H_V)$,
$$R^{\mathrm{bc},\mathrm{D}}(V; [0, L]) = \frac{\lambda_{2,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L])}{\lambda_{1,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L])} > \frac{\lambda_{2,p}^{\mathrm{bc}}(x)}{\lambda_{1,p}^{\mathrm{bc}}(x)} =: R_\infty^{\mathrm{bc}, p}. \tag{12}$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.finite
label: PROVED
-->

*Proof of Lemma \ref{lem:finite}.* Consider the two-parameter comparison family $Q_{t,c}(x) = t V(x) + c x$ for $(t, c) \in [0, 1] \times [0, \infty)$. First suppose $R^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \le R_\infty^{\mathrm{bc}, p} - \delta$ for some $\delta > 0$. By minimax comparison on $[0, L]$, for every $t \in [0, 1]$ and $c \ge 0$,
$$\lambda_i^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) \le \lambda_i^{\mathrm{bc},\mathrm{D}}(Q_{t,c}; [0, L]) \le \lambda_i^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) + V(L), \qquad i \in \{1, 2\}.$$
Since $\lambda_1^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) \to \infty$ as $c \to \infty$ and $R^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) \to R_\infty^{\mathrm{bc}, p}$, we have
$$R^{\mathrm{bc},\mathrm{D}}(Q_{t,c}; [0, L]) \ge \frac{\lambda_2^{\mathrm{bc},\mathrm{D}}(cx; [0, L])}{\lambda_1^{\mathrm{bc},\mathrm{D}}(cx; [0, L]) + V(L)} \longrightarrow R_\infty^{\mathrm{bc}, p} \qquad \text{uniformly in } t \in [0, 1] \text{ as } c \to \infty.$$
Hence there exists $C > 0$ such that $R^{\mathrm{bc},\mathrm{D}}(Q_{t,c}; [0, L]) \ge R_\infty^{\mathrm{bc}, p} - \delta/2 > R^{\mathrm{bc},\mathrm{D}}(V; [0, L])$ for all $c > C$ and $t \in [0, 1]$. By continuity of the eigenvalues in $(t, c)$, $R^{\mathrm{bc},\mathrm{D}}(Q_{t,c}; [0, L])$ attains its minimum over the compact rectangle $[0, 1] \times [0, C]$ at some $(t_*, c_*)$ with $c_* \le C$ (and strictly below $R_\infty^{\mathrm{bc}, p}$). At $(t_*, c_*)$, increasing $c$ remains in the strip, so (9) gives $\partial_c \log R(Q_{t_*, c_*}) = \int_0^L x F\,dx \ge 0$. Lemma \ref{lem:wall} rules out $t_* = 0$ immediately (for $Q_{0,c_*} = c_* x$, $\int_0^L x F < 0$). Thus $t_* \in (0, 1]$. Decreasing $t$ stays in $(0, 1]$, so $\partial_t \log R(Q_{t_*, c_*}) = \int_0^L V F \le 0$. Applying Lemma \ref{lem:secant} to the convex potential $V$ and $F$ gives $\int_0^L V F \ge 0$, hence $\int_0^L V F = 0$, which forces $V$ to be affine on $[0, L]$ since $F$ vanishes only at isolated points. Because $V(0) = 0$, $V(x) = s x$ ($s \ge 0$), so $Q_{t_*, c_*}(x) = (t_* s + c_*)x$, contradicting Lemma \ref{lem:wall}.

Therefore $R^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \ge R_\infty^{\mathrm{bc}, p}$ for every $V$ satisfying $(H_V)$. Finally, if equality $R^{\mathrm{bc},\mathrm{D}}(V; [0, L]) = R_\infty^{\mathrm{bc}, p}$ held for some $V$, then $(1, 0)$ would already minimize $R^{\mathrm{bc},\mathrm{D}}(Q_{t,c}; [0, L])$ over $[0, 1] \times [0, \infty)$, yielding $\int_0^L x F \ge 0$ and $\int_0^L V F \le 0$. Lemma \ref{lem:secant} again forces $V(x) = s x$, which contradicts Lemma \ref{lem:wall} because $R^{\mathrm{bc},\mathrm{D}}(sx; [0, L]) > R_\infty^{\mathrm{bc}, p}$ strictly for every finite $L < \infty$. $\square$

# Passage to the half-line and equality rigidity {#sec.halfline}

```{=latex}
\begin{lemma}[Half-line convergence and uniform-convexity rigidity]\label{lem:rigidity}
```

Let $1 < p < \infty$, $\mathrm{bc} \in \{\mathrm{D}, \mathrm{N}\}$, and let $V$ satisfy $(H_V)$. Then:
1. As $L \to \infty$, $\lambda_{i,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \downarrow \lambda_{i,p}^{\mathrm{bc}}(V)$ for $i \in \{1, 2\}$, establishing the non-strict inequality (4).
2. Let $u_{i,L}$ and $u_i$ be the $L^p$-normalized eigenfunctions on $[0, L]$ (extended by zero to $[0, \infty)$) and $(0, \infty)$, respectively, with $u_{1,L}, u_1 > 0$ on $(0, L)$ and $u_{2,L}, u_2 > 0$ immediately to the right of $0$ (that is, $u_{2,L}'(0^+), u_2'(0^+) > 0$ for $\mathrm{bc} = \mathrm{D}$ and $u_{2,L}(0), u_2(0) > 0$ for $\mathrm{bc} = \mathrm{N}$). Then $u_{i,L} \to u_i$ strongly in $W_V$ and in $L^p((1 + x)\,dx)$ as $L \to \infty$, and $u_{i,L} \to u_i$ in $C^1([0, R])$ for every $R > 0$.
3. If equality holds in (4) for $V$, then $V(x) = c x$ for some $c > 0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.rigidity
label: PROVED
-->

*Proof of Lemma \ref{lem:rigidity}.* For (1), extending any $u \in W_0(0, L; \mathrm{bc})$ by zero outside $[0, L]$ gives $\lambda_{i,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L])$ nonincreasing in $L$ and bounded below by $\lambda_{i,p}^{\mathrm{bc}}(V)$ for both $i \in \{1, 2\}$. Conversely, fix $\varepsilon > 0$ and take a smooth cutoff $\eta_L \in C_c^\infty([0, L))$ satisfying $0 \le \eta_L \le 1$, $\eta_L \equiv 1$ on $[0, L - 1]$, and $|\eta_L'| \le 2$. For $i = 1$, pick $v \in S_V$ with $J(v) < \lambda_{1,p}^{\mathrm{bc}}(V) + \varepsilon/2$; since $\eta_L v \to v$ strongly in $W_{V,\mathrm{bc}}$ and $L^p(0, \infty)$ as $L \to \infty$, $\lambda_{1,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \le J(\eta_L v / \|\eta_L v\|_{L^p}) < \lambda_{1,p}^{\mathrm{bc}}(V) + \varepsilon$ for large $L$. For $i = 2$, choose a compact symmetric set $K \subset S_V$ with $\gamma(K) \ge 2$ and $\max_{u \in K} J(u) < \lambda_{2,p}^{\mathrm{bc}}(V) + \varepsilon/2$. Because $K$ is compact in $W_{V,\mathrm{bc}}$ and $\|u\|_{L^p} = 1$ on $K$, we have $\inf_{u \in K} \|\eta_L u\|_{L^p} \to 1$ and $\sup_{u \in K} \|\eta_L u - u\|_{W_V} \to 0$ as $L \to \infty$. Once $L$ is sufficiently large that $\|\eta_L u\|_{L^p} \ge 1/2$ on $K$, the normalized cutoff map $\Phi_L(u) = \eta_L u / \|\eta_L u\|_{L^p}$ is continuous and odd from $K$ into $S_0(0, L; \mathrm{bc})$. By monotonicity of Krasnoselskii genus under odd continuous maps, $\gamma(\Phi_L(K)) \ge \gamma(K) \ge 2$, and uniform convergence $\Phi_L(u) \to u$ in $W_V$ ensures $\max_{v \in \Phi_L(K)} J(v) \to \max_{u \in K} J(u)$ as $L \to \infty$. Thus $\lambda_{i,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \downarrow \lambda_{i,p}^{\mathrm{bc}}(V)$ for $i \in \{1, 2\}$. Passing (12) to the limit $L \to \infty$ gives $\lambda_{2,p}^{\mathrm{bc}}(V)/\lambda_{1,p}^{\mathrm{bc}}(V) \ge \lambda_{2,p}^{\mathrm{bc}}(x)/\lambda_{1,p}^{\mathrm{bc}}(x)$.

For (2), note first that since $V(0) = 0$, $V$ is nondecreasing and convex, and $V(\infty) = \infty$, there exists $x_1 > 0$ with $V(x_1) > 0$, and convexity yields $V(x) \ge (V(x_1)/x_1)x$ for all $x \ge x_1$. Thus there exists $C_V > 0$ such that
$$x \le C_V(1 + V(x)) \qquad \text{for all } x \ge 0. \tag{13}$$
Since $\int_0^\infty (|u_{i,L}'|^p + V|u_{i,L}|^p)\,dx = \lambda_{i,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \le M$, the sequence $(u_{i,L})$ is bounded in $W_{V,\mathrm{bc}}$ and satisfies the uniform tail bound
$$\int_R^\infty |u_{i,L}(x)|^p\,dx \le \frac{M}{V(R)} \to 0 \qquad \text{as } R \to \infty.$$
Moreover, on every fixed compact subinterval $[0, R]$, the equation $(\phi_p(u_{i,L}'))' = (V - \lambda_{i,L}) \phi_p(u_{i,L})$ together with $\|u_{i,L}\|_{W_V} \le C$ yields uniform bounds on $\|u_{i,L}\|_{W^{1,p}(0, R)}$ and $\|\phi_p(u_{i,L}')\|_{W^{1, p/(p-1)}(0, R)}$ for all $L > R$. By the one-dimensional Sobolev embeddings $W^{1,p}(0, R) \hookrightarrow C([0, R])$ and $W^{1,p/(p-1)}(0, R) \hookrightarrow C([0, R])$ together with continuity of $\phi_p^{-1}$, any weakly convergent subsequence $u_{i,L} \rightharpoonup \tilde u_i$ in $W_V$ also converges in $C^1([0, R])$ for every $R > 0$ with $\phi_p(u_{i,L}') \to \phi_p(\tilde u_i')$ locally uniformly; hence $\tilde u_i$ solves (1) weakly on $(0, \infty)$ at $\lambda_{i,p}^{\mathrm{bc}}(V)$ with left boundary condition $\mathrm{bc}$ and $\|\tilde u_i\|_{L^p(0,\infty)} = 1$.

For $i = 1$, $\tilde u_1 \ge 0$ and left initial sign normalization imply $\tilde u_1 = u_1$ by uniqueness of the normalized solution to the initial-value problem for (7) at $\lambda = \lambda_{1,p}^{\mathrm{bc}}(V)$ with initial angle $\theta_0$ (which already pins down the unique normalized ground state $u_1 > 0$). Norm convergence of $(u_{1,L}', V^{1/p} u_{1,L})$ in $L^p$ follows because the energies converge to $\lambda_{1,p}^{\mathrm{bc}}(V)$ and $L^p$ is uniformly convex for $1 < p < \infty$; by (13), $u_{1,L} \to u_1$ strongly in $L^p((1+x)\,dx)$ as well.

For $i = 2$, let $z_0(L) \in (0, L)$ be the unique interior zero of $u_{2,L}$. On $[0, z_0(L)]$ and $[z_0(L), L]$, the normalized restrictions of $u_{2,L}$ have Rayleigh quotients both equal to $\lambda_{2,p}^{\mathrm{bc},\mathrm{D}}(V; [0, L]) \le M$. If $z_0(L) \to 0$, the Dirichlet or Neumann-Dirichlet Poincaré inequality on $[0, z_0(L)]$ ($u_{2,L}(z_0(L)) = 0$) would force either $\lambda_1^{\mathrm{D},\mathrm{D}}(0; [0, z_0(L)]) = (p - 1)(\pi_p / z_0(L))^p \to \infty$ or $\lambda_1^{\mathrm{N},\mathrm{D}}(0; [0, z_0(L)]) = (p - 1)(\pi_p / (2 z_0(L)))^p \to \infty$, contradicting the upper bound $M$. Likewise, if $z_0(L) \to \infty$, the right piece $[z_0(L), L]$ has Rayleigh quotient at least $V(z_0(L)) \to \infty$, again contradicting $M$. Thus $z_0(L)$ stays in a compact subinterval $[z_-, z_+] \subset (0, \infty)$. Along a subsequence $z_0(L) \to z_\infty \in (0, \infty)$, local $C^1$ convergence together with tail tightness gives a half-line solution $\tilde u_2 \in W_{V,\mathrm{bc}}$ with $\|\tilde u_2\|_{L^p} = 1$, $\tilde u_2 \ge 0$ on $(0, z_\infty)$, $\tilde u_2 \le 0$ on $(z_\infty, \infty)$, energy $\lambda_{2,p}^{\mathrm{bc}}(V)$, left sign normalization ($\tilde u_2'(0) > 0$ for $\mathrm{bc} = \mathrm{D}$ or $\tilde u_2(0) > 0$ for $\mathrm{bc} = \mathrm{N}$, by IVP uniqueness from $z_\infty$ since $\tilde u_2'(z_\infty) < 0$), and continuous derivative at $z_\infty$. At the eigenvalue $\lambda_{2,p}^{\mathrm{bc}}(V)$ with fixed left initial angle $\theta_0$, initial-value uniqueness for (7) up to positive scalar scaling shows there is at most one normalized $L^p$ solution $\tilde u_2 =: u_2$ on $(0, \infty)$ (with unique zero $z_0 = z_\infty$). Therefore the entire family converges: $u_{2,L} \to u_2$ in $C^1_{\mathrm{loc}}([0, \infty))$ and strongly in $W_V$ and $L^p((1 + x)\,dx)$ by uniform convexity of $L^p$ together with (13). Moreover, splitting at $z_0$ and repeating the exact five-step odd-evaluation argument of Lemma \ref{lem:angle} on $S_V$ confirms that $\lambda_{2,p}^{\mathrm{bc}}(V)$ is attained uniquely by $u_2$.

For (3), suppose equality holds in (4) for $V$. Consider $Q_{t,c} = tV + cx$ for $(t, c) \in [1/2, 2] \times [0, 1]$, each satisfying $(H_V)$. By (13), $\frac{1}{2} V(x) \le Q_{t,c}(x) \le (2 + C_V)(1 + V(x))$, so the spaces $W_{Q_{t,c}}$ have uniformly equivalent norms on $[1/2, 2] \times [0, 1]$. Applying the cutoff upper bound, uniform tail bound $\int_R^\infty |u|^p \le 2M/V(R)$, local $C^1$ flux compactness, IVP uniqueness at the limiting eigenvalue, and uniform convexity of $L^p$ to any sequence $(L_n, t_n, c_n) \to (\infty, t, c)$ shows that $\lambda_{i,p}^{\mathrm{bc},\mathrm{D}}(Q_{t_n,c_n}; [0, L_n]) \to \lambda_{i,p}^{\mathrm{bc}}(Q_{t,c}) > 0$ and $u_i^{(L_n)}(Q_{t_n,c_n}) \to u_i(Q_{t,c})$ strongly in $W_V$ (in particular, $(1 + V)^{1/p} u_i^{(L_n)} \to (1 + V)^{1/p} u_i$ in $L^p(0, \infty)$). Applying the elementary inequality $\bigl||a|^p - |b|^p\bigr| \le p(|a|^{p-1} + |b|^{p-1})|a - b|$ pointwise together with Hölder's inequality ($L^{p/(p-1)} \times L^p$) yields $(1 + V)|u_i^{(L_n)}|^p \to (1 + V)|u_i|^p$ in $L^1(0, \infty)$ and hence
$$F_{L_n, t_n, c_n} \longrightarrow F_{t,c} \qquad \text{strongly in } L^1\bigl((1 + V(x))\,dx\bigr)$$
(and by (13), strongly in $L^1((1 + x)\,dx)$ as well), where $F_{t,c} = |u_2(Q_{t,c})|^p/\lambda_2(Q_{t,c}) - |u_1(Q_{t,c})|^p/\lambda_1(Q_{t,c})$. The same sequential compactness argument gives continuity of $(t, c) \mapsto F_{t,c}$ in $L^1((1 + V(x))\,dx)$ on $[1/2, 2] \times [0, 1]$ and uniform convergence $\sup_{(t,c)\in [1/2, 2]\times [0,1]} \|F_{L, t, c} - F_{t,c}\|_{L^1((1+V)\,dx)} \to 0$ as $L \to \infty$.

Since $R^{\mathrm{bc}}(Q_{t,c}) \ge R_\infty^{\mathrm{bc}, p} = R^{\mathrm{bc}}(V)$ by (1), $(1, 0)$ minimizes $R^{\mathrm{bc}}(Q_{t,c})$ over $[1/2, 2] \times [0, \infty)$. Integrating (9) via the fundamental theorem of calculus on intervals anchored at $(1, 0)$ yields, for $c \in (0, 1]$ (with $t = 1$) and $h \in (0, 1/2]$ (with $c = 0$),
$$\frac{\log R^{\mathrm{bc},\mathrm{D}}(V + cx; [0, L]) - \log R^{\mathrm{bc},\mathrm{D}}(V; [0, L])}{c} = \int_0^1 \left(\int_0^L x F_{L, 1, sc}(x)\,dx\right) ds,$$
$$\frac{\log R^{\mathrm{bc},\mathrm{D}}((1 \pm h)V; [0, L]) - \log R^{\mathrm{bc},\mathrm{D}}(V; [0, L])}{\pm h} = \int_0^1 \left(\int_0^L V(x) F_{L, 1 \pm sh, 0}(x)\,dx\right) ds.$$
Passing $L \to \infty$ by uniform $L^1((1 + V)\,dx)$ and $L^1((1 + x)\,dx)$ convergence at fixed $c, h > 0$ gives, since $(1, 0)$ minimizes $R^{\mathrm{bc}}(Q_{t,c})$,
$$\int_0^1 \left(\int_0^\infty x F_{1, sc}(x)\,dx\right) ds \ge 0, \qquad \int_0^1 \left(\int_0^\infty V(x) F_{1 + sh, 0}(x)\,dx\right) ds \ge 0, \qquad \int_0^1 \left(\int_0^\infty V(x) F_{1 - sh, 0}(x)\,dx\right) ds \le 0.$$
Letting $c \to 0^+$ and $h \to 0^+$ via continuity in $L^1((1 + V(x))\,dx)$ yields
$$\int_0^\infty x F(x)\,dx \ge 0 \qquad \text{and} \qquad \int_0^\infty V(x) F(x)\,dx = 0,$$
where $F = F_{1, 0}$ satisfies $\int_0^\infty F(x)\,dx = 1/\lambda_2 - 1/\lambda_1 < 0$. Passing the Riccati flux comparison of Lemma \ref{lem:angle} to $(0, \infty)$ via local $C^1$ convergence $u_{i,L} \to u_i$ shows that $u_2/u_1$ is strictly decreasing on $(0, \infty)$: on $(0, z_0)$, the left-boundary integrating factor argument gives $z_2 < z_1$; on $(z_0, \infty)$, $z_{2,L}(x) > z_{1,L}(x)$ passes to $z_2(x) \ge z_1(x)$, and strictness $z_2(x) > z_1(x)$ holds because $w(x_0) = z_2(x_0) - z_1(x_0) = 0$ at any $x_0 \in (z_0, \infty)$ would give $w'(x_0) = -(\lambda_2 - \lambda_1) < 0$, forcing $w(x) < 0$ immediately to the right of $x_0$ and contradicting $z_2 \ge z_1$. Hence $|u_2|/u_1$ is strictly increasing on $(z_0, \infty)$ as well.

Therefore $F$ has the $+, -, +$ sign pattern on $(0, \infty)$ with crossings $0 \le a < b < \infty$ (where $b < \infty$ by the same argument as Lemma \ref{lem:secant}(1) applied to $\int_0^\infty F < 0$ and $\int_0^\infty x F \ge 0$). Defining the secant $L_{\mathrm{sec}}(x) = s x + d$ through $(a, V(a))$ and $(b, V(b))$ gives $s \ge 0$, $d \le 0$, and $(V(x) - L_{\mathrm{sec}}(x))F(x) \ge 0$ everywhere on $[0, \infty)$ (again $(V(0) - L_{\mathrm{sec}}(0))F(0) = 0$ when $a = 0$). Since
$$0 = \int_0^\infty V(x) F(x)\,dx = \int_0^\infty \bigl(V(x) - s x - d\bigr) F(x)\,dx + s \int_0^\infty x F(x)\,dx + d \int_0^\infty F(x)\,dx,$$
every term on the right must vanish. Since $F$ vanishes in $(0, \infty)$ only at $\{a, b\}$, we obtain $V(x) = s x + d$ for all $x \in [0, \infty)$. Finally, $V(0) = 0$ gives $d = 0$, and $V(\infty) = \infty$ gives $s > 0$, so $V(x) = s x$. $\square$

*Proof of Theorem \ref{thm:main}.* Inequality (4) and equality rigidity follow directly from Lemma \ref{lem:rigidity}(1) and (3). At $p = 2$ and $V(x) = x$, the Airy equation $-u'' + (x - \lambda)u = 0$ with $u \in L^2(0, \infty)$ has unique decaying branch $u(x) = \mathrm{Ai}(x - \lambda)$ up to scaling, yielding $\lambda_{k,2}^{\mathrm{D}}(x) = |a_k|$ and $\lambda_{k,2}^{\mathrm{N}}(x) = |a'_k|$ and hence (5). $\square$

# Numerical checks and boundary examples {#sec.numerics}

Independent pure-Python numerical checks cross-check representative quantitative aspects of Theorem \ref{thm:main} and Lemmas \ref{lem:angle}-\ref{lem:secant} together with the truncation identity of Lemma \ref{lem:wall}: the 50-digit Airy constants at $p = 2$, the boundary identity (11) across $p \in \{1.5, 2.0, 2.5\}$ on $[0, 4]$, the $+, -, +$ crossing and secant alignment, convex test examples, and exploratory hypothesis-boundary examples. Using 60-digit precision arithmetic, the Airy roots and sharp $p = 2$ ratios evaluate to
$$|a_1| = 2.33810741045976703848\dots, \qquad |a_2| = 4.08794944413097061663\dots, \qquad \frac{|a_2|}{|a_1|} = 1.74840104686512817015\dots,$$
$$|a'_1| = 1.01879297164747108901\dots, \qquad |a'_2| = 3.24819758217983653787\dots, \qquad \frac{|a'_2|}{|a'_1|} = 3.18828032051225960672\dots$$
(each truncated to 20 decimal places).

Table 2 reports finite-domain half-line shooting approximations across $p \in \{1.5, 2.0, 2.5\}$ and both boundary conditions, including the exact $p = 2$ harmonic-oscillator values $\lambda_2/\lambda_1 = 7/3$ (Dirichlet) and $5$ (Neumann) for $V(x) = x^2$, the flat-shelf potential $(x - 1)_+$, single- and multi-knee piecewise linear potentials, and smooth superlinear potentials $\cosh x - 1$ and $e^x - 1$, alongside the boundary-hypothesis violation examples $V(x) = \sqrt{x}$ (concave numerical check on $[0, 12]$ providing numerical evidence below the linear benchmark) and $V(x) = 5 + x$ (positive offset, where strict violation follows analytically from $\lambda_{i,p}(V + c_0) = \lambda_{i,p}(V) + c_0$). Numerical entries in Table 2 are rounded finite-domain shooting approximations ($L \in [5, 12]$) computed directly from unrounded solver outputs, not certified continuum enclosures.

| Potential $V(x)$ | $p=1.5$ D | $p=1.5$ N | $p=2.0$ D | $p=2.0$ N | $p=2.5$ D | $p=2.5$ N |
|:---|---:|---:|---:|---:|---:|---:|
| $x$ | $1.614338$ | $2.470118$ | $1.748401$ | $3.188280$ | $1.853089$ | $3.939450$ |
| $x^2$ | $1.988287$ | $3.394121$ | $2.333333$ | $5.000000$ | $2.649734$ | $7.041020$ |
| $x^3$ | $2.221959$ | $3.945803$ | $2.759572$ | $6.227388$ | $3.312606$ | $9.466552$ |
| $(x - 1)_+$ | $1.970428$ | $3.706590$ | $2.244425$ | $5.675524$ | $2.479210$ | $8.466266$ |
| $V_{\mathrm{k}1}(x)$ | $1.951832$ | $3.543396$ | $2.194915$ | $5.213311$ | $2.387936$ | $7.364011$ |
| $V_{\mathrm{k}2}(x)$ | $1.890816$ | $3.157212$ | $2.154052$ | $4.483614$ | $2.371964$ | $6.083457$ |
| $\cosh x - 1$ | $2.114221$ | $3.616709$ | $2.592475$ | $5.518796$ | $3.082102$ | $8.053813$ |
| $e^x - 1$ | $1.936672$ | $3.097406$ | $2.316383$ | $4.464212$ | $2.695886$ | $6.124773$ |
| $\sqrt{x}^*$ | $1.344807$ | $1.801678$ | $1.391252$ | $2.085790$ | $1.424326$ | $2.341199$ |
| $(5 + x)^\dagger$ | $1.196168$ | $1.295462$ | $1.238460$ | $1.370407$ | $1.266612$ | $1.418721$ |

: Finite-domain half-line eigenvalue ratios $\lambda_{2,p}^{\mathrm{bc}}(V)/\lambda_{1,p}^{\mathrm{bc}}(V)$ across $p \in \{1.5, 2.0, 2.5\}$, where $V_{\mathrm{k}1}(x) = 0.2x + 2(x - 0.8)_+$ and $V_{\mathrm{k}2}(x) = 0.5x + (x - 0.6)_+ + (x - 1.5)_+$ are single-knee and multi-knee convex potentials. $^*$Concave numerical check on $[0, 12]$ (convexity dropped). $^\dagger$Positive offset ($V(0) > 0$; analytically violates bound).

These finite-domain computations confirm strict separation above the linear benchmark across smooth, piecewise-linear, and flat-shelf convex potentials, while illustrating the sensitivity to concavity and nonzero origin values.

# Concluding remarks {#sec.concluding}

Theorem \ref{thm:main} establishes that linear potentials $V(x) = cx$ ($c > 0$) are the unique global minimizers of the fundamental eigenvalue ratio $\lambda_{2,p}^{\mathrm{bc}}(V)/\lambda_{1,p}^{\mathrm{bc}}(V)$ on the half-line $(0, \infty)$ across the entire range $1 < p < \infty$ and for both Dirichlet and Neumann conditions at $x = 0$, among all nondecreasing convex potentials satisfying $V(0) = 0$ and $\lim_{x \to \infty} V(x) = \infty$. The structural assumptions on $V$ are reflected immediately in the sensitivity of the lower bound: an additive offset $V(x) + c_0$ ($c_0 > 0$) satisfies $\lambda_{i,p}^{\mathrm{bc}}(V + c_0) = \lambda_{i,p}^{\mathrm{bc}}(V) + c_0$ and therefore strictly lowers the eigenvalue ratio $\lambda_{2,p}^{\mathrm{bc}}(V + c_0)/\lambda_{1,p}^{\mathrm{bc}}(V + c_0) < \lambda_{2,p}^{\mathrm{bc}}(V)/\lambda_{1,p}^{\mathrm{bc}}(V)$, while the finite-domain numerical checks in Section \ref{sec.numerics} provide evidence that concave potentials such as $\sqrt{x}$ and $\ln(1 + x)$ can fall below the linear benchmark.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/half-line-plaplacian-convex-ratio-lower-bound (DOI: 10.5281/zenodo.25822366). Running `make check`, `make figures`, `make pdf`, and `make lean` reproduces the numerical checks, figures, PDFs, and Lean 4 builds.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mark S. Ashbaugh and Rafael D. Benguria, whose comparison framework for Schrödinger eigenvalue ratios and gaps [AB89a; AB89b], together with Richard Lavine's convex-potential secant and linear-endpoint identity [Lav94], informs the finite-interval truncation argument used in this work.

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI), Grok (xAI) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, figures, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AB89a]** M. S. Ashbaugh, R. D. Benguria, *Optimal bounds for ratios of eigenvalues of one-dimensional Schrödinger operators with Dirichlet boundary conditions and positive potentials*, Comm. Math. Phys. **124** (1989), 403-415, doi:10.1007/BF01219657.
- **[AB89b]** M. S. Ashbaugh, R. D. Benguria, *Optimal lower bound for the gap between the first two eigenvalues of one-dimensional Schrödinger operators with symmetric single-well potentials*, Proc. Amer. Math. Soc. **105** (1989), 419-424, doi:10.1090/S0002-9939-1989-0942630-X.
- **[ACH21]** B. Andrews, J. Clutterbuck, D. Hauer, *The fundamental gap for a one-dimensional Schrödinger operator with Robin boundary conditions*, Proc. Amer. Math. Soc. **149** (2021), 1481-1493, doi:10.1090/proc/15140.
- **[BL06]** R. D. Benguria, H. Linde, *A second eigenvalue bound for the Dirichlet Schrödinger operator*, Comm. Math. Phys. **267** (2006), 741-755, arXiv:math-ph/0511032.
- **[CH11]** D.-Y. Chen, M.-J. Huang, *Dirichlet operators with convex potentials on the half-line*, Acta Math. Hungar. **130** (2011), 195-201, doi:10.1007/s10474-010-0009-7.
- **[CH26]** R. Chen, D. Hauer, *Fundamental Gaps for the Dirichlet p-Laplacian on Convex Domains*, preprint, 2026, arXiv:2608.13443.
- **[HK06]** M. Horváth, M. Kiss, *A bound for ratios of eigenvalues of Schrödinger operators with single-well potentials*, Proc. Amer. Math. Soc. **134** (2006), 1425-1434, doi:10.1090/S0002-9939-05-08100-1.
- **[Hua99]** M.-J. Huang, *On the eigenvalue ratio for vibrating strings*, Proc. Amer. Math. Soc. **127** (1999), 1805-1813, doi:10.1090/S0002-9939-99-05015-7.
- **[Lav94]** R. Lavine, *The eigenvalue gap for one-dimensional convex potentials*, Proc. Amer. Math. Soc. **121** (1994), 815-821, doi:10.2307/2160281.
- **[Per26]** M. Perreault, *Sharp Conical Lower Bounds and Large-p Asymptotics for the Fundamental Eigenvalue Ratio of One-Dimensional p-Laplacian Confining Convex Wells*, version 1.0, 2026, doi:10.5281/zenodo.25774980.
