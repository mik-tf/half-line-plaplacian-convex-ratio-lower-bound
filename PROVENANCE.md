# Provenance

Author model family: Gemini (Google)
Referee model family: ChatGPT (OpenAI), Grok (xAI)
Priority auditor model family: ChatGPT (OpenAI)

## Commit log

| Date (UTC) | Commit | Milestone |
|---|---|---|
| 2026-12-30 | Milestone 1+2 | Lean 4 core proofs (`lean/Challenge.lean`, `lean/HalfLinePLaplacian/Core.lean`), pure-Python verification suite (`code/`), figures (`figures/`), manuscript (`paper.md`), and companion introduction (`intro/intro.md`), version 1.0. |

## Authorship

- Idea and mathematical direction: Michaël Perreault.
- AI assistance: disclosed in the paper's `Use of AI` section using canonical product-family names (`Gemini (Google)`, `ChatGPT (OpenAI)`, `Grok (xAI)`, `Qwen (Alibaba)`), checked by independent cross-family referees.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Variational genus-2 minimax and five-step odd-evaluation nodal equivalence (Section 1.1 & Lemma 1, passed to $(0,\infty)$ in Lemma 5) | cited / new adaptation | Ljusternik-Schnirelmann genus, Sobolev embedding $W^{1,p} \hookrightarrow C$, and odd-evaluation split outside Mathlib | ChatGPT (OpenAI) |
| Lemma 1 (Regular $p$-angle flow, directional variation, and Riccati lobe comparison on $[0, L]$) | new | Analytic ODE/Gronwall regularity, $p$-sine calculus, and boundary integrating-factor asymptotics outside Mathlib | ChatGPT (OpenAI) |
| Lemma 2 application (linking spectral eigenfunctions $(u_1, u_2)$ and nodal $F$ on $[0, L]$ to Lean theorems) | new | Only the conditional algebraic/integral statements (`right_flank_required`, `secant_strict`) are proved in Lean 4; spectral $F$ satisfaction relies on Lemma 1 analytic prose | ChatGPT (OpenAI) |
| Lemma 3 (Dirichlet-truncation Pohozaev boundary identity (11) and linear slope monotonicity; adapts $p=2$ Lavine 1994 eq. (3.6) to all $p$ ratios) | new | Weak $W^{1,\infty}$ Pohozaev differentiation and ODE limit at $x = L$ outside Mathlib (`wall_contradiction` sign contradiction proved conditionally in Lean 4) | ChatGPT (OpenAI) |
| Lemma 4 (Finite-interval strip minimization on $[0, L]$) | new | Eigenvalue continuity in $(t, c)$ and minimax asymptotic compactness | ChatGPT (OpenAI) |
| Lemma 5 (Odd-continuous cutoff, local $C^1$/flux compactness, IVP uniqueness, $L^1((1+V)\,dx)$ parameter differentiation, $L^p$ uniform-convexity rigidity, and Airy branch selection at $p = 2$) | new | Sobolev compact embeddings, Clarkson/uniform convexity, weighted $L^1$ power-difference convergence, and Airy ODE asymptotics outside Mathlib | ChatGPT (OpenAI) |

## Cross-Family Adversarial Priority Audit

Priority auditor model family: ChatGPT (OpenAI)
- Scope: Checked proof bodies and intermediate estimates of adjacent literature across open-access full texts (`arXiv:2608.13443v3`, `arXiv:2002.06900v1`, `doi:10.5281/zenodo.25774980` public GitHub source, plus Ashbaugh-Benguria 1989, Lavine 1994, Huang 1999, Horváth-Kiss 2006, Benguria-Linde 2006, and Choi `doi:10.5281/zenodo.25588340` record).
- Direct proof-level antecedents acknowledged: Lavine (1994, Lemmas 3.2-3.3, eqs. (3.3) and (3.6)) introduced the convex secant crossing decomposition and finite-interval linear-potential Pohozaev endpoint identity for $p = 2$ gaps; Huang (1999, Lemma 4.2) used an endpoint multiplier identity and secant comparison for string eigenvalue ratios; Chen and Hauer (2026, `arXiv:2608.13443v3`, eq. (2.1)) adapted the Andrews-Clutterbuck-Hauer (2021, `arXiv:2002.06900v1` Theorem 1.2) nonlinear all-$p$ one-dimensional affine-potential comparison principle to bounded-interval fundamental gaps (while showing $G_{p,N} = 0$ for $1 < p < 2$ in higher dimensions). The contribution of this paper is adapting the Dirichlet-right Pohozaev barrier and secant argument to dimensionless half-line ratios $\lambda_{2,p}/\lambda_{1,p}$ across all $1 < p < \infty$ and both Dirichlet and Neumann left boundaries under $V(0) = 0$, together with half-line equality rigidity via $L^p$ uniform convexity.
- Remaining scope limits explicitly recorded: OpenAlex automated and direct API queries returned HTTP 429 rate limits, and the Springer full text behind `doi:10.1007/s10474-010-0009-7` was paywalled so bibliographic metadata and abstract were inspected. No prior work establishing the claimed half-line eigenvalue ratio lower bound or linear rigidity was found.

## Not done

- No human referee has examined the proof.
- The Lean 4 project (`lean/HalfLinePLaplacian/Core.lean`, matched by `lean/Challenge.lean`) proves only the three conditional finite-interval algebraic/integral truncation pillars (`right_flank_required`, `secant_strict`, `wall_contradiction`); `lean/Challenge.lean` intentionally uses 3 `sorry` stubs while `Core.lean` has 0 `sorry`s, and the ODE angle flow, genus-2 nodal equivalence, Riccati comparison, and half-line passage remain analytic prose in `paper.md`.
- The pure-Python checks in `code/` test finite-domain approximations, identities, convex potentials, and hypothesis boundaries and do not constitute certified numerical or formal proofs.
