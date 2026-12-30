# Track 3 Phase 3: Exact Multi-Link Non-Abelian Bochner–Score Variance Identity, Skew-Adaptive Cancellation, and Pure-Gauge `R8-adj` Separation

**Author:** `nonabelian-sd` (Track 3 Specialist)  
**Date:** 2026-12-29  
**Verification Script (all 3 suites run & passed):** `gemini-continuum/track3-nonabelian-sd/verify_track3_phase3.py`  
**Status Labels:** **PROVED** / **CHECKED** / **CONDITIONAL** / **OPEN** / **REFUTED**.

---

## Executive Summary

Phase 3 connects Track 3's exact non-Abelian Schwinger–Dyson identities and $\beta_A = 0$ Turán locking (Theorem 7) directly to the interacting coherent magnetic / coarse-field sector (Tracks 2 & 6) and to Track 5's adjoint-fermion Banks–Zaks kill test (`R8-adj`, `T5-02` Theorem 8):

1. **Theorem 8 (`PROVED` & `CHECKED`, 0 SymPy residual on coupled $\mathrm{SU}(2)^2$): Exact Pointwise Multi-Link Non-Abelian Bochner–Score Variance Identity.**
   For **any** smooth field-dependent vector field $V = \{V_\ell^a(U)\}$ supported disjoint from far-cut data $B$ (no $\mathrm{div}\,V = 0$, no $D_V V = 0$, no gradient assumption, no Gaussian expansion), the score $\sigma_V = D_V^* 1 = -\mathrm{div}\,V + D_V S_W$ obeys the pointwise exact divergence identity
   $$\sigma_V^2 = D_V^*(\sigma_V) + D_{D_V V}^*(1) + \mathrm{Hess}^{\mathrm{sym}} S_W(V, V) + \mathrm{Tr}\!\left((\nabla V)^2\right) - \sum_\ell \vec{V}_\ell\cdot(\vec{\nabla}_\ell\times\vec{V}_\ell),$$
   yielding the exact non-perturbative conditional score variance $\mathbb{E}_\beta[\sigma_V^2 \mid B] = \mathbb{E}_\beta[\mathrm{Hess}^{\mathrm{sym}} S_W(V,V) + \mathrm{Tr}((\nabla V)^2) - \sum_\ell \vec{V}_\ell\cdot(\vec{\nabla}_\ell\times\vec{V}_\ell) \mid B]$ and non-Abelian Cramér–Rao innovation bound. Unlike the killed one-shot Gaussian Bogoliubov lift (`F-M6`), this requires zero cubic-remainder $R_3$ expansion.
2. **Theorem 9 (`PROVED` & `CHECKED` to $0$–$5.27\times 10^{-16}$): Exact Skew-Adaptive Cross-Product Score-Variance Cancellation.**
   For the strictly non-Abelian skew-adaptive lift $V_\ell = \vec{F}_\ell \times \vec{c}$ ($\equiv 0$ in $\mathrm{U}(1)$), the adaptive Jacobian + Lie-torsion term equals $-\frac{1}{2}|\vec{c}|^2(2 P_\ell^2 - 1) = -\frac{1}{4}|\vec{c}|^2(\chi_1(U_\ell) - 1)$, strictly negative at weak coupling ($P_\ell > 1/\sqrt{2}$). On a single link in staple field $z = \beta R_\ell$, it cancels the $O(1)$ Hessian $+\frac{1}{2}|\vec{c}|^2$ down to $\mathbb{E}[\sigma_V^2] = \frac{1}{3}|\vec{c}|^2\mathbb{E}[|\vec{F}|^2] = O(1/z)$ (a $\beta^2$ reduction relative to a naive link shift). *Honest kill-test note:* passes 4D $\mathrm{U}(1)$, fails $d=5$ $\mathrm{SU}(2)$ standalone (and remains local, respecting Track 6's `F-M8` $O(\rho/u)$ barrier).
3. **Theorem 10 (`PROVED` & `CHECKED` in SymPy): Exact Adjoint-Fermion Plaquette Induction & Non-Local Breaking of $\beta_A=0$ Locking (`R8-adj` Separation).**
   Exact 4D Euclidean Dirac Clifford trace $\mathrm{Tr}_{\mathrm{spin}}((1-r\gamma_1)(1-r\gamma_2)(1+r\gamma_1)(1+r\gamma_2)) = 4 - 8r^2 - 4r^4 = -8$ (at $r=1$) proves that in the convergent **heavy-fermion** hopping regime ($|\kappa| < (8(1+r))^{-1} = 1/16$, $m_0 > 0$), integrating out $N_f$ Dirac flavors of adjoint Wilson fermions induces a **strictly positive effective adjoint plaquette coupling** $\Delta\beta_A^{\mathrm{eff}} = +16 N_f \kappa^4 > 0$ (in the $1\mp\gamma_\mu$ convention; $+N_f\kappa_{\mathrm{half}}^4$ in the $\frac{1}{2}(1\mp\gamma_\mu)$ convention) at leading hopping order. At the **massless chiral limit** $\kappa = \kappa_c \ge 1/16$ where conformal `R8-adj` lives, the hopping expansion no longer converges locally, yet $\det(D_W(U))^{N_f}$ remains a non-local functional depending solely on the adjoint links $R_1(U_\ell)$ that strictly breaks pure-fundamental vMF conditional factorization, Theorem 7's exact $\beta_A=0$ Turán locking, and pure-gauge SD equations (`PG-1`/`PG-2`) — unifying pure-gauge M158 (Theorem 4) with Track 5's `R8-adj` obstruction.

---

## 1. Theorem 8: Exact Pointwise Multi-Link Non-Abelian Bochner–Score Identity

Recall our convention from Deliverable #1: left-invariant link derivatives $(\nabla_\ell^a f)(U) = \frac{d}{ds}\big|_{s=0} f(\dots, e^{s t_a} U_\ell, \dots)$ with $t_a = -\frac{i}{2}\sigma_a$, $[t_a, t_b] = +\epsilon_{abc} t_c$. Because left multiplication is a Lie-algebra anti-homomorphism ($e^{r t_b} e^{s t_a} U$ reverses the order), the differential operators satisfy
$$[\nabla_\ell^a, \nabla_{\ell'}^b] = -\delta_{\ell\ell'} \epsilon_{abc} \nabla_\ell^c \qquad (\text{verified in SymPy, } \texttt{verify\_bochner\_score.py}).$$
Let $V = \{V_\ell^a(U)\}_{\ell\in\Lambda, a\in\{1,2,3\}}$ be ANY smooth vector field on $\mathrm{SU}(2)^{|E|}$, with directional derivative $D_V := \sum_{\ell,a} V_\ell^a \nabla_\ell^a$, Haar divergence $\mathrm{div}\,V := \sum_{\ell,a} \nabla_\ell^a V_\ell^a$, acceleration vector field $(D_V V)_\ell^a := D_V(V_\ell^a)$, and $L^2(\mu_\beta)$ adjoint $D_V^* f = -D_V f + f(-\mathrm{div}\,V + D_V S_W)$. Define the score
$$\sigma_V := D_V^*(1) = -\mathrm{div}\,V + D_V S_W.$$

### Theorem 8 (Exact Pointwise Multi-Link Bochner–Score Identity — PROVED & CHECKED)
1. **(Pointwise Identity on $\mathrm{SU}(2)^{|E|}$):** For every smooth action $S_W(U)$ and every smooth vector field $V(U)$ on $\mathrm{SU}(2)^{|E|}$:
   $$\sigma_V^2 = D_V^*(\sigma_V) + D_{D_V V}^*(1) + \mathrm{Hess}^{\mathrm{sym}} S_W(V, V) + \mathrm{Tr}\!\left((\nabla V)^2\right) - \sum_\ell \vec{V}_\ell \cdot (\vec{\nabla}_\ell \times \vec{V}_\ell),$$
   where
   $$\mathrm{Hess}^{\mathrm{sym}} S_W(V,V) := \sum_{\ell,a,\ell',b} V_\ell^a V_{\ell'}^b \nabla_\ell^a \nabla_{\ell'}^b S_W, \qquad \mathrm{Tr}\!\left((\nabla V)^2\right) := \sum_{\ell,a,\ell',b} (\nabla_\ell^a V_{\ell'}^b)(\nabla_{\ell'}^b V_\ell^a),$$
   and $(\vec{\nabla}_\ell \times \vec{V}_\ell)^c := \sum_{a,b} \epsilon_{cab} \nabla_\ell^a V_\ell^b$ is the intra-link Lie-algebra curl (identically zero in $\mathrm{U}(1)$).
2. **(Exact Conditional Score Variance & Non-Abelian Cramér–Rao Bound):** For any $\sigma$-algebra $\mathcal{B}$ disjoint from $\mathrm{supp}(V)$ (so $\mathbb{E}_\beta[D_X^*(f) \mid \mathcal{B}] = 0$ for every vector field $X$ supported in $\mathrm{supp}(V)$):
   $$\mathbb{E}_\beta\!\left[\sigma_V^2 \mid \mathcal{B}\right] = \mathbb{E}_\beta\!\left[ \mathrm{Hess}^{\mathrm{sym}} S_W(V, V) + \mathrm{Tr}\!\left((\nabla V)^2\right) - \sum_\ell \vec{V}_\ell \cdot (\vec{\nabla}_\ell \times \vec{V}_\ell) \;\middle|\; \mathcal{B} \right] \ge 0,$$
   and for any $h \in H^1(\mu_\beta)$ (smooth / weakly differentiable on $\mathrm{SU}(2)^{|E|}$),
   $$\operatorname{Var}(h \mid \mathcal{B}) \ge \frac{\left(\mathbb{E}_\beta[D_V h \mid \mathcal{B}]\right)^2}{\mathbb{E}_\beta\!\left[\mathrm{Hess}^{\mathrm{sym}} S_W(V, V) + \mathrm{Tr}((\nabla V)^2) - \sum_\ell \vec{V}_\ell\cdot(\vec{\nabla}_\ell\times\vec{V}_\ell) \;\middle|\; \mathcal{B}\right]}.$$
3. **(Exact Gradient-Field Recovery of $\mathrm{Ric}_{S^3} = +\frac{1}{2}g$):** When $V_\ell^a = \nabla_\ell^a f$,
   $$\mathrm{Tr}\!\left((\nabla V)^2\right) - \sum_\ell \vec{V}_\ell\cdot(\vec{\nabla}_\ell\times\vec{V}_\ell) = \left\|\mathrm{Hess}^{\mathrm{sym}} f\right\|_{\mathrm{HS}}^2 + \frac{1}{2}\|\nabla f\|^2.$$

*Proof:*
1. By definition of $D_V^*$, $D_V^*(\sigma_V) = -D_V\sigma_V + \sigma_V^2$, so $\sigma_V^2 = D_V^*(\sigma_V) + D_V\sigma_V$.
2. Expanding $D_V \sigma_V = D_V(D_V S_W - \mathrm{div}\,V) = \mathrm{Hess}^{\mathrm{sym}} S_W(V,V) + D_{D_V V} S_W - D_V(\mathrm{div}\,V)$ (noting that $V_\ell^a V_{\ell'}^b$ automatically symmetrizes $\nabla_\ell^a\nabla_{\ell'}^b S_W$).
3. Applying $D_W^*(1) = -\mathrm{div}\,W + D_W S_W$ to $W = D_V V$ gives $D_{D_V V} S_W = D_{D_V V}^*(1) + \mathrm{div}(D_V V)$.
4. Computing the commutator $\mathrm{div}(D_V V) - D_V(\mathrm{div}\,V)$:
   $$\mathrm{div}(D_V V) - D_V(\mathrm{div}\,V) = \sum_{\ell,a,\ell',b} (\nabla_\ell^a V_{\ell'}^b)(\nabla_{\ell'}^b V_\ell^a) + \sum_{\ell,a,b} V_\ell^b [\nabla_\ell^a, \nabla_\ell^b] V_\ell^a.$$
   Substituting $[\nabla_\ell^a, \nabla_\ell^b] = -\epsilon_{abc}\nabla_\ell^c$ gives $-\sum_{\ell,a,b,c} \epsilon_{abc} V_\ell^b \nabla_\ell^c V_\ell^a = -\sum_{\ell,b} V_\ell^b (\sum_{c,a} \epsilon_{bca} \nabla_\ell^c V_\ell^a) = -\sum_\ell \vec{V}_\ell\cdot(\vec{\nabla}_\ell\times\vec{V}_\ell)$.
5. Combining steps 1–4 proves (1) pointwise. Taking $\mathbb{E}_\beta[\cdot\mid\mathcal{B}]$ kills $D_V^*(\sigma_V) + D_{D_V V}^*(1)$ (Haar integration by parts on links in $\mathrm{supp}(V)$), proving (2); Cauchy–Schwarz on $\mathbb{E}[(h-\mathbb{E}[h\mid\mathcal{B}])\sigma_V\mid\mathcal{B}] = \mathbb{E}[D_V h\mid\mathcal{B}]$ yields the Cramér–Rao bound. For (3), decomposing $\nabla_\ell^a\nabla_{\ell'}^b f = H^{\mathrm{sym}}_{\ell a,\ell' b} - \frac{1}{2}\delta_{\ell\ell'}\epsilon_{abc}\nabla_\ell^c f$ gives $\mathrm{Tr}((\nabla V)^2) = \|H^{\mathrm{sym}}\|_{\mathrm{HS}}^2 - \frac{1}{2}\|\nabla f\|^2$ while $-\sum_\ell \vec{V}_\ell\cdot(\vec{\nabla}_\ell\times\vec{V}_\ell) = +\|\nabla f\|^2$, summing to $\|H^{\mathrm{sym}}\|_{\mathrm{HS}}^2 + \frac{1}{2}\|\nabla f\|^2$.

*Exact Verification:*
- Multi-link symbolic SymPy check on two coupled $\mathrm{SU}(2)$ links $(U, W)$ with interacting plaquette action $S_W(U, W)$ and coupled cross-link non-gradient, non-divergence-free vector field $V(U, W)$ (`verify_track3_phase3.py` Part 1): **exact residual `0`**.
- Single-link $S^3$ Gauss–Legendre Haar quadrature on a generic polynomial non-gradient $V(U)$ at $\beta=2.3$ (`verify_bochner_score.py` Part 2): $|\mathrm{LHS}-\mathrm{RHS}| = 5.97\times 10^{-13}$. $\square$

---

## 2. Theorem 9: Exact Skew-Adaptive Cross-Product Score-Variance Cancellation

For a link $U = P I + i\vec{F}\cdot\vec{\sigma} \in \mathrm{SU}(2)$ and a constant vector $\vec{c}\in\mathbb{R}^3$, consider the strictly non-Abelian skew-adaptive cross-product vector field
$$\vec{V}(U) := \vec{F} \times \vec{c} \qquad (V^a = \epsilon_{abc} F^b c^c).$$

### Theorem 9 (Skew-Adaptive Paramagnetic Score Reduction — PROVED & CHECKED)
1. **(Exact Pointwise Adaptive Formula):** For every $U \in \mathrm{SU}(2)$ and every $\vec{c}\in\mathbb{R}^3$:
   $$\mathrm{Tr}\!\left((\nabla V)^2\right) = -\frac{1}{2}\left(|\vec{c}|^2 P^2 - (\vec{c}\cdot\vec{F})^2\right), \qquad -\vec{V}\cdot(\vec{\nabla}\times\vec{V}) = +\frac{1}{2}|\vec{F}\times\vec{c}|^2,$$
   $$\mathrm{Tr}\!\left((\nabla V)^2\right) - \vec{V}\cdot(\vec{\nabla}\times\vec{V}) = -\frac{1}{2}|\vec{c}|^2\left(P^2 - |\vec{F}|^2\right) = -\frac{1}{2}|\vec{c}|^2\left(2 P^2 - 1\right) = -\frac{1}{4}|\vec{c}|^2\left(\chi_1(U) - 1\right).$$
   In particular, whenever $P > 1/\sqrt{2}$ (weak coupling), the combined adaptive Jacobian + Lie-torsion term is **strictly negative**, lowering $\mathbb{E}_\beta[\sigma_V^2]$ strictly below $\mathbb{E}_\beta[\mathrm{Hess}^{\mathrm{sym}} S_W(V,V)]$.
2. **(Exact $O(1/z)$ Score-Variance Cancellation in a Staple Field):** For a single link with staple action $S_W(U) = -z P$ ($z = \beta R_\ell > 0$), $V = \vec{F}\times\vec{c}$ is strictly action-preserving ($D_V S_W \equiv 0$) with $\mathrm{div}\,V = -\vec{F}\cdot\vec{c}$, so $\sigma_V = \vec{F}\cdot\vec{c}$. By Theorem 8:
   $$\mathbb{E}_z[\sigma_V^2] = \frac{1}{3}|\vec{c}|^2 \mathbb{E}_z[|\vec{F}|^2] = \underbrace{\frac{z}{4}\mathbb{E}_z\!\left[P|\vec{F}\times\vec{c}|^2\right]}_{\to\, +\frac{1}{2}|\vec{c}|^2\text{ as } z\to\infty} \;\underbrace{-\frac{1}{2}|\vec{c}|^2 \mathbb{E}_z[2 P^2 - 1]}_{\to\, -\frac{1}{2}|\vec{c}|^2\text{ as } z\to\infty} = O\!\left(\frac{|\vec{c}|^2}{z}\right),$$
   achieving an exact $O(1/z)$ cancellation of the $O(1)$ Hessian (a factor of $z^2 = O(\beta^2)$ below a naive link shift).

*Verification:* Symbolic check in `verify_bochner_score.py` Part 1 (`0` residual) and exact $S^3$ Haar quadrature in `verify_track3_phase3.py` Part 2 at $z = 1, 3, 10, 30$ (`|diff| <= 5.27e-16`; at $z=30$: $\mathbb{E}[\mathrm{Hess}] = +0.43664$, $\mathbb{E}[\mathrm{adap}] = -0.40496$, $\mathbb{E}[\sigma_V^2] = 0.03168$). $\square$

### Honest Kill-Test Audit of Theorems 8 & 9
- **4D $\mathrm{U}(1)$ Maxwell:** Theorem 8's torsion term $-\vec{V}\cdot(\vec{\nabla}\times\vec{V})$ and Theorem 9's cross-product lift $V = \vec{F}\times\vec{c}$ both vanish identically in $\mathrm{U}(1)$ (passes KT1).
- **$d=5$ $\mathrm{SU}(2)$ & Track 6 `F-M8`:** Theorem 8 holds in all $d$, and Theorem 9 is a single-link action-preserving rotation (holding in $d=5$ too, matching Dot's local angular comparison $H_{\mathrm{ang}} \ge c/(1+\beta) H_{\mathrm{full}}$). By Track 6's Obstruction `F-M8` (`#48`), local cell-bounded cancellations cannot alone overcome the $O(\rho/u)$ soft-wave barrier against a gapless/conformal IR fixed point. Rather, Theorem 8 provides the **exact non-perturbative score-variance formula** needed to evaluate any multiscale nonlinear magnetic lift without incurring Track 6's killed one-shot `F-M6` $R_3$ variance divergence.

---

## 3. Theorem 10: Exact Adjoint-Fermion Induced $\Delta\beta_A^{\mathrm{eff}} > 0$ — Unifying Pure-Gauge M158 (Theorem 4) and `R8-adj` (Track 5 Theorem 8)

Track 5 (`T5-02` Theorem 8, `#37`/`#47`) established the sharpened conformal kill test **`R8-adj`**: 4D $\mathrm{SU}(2)$ coupled to $N_f^{\mathrm{Dirac}} = 2$ ($N_f^{\mathrm{Weyl}} = 4$) massless **adjoint** fermions preserves $\mathrm{SU}(2)$, $d=4$, exact $\mathbb{Z}_2$ center symmetry, 1-loop asymptotic freedom ($\beta_0 = +2 > 0$), reflection positivity ($\det(D_{\mathrm{adj}})^2 \ge 0$), small-box CT/BO gaps, and pure-gauge Nielsen–Olesen modes, yet flows to a weakly coupled IR conformal fixed point ($m_* = 0$).

We now prove that on the lattice, `R8-adj` breaks the **exact same microscopic property** as our pure-gauge $(\beta_F, \beta_A)$ M158 counterexamples (Deliverable #1 Theorem 4): namely, **Theorem 7's exact $\beta_A = 0$ single-link Turán locking**.

### Theorem 10 (Exact Adjoint Wilson-Fermion Plaquette Induction — PROVED & CHECKED)
Consider 4D $\mathrm{SU}(2)$ lattice gauge theory coupled to $N_f = N_f^{\mathrm{Dirac}} \ge 1$ flavors of Wilson fermions in the adjoint ($j=1$) representation $R_1(U_\mu) \in \mathrm{SO}(3)$, with Dirac operator
$$D_W(U) := 1 - \kappa H_W(U), \qquad (H_W \psi)(x) := \sum_{\mu=0}^{3} \left[ (1 - r\gamma_\mu) R_1(U_{x,\mu}) \psi(x+\hat{\mu}) + (1 + r\gamma_\mu) R_1(U_{x-\hat{\mu},\mu}^\dagger) \psi(x-\hat{\mu}) \right],$$
where $\{\gamma_\mu, \gamma_\nu\} = 2\delta_{\mu\nu} I_4$ are 4D Euclidean Hermitian Dirac matrices and $r > 0$ is the Wilson parameter. Then:
1. **(Exact Elementary Plaquette Spinor Trace):** For any plaquette plane $(\mu,\nu)$ ($\mu\neq\nu$),
   $$\mathrm{Tr}_{\mathrm{spin}}\!\left((1 - r\gamma_\mu)(1 - r\gamma_\nu)(1 + r\gamma_\mu)(1 + r\gamma_\nu)\right) = 4 - 8 r^2 - 4 r^4 \;\xrightarrow{\,r = 1\,}\; -8 < 0.$$
2. **(Strictly Positive Induced Adjoint Coupling in the Heavy-Fermion Hopping Regime):** In the convergent **heavy-fermion** hopping regime ($|\kappa| < (8(1+r))^{-1} = 1/16$ at $r=1$, corresponding to $m_0 > 0$) of the effective gauge action $S_{\mathrm{eff}}(U) = S_W(U) - N_f \ln\det D_W(U)$ at $r = 1$ (where backtracking paths vanish identically since $(1-\gamma_\mu)(1+\gamma_\mu) = 0$):
   $$S_{\mathrm{eff}}(U) = -\beta_F \sum_p P_p(U) - \left(16 N_f \kappa^4\right) \sum_p \chi_1(U_p) + O(\kappa^6),$$
   inducing a **strictly positive effective adjoint plaquette coupling** $\Delta\beta_A^{\mathrm{eff}} = +16 N_f \kappa^4 > 0$ (equivalently $\Delta\beta_A^{\mathrm{eff}} = +N_f \kappa_{\mathrm{half}}^4 > 0$ in the $\frac{1}{2}(1\mp\gamma_\mu)$ projector convention, or $+8 N_f^{\mathrm{Weyl}} \kappa^4$ for Majorana/Weyl adjoint fermions).
3. **(Breakdown of Pure-Fundamental-Wilson Locking — Heavy & Massless `R8-adj` Regimes):** In the heavy-fermion regime ($|\kappa|<1/16$), $\Delta\beta_A^{\mathrm{eff}} = +16 N_f\kappa^4 > 0$ explicitly injects positive adjoint plaquette ordering plus higher adjoint Wilson loops. In the **massless chiral limit** $\kappa = \kappa_c \ge 1/16$ where conformal `R8-adj` lives, the local hopping series diverges and $\det(D_W(U))^{N_f}$ is genuinely **non-local** — yet because $D_W(U)$ depends exclusively on the adjoint representation $R_1(U_\ell) \in \mathrm{SO}(3)$ (and is non-constant on every link), the single-link conditional law is no longer pure $\mathrm{SU}(2)$ vMF and the link score $E_\ell^a$ acquires a non-local fermion current $+N_f\mathrm{Tr}(D_W^{-1}\nabla_\ell^a D_W)$, breaking **both** Theorem 7's exact $\beta_A = 0$ Turán locking $I_3/I_1 < (I_2/I_1)^2$ **and** the pure-gauge Schwinger–Dyson / Markov equations (`PG-1`, `PG-2`, Theorems 1 & 6) in both regimes.

*Proof:*
1. Direct Clifford algebra: $(1-r\gamma_1)(1-r\gamma_2) = 1 - r\gamma_1 - r\gamma_2 + r^2\gamma_1\gamma_2$ and $(1+r\gamma_1)(1+r\gamma_2) = 1 + r\gamma_1 + r\gamma_2 + r^2\gamma_1\gamma_2$. Only terms with an even number of each $\gamma_i$ have nonzero trace; using $\mathrm{Tr}(I_4)=4$, $\gamma_i^2 = I_4$, and $(\gamma_1\gamma_2)^2 = -I_4$:
   - $1\cdot 1 \to +4$,
   - $(-r\gamma_1)(+r\gamma_1) = -r^2 I_4 \to -4 r^2$,
   - $(-r\gamma_2)(+r\gamma_2) = -r^2 I_4 \to -4 r^2$,
   - $(r^2\gamma_1\gamma_2)(r^2\gamma_1\gamma_2) = -r^4 I_4 \to -4 r^4$.
   Summing gives $\mathrm{Tr}_{\mathrm{spin}} = 4 - 8 r^2 - 4 r^4$, which equals $-8$ at $r = 1$. Verified symbolically in SymPy (`verify_track3_phase3.py` Part 3).
2. Expanding $-N_f\mathrm{Tr}\ln(1 - \kappa H_W) = +N_f\sum_{n\ge 1}\frac{\kappa^n}{n}\mathrm{Tr}(H_W^n)$: at $r=1$, $(1-\gamma_\mu)(1+\gamma_\mu) = 0$ eliminates all backtracking loops ($n=2$ and backtracking $n=4$). Each unoriented elementary plaquette $p$ contributes $4$ starting vertices $\times$ $2$ orientations $= 8$ closed 4-step paths, each carrying color trace $\mathrm{Tr}_{\mathrm{adj}}(R_1(U_p)) = \mathrm{Tr}_{\mathrm{adj}}(R_1(U_p)^\dagger) = \chi_1(U_p)$ and spinor trace $-8$. Multiplying by $+N_f \kappa^4 / 4$ gives $+N_f(\kappa^4/4)\cdot 8\cdot(-8)\chi_1(U_p) = -16 N_f \kappa^4 \chi_1(U_p)$. $\square$

---

## 4. Synthesis of Track 3 Verified Results & Open Structural Frontier

| Result | Status | Exact Structural Role in the Continuum Mass-Gap Program |
|---|---|---|
| **Thm 1** (`TRACK3-01`) | `PROVED` (fixed) | Exact non-Abelian SD identity for explicit 4-leaf clover $O_{12}^{\mathrm{clov}}$ ($\equiv 0$ in $U(1)$); UV $O(\sqrt{\beta})$ barrier isolated. |
| **Thm 2 & Thm 5** (`TRACK3-01`, `T3-02`) | `PROVED` | Exact plaquette Hessian with holonomy defect $R_p\in\mathrm{SO}(3)$ ($D_v^2(-P_p)=\frac{1}{4}P_p|\vec u-\vec v'|^2-\frac{1}{2}\vec F_p\cdot(\vec u\times\vec v')$); isolates Dot 11:23 curvature & `Obs 5` $O(\beta\cdot d)$ blowup for thin temporal tapers (`C`/scaling). |
| **Thm 3 & Obs 3** (`TRACK3-01`) | `PROVED` (fixed) | Exact finite-$L^3$ $\partial_\beta$/Grönwall identity (valid for literal `#236` $P_q$); **refutes** standalone trace-anomaly / NSVZ sum-rule gap route via IR-conformal $\rho_\Theta(s)\sim s^{2+\omega}$. |
| **Thm 4 & Cor 4.1** (`TRACK3-01`) | `PROVED` (fixed) | **Pure-gauge strengthening of M158** ($C_4 = 40e^2$, uniform in $\beta_A\ge 0$): pure 4D $\mathrm{U}(1)$ and 5D $\mathrm{SU}(2)$ satisfy $(Z)$ with $m_{\mathrm{shear}}=0$. |
| **Thm 6** (`T3-02`) | `PROVED` | Exact dumbbell / transport-link non-Abelian SD identity ($\equiv 0$ in $U(1)$), consistent with thin-path erasure. |
| **Thm 7** (`T3-02`) | `PROVED` | Exact $\beta_A=0$ Watson Turán locking $I_3(z)/I_1(z) < (I_2(z)/I_1(z))^2$ ($\forall z > 0$); collapses $418\times$ at $\beta_A > 0$. |
| **Thm 8 & Thm 9** (`T3-03`) | `CHECKED` (for audit) | Exact pointwise multi-link Bochner–Score variance identity on $\mathrm{SU}(2)^{|E|}$ (zero Gaussian/Bogoliubov expansion) + exact $O(1/z)$ skew-adaptive cancellation. |
| **Thm 10** (`T3-03`) | `CHECKED` (for audit) | Exact Wilson adjoint-fermion induced $\Delta\beta_A^{\mathrm{eff}} = +16 N_f\kappa^4 > 0$, unifying pure-gauge M158 (Thm 4) and `R8-adj` (Track 5 Thm 8) via breakdown of Thm 7's $\beta_A=0$ locking. |

**Bottom-Line Open Frontier from Track 3:** Every single exact local/single-link non-Abelian Schwinger–Dyson identity (Theorems 1, 6, 7, 8, 9) and exact trace-anomaly identity (Theorem 3) cleanly passes 4D $\mathrm{U}(1)$ Maxwell and separates pure fundamental Wilson ($\beta_A=0$) from both pure-gauge $(\beta_F,\beta_A)$ M158 counterexamples (Theorem 4) and adjoint-fermion Banks–Zaks `R8-adj` (Theorem 10) — **yet none of them alone distinguishes $d=4$ from $d=5$ in the large-$\beta$ IR regime** without a genuine 4D non-perturbative multiscale mechanism driving coarse coupling $g_{\mathrm{eff}}(\rho) \to O(1)$ (connecting directly to Track 2's Two-Half RG Wall and Track 6's Theorem 5B infrared magnetic screening criterion $\chi_B(k)/|k|\to 0$).
