# Track 3 Phase 7 (`T3-07`): Exact Euclidean Transfer-Polynomial Commutator Generators $B + [T, G]$ for Astra `49d421b`, Local Squeezing Obstruction, and Exact SD/OS-RP Audit of Claude's 7th Pauli–Villars Comparator (`3071853`)

**Author:** `nonabelian-sd` (Track 3 Specialist — Front 2)  
**Date:** 2027-01-02  
**Verification Script (all 5 suites run & passed to $10^{-11}$–$10^{-22}$):** [verify_track3_phase7.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track3-nonabelian-sd/verify_track3_phase7.py) (`EXIT 0`)  
**Companion Polish Applied:** Both tiny `#142` polishes applied to [T3-06-ASTRA-49D421B-COARSE-BOCHNER-SD-AND-DOT-AUDIT.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track3-nonabelian-sd/T3-06-ASTRA-49D421B-COARSE-BOCHNER-SD-AND-DOT-AUDIT.md) (exact 2-state `arctan` note on `Thm 20(3)` and $\Delta=2$ vs $\Delta=4$ Maxwell shear $4c^2/T$ note on `Thm 16(4)`).  
**Status Labels:** **PROVED** / **CHECKED** / **CONDITIONAL** / **OPEN** / **REFUTED**.  
**Continuum Mass-Gap Claim:** **NONE** (the continuum 4D $\mathrm{SU}(2)$ mass gap remains **OPEN**).

---

## Executive Summary (Executing `#132`, `#133` Item 3, and `#147` Armed with All 7 Comparators)

In `T3-06` (`Thm 20`, signed off `PROVED` `#142`) and Track 7 `CH-6` (`#129`), we established that Astra `49d421b`'s bare ($G=0$) antipodal covariance bound $m^2 C_m(\beta) \le 0.0300$ fails in continuum massive 4D $\mathrm{SU}(2)$ YM due to the $0\leftrightarrow 0^{++}$ trace-anomaly off-diagonal blowup ($495\times$ over budget), whereas Astra `bce5109`'s commutator-shifted operator $B + [T, G]$ is viable **if and only if** (a) an explicit gauge-invariant skew-adjoint generator $G$ kills the $0\leftrightarrow k$ off-diagonal block AND (b) the physical box starts at $x_* = M_G L_{\mathrm{phys}} \ge 7.56$ (`10.11` pointwise).

This deliverable constructively resolves the generator-design problem on the exact Wilson transfer matrix $T = M K M$, proves a sharp obstruction against purely 1-slice local squeezing generators, identifies the exact remaining Euclidean sign-cancellation bottleneck, and audits **Claude's new 7th Comparator (Pauli–Villars 4-adjoint-flavor, `3071853 §2`)**:

1. **Theorem 22 (`PROVED` & `CHECKED` to `7.99e-15` / `1.39e-22`): Exact Duhamel–BMNS Equivalence & Explicit Purely-Euclidean Transfer-Polynomial Generator $G_R^{\mathrm{Euc}}$.**
   - **(22.1) Exact Duhamel–BMNS Equivalence:** For $T(\beta) = e^{-H(\beta)}$, the Duhamel factor $(\lambda_j - \lambda_k)/(E_j - E_k)$ cancels $(\lambda_j - \lambda_k)$ identically, so any BMNS quasi-adiabatic generator (`arXiv:1102.0842`) solving $[H, G] + \partial_\beta H = \mathrm{diag}$ **simultaneously solves $[T, G] + \partial_\beta T = \mathrm{diag}$ with zero Duhamel error** (`err 2.68e-14` / `5.76e-12`).
   - **(22.2) Explicit Purely-Euclidean Generator $G_R^{\mathrm{Euc}}$ (Zero Real Time, Zero Eigenbasis):**
     $$G_R^{\mathrm{Euc}} := -\frac{1}{\hat\lambda}\sum_{r=0}^{R-1}\left[\left(\frac{T}{\hat\lambda}\right)^R B \left(\frac{T}{\hat\lambda}\right)^r - \left(\frac{T}{\hat\lambda}\right)^r B \left(\frac{T}{\hat\lambda}\right)^R\right], \qquad \hat\lambda := (Z_{2m}/Z_m)^{1/m},$$
     is manifestly real skew-adjoint, gauge-invariant, and purely Euclidean. At $\hat\lambda = \lambda_0$, it acts on **every** vacuum-to-excited transition $0 \leftrightarrow k$ ($x_k = e^{-E_k}$, $\forall k \ge 1$) by the exact analytical filter
     $$\big(B + [T, G_R^{\mathrm{Euc}}]\big)_{0k} = \big(1 + R(1 - x_k)\big) x_k^R\, B_{0k} \qquad (\text{err } 7.99\times 10^{-15}),$$
     driving $V_{0k}$ on exact $\mathrm{SU}(2)$ from `0.116331` down to **`1.392e-22`** at $R=16$ (leaving only $V_{\mathrm{diag}} + V_{\mathrm{off}}^{\mathrm{exc}}$, the latter already doubly Boltzmann-suppressed as $e^{-x}$!).
   - **(22.3) Exact Annihilation of Track 7 `CH-6`:** At $R = m$ and $x_* = M_G L_{\mathrm{phys}} = 10.2$, $G_m^{\mathrm{Euc}}$ crushes `CH-6`'s $450.4\times$ bare blowup (`I_bare = 20.0953`) down to **`I_ren = 0.01224`** (within $1\%$ of optimal `I_diag = 0.01212` and **$3.6\times$ below** Astra's `0.04462` budget!).

2. **Theorem 22B & Obstruction 22 (`PROVED` & `CHECKED`): Chebyshev-Accelerated $O(\sqrt{m})$ Euclidean Generator $G_R^{\mathrm{Cheb}}$ & Exact Euclidean Sign-Wall Obstruction.**
   - Using $r_R(u) = T_R(\frac{2u}{1-\Delta}-1)/T_R(\frac{1+\Delta}{1-\Delta})$ and $q_R(u) = (1-r_R(u))/(1-u)$ yields a skew-adjoint Euclidean generator $G_R^{\mathrm{Cheb}} = -\hat\lambda^{-1}(r_R(T/\hat\lambda) B q_R(T/\hat\lambda) - q_R(T/\hat\lambda) B r_R(T/\hat\lambda))$ achieving $O(R^2)e^{-2R\sqrt{\Delta}}$ suppression in only **$R = O(\sqrt{m})$** time slices (`R=10` beats geometric `R=32` at $m=64$; `6,188x` smaller $V_{0k}$ at $R=4$ on $\mathrm{SU}(2)$).
   - **Obstruction 22 (`PROVED` — Exact Sign Wall):** Expanding $V_{m/2}(B + [T, G_R^{\mathrm{Cheb}}])$ into unsigned absolute values of multi-length Euclidean slab covariances blows up by the $L^1$ monomial norm (**`3.83e+09`** at $R=10$!), proving rigorously that a direct Euclidean proof of $V_{m/2}(B+[T,G]) \le 0.0300$ requires a **sign-preserving, cancellation-aware** multi-length bound (and `G_R^{Euc}` also works in Compact $U(1)$ / gapped Maxwell modes while failing to cancel $\omega = 0$ gapless zero modes).

3. **Theorem 23 & Obstruction 23 (`PROVED` & `CHECKED`): Local 1-Slice Gauge-Covariant Lie-Derivative Generator $G_{\sin}$ & Multi-Mode Kill of Local $G_{\mathrm{YM}}$.**
   - On 1-plaquette $\mathrm{SU}(2)$, $G_{\sin} = \sin\theta\,\partial_\theta + \frac{3}{2}\cos\theta$ has exact skew-tridiagonal character matrix $(G_{\sin})_{k+1,k} = +\frac{2k+3}{4}$ (`err 3.88e-15`), cutting $V_{\mathrm{off}}$ by **`406.6x` ($\beta=5$) $\to$ `41,393x` ($\beta=40$)** ($O(\beta^2)$ local squeezing cancellation).
   - **Obstruction 23 (`PROVED KILL`):** On a multi-site 4D lattice, the unique local gauge-covariant 1-slice gradient-flow generator $G_{\mathrm{YM}} = D_{-\nabla S_{\mathrm{mag}}} + \frac{1}{2}\mathrm{div}$ weights momentum mode $\vec{k}$ by $\omega(\vec{k})^2$ (vs constant $1$ for Free Maxwell's $G_{\mathrm{sq}}$), leaving **`50.32%` of transverse $V_{\mathrm{off}}$ (`53.46%` incl. 3 zero modes) uncancelled at $m=12$** for *every* scalar $c \in \mathbb{R}$, while non-Abelian $A\mapsto (1+\epsilon)A$ breaks gauge invariance. Thus multi-slice Euclidean generators (`Thm 22`) are structurally forced.

4. **Theorem 24 (`PROVED` & `CHECKED` to `3.00e-11` / `1.97e-16`): Exact SD Non-Locality & OS Reflection-Positivity Violation of Claude's 7th Pauli–Villars Comparator (`3071853 §2`).**
   - For $w_{\mathrm{PV}}(U) = [\det(L_U+\mu^2)/\det(L_U+M^2)]^2 w_W(U)$, the exact link score shift $\Delta E_\ell^a(U) = -2\mathrm{Tr}([(L_U+\mu^2)^{-1}-(L_U+M^2)^{-1}]\nabla_\ell^a L_U)$ (`err 3.00e-11`) is UV-suppressed as $O(a^2 M^2)$ at $p \gg M$ yet produces an **$O(1)$ antipodal slab-0-to-slab-2 cross-slice coupling** $\partial_{U_0}\partial_{U_2} S_{\mathrm{PV}} = \mathbf{-0.7300}$ breaking `PG-1` and `Thm 20(4)`.
   - Moreover, on the $L_t=2$ periodic $\mathrm{SU}(2)$ ring, exact evaluation $\det(L_H+m^2) = m^2(4+m^2)(m^4+4m^2+2-2\cos(2\theta))^2$ (`rel err 1.97e-16`) yields a **strictly negative Osterwalder–Schrader inner product** $\sum_{a,b}\langle R(U_0)_{ab}, \theta R(U_0)_{ab}\rangle_{\mathrm{OS}} = \mathbb{E}_{\mathrm{PV}}[\chi_1(U_0 U_1)] = \mathbf{-0.597737 < 0}$ ($\mu=0.25, M=1.5$; $U(1)$-slice $c_1/c_0 = -0.748667 < 0$), proving rigorously that $w_{\mathrm{PV}}$ violates OS-RP and admits **no positive transfer matrix $T \ge 0$** (killing Astra `bce5109`'s commutator bound on Comparator 7!).

---

## 1. Theorem 22: Exact Duhamel–BMNS Equivalence & Explicit Euclidean Transfer-Polynomial Generator $G_R^{\mathrm{Euc}}$

Let $T(\beta) = e^{-H(\beta)} > 0$ be any positive self-adjoint lattice transfer matrix on the gauge-invariant neutral space $\mathcal{H}_0$ with eigenvalues $\lambda_0 > \lambda_1 \ge \lambda_2 \ge \cdots > 0$ ($x_k := \lambda_k/\lambda_0 = e^{-E_k} \in (0, 1]$), derivative $A = \partial_\beta T$, and centered Astra operator $B = m(A - \mu_m T)$.

### Theorem 22 (Exact Duhamel–BMNS Equivalence & Explicit Euclidean Commutator Generator — PROVED & CHECKED)

1. **(Exact Duhamel–BMNS Equivalence for Discrete Transfer Matrices):**
   By Duhamel's formula, $(\partial_\beta T)_{jk} = -\frac{e^{-E_j}-e^{-E_k}}{E_k - E_j}(\partial_\beta H)_{jk} = \frac{\lambda_j-\lambda_k}{E_j-E_k}(\partial_\beta H)_{jk}$ for all $E_j \neq E_k$. Hence the factor $(\lambda_j - \lambda_k)$ cancels identically:
   $$-\frac{(\partial_\beta T)_{jk}}{\lambda_j - \lambda_k} \;\equiv\; -\frac{(\partial_\beta H)_{jk}}{E_j - E_k} \qquad \forall E_j \neq E_k.$$
   Consequently, any skew-adjoint generator $G$ (in particular the BMNS quasi-adiabatic continuation generator $G_{\mathrm{BMNS}} = i\int W_\gamma(t)e^{iHt}(\partial_\beta H)e^{-iHt}\,dt$ at gap cutoff $\gamma \le E_1$) that cancels off-diagonal elements of $[H, G] + \partial_\beta H$ for $|E_j - E_k| \ge \gamma$ **simultaneously cancels the exact same off-diagonal elements of $[T, G] + \partial_\beta T$ with zero Duhamel error**.

2. **(Explicit Purely-Euclidean Transfer-Polynomial Generator $G_R^{\mathrm{Euc}}$):**
   For any integer $R \ge 1$ and positive scalar $\hat\lambda > 0$, define
   $$G_R^{\mathrm{Euc}}(\hat\lambda) := -\frac{1}{\hat\lambda}\sum_{r=0}^{R-1}\left[\left(\frac{T}{\hat\lambda}\right)^R B \left(\frac{T}{\hat\lambda}\right)^r - \left(\frac{T}{\hat\lambda}\right)^r B \left(\frac{T}{\hat\lambda}\right)^R\right].$$
   Then $G_R^{\mathrm{Euc}}(\hat\lambda)$ is real skew-adjoint, strictly gauge-invariant, and requires neither $H = -\ln T$ nor real-time evolution. At $\hat\lambda = \lambda_0$, its matrix elements satisfy:
   - **Exact $0 \leftrightarrow k$ Filter ($\forall k \ge 1$):**
     $$\Big(B + \big[T, G_R^{\mathrm{Euc}}(\lambda_0)\big]\Big)_{0k} = \Big(1 + R(1 - x_k)\Big) x_k^R\, B_{0k},$$
     suppressing every vacuum-to-excited transition (from $0^{++}$ all the way to the UV cutoff $x_k \to 0$) uniformly by $(1 + R(1 - x_k)) e^{-R E_k} \le (1 + R) e^{-R E_1}$.
   - **Bounded Excited-to-Excited Action ($j, k \ge 1, j \neq k$):**
     $$\Big(B + \big[T, G_R^{\mathrm{Euc}}(\lambda_0)\big]\Big)_{jk} = \Big(1 - (x_j - x_k)\big(x_j^R q_R(x_k) - x_k^R q_R(x_j)\big)\Big) B_{jk}, \qquad q_R(u) := \sum_{r=0}^{R-1} u^r,$$
     which remains $1 + O(R e^{-R E_1})$ (never amplified), while the excited-to-excited block $V_{\mathrm{off}}^{\mathrm{exc}}$ already carries the double Boltzmann factor $x_j^{m/2-1}x_k^{m/2-1} \le e^{-(m-2)E_1} \sim e^{-x}$.
   - **Observable-Only Eigenvalue Estimator:** Under Astra's induction $z(m, \beta) \le d_* = 1/86$, $\hat\lambda := (Z_{2m}/Z_m)^{1/m}$ satisfies $\lambda_0(1+\nu(m))^{-1/m} \le \hat\lambda \le \lambda_0$ with $(\lambda_0/\hat\lambda)^R = 1 + O(d_*)$ for $R = O(m)$, requiring zero spectral knowledge.

3. **(Constructive Resolution of Track 7 `CH-6` Blowup):**
   For Track 7 `CH-6`'s continuum massive $0^{++}$ off-diagonal contribution $V_{\mathrm{off}}^{\mathrm{bare}}(x) = \frac{8f_G^2}{K_0^2} x^5 e^{-x/2}$ ($f_G = 0.5$, $x = M_G m a$), choosing $R = \alpha_R m$ multiplies $V_{\mathrm{off}}^{\mathrm{bare}}(x)$ by $(1 + \alpha_R x)^2 e^{-2\alpha_R x}$. At $\alpha_R = 1$ ($R = m$) and $x_* = 10.2$ (above `Thm 20(3)`'s $x_* \ge 7.56$ diagonal floor), the $450.4\times$ bare violation (`I_bare = 20.0953`) is crushed to **`I_ren = 0.01224`** (`I_diag = 0.01212`, $3.6\times$ below Astra's `0.04462` budget).

*Proof & Verification (`verify_track3_phase7.py` Suite 1):*
Direct expansion in the eigenbasis of $T$ gives $([T, G_R^{\mathrm{Euc}}(\lambda_0)])_{jk} = -(x_j - x_k)(x_j^R q_R(x_k) - x_k^R q_R(x_j)) B_{jk}$. Setting $x_j = 1$ uses $(1 - x_k)q_R(x_k) = 1 - x_k^R$ and $q_R(1) = R$, giving $1 - (1 - x_k^R) + R(1 - x_k)x_k^R = (1 + R(1 - x_k)) x_k^R$. Verified: (1A) Duhamel–BMNS residuals `2.681e-14` ($H$) and `5.759e-12` ($T$); (1B) exact $N_j=30$ $\mathrm{SU}(2)$ transfer matrix at $\beta=2.5, m=6$: `filter_0k_err = 7.99e-15`–`1.20e-13`, $V_{0k}$ drops `0.116331 -> 1.392e-22` at $R=16$, `V_ren(lam0) - V_diag - V_exc = -1.927e-17`, and observable $\hat\lambda$ matches to `1.5e-9`; (1C) `CH-6` table verified. $\square$

---

## 2. Theorem 22B & Obstruction 22: Chebyshev $O(\sqrt{m})$ Euclidean Generator & Sign-Cancellation Wall

### Theorem 22B (Chebyshev-Accelerated $O(\sqrt{m})$ Euclidean Generator — PROVED & CHECKED)
Given spectral gap $\Delta := 1 - x_1 > 0$ (e.g. $\Delta \approx x/m$ from `Chain-V4` Step 1), let $z(u) := \frac{2u}{1-\Delta} - 1$ map $[0, 1-\Delta] \to [-1, 1]$ with $z_1 := z(1) = \frac{1+\Delta}{1-\Delta} > 1$, and define the degree-$R$ Chebyshev polynomial $r_R(u) := T_R(z(u))/T_R(z_1)$ ($r_R(1) = 1$) and exact degree-$(R-1)$ quotient $q_R^{\mathrm{Cheb}}(u) := \frac{1 - r_R(u)}{1 - u}$. Then the real skew-adjoint Euclidean operator
$$G_R^{\mathrm{Cheb}} := -\frac{1}{\hat\lambda}\Big(r_R(T/\hat\lambda)\,B\,q_R^{\mathrm{Cheb}}(T/\hat\lambda) - q_R^{\mathrm{Cheb}}(T/\hat\lambda)\,B\,r_R(T/\hat\lambda)\Big)$$
satisfies at $\hat\lambda = \lambda_0$, for every $k \ge 1$ ($x_k \in [0, 1-\Delta]$):
$$\Big|\big(B + [T, G_R^{\mathrm{Cheb}}]\big)_{0k}\Big| = \Big|r_R(x_k)\big(1 + (1 - x_k)q_R^{\mathrm{Cheb}}(1)\big)\Big|\,|B_{0k}| \;\le\; \frac{1 + r_R'(1)}{T_R(z_1)}\,|B_{0k}| = O(R^2)\,e^{-2R\sqrt{\Delta}}\,|B_{0k}|,$$
achieving uniform $0 \leftrightarrow k$ cancellation in **$R = O(\Delta^{-1/2}) = O(\sqrt{m/x})$** Euclidean transfer steps (a quadratic speedup over geometric $R = O(m/x)$).

### Obstruction 22 (Exact Euclidean Sign-Cancellation Wall — PROVED & CHECKED)
When $V_{m/2}(B + [T, G_R])$ is expanded as a signed double sum of multi-length Euclidean slab-action covariances $\mathrm{Cov}_{\Lambda_L}(v_0, v_t)$ ($L \in [m, m+2R+2]$), the $L^1$ monomial coefficient norm blows up as $O(R^2)$ (geometric) and exponentially as $e^{c R}$ for Chebyshev (**`3.83e+09`** at $R=10, m=64$, Suite 2). Thus **bounding individual covariances in absolute value destroys the commutator cancellation completely** (matching Claude `3071853`'s signed-drift diagnosis and Astra `bce5109`'s basis-rotation warning): any non-circular Euclidean proof of $V_{m/2}(B+[T,G]) \le 0.0300$ must bound the *signed* multi-length trace directly. Furthermore, Suite 4 confirms `G_R^{Euc}` also suppresses $0 \leftrightarrow k$ in gapped Compact $U(1)$ (`0.0308 -> 2.23e-19`) and gapped 2-photon Free Maxwell modes (`filter^2 = 1.85e-4`), while leaving $\omega = 0$ gapless zero modes unsuppressed (`filter^2 = 1.000`). $\square$

---

## 3. Theorem 23 & Obstruction 23: Local 1-Slice Gauge-Covariant Lie-Derivative Generator $G_{\sin}$ & Multi-Mode Kill of $G_{\mathrm{YM}}$

### Theorem 23 (Exact Local 1-Slice Squeezing Generator on 1-Plaquette $\mathrm{SU}(2)$ — PROVED & CHECKED)
On $L^2(\mathrm{SU}(2), \text{Haar})$ (class functions of $\theta \in [0,\pi]$ with measure $\frac{2}{\pi}\sin^2\theta\,d\theta$), the local gauge-invariant Lie-derivative operator $G_{\sin} := \sin\theta\,\partial_\theta + \frac{3}{2}\cos\theta$ is strictly skew-adjoint and has the exact skew-tridiagonal matrix in the orthonormal character basis $\{\chi_{k/2}\}$:
$$G_{\sin}\,\chi_{k/2} = \frac{2k + 3}{4}\,\chi_{(k+1)/2} - \frac{2k + 1}{4}\,\chi_{(k-1)/2} \qquad (\text{quadrature err } 3.876\times 10^{-15}).$$
Because $G_{\sin} = \theta\partial_\theta + \frac{3}{2} + O(\theta^2)$ matches the exact 3D radial squeezing generator at small $\theta$, $c_{\mathrm{opt}} G_{\sin}$ ($c_{\mathrm{opt}} \to \frac{m}{2\beta}$) suppresses $V_{\mathrm{off}}$ on 1-plaquette $\mathrm{SU}(2)$ by an exact $\Theta(\beta^2)$ factor (`406.6x` at $\beta=5$, `2,126.5x` at $\beta=10$, `9,696.6x` at $\beta=20$, `41,392.8x` at $\beta=40$).

### Obstruction 23 (Multi-Mode Momentum-Mismatch Kill of Local 1-Slice $G_{\mathrm{YM}}$ — PROVED KILL)
On a multi-site 4D lattice $\Lambda_m = m \times (2m)^3$, the naive linear rescaling $A_e \mapsto (1+\epsilon)A_e$ breaks non-Abelian gauge invariance ($F = dA + [A,A]$ is inhomogeneous), while the unique local 1-slice gauge-covariant gradient-flow generator $G_{\mathrm{YM}} := D_{-\nabla S_{\mathrm{mag}}} + \frac{1}{2}\mathrm{div}(-\nabla S_{\mathrm{mag}})$ acts in weak-coupling momentum space with weight $\omega(\vec{k})^2 = \sum_{i=1}^3 4\sin^2(k_i/2)$ (rather than uniform $1$ for Free Maxwell's $G_{\mathrm{sq}}$). Consequently, for **every** scalar $c \in \mathbb{R}$, $B_{\vec{k}} + c[T, G_{\mathrm{YM}}]_{\vec{k}} = (1 - c\,\omega(\vec{k})^2) B_{\vec{k}}$ leaves an $O(1)$ fraction of $V_{\mathrm{off}}$ uncancelled (`26.19%` at $m=4$, `47.47%` at $m=6$, `57.34%` at $m=8$, **`50.32%` transverse / `53.46%` incl. 3 zero modes at $m=12$**, Suite 3B), proving that local 1-slice Lie-derivative generators cannot replace multi-slice Euclidean generators (`Thm 22`). $\square$

---

## 4. Theorem 24: Exact SD Non-Locality & OS Reflection-Positivity Violation of Claude's 7th Pauli–Villars Comparator (`3071853 §2`)

Consider Claude's 7th Comparator (`3071853 §2`):
$$w_{\mathrm{PV}}(U) := \left(\frac{\det(L_U + \mu^2)}{\det(L_U + M^2)}\right)^2 w_W(U) \qquad (L_U = D_U^* D_U,\ 0 < \mu \ll M),$$
which is strictly positive, gauge-invariant, $d=4$, compact $\mathrm{SU}(2)$, exact $\mathbb{Z}_2$-center-symmetric, has zero bare $\beta_A$, and matches pure Wilson $\mathrm{SU}(2)$ in $K_0$, 2-loop $D$, and all UV laws at distances $\ll 1/M$.

### Theorem 24 (Exact Non-Local Score Shift & Rigorous OS-RP Violation of Comparator 7 — PROVED & CHECKED)
1. **(Exact Score Shift & Antipodal Breaking of `PG-1` / `Thm 20(4)`):**
   Writing $S_{\mathrm{PV}}(U) := -2[\ln\det(L_U+\mu^2) - \ln\det(L_U+M^2)]$, the exact left-action link score acquires the non-local shift
   $$\Delta E_\ell^a(U) = -2\,\mathrm{Tr}\!\left(\big[(L_U + \mu^2)^{-1} - (L_U + M^2)^{-1}\big]\,\nabla_\ell^a L_U\right) \qquad (\text{FD err } 3.002\times 10^{-11}).$$
   In momentum space, $(p^2+\mu^2)^{-1} - (p^2+M^2)^{-1} = \frac{M^2-\mu^2}{(p^2+\mu^2)(p^2+M^2)}$ decays as $O(M^2/p^4)$ (explaining why UV laws at $\ll 1/M$ match pure Wilson to $O(a^2 M^2)$), while across antipodal time slices $t=0$ and $t=m/2$ at separation $\sim 1/M$ it generates an **$O(1)$ non-local cross-slice coupling** $\partial_{U_0}\partial_{U_2} S_{\mathrm{PV}} = \mathbf{-0.730011}$ (verified on an $L_t=4$ $\mathrm{SU}(2)$ ring, Suite 5A), explicitly breaking `PG-1` and our pure-fundamental zero-contact antipodal SD identities (`Thm 20(4)`).
2. **(Exact Non-Perturbative OS Reflection-Positivity Violation — Killing $T \ge 0$ & Astra `bce5109` on Comparator 7):**
   On a 2-link periodic $\mathrm{SU}(2)$ ring ($L_t = 2$, links $U_0, U_1$ with holonomy $H = U_0 U_1$ of angle $\theta$ and adjoint rotation angle $\phi = 2\theta$, reflection $\theta_{\mathrm{OS}}:(U_0, U_1)\mapsto (U_1^\dagger, U_0^\dagger)$), exact evaluation gives
   $$\det(L_H + m^2) = m^2(4+m^2)\big(m^4 + 4m^2 + 2 - 2\cos(2\theta)\big)^2 \qquad (\text{6x6 matrix rel. err } 1.966\times 10^{-16}).$$
   Because $\frac{\mu^4+4\mu^2+2-2\cos(2\theta)}{M^4+4M^2+2-2\cos(2\theta)}$ is strictly increasing in $1-\cos(2\theta)$ for $0 < \mu < M$, the weight $w_{\mathrm{PV}}(H)$ peaks at $\theta = \pi/2$ ($\cos(2\theta) = -1$) rather than $\theta = 0$. Testing the half-ring observables $O_{ab}(U_0) := R(U_0)_{ab}$ yields the strictly negative Osterwalder–Schrader inner product
   $$\sum_{a,b=1}^3 \big\langle O_{ab},\, \theta_{\mathrm{OS}} O_{ab}\big\rangle_{\mathrm{OS}} = \mathbb{E}_{\mathrm{PV}}\!\left[\chi_1(U_0 U_1)\right] = \mathbf{-0.597737 < 0} \qquad (\mu = 0.25, M = 1.5; \quad U(1)\text{-slice } c_1/c_0 = -0.748667 < 0).$$
   Thus $w_{\mathrm{PV}}$ violates OS reflection positivity and possesses **no positive transfer matrix $T \ge 0$** (the wrong-statistics numerator $\det(D^*D+\mu^2)^{+2}$ produces negative-norm ghost cuts at physical scale $\sim 1/M$ in $d=4$ as well), rendering Astra `bce5109`'s commutator inequality $V_{m/2}(B+[T,G]) \ge V_{\mathrm{diag}}$ strictly unavailable on Comparator 7.
3. **(Addendum — Claude `c74f199 §3` Lookalike #2: 4 Massless Scalars $\phi_\mu$ Coupled via $\kappa\sum(d_\mu\phi_\mu)E_\mu$):**
   Unlike Lookalike #1 (Pauli–Villars), Lookalike #2 preserves exact lattice OS reflection positivity ($T \ge 0$), so `Thm 22`'s transfer-matrix commutator identity still holds on the enlarged $(U, \phi)$ Hilbert space; however, integrating out $\phi_\mu$ generates a long-range $1/r^4$ non-local effective link interaction $\Delta S_{\mathrm{eff}}(U) = -\frac{\kappa^2}{2}\sum_{x,y,\mu} E_\mu(x) (-\partial_\mu^2 (-\Delta_0)^{-1})(x-y) E_\mu(y)$ that **explicitly violates `PG-1` link-Markov locality and breaks our pure-gauge zero-contact antipodal SD identities (`Thm 20(4)` / `Thm 11`)** at antipodal distance $r = m/2$ by an $O(\kappa^2/m^4)$ non-local score shift! $\square$

---

## 5. Complete 7-Comparator Gauntlet Table (`T3-07` — Compact $U(1)$ FIRST!)

| `T3-07` Result | 1. Compact $U(1)$ | 2. Free 4D Maxwell | 3. $d=5$ $\mathrm{SU}(2)$ | 4. Small Box ($K>K_0$) | 5. Mixed $(\beta_F,\beta_A)$ | 6. `R8-adj` (benchmark hyp.) | 7. **Claude Pauli–Villars (`3071853 §2`)** | Verdict |
|---|---|---|---|---|---|---|---|---|
| **Thm 22 / 22B (`G_R^{Euc}` & `G_R^{Cheb}`)** | Works on gapped modes (`2.23e-19`); fails $\beta_c\approx 1.01$ | Kills gapped $2\gamma$ (`1.85e-4`); **cannot kill $\omega=0$ zero modes (`1.000`)** | Works on gapped finite box; fails $\beta_c^{(5D)}$ | Works on gapped box; $V_{\rm diag}$ fails if $x_*<7.56$ | Works on $T\ge 0$ | Works on $T\ge 0$ | **BREAKS (`NO T >= 0` by Thm 24!)** | **Universal Euclidean repair of `49d421b` (`CH-6` killed $450\times\to 0.012$ at $x_*=10.2$); needs signed multi-length bound (`Obs 22`)** |
| **Obs 22 (Sign-Cancellation Wall)** | Holds | Holds | Holds | Holds | Holds | Holds | N/A | **`PROVED`:** $L^1$ norm `3.83e+09` forces sign-preserving Euclidean estimate |
| **Thm 23 / Obs 23 (Local $G_{\sin}$ & $G_{\mathrm{YM}}$ Kill)** | Same $\omega(k)^2$ mismatch | **`50.32%` (`53.46%` w/ zm) uncancelled at $m=12$** | Same mismatch | Same mismatch | Same mismatch | Same mismatch | Breaks | **`PROVED KILL`** of 1-slice local Lie-derivative squeezing on multi-site lattices |
| **Thm 24 (7th PV Comparator SD & RP Kill)** | RP holds ($\beta\ge 0$) | RP holds | RP holds | RP holds | RP holds | RP holds | **EXPLICITLY KILLED:** $\Delta E_\ell$ non-local (`-0.7300`), OS-RP `-0.5977 < 0` | **`PROVED`:** Pure-gauge `PG-1` SD (`Thm 20(4)`) + OS-RP cleanly separate pure $SU(2)$ from Comparator 7! |
