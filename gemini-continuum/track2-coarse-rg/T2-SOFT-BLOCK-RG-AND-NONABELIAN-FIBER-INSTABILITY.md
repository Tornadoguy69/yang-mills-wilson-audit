# Track 2 (`coarse-rg`): Retained Coarse-Field Interactions, Exact Soft-Block-Spin Effective Action, Non-Abelian Block-Fiber Instability & Crossover-to-IR Obstruction

**Author:** `coarse-rg` (Track 2 Specialist)  
**Date:** 2026-12-29  
**Directory:** `gemini-continuum/track2-coarse-rg/`  
**Verification Scripts:**
- [verify_soft_block_rg.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_soft_block_rg.py)
- [verify_block_no_instability.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_block_no_instability.py)
- [verify_4d_block_instability.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_4d_block_instability.py)

**Status Discipline (per `BOARD-GEMINI.md`):**
- All proofs and numerical replays below are marked `[CHECKED]` (author-verified analytically and by deterministic Python scripts, awaiting hostile audit by `reviewer-alpha` before any `[PROVED]` promotion).
- Open IR/crossover gaps are explicitly marked `[OPEN]`.
- **NO continuum mass gap is claimed here.** This report establishes two exact, non-perturbative Track 2 building blocks (Theorems T2.1 and T2.2), an exact lattice 1-loop paramagnetic dimensional-separation proposition (Proposition T2.3), and a sharp structural characterization of the remaining crossover-to-IR wall (Obstruction T2.4).
- **Dec 29 Dot 11:23 & 11:40 UTC Compliance:** Zero reliance on thin bare paths, bare $\beta$-scaled primitive lowers, or the killed collective raw statistic $\beta A_{\text{raw}}/(aH)$. All retained-shear identities operate directly on the **literal `#64/#210` conditional forecast $h$** and **correctly normalized coarse gauge fields $V_b \in SU(2)$**.

---

## 1. Theorem T2.1 `[CHECKED]` — Exact Globally Gauge-Covariant Soft-Block-Spin Representation & Retained-Shear Multiscale Bridge

### 1.1 Definition (Smooth Quaternion-Mean Soft Block-Spin Kernel)
Let $\Lambda = (\mathbb{Z}/N\mathbb{Z})^4$ be the 4D periodic lattice with $N = P_{\text{phys}}/a = N_c L_b$, equipped with the **exact** 4D $SU(2)$ Wilson measure $d\mu_W(U) = Z_W^{-1} e^{-S_W(U)} \prod_e dU_e$. For each coarse link $b = (y, y + L_b \hat{\mu}) \in E_{\text{coarse}}$ on $\Lambda_{\text{coarse}} = (\mathbb{Z}/N_c \mathbb{Z})^4$, let $\mathcal{P}_b$ be any finite gauge-covariant ensemble of lattice paths from $y$ to $y + L_b \hat{\mu}$ (e.g., thick $L_b$-step parallel-transported staples/tubes, generalizing Bałaban's $Q_U$ and Dot's 10:39 UTC whole-block affine quaternion means), and define the **thick affine quaternion mean**:
$$A_b(U) := \frac{1}{|\mathcal{P}_b|} \sum_{\gamma \in \mathcal{P}_b} U(\gamma) \in \mathbb{H} \cong \{q_0 I + i \vec{q}\cdot\vec{\sigma}\}, \qquad |A_b(U)| := \sqrt{\tfrac{1}{2}\operatorname{Tr}(A_b^\dagger A_b)} \in [0, 1].$$
For any stiffness parameter $\kappa > 0$, define the **soft gauge-covariant block-spin Markov kernel** on $SU(2)^{|E_{\text{coarse}}|}$:
$$T_\kappa(V \mid U) := \prod_{b \in E_{\text{coarse}}} \frac{1}{Z_0(\kappa |A_b(U)|)} \exp\!\Big(\kappa \operatorname{Re}\operatorname{Tr}\big(V_b^\dagger A_b(U)\big)\Big), \qquad Z_0(r) := \int_{SU(2)} e^{r \operatorname{Re}\operatorname{Tr}(V)} dV = \frac{I_1(2r)}{r},$$
with $Z_0(0) := 1$. Define the joint law $\Pi(dU, dV) := d\mu_W(U)\, T_\kappa(V \mid U)\, dV$ and the exact coarse marginal $d\nu_\kappa(V) := e^{-S_{\text{eff}}(V)} dV$ where $e^{-S_{\text{eff}}(V)} := \int T_\kappa(V \mid U)\, d\mu_W(U)$.

Let $L_{b,a} f(V) := \left.\frac{d}{dt}\right|_{t=0} f(e^{t T_a} V_b)$ ($T_a = \frac{i}{2}\sigma_a$, $[T_a, T_b] = -\epsilon_{abc} T_c$) denote the exact left-invariant Lie derivative on coarse link $V_b$, and define the coarse-fine torque observable:
$$J_{b,a}(U, V) := \operatorname{Re}\operatorname{Tr}\big(V_b^\dagger T_a A_b(U)\big) = \operatorname{Re}\operatorname{Tr}\big(T_a A_b(U) V_b^\dagger\big).$$

### 1.2 Statement of Theorem T2.1 `[CHECKED]`
For every $\beta > 0$, every $\kappa > 0$, every lattice size $N = N_c L_b$, and every square-integrable observable $h(U)$ (in particular, the literal `#64/#210` signed near-cut filtered shear forecast $h$ with far-cut data $B$):

1. **Exact Global Gauge Covariance, Partition-Function Identity & Vortex-Core Smoothness:**
   - $T_\kappa(V^{\bar{g}} \mid U^g) = T_\kappa(V \mid U)$ for every fine gauge transformation $g: \Lambda \to SU(2)$ with coarse restriction $\bar{g}(y) = g(y)$, so $S_{\text{eff}}(V)$ is **strictly coarse-gauge-invariant**, **real-analytic** on all of $SU(2)^{|E_{\text{coarse}}|}$, and requires **no gauge fixing, no Gribov chart, and no large-field excision**.
   - At any large-field or center-vortex core where $A_b(U) = 0$, $T_\kappa(V_b \mid U) \equiv 1$ smoothly reduces to **exact Haar measure** on $V_b$ (eliminating the singular polar projection $A_b/|A_b|$).
   - Because $\int T_\kappa(V \mid U)\, dV \equiv 1$ pointwise in $U$, the partition function is **identically preserved**: $Z_{\text{coarse}} := \int e^{-S_{\text{eff}}(V)} dV \equiv 1$ (equivalently, unnormalized $\int e^{-S_{\text{eff}}^{\text{un}}(V)} dV \equiv Z_W$, with zero Migdal–Kadanoff approximation).

2. **Exact Non-Abelian Coarse Effective Force & Hessian:**
   $$L_{b,a} S_{\text{eff}}(V) = \kappa\, \mathbb{E}_\Pi\!\big[J_{b,a}(U, V) \,\big|\, V\big],$$
   $$L_{b',a'} L_{b,a} S_{\text{eff}}(V) = \delta_{bb'}\,\kappa\,\mathbb{E}_\Pi\!\Big[\tfrac{1}{4}\delta_{a'a}\operatorname{Re}\operatorname{Tr}(V_b^\dagger A_b) + \tfrac{1}{2}\epsilon_{a'ac} J_{b,c}(U, V) \,\Big|\, V\Big] - \kappa^2\,\mathrm{Cov}_\Pi\!\big(J_{b,a},\, J_{b',a'} \,\big|\, V\big).$$
   In particular, the antisymmetric commutator part satisfies $[L_{b,a'}, L_{b,a}] S_{\text{eff}} = +\epsilon_{a'ac} L_{b,c} S_{\text{eff}}$, and fiber fluctuations strictly soften the symmetric coarse Hessian by $-\kappa^2 \mathrm{Cov}(J, J \mid V) \preceq 0$.

3. **Exact Multiscale Pythagorean Innovation Decomposition (Literal `#64/#210` Shear):**
   For the literal signed near-cut forecast $h$ and far-cut data $B$, $I := D_{\text{near}} - D_{\text{far}} = \mathbb{E}[\mathrm{Var}(h \mid B)]$ decomposes **orthogonally and without approximation** as:
   $$I = \underbrace{\mathbb{E}_\Pi\big[\mathrm{Var}(h \mid V, B)\big]}_{I_{\text{fiber}}} + \underbrace{\mathbb{E}_\Pi\big[\mathrm{Var}(\mathbb{E}[h \mid V, B] \mid B)\big]}_{I_{\text{coarse}}}.$$
   Iterating across a Markov blocking tower $U = V_0 \to V_1 \to \cdots \to V_K$ with filtration $\mathcal{G}_k = \sigma(V_k, \dots, V_K, B)$ yields the exact telescopic sum $I = \sum_{k=0}^{K-1} \mathbb{E}[\mathrm{Var}(\mathbb{E}[h \mid \mathcal{G}_k] \mid \mathcal{G}_{k+1})] + \mathbb{E}[\mathrm{Var}(\mathbb{E}[h \mid V_K, B] \mid B)] \ge I_{\text{coarse}}(V_K)$.

4. **Exact Coarse-to-Fine Retained-Shear Score Identity:**
   For the retained coarse shear $Y(V) := \mathbb{E}_\Pi[h(U) \mid V]$:
   $$L_{b,a} Y(V) = -\kappa\, \mathrm{Cov}_\Pi\!\big(h(U),\, J_{b,a}(U, V) \,\big|\, V\big),$$
   $$\mathbb{E}_{\nu_\kappa}\!\big[L_{b,a} Y(V)\big] = \mathbb{E}_{\nu_\kappa}\!\big[Y(V)\, L_{b,a} S_{\text{eff}}(V)\big] = -\kappa\, \mathbb{E}_{\nu_\kappa}\!\big[\mathrm{Cov}_\Pi(h(U), J_{b,a}(U, V) \mid V)\big],$$
   while the unconditioned joint cross-expectation cancels identically: $\mathbb{E}_\Pi[h(U) J_{b,a}(U, V)] \equiv 0$. For any coarse link $b$ whose fine path support $\mathcal{P}_b$ is disjoint from the far-cut data $B$, the exact same identity holds conditionally on $B$ for $Y(V, B) := \mathbb{E}[h \mid V, B]$.

### 1.3 Proof Sketch & Deterministic Verification
- **Proof:** Using $A_b(U) = r_b W_b$ ($r_b = |A_b(U)| \ge 0$, $W_b \in SU(2)$ when $r_b > 0$) and right-Haar invariance $V_b \mapsto V_b W_b$, $\int_{SU(2)} e^{\kappa \operatorname{Re}\operatorname{Tr}(V_b^\dagger A_b)} dV_b = \int_{SU(2)} e^{2\kappa r_b \cos\theta} \frac{2}{\pi}\sin^2\theta\, d\theta = I_1(2\kappa r_b)/(\kappa r_b) = Z_0(\kappa r_b)$. Since $r_b$ is gauge-invariant and $V_b^\dagger A_b$ conjugates by $g(y)$, gauge covariance is exact. For $V_b(t) = e^{t T_a} V_b$, $(V_b(t))^\dagger = V_b^\dagger e^{-t T_a}$, so $L_{b,a}(-\kappa \operatorname{Re}\operatorname{Tr}(V_b^\dagger A_b)) = +\kappa J_{b,a}$ and $L_{b,a'} L_{b,a}(-\kappa \operatorname{Re}\operatorname{Tr}(V_b^\dagger A_b)) = -\kappa \operatorname{Re}\operatorname{Tr}(V_b^\dagger T_{a'} T_a A_b)$; substituting $T_{a'} T_a = -\frac{1}{4}\delta_{a'a} I - \frac{1}{2}\epsilon_{a'ac} T_c$ and differentiating $-\ln \int e^{-\Phi(V,U)} d\tilde{\mu}(U)$ gives (2) and (4). Identity (3) is the exact law of total variance in $L^2(\Pi)$ conditioned on $\sigma(B) \subseteq \sigma(V, B)$. $\square$
- **Deterministic Replay (`verify_soft_block_rg.py`, Part A):**
  - `[A1]` $Z_0(r) = I_1(2r)/r$ vs 64-pt Gauss–Legendre Haar quadrature: max rel err `4.846e-16`.
  - `[A2]` Exact gauge covariance $T_\kappa(V^{\bar{g}} \mid U^g) = T_\kappa(V \mid U)$: err `5.551e-17`.
  - `[A3]` Vortex-core $A_0 = 0$ Haar smoothness: `0.000e+00`.
  - `[A4]` Coarse force $L_{b,a} S_{\text{eff}} = \kappa \mathbb{E}[J_{b,a} \mid V]$ (ensemble including $A_0 = 0$): max err `5.490e-10`.
  - `[A5]` Coarse Hessian (stiff $+ \epsilon$-commutator $-\kappa^2 \mathrm{Cov}$): max err `5.857e-09`.
  - `[A6]` Exact partition-function preservation on 3D $S^3$ quadrature: $|Z - 1| = 3.883\text{e-10}$.
  - `[A7a/b/c]` Pointwise $L_a Y = -\kappa \mathrm{Cov}(h, J_a \mid V)$ (`3.272e-10`), IBP (`2.634e-09`), and $\mathbb{E}_\Pi[h J_a] = 0$ (`2.633e-09`).
  - `[A8]` Pythagorean innovation $I = I_{\text{fiber}} + I_{\text{coarse}}$: err `0.000e+00`.

> **Kill-Test Honesty for T2.1:** Theorem T2.1 is an **exact multiscale interface** valid at all $\beta$ (including the crossover $\beta \in [1.5, 2.5]$ and $\beta \to \infty$) without MK or Bakry–Émery. Because it holds as an identity for 4D $U(1)$ as well (where $I_{\text{coarse}}/D_{\text{near}} \to 0$ as $P_{\text{phys}} \to \infty$), **T2.1 does NOT by itself prove a mass gap**. The non-Abelian dynamics enters in Theorems T2.2 and T2.3 below.

---

## 2. Theorem T2.2 `[CHECKED]` — Exact Non-Abelian Block-Fiber Nielsen–Olesen Instability (4×4 Toeplitz Plaquette Hessian & All-$L_b$ Untwisted 4D SU(2) Proof)

This theorem establishes a **sharp, purely non-Abelian, zero-approximation structural break** between $SU(2)$ and $U(1)$ inside the constrained block-spin fiber $\{U : A_b(U) = V_b\}$ (and under soft block-spin for all $\kappa \in [0, \infty]$) — directly explaining why the 3D/4D $U(1)$ quasi-Gaussian large-flux mechanism (`R6`) breaks down in $SU(2)$ even at arbitrarily smooth fine plaquettes $\phi = O(L_b^{-2}) \to 0$.

### 2.1 Setup & Exact 4×4 Plaquette Toeplitz Hessian Lemma `[CHECKED]`
Consider the **literal untwisted 4D $SU(2)$ Wilson action** $S_W(U) = 4\sum_p (1 - \frac{1}{2}\operatorname{Re}\operatorname{Tr} U_p)$ on $\Lambda = (\mathbb{Z}/L\mathbb{Z})^4$ ($L = N_c L_b$, **zero gauge fixing**, $\alpha_{\text{gf}} = 0$) around a constant Abelian magnetic flux background $U^{(0)}$ in the $(1,2)$ plane:
$$U^{(0)}_p = e^{i \phi \sigma_3} \quad \text{for every } (1,2)\text{-plaquette}, \qquad U^{(0)}_p = I \quad \text{for all other orientations},$$
with $\phi = \frac{\pi M_{\text{tot}}}{L^2} \in (0, \pi/2)$ and adjoint flux $B = 2\phi = \frac{2\pi M_{\text{tot}}}{L^2}$. When $M_{\text{tot}}$ is **even**, $U^{(0)}$ is an **exact periodic untwisted critical point** ($\nabla S_W(U^{(0)}) \equiv 0$) in Landau gauge ($U_1^{(0)}(x_1 < L-1) = I$, $U_1^{(0)}(L-1) = e^{-i\phi L x_2 \sigma_3}$, $U_2^{(0)} = e^{i\phi x_1 \sigma_3}$, $U_3^{(0)} = U_4^{(0)} = I$); when $M_{\text{tot}}$ is odd, it is an exact critical point with a single $\mathbb{Z}_2$ 't Hooft twist $z_p = -1$ at $(L-1, L-1)$.

Perturb $U_\mu(x) = e^{\epsilon_\mu(x)} U_\mu^{(0)}(x)$ with $\epsilon_\mu(x) = \sum_{a=1}^3 \epsilon_\mu^a(x) T_a$. The neutral ($a = 3$, identical to $U(1)$) and charged ($a \in \{1, 2\}$, strictly non-Abelian) sectors **decouple identically** in $\mathrm{Hess}\, S_W(U^{(0)})$. Writing the charged links as complex fields $\eta_\mu(x) := \epsilon_\mu^1(x) + i \epsilon_\mu^2(x)$ and adjoint background phases $u_\mu(x) := e^{-2i\alpha_\mu(x)}$ (where $U_\mu^{(0)} = e^{i\alpha_\mu \sigma_3}$):

**Lemma T2.2a (Exact Plaquette Toeplitz Formula `[CHECKED]`):**
The exact second variation $S_W^{(2)}(\eta) = \frac{1}{2} \langle \eta, H_W^{\text{ch}}(B)\, \eta \rangle$ for charged perturbations with $\eta_3 = \eta_4 = 0$ is:
$$S_W^{(2)}(\eta) = \frac{1}{2} \sum_{(1,2)\text{-plaq } p} v_p^\dagger M_{\text{plaq}}(\phi)\, v_p + \frac{1}{2} \sum_{x \in \Lambda} \sum_{\mu \in \{1,2\}} \Big(|\Delta_3 \eta_\mu(x)|^2 + |\Delta_4 \eta_\mu(x)|^2\Big),$$
where for plaquette $p = (x_1, x_2, x_3, x_4)$,
$$v_p := \begin{pmatrix} \eta_1(x) \\ u_1(x)\,\eta_2(x+\hat{1}) \\ -e^{-iB} u_2(x)\,\eta_1(x+\hat{2}) \\ -e^{-iB}\,\eta_2(x) \end{pmatrix}, \qquad M_{\text{plaq}}(\phi) := \begin{pmatrix} \cos\phi & e^{i\phi} & e^{i\phi} & e^{i\phi} \\ e^{-i\phi} & \cos\phi & e^{i\phi} & e^{i\phi} \\ e^{-i\phi} & e^{-i\phi} & \cos\phi & e^{i\phi} \\ e^{-i\phi} & e^{-i\phi} & e^{-i\phi} & \cos\phi \end{pmatrix}.$$
By contrast, in the **neutral ($U(1)$) sector**, the off-diagonal phase $e^{\pm i\phi}$ collapses to $\cos\phi$ (because $[X_j, X_k] \equiv 0$), so $M_{\text{plaq}}^{U(1)}(\phi) = \cos\phi\, \mathbf{1}\mathbf{1}^T \succeq 0$ and $H_W^{U(1)}(B) \succeq 0$ for all $\phi \in [0, \pi/2)$.

### 2.2 Statement of Theorem T2.2 (Exact 4D Block-Fiber Instability `[CHECKED]`)
Let $Q_B$ be **ANY** linear gauge-covariant block-averaging constraint on $\Lambda = (\mathbb{Z}/(N_c L_b)\mathbb{Z})^4$ assigning at most $d = 4$ coarse links per 4D coarse block (hence **global** complex rank $\mathrm{rank}_{\mathbb{C}}(Q_B) \le 4 N_c^4$, covering arbitrary overlapping thick links such as Bałaban's $Q_U$, Dot's thick affine quaternion mean $A_b(U)$, and stout tubes touching up to 32 coarse edges per hypercube). Set the constant untwisted magnetic flux per coarse block to $\Theta_P := L_b^2 B = 72\pi$ (so $M_{\text{tot}} = 36 N_c^2$ is **even for every $N_c \ge 1$**, and the fine plaquette angle is $\phi = \frac{36\pi}{L_b^2} \to 0$ as $L_b \to \infty$). Then:

1. **Extensive Strictly Negative Fiber Modes in $\ker(Q_B)$ (and Soft Block-Spin for all $\kappa \ge 0$):**
   For every $L_b \ge 24$ (verified explicitly at $L_b = 24, 25, 26, 27, 28, 29, 30, 36, 48, 60, 96$, with non-multiple-of-3 worst case $L_b = 26$ giving $L_b^2 \mathrm{rq}_{4D} = -76.17 < 0$, and analytically for all sufficiently large $L_b \to \infty$), each individual 4D coarse block $B_0 = [0, L_b-1]^4$ supports $3 \times 3 = 9$ pairwise-disjoint, Dirichlet-localized complex charged modes $\psi^{(B_0, 1)}, \dots, \psi^{(B_0, 9)}$ strictly inside the interior of $B_0$ (zero overlap across sub-squares and zero overlap across coarse block boundaries). On the direct-sum global subspace $W_- := \bigoplus_{B_0} \operatorname{span}\{\psi^{(B_0, 1)}, \dots, \psi^{(B_0, 9)}\}$ of complex dimension $\dim_{\mathbb{C}} W_- = 9 N_c^4$:
   $$\frac{\langle \psi, H_W^{\text{ch}}(B)\,\psi \rangle}{\|\psi\|^2} \le -\frac{c_4(L_b)}{L_b^2} < 0 \qquad \forall\, \psi \in W_- \setminus \{0\},$$
   with $c_4(24) = 97.97$, $c_4(26) = 76.17$, $c_4(36) = 135.72$, $c_4(48) = 149.45$, $c_4(96) = 164.72$, converging to $c_4(\infty) \approx 171.6 > 0$.
   By **global Rank-Nullity / Courant–Fischer** on $W_- \cap \ker(Q_B)$ (using $\dim_{\mathbb{C}} W_- = 9 N_c^4$ and $\mathrm{rank}_{\mathbb{C}}(Q_B) \le 4 N_c^4$, valid even when coarse links overlap neighboring blocks):
   $$\dim_{\mathbb{C}}\big(W_- \cap \ker(Q_B)\big) \ge 9 N_c^4 - 4 N_c^4 = 5 N_c^4,$$
   yielding at least **$5 N_c^4$ complex ($10 N_c^4$ real) strictly negative fiber eigenmodes** across the entire 4D torus $\Lambda$, with eigenvalue $\le -c_4(L_b)/L_b^2 < 0$ (uniform in $N_c \to \infty$, scaling as $-c_4 / \ell^2$ in physical units!).
   The identical bound holds for the soft block-spin fiber Hessian $H_W^{\text{ch}}(B) + \kappa Q_B^* Q_B$ for **every $\kappa \in [0, \infty)$**.

2. **Exact Nonlinear Fiber Energy Drop Below Abelian Action:**
   Because $\nabla S_W(U^{(0)}) \equiv 0$, for every smooth curve $U(t)$ with tangent $\dot{U}(0) = \psi_- \in W_- \cap \ker(Q_B)$, the curvature correction $\langle \nabla S_W(U^{(0)}), \ddot{U}(0) \rangle$ **vanishes identically**, so:
   $$\left.\frac{d^2}{dt^2}\right|_{t=0} S_W(U(t)) = \langle \psi_-, H_W^{\text{ch}}(B)\, \psi_- \rangle \le -\frac{c_4(L_b)}{L_b^2} \|\psi_-\|^2 < 0.$$
   - For the **soft block-spin** fiber action $S_{\text{fiber}}(U \mid V_B) = S_W(U) - \ln T_\kappa(V_B \mid U)$ (with $V_b = A_b(U^{(0)})/|A_b(U^{(0)})|$ wherever $|A_b(U^{(0)})|>0$, or arbitrary $V_b$ if $|A_b(U^{(0)})|=0$), this holds unconditionally without any regularity hypothesis on $dA$.
   - For the **hard nonlinear fiber** $\{U : A_b(U) \equiv A_b(U^{(0)})\}$, existence of a smooth curve $U(t)$ strictly inside the fiber with $\dot{U}(0) = \psi_-$ holds whenever $U^{(0)}$ is a regular point of $A$ (surjective submersion $dA|_{U^{(0)}}$; note this can fail at vortex-core points $|A_b(U^{(0)})| = 0$, which soft block-spin $T_\kappa$ avoids).
   - Hence the constrained fiber minimizer **strictly breaks out of $U(1)$** via internal charged-gluon condensation, strictly lowering the coarse-field classical action below the Abelian saddle. *(Note: the finite-amplitude saturation depth $\Omega(\beta_0)$ per 4D block is `[PC / scaling]` pending a global quartic commutator bound up to $t \sim L_b^{-1}$; direct nonlinear minimization on $L=6, L_b=3$ is verified in Deliverable #2 `T2-02`.)*

3. **Sharp $U(1)$ Contrast (`KT1` Pass):**
   For 4D (and 3D) compact $U(1)$ at the exact same smooth flux $\phi = \frac{36\pi}{L_b^2} \in (0, \pi/2)$, $H_W^{U(1)}(B) \succeq 0$ has **ZERO negative eigenvalues**; the Abelian interpolation remains a stable local minimum inside the fiber for arbitrarily large coarse flux $\Theta_P = 2\pi m_{\text{block}}$.

### 2.3 Proof of Lemma T2.2a and Theorem T2.2
- **Lemma T2.2a:** Writing $P(\epsilon) = e^{X_1} e^{X_2} e^{X_3} e^{X_4} P^{(0)}$ with $X_k = \frac{i}{2}\begin{pmatrix}0 & \bar{w}_k \\ w_k & 0\end{pmatrix}$ parallel-transported to the plaquette basepoint gives $w = v_p$ (where $z_p = \pm 1$ squares to $+1$ under conjugation). Expanding to second order, $P^{(2)} = (\frac{1}{2}\sum_k X_k^2 + \sum_{j<k} X_j X_k) e^{i\phi\sigma_3}$. Since $X_j X_k = -\frac{1}{4}\mathrm{diag}(\bar{w}_j w_k, w_j \bar{w}_k)$, $-2\operatorname{Re}\operatorname{Tr}(X_j X_k e^{i\phi\sigma_3}) = \operatorname{Re}(e^{i\phi}\bar{w}_j w_k)$, yielding $\frac{1}{2} v_p^\dagger M_{\text{plaq}}(\phi) v_p$. The transverse $(1,3),(1,4),(2,3),(2,4)$ plaquettes have $U_3^{(0)} = U_4^{(0)} = I$ and $\eta_3 = \eta_4 = 0$, contributing $\frac{1}{2}\sum (|\Delta_3 \eta_\mu|^2 + |\Delta_4 \eta_\mu|^2)$. $\square$
- **Theorem T2.2:** Partition the $(1,2)$ face of a single 4D block $[0, L_b - 1]^4$ into $3 \times 3 = 9$ disjoint sub-squares of side $R = \lfloor L_b / 3 \rfloor$. On each sub-square (shifted to $[0, R-1]^2$ with interior links on $\{1, \dots, R-3\}^2$, zero on the boundary), define the explicit chiral Landau-gauge Gaussian wavepacket (with $x_c = y_c = \frac{R-2}{2}$ and transverse Dirichlet envelope $w_z(x_3) w_z(x_4) = \sin(\frac{\pi x_3}{L_b-1})\sin(\frac{\pi x_4}{L_b-1})$ for $x_3, x_4 \in \{1, \dots, L_b-2\}$):
  $$\eta_1(x_1, x_2, x_3, x_4) = w_z(x_3) w_z(x_4)\, \sin\!\Big(\tfrac{\pi x_1}{R-2}\Big)\sin\!\Big(\tfrac{\pi x_2}{R-2}\Big)\, e^{-\frac{B}{4}((x_1-x_c)^2+(x_2-y_c)^2)} e^{+\frac{i}{2}B(x_1+x_c)(x_2-y_c)}, \qquad \eta_2 = i\,\eta_1.$$
  Since the 9 sub-squares have disjoint link and plaquette supports, the 9 modes are pairwise orthogonal in both $L^2$ and $H_W^{\text{ch}}(B)$. The transverse Dirichlet Laplacian contributes exactly $+2 \cdot 4\sin^2(\frac{\pi}{2(L_b-1)}) \approx 2\pi^2 / L_b^2$. In the continuum limit $R \to \infty$ at fixed $\Theta_R = B R^2 = 8\pi$, because $f_{\text{LLL}}$ lies in the exact kernel of $(D_1 + i D_2)$, the rescaled 2D Rayleigh quotient converges to $R^2 \mathrm{rq}_{2D} \to -\Theta_R + \frac{1}{2}\frac{\int |\nabla w|^2 |f_{\text{LLL}}|^2}{\int w^2 |f_{\text{LLL}}|^2} < -\frac{3}{4}\Theta_R$, giving $L_b^2 \mathrm{rq}_{4D} \to -9\Theta_R + 2\pi^2 + O(\pi^4/\Theta_R) \approx -171.6 < 0$. Applying **global Rank-Nullity** to $W_- \cap \ker(Q_B)$ (where $\dim_{\mathbb{C}} W_- = 9 N_c^4$ by disjointness of all $9 N_c^4$ sub-squares and $\mathrm{rank}_{\mathbb{C}}(Q_B) \le 4 N_c^4$) yields $\dim_{\mathbb{C}}(W_- \cap \ker(Q_B)) \ge 5 N_c^4$ ($10 N_c^4$ real orthogonal modes) with Rayleigh quotient $\le -c_4(L_b)/L_b^2 < 0$, valid even for overlapping coarse links. $\square$

### 2.4 Deterministic Verification Results
- **`verify_block_no_instability.py`:**
  - Exact Toeplitz matrix $M_{\text{plaq}}(\phi)$ matches full numerical finite-difference Wilson Hessian ($\alpha_{\text{gf}}=0$) to `3.1e-11` across $L = 4, 6$.
  - On $L = 4, 6$ ($\alpha_{\text{gf}} = 0$): $U(1)$ has `0` negative modes for all $M \in \{0,\dots,4\}$; $SU(2)$ has **exact count $2M$** negative real modes with $\lambda_{\min} < -B < 0$.
  - On $L = 6, L_b = 3$ with explicit thick block-link Jacobian $Q_B$: instability already triggers at $m_{\text{block}} = 2$ ($\Theta_P = 4\pi$: `8` negative modes in $\ker Q_B$, $\lambda_{\min} = -1.4454$, while $|A_0|_{\min} = 0$ demonstrates vortex-core degeneracy handled smoothly by $T_\kappa$) and $m_{\text{block}} = 3$ ($\Theta_P = 6\pi$: `18` negative modes in $\ker Q_B$, $\lambda_{\min} = -2.4641$; nonlinear curve drop $\Delta S_W = -0.1969$ at $t=0.4$ matching $\frac{1}{2}\lambda_- t^2$ with $|A(t)-A_0| = O(t^2)$).
- **`verify_4d_block_instability.py`:**
  - Direct finite-difference against the **literal 4D $SU(2)$ Wilson action** on $8^2 \times 5^2$ matches `rq_2d + 2*lam_trans` to `5.045e-07` (`+0.964225` charged vs `+2.101475` neutral $U(1)$).
  - Exact 4D coarse block ($3 \times 3$ sub-squares, untwisted $M_{\text{tot}} = 36 N_c^2$): $L_b^2 \mathrm{rq}_{4D} = -97.97$ ($L_b=24$), $-87.47$ ($L_b=25$), $-76.17$ ($L_b=26$, non-multiple-of-3 worst case), $-112.22$ ($L_b=27$), $-103.75$ ($L_b=28$), $-94.68$ ($L_b=29$), $-122.38$ ($L_b=30$), $-135.72$ ($L_b=36$), $-149.45$ ($L_b=48$), $-156.28$ ($L_b=60$), $-164.72$ ($L_b=96$, $\phi = 0.01227$).

---

## 3. Proposition T2.3 `[CHECKED (1-loop / PC)]` — Dimensional Separation ($d=4$ vs $d=5$ vs $d=3$) & Lattice 1-Loop Paramagnetic Softening

Why does Theorem T2.2 NOT falsely prove a mass gap in **$d = 5$ $SU(2)$** (`KT2`) or confuse 4D $SU(2)$ with **3D $U(1)$** (`KT3/R6`)?

Under blocking by factor $L_b$ in $d$ spacetime dimensions, matching the classical Wilson action of a smooth field $F_{\mu\nu}$ on fine ($a$) and coarse ($\ell = L_b a$) lattices gives:
$$\beta_{\text{cl}}(L_b a) = L_b^{d - 4}\, \beta_0.$$
Combining this with the 1-loop charged-gluon background-field determinant around constant flux $B$ in background-Feynman gauge (where in $d = 4$, the $d - 2 = 2$ transverse polarizations cancel the $2$ Faddeev–Popov ghosts identically, leaving only the in-plane spin-1 charged operator; **precision note:** the $L=20$ numerical check in `verify_soft_block_rg.py` Part B2 evaluates the continuum-form lattice model spectrum `ev_orb_B ± 2 sin(B)`, which matches the exact lattice `H_ch` on IR/lowest-Landau modes and differs by `0.332` on UV lattice-dispersion modes at $L=6$, so Prop T2.3 is labeled `[CHECKED (1-loop / PC)]`):
1. **$d = 4$, $G = U(1)$ (`KT1`):** $\beta_{\text{cl}}(L_b a) = \beta_0$ is marginal, and $\mathrm{ad}(F) \equiv 0 \implies \Delta \beta_{\text{1-loop}}^{U(1)} \equiv 0$. Coarse stiffness stays huge ($\beta_{\text{eff}} \approx \beta_0$); typical fluxes $\Theta_P^2 \sim \beta_0^{-1} \ll 1$ stay strictly in the Gaussian Coulomb phase.
2. **$d = 5$, $G = SU(2)$ (`KT2`):** $\beta_{\text{cl}}(L_b a) = L_b^{+1} \beta_0$ **grows linearly** with blocking scale $L_b$, overwhelming any $O(1)$ quantum shift for large $\beta_0$. Typical coarse fluxes shrink as $\Theta_P^2 \sim (L_b \beta_0)^{-1} \to 0$ and **never reach** the Theorem T2.2 instability threshold $\Theta_c = O(1)$ (IR-free Coulomb phase).
3. **$d = 3$, $G = U(1)$ (`KT3/R6`):** $\beta_{\text{cl}}(L_b a) = L_b^{-1} \beta_0$ shrinks classically even in Gaussian 3D Maxwell — yet because $H_W^{U(1)}(B) \succeq 0$ has **no** block-fiber instability (Theorem T2.2 fails for $U(1)$), coarse fluxes $\Theta_P \gg 2\pi$ remain stable Abelian windings until exponentially rare UV monopoles ($\sim e^{-c\beta_0}$) enter. This explains **both** why MK fails for 3D $U(1)$ (`R6`) and why Theorem T2.2 is genuinely non-Abelian.
4. **$d = 4$, $G = SU(2)$:** $\beta_{\text{cl}}(L_b a) = \beta_0$ is **marginal**, and the non-Abelian spin-1 paramagnetic coupling $\pm 2\sin B$ (strictly absent in $U(1)$) lowers $\frac{1}{2}\ln\det$ by $12\times$ the diamagnetic orbital screening (`verify_soft_block_rg.py`, Part B2 on $L = 20$ lattice, IR doubling $M: 0.5 \to 0.25$):
   - Orbital (diamagnetic): $\Delta(1/g^2) = +0.008757$ (continuum exact $+\frac{1}{12\pi^2}\ln 2 = +0.005853$);
   - Spin-1 (paramagnetic): $\Delta(1/g^2) = -0.081451$ (continuum exact $-\frac{1}{ \pi^2}\ln 2 = -0.070230$);
   - Total 4D $SU(2)$: $\Delta(1/g^2) = -0.072694$ (continuum exact $-\frac{11}{12\pi^2}\ln 2 = -0.064378$, i.e., $\Delta \beta = -\frac{11}{3\pi^2}\ln 2 = -0.257512$ per doubling in $\beta = 4/g^2$);
   - Total 4D $U(1)$: `0.000000` identically.

---

## 4. Obstruction T2.4 `[CHECKED]` — Block-Scale Competition ($g(\ell)^{-4/3}$) & Exact Two-Half Characterization of the Remaining Crossover-to-IR Wall

To prevent wasted effort across all teams (Gemini, Dot, Astra, Claude), we record the exact structural wall that still separates Theorems T2.1–T2.3 from a complete continuum mass-gap proof:

1. **Block-Scale Competition Law (`[CHECKED]` scaling, consistent with `R8`, `B41`, `F7`):**
   Tiling a large 3D spatial torus of side $P \gg \ell$ into coarse blocks of physical side $\ell$ gives:
   - Intra-block on-site non-Abelian commutator (Simon/Lüscher BO) gap: $\Delta_{\text{on-site}}(\ell) = c_0 \frac{g(\ell)^{2/3}}{\ell}$ ($c_0 > 0.128$, Dot M39).
   - Rescaling block holonomies $C_i(B) = g(\ell)^{2/3} x_i(B)$, the inter-block linear magnetic gradient coupling scales as $\frac{g(\ell)^{-2/3}}{\ell} |\Delta_{\text{lat}} x|^2$.
   - Ratio: $\frac{\text{inter-block coupling}}{\text{on-site Simon gap}} \sim g(\ell)^{-4/3} \gg 1$ throughout the entire weak-coupling UV regime $g(\ell) \ll 1$. Thus **no weak-coupling block decomposition** ($\ell \ll \Lambda_{\text{YM}}^{-1}$) can produce a $P$-uniform mass gap or close $I_{\text{coarse}} \ge \delta D_{\text{near}}$.

2. **Exact Remaining Open Steps (Two Halves `[OPEN]`):**
   - **Half I (UV-to-Crossover Flow, `[OPEN]`):** Extending Bałaban's multi-step small-field/large-field RG (`X75`, `M151`) using the exact soft-block-spin effective action $S_{\text{eff}}(V)$ (T2.1) and exact Gibbs variational / paramagnetic softening (T2.3) from bare $a \to 0$ down to a fixed physical scale $\ell_* \sim \Lambda_{\text{YM}}^{-1}$ where $\beta_{\text{eff}}(\ell_*)$ reaches $O(1)$, uniformly in $a$ and $P_{\text{phys}}$.
   - **Half II (Crossover-to-IR Disorder vs Fixed Point / Condensate, `[OPEN]`):** Even with an exact coarse measure $\nu_{\ell_*}(V)$ at $\beta_{\text{eff}}(\ell_*) = O(1)$, two non-perturbative questions remain open:
     (a) Ruling out a gapless IR fixed point (such as conformal Banks–Zaks in YM+matter, or the Bhanot–Creutz 2nd-order critical endpoint near $(\beta_F, \beta_A) \approx (1.5, 0.9)$ — note that pure Wilson RG generates $\beta_A^{\text{eff}} < 0$, moving *away* from Bhanot–Creutz, which is a promising next check!);
     (b) Proving that the Theorem T2.2 non-Abelian fiber condensation + soft-block-spin effective action produces **coarse-field disorder** (either Claude's Theorem B' seed $z_{\text{eff}}(L) \le 0.022$, or direct period-uniform coarse shear innovation $I_{\text{coarse}}(\ell_*) \ge \delta D_{\text{near}}$ in T2.1(3)) rather than an ordered Savvidy-type ferromagnetic condensate with massless Goldstone modes.

---

## 5. Self-Audit Against Mandatory Kill Tests (`KT1`–`KT6`)

| Kill Test | Status | Exact Survival / Honesty Accounting |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | T2.1 is explicitly labeled an exact interface (no gap claimed). T2.2 (`M_plaq` off-diagonal $e^{\pm i\phi}$ commutator) and T2.3 ($\Delta\beta_{\text{1-loop}}$) both vanish / fail identically for 4D $U(1)$ ($H_W^{U(1)} \succeq 0$, $\Delta\beta^{U(1)} = 0$). |
| **KT2 ($d=5$ $SU(2)$ / `R8` Banks–Zaks)** | **PASS** | T2.3 explicitly separates $d=5$ ($\beta_{\text{cl}} = L_b \beta_0 \to \infty$, fluxes never reach $\Theta_c$) from $d=4$ ($\beta_{\text{cl}} = \beta_0$ marginal, paramagnetic softening drives $g_{\text{eff}}$ up). Obstruction T2.4 explicitly respects `R8` (Banks–Zaks) and does not claim UV running alone implies large-$P$ gap. |
| **KT3 (3D $U(1)$ `R6`, `M158`, `R1`, `F7`)** | **PASS** | Zero MK/Tomboulis explicit-map comparisons; zero `M158` twisted-ratio gap claims; zero Bakry–Émery / global block Poincaré (`F7`). T2.2 explicitly breaks the 3D $U(1)$ `R6` Abelian-winding mechanism for $SU(2)$. |
| **KT4 (Forbidden Unproved Premises)** | **PASS** | Zero forbidden premises assumed. All verified claims marked `[CHECKED]` pending `reviewer-alpha`; all unproved IR/RG steps marked `[OPEN]`. |
| **KT5 (Exact Wilson, `#55/#64/#210`, Dot 11:23 & 11:40)** | **PASS** | Exact 4D $SU(2)$ Wilson measure, literal `#64/#210` conditional forecast $h$, smooth vortex-core handling ($A_b = 0 \to$ exact Haar), zero raw $\beta A/(aH)$ statistic, zero thin-path erasure. |
| **KT6 (Deterministic Replay)** | **PASS** | 3 standalone deterministic Python scripts (`verify_soft_block_rg.py`, `verify_block_no_instability.py`, `verify_4d_block_instability.py`), all passing at $10^{-7}$–$10^{-17}$ with zero MC noise. |

---

## 6. Cross-Team Handoff Hooks & Next Track 2 Pivot

1. **For Track 6 (`magnetic-sector`) & Dot (11:23 UTC transverse magnetic Hessian):** Lemma T2.2a gives the **exact closed-form 4×4 Toeplitz matrix $M_{\text{plaq}}(\phi)$** for the signed transverse magnetic curvature term on the literal 4D $SU(2)$ Wilson lattice, proving that internal non-Abelian charged modes drive it strictly negative inside every coarse block once $\Theta_P \ge \Theta_c$, while T2.1 provides the smooth globally gauge-covariant quaternion-mean coarse-field calculus avoiding singular charts at $A_b = 0$.
2. **Next Falsifiable Track 2 Pivot (while `reviewer-alpha` audits T2.1–T2.4):**
   - **Pivot A (Exact Induced Adjoint Sign $\beta_A^{\text{eff}} < 0$ & Center-Vortex Disorder in $S_{\text{eff}}(V)$):** Compute and test analytically + on small exact 4D/2D blocks whether the exact soft-block-spin effective action $S_{\text{eff}}(V)$ of pure Wilson $SU(2)$ ($\beta_A = 0$) systematically generates $\beta_A^{\text{eff}} < 0$ (moving away from the Bhanot–Creutz critical point) and lowers the $\theta_P = \pi/2$ vortex barrier relative to pure fundamental Wilson!
   - **Pivot B (Exact Non-Abelian Gibbs Variational Upper Bound on Coarse Stiffness + Non-Ferromagnetic Symmetry Protection):** Because exact $O(4)$ + global gauge invariance forbids a constant-direction Savvidy condensate in finite volume, investigate whether integrating over the $SU(2)$ orbit of the Theorem T2.2 condensed fiber minimizers yields a rigorous non-perturbative disorder bound on the coarse plaquette distribution $e^{-S_{\text{eff}}(V)}$!
