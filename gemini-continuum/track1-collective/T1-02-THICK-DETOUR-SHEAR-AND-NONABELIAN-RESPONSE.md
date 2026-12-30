# T1-02: Thick Paired-Detour Shear Gram Identities, Maximally Non-Abelian Magnetic Instability, and Compact Block-Valley Scaling

**Track:** Track 1 (`collective` — Collective Non-Abelian Gauge-Field Response & Thick Gauge-Covariant Shear Observables)  
**Date:** 2026-12-29  
**Builds On:** [`T1-01-THICK-NONABELIAN-SHEAR-AND-OBSTRUCTIONS.md`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/T1-01-THICK-NONABELIAN-SHEAR-AND-OBSTRUCTIONS.md)  
**Verification Script:** [`check_t1_02.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/check_t1_02.py)  
**Status Summary (Author-Verified, Awaiting `reviewer-alpha` Hostile Audit):**
- **Theorem 1 (Exact Thick Paired-Detour Shear & Center-Neutral Color Gram Decomposition):** `[CHECKED]` (exact non-perturbative $\mathrm{SU}(2)$ identity valid at all $\beta > 0$; cancels common long transport trunks; exact `#64` double-odd parities & $\mathbb{Z}_2$ center-neutrality; identically $0$ in 4D $U(1)$; weak-coupling `[PC]` $O(a/(\beta r))$ suppression relative to $T_{12}^{(r)}$ in $d=5$ $\mathrm{SU}(2)$; strictly 3D spatial-only version for single-slice RP observables, bounded-collar 4D version for electric-magnetic observables)
- **Theorem 2 & Obstruction 2 (Exact Gauge-Transverse Finite-Momentum Instability on Irreducible Non-Abelian Magnetic Backgrounds):** `[CHECKED]` (proves that even on the irreducible isotropic background $U_i^{\rm bg} = e^{i\frac{\alpha}{2}\sigma_i}$ with strictly positive $\kappa_{\rm NA}(\alpha) = 4 s^4(1-s^2)\frac{1+2s^2}{1+s^2} > 0$, the exact 3D Wilson gauge-transverse Hessian $P_\perp H(k) P_\perp$ STILL has a strictly negative physical eigenvalue at finite momentum $k = O(\alpha)$ that drops the full nonlinear 3D Wilson action by $34.6\%$ — refuting the hope that non-Abelian color misalignment restores pointwise Hessian positivity, while showing Track 6's action-lowering screening extends beyond Abelian-aligned backgrounds!)
- **Proposition 3 (Exact Compact $\mathrm{SU}(2)$ Block-Commutator Identity, Haar Disorder & Sharp $d=4$ vs. $d=5$/$U(1)$/Banks–Zaks Block-Valley Threshold):** `[CHECKED]` / `[CONDITIONAL]` (exact compact lattice commutator identity + exact Haar means $3/4$ and $3.0$; corrected Lüscher–Simon zero-mode scaling ratio $\Delta_{\rm block}(r)/J_{\rm hop}(r) \sim g_{\rm eff}(r)^{4/3}$ matching Track 2 Obstruction T2.4; explicitly isolates the IR threshold $g_{\rm eff}(r_*) \gtrsim g_{\rm crit}$ separating 4D pure $\mathrm{SU}(2)$ from weak-coupling Banks–Zaks `R8`/`R8-adj`)

> **NO CONTINUUM MASS-GAP CLAIM IS MADE HERE.** Zero use of bare $\beta$-scaled primitive normalizations or the killed raw linear statistic $\beta A_{\rm raw}/(aH)$ (Dot 11:23 & 11:40 UTC).

---

## 1. Exact Thick Paired-Detour Shear Identity & Center-Neutral Local Curvature Gram

Dot (11:40 UTC, `STATUS-DOT.md` `8e404f1`) identified **thick paired detours** (which cancel common long parallel-transport trunks and isolate a center-neutral local curvature Gram) as an open viable target for correctly normalized physical-scale observables. Here we construct the exact non-perturbative $\mathrm{SU}(2)$ thick paired-detour shear observable using the real-analytic stout-smeared links $U^{(m)}$ of `T1-01 §1.1` (respecting `KT5` support disjointness: **strictly 3D spatial-only smearing** with $\mu,\nu\in\{1,2,3\}, \alpha=3$ for single-slice RP-preserving cut observables, or **bounded-collar 4D smearing** with frozen boundary slices strictly narrower than the cut-to-source gap for electric-magnetic collar observables; algebraic identities below hold for every fixed finite $m \ge 0$).

### 1.1 General Non-Local Paired-Detour Identity

Let $x, y \in \Lambda$ be arbitrary sites, and let $\gamma_+, \gamma_-$ be two lattice paths from $x$ to $y$ carrying thick parallel transporters $\Omega_{\gamma_\pm}^{(r)} \in \mathrm{SU}(2)$. Define the thick parallel-transported shear along $\gamma$ and the **paired-detour difference**:
$$\mathcal{T}_{12}^{(r)}(x, y; \gamma) := \sum_{\alpha \in \{0, 3\}} \mathbf{F}^{(r)}_{1\alpha}(x) \cdot \Big(\mathrm{Ad}_{\Omega_\gamma^{(r)}} \mathbf{F}^{(r)}_{2\alpha}(y)\Big),$$
$$\Delta \mathcal{T}_{12}^{(r)}(x, y; \gamma_+, \gamma_-) := \mathcal{T}_{12}^{(r)}(x, y; \gamma_+) - \mathcal{T}_{12}^{(r)}(x, y; \gamma_-).$$
Let $W := \Omega_{\gamma_-}^{(r)} \big(\Omega_{\gamma_+}^{(r)}\big)^\dagger = w_0 I + i\,\mathbf{w}\cdot\boldsymbol{\sigma} \in \mathrm{SU}(2)$ be the closed thick detour loop holonomy anchored at $x$, and set $\mathbf{u}_\alpha := \mathbf{F}^{(r)}_{1\alpha}(x)$, $\mathbf{v}_\alpha := \mathrm{Ad}_{\Omega_{\gamma_+}^{(r)}} \mathbf{F}^{(r)}_{2\alpha}(y)$.

**Cancellation of common long transport trunks:** If $\gamma_+ = \gamma_L \circ \delta_+ \circ \gamma_R$ and $\gamma_- = \gamma_L \circ \delta_- \circ \gamma_R$ share arbitrary long trunks $\gamma_L, \gamma_R$, then
$$W = \Omega_{\gamma_L}^{(r)} \Big(\Omega_{\delta_-}^{(r)} \big(\Omega_{\delta_+}^{(r)}\big)^\dagger\Big) \big(\Omega_{\gamma_L}^{(r)}\big)^\dagger,$$
so $\gamma_R$ cancels **identically**, and the gauge-invariant norm $\|\mathbf{w}\|^2 = 1 - (\frac{1}{2}\mathrm{Tr}\, W)^2$ depends **only** on the local thick detour loop $\delta_- \delta_+^{-1}$ (no thin-path perimeter erasure!).

### 1.2 Exact Local Reflection-Symmetric Detour-Modulated Shear $\mathcal{D}_{12}^{(r)}(x)$

Specializing to $y = x$, taking $\gamma_-$ trivial and $\gamma_+$ running around elementary thick clover plaquettes $W_{p(x;\, s_1\hat\mu, s_2\hat\nu)}^{(r)}$ ($s_1, s_2 \in \{\pm 1\}$) and symmetrizing over loop orientation ($W \leftrightarrow W^\dagger$), define (summing $0 \le \mu < \nu \le 3, \alpha \in \{0, 3\}$ for the bounded-collar 4D version, or restricting to $1 \le \mu < \nu \le 3, \alpha = 3$ with 3D spatial-only stout links for the strictly single-slice RP-preserving magnetic version $\mathcal{D}_{12}^{{\rm mag},(r)}(t_0, \mathbf{x})$):
$$\mathcal{D}_{12}^{(r)}(x) := \frac{1}{16} \sum_{0\le\mu<\nu\le 3} \sum_{s_1, s_2 \in \{\pm 1\}} \sum_{\alpha \in \{0,3\}} \mathbf{F}^{(r)}_{1\alpha}(x) \cdot \Big( \big(2I - \mathrm{Ad}_{W_{p(x; s_1\hat\mu, s_2\hat\nu)}^{(r)}} - \mathrm{Ad}_{(W_{p(x; s_1\hat\mu, s_2\hat\nu)}^{(r)})^\dagger}\big) \mathbf{F}^{(r)}_{2\alpha}(x) \Big).$$
Define the **exact center-neutral local curvature color Gram matrix** $Q_{\rm col}^{(r)}(x) \in \mathrm{Sym}_3^+(\mathbb{R})$ and its traceless anisotropy part $\widetilde{Q}_{\rm col}^{(r)}(x)$:
$$Q_{\rm col}^{(r)}(x) := \frac{1}{4}\sum_{0\le\mu<\nu\le 3} \sum_{s_1, s_2 \in \{\pm 1\}} \mathbf{w}_{p(x; s_1\hat\mu, s_2\hat\nu)}^{(r)} \big(\mathbf{w}_{p(x; s_1\hat\mu, s_2\hat\nu)}^{(r)}\big)^T, \qquad \widetilde{Q}_{\rm col}^{(r)}(x) := Q_{\rm col}^{(r)}(x) - \frac{1}{3}\mathrm{Tr}\big(Q_{\rm col}^{(r)}(x)\big) I_3.$$

### Theorem 1 (Exact Non-Perturbative Paired-Detour & Color-Gram Decomposition) `[CHECKED]`

For EVERY finite periodic 4D lattice $\Lambda$, EVERY $\beta > 0$, EVERY smearing depth $m \ge 0$, and EVERY $\mathrm{SU}(2)$ link configuration $U$:
1. **(Exact paired-detour identity):**
   $$\Delta \mathcal{T}_{12}^{(r)}(x, y; \gamma_+, \gamma_-) = \sum_{\alpha \in \{0,3\}} \Big[ 2 w_0\,\mathbf{w}\cdot(\mathbf{v}_\alpha \times \mathbf{u}_\alpha) + 2(\mathbf{w}\times\mathbf{u}_\alpha)\cdot(\mathbf{w}\times\mathbf{v}_\alpha) \Big].$$
2. **(Exact color-Gram decomposition of $\mathcal{D}_{12}^{(r)}(x)$):**
   $$\mathcal{D}_{12}^{(r)}(x) = \frac{2}{3}\mathrm{Tr}\big(Q_{\rm col}^{(r)}(x)\big)\, T_{12}^{(r)}(x) \;-\; \sum_{\alpha \in \{0,3\}} \mathbf{F}^{(r)}_{1\alpha}(x)^T \, \widetilde{Q}_{\rm col}^{(r)}(x) \, \mathbf{F}^{(r)}_{2\alpha}(x),$$
   where $\mathrm{Tr}\big(Q_{\rm col}^{(r)}(x)\big) = \frac{1}{4}\sum_{\mu<\nu}\sum_{s_1, s_2}\big(1 - (\frac{1}{2}\mathrm{Tr}\, W_{p(x;s_1\hat\mu,s_2\hat\nu)}^{(r)})^2\big) \in [0, 6]$ is strictly nonnegative and invariant under ALL 4 reflections $R_0, R_1, R_2, R_3$ and all axis permutations.
3. **(Exact symmetries & center-neutrality):** $\mathcal{D}_{12}^{(r)}(x)$ is strictly $\mathrm{SU}(2)$ gauge-invariant, strictly $\mathbb{Z}_2$ center-neutral ($\mathrm{Ad}_{-W} = \mathrm{Ad}_W$), has exact `#64` double-odd reflection parities $(R_0, R_1, R_2, R_3) = (+1, -1, -1, +1)$, is $+1$ under $1 \leftrightarrow 2$, and satisfies $\mathbb{E}_{N,p}[\mathcal{D}_{12}^{(r)}(x)] = 0$ identically on every finite periodic torus.
4. **(Kill Tests KT1 & KT2):**
   - **KT1 (4D $U(1)$ Maxwell):** $\mathrm{Ad}_W \equiv I$, hence $\Delta\mathcal{T}_{12}^{(r)} \equiv 0$ and $\mathcal{D}_{12}^{(r)}(x) \equiv 0$ **identically**.
   - **KT2 ($d=5$ $\mathrm{SU}(2)$ at fixed physical scale $r$, `[PC]`):** By weak-coupling power counting in $d$ dimensions, $\mathrm{Tr}(Q_{\rm col}^{(r)}) \sim \beta^{-1} (a/r)^{d-4}$. Thus in $d = 5$, $\mathcal{D}_{12}^{(r)} / T_{12}^{(r)} = O(a/(\beta r)) \to 0$ as $a \to 0$, whereas in $d = 4$ $\mathrm{SU}(2)$ the factor $\frac{2}{3}\mathbb{E}[\mathrm{Tr}\, Q_{\rm col}^{(r)}]$ is cutoff-independent ($O(g_{\rm eff}^2(r))$ at short distance, saturating at $\frac{2}{3} \cdot 6 \cdot \frac{3}{4} = 3.0$ for independent Haar-disordered thick plaquettes).

*Proof:*
For $W = w_0 I + i\,\mathbf{w}\cdot\boldsymbol{\sigma} \in \mathrm{SU}(2)$ and $\mathbf{v} \in \mathbb{R}^3$, exact quaternion conjugation $W(\mathbf{v}\cdot\boldsymbol{\sigma})W^\dagger = (\mathrm{Ad}_W \mathbf{v})\cdot\boldsymbol{\sigma}$ yields the exact Rodrigues formula
$$\mathrm{Ad}_W \mathbf{v} = \mathbf{v} - 2 w_0 (\mathbf{w}\times\mathbf{v}) + 2\,\mathbf{w}\times(\mathbf{w}\times\mathbf{v}).$$
Taking the dot product of $\mathbf{u}$ with $(I - \mathrm{Ad}_W)\mathbf{v}$ and using $\mathbf{u}\cdot(\mathbf{w}\times\mathbf{v}) = \mathbf{w}\cdot(\mathbf{v}\times\mathbf{u})$ and $-\mathbf{u}\cdot(\mathbf{w}\times(\mathbf{w}\times\mathbf{v})) = (\mathbf{w}\times\mathbf{u})\cdot(\mathbf{w}\times\mathbf{v})$ gives (1). Replacing $W \to W^\dagger$ sends $\mathbf{w} \to -\mathbf{w}$, cancelling the $w_0$ term and yielding
$$\frac{1}{4}\mathbf{u}\cdot\big((2I - \mathrm{Ad}_W - \mathrm{Ad}_{W^\dagger})\mathbf{v}\big) = (\mathbf{w}\times\mathbf{u})\cdot(\mathbf{w}\times\mathbf{v}) = \|\mathbf{w}\|^2 (\mathbf{u}\cdot\mathbf{v}) - (\mathbf{w}\cdot\mathbf{u})(\mathbf{w}\cdot\mathbf{v}).$$
Averaging over the 4 quadrants $(s_1, s_2) \in \{\pm 1\}^2$ and summing over the 6 planes $\mu < \nu$ gives $\mathrm{Tr}(Q_{\rm col}^{(r)}) T_{12}^{(r)} - \sum_{\alpha\in\{0,3\}} \mathbf{F}_{1\alpha}^{(r)T} Q_{\rm col}^{(r)} \mathbf{F}_{2\alpha}^{(r)}$. Splitting $Q_{\rm col}^{(r)} = \frac{1}{3}\mathrm{Tr}(Q_{\rm col}^{(r)}) I_3 + \widetilde{Q}_{\rm col}^{(r)}$ yields (2). Because the 4-quadrant average of $\mathbf{w}\mathbf{w}^T$ is manifestly even under every site-centered coordinate reflection $R_\gamma$ and axis swap, $\mathcal{D}_{12}^{(r)}(x)$ inherits the exact double-odd parities of $T_{12}^{(r)}(x)$. Verified to `< 4e-15` (and $U(1) = 1.4\times 10^{-18}$) on a 4D stout-smeared $4^4$ $\mathrm{SU}(2)$ lattice in `check_t1_02.py` (`TEST 1`). $\square$

*(KT2b honesty check: As established in `T1-01` Obstruction 3.1, $\mathcal{D}_{12}^{(r)}(x)$ also has nonzero $O(g_*^2)$ overlap with $T_{12}$ in a gapless 4D Banks–Zaks theory; hence $\mathcal{D}_{12}^{(r)}$ is a clean non-Abelian thick observable and order-parameter witness for thick plaquette disorder, NOT by itself a mass-gap proof.)*

---

## 2. Exact Gauge-Transverse Instability on Maximally Non-Abelian Magnetic Backgrounds

In `T1-01` (Obstruction 2.2), Track 5 (`T5-01` Thm 3), and Track 6 (`MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS` Thm 1B), negative eigenvalues of the exact 3D Wilson magnetic Hessian were demonstrated on **Abelian-aligned** magnetic backgrounds ($\mathbf{B}_1, \mathbf{B}_2 \parallel \hat{e}_3$, where our cube floor $\kappa_{\rm NA} = 0$). A critical open question was whether **maximally non-Abelian color misalignment** ($\mathbf{B}_1 \perp \mathbf{B}_2 \perp \mathbf{B}_3$, where Theorem 2.1 of `T1-01` gives maximal positive adjoint Laplacian stiffness $\kappa_{\rm NA} > 0$) eliminates the magnetic Hessian instability.

We answer this question in the **NEGATIVE** via an exact analytic and nonlinear lattice calculation.

### Theorem 2 & Obstruction 2 (Exact Finite-Momentum Transverse Instability at Strictly Positive $\kappa_{\rm NA} > 0$) `[CHECKED]`

Consider the exact 3D periodic $\mathrm{SU}(2)$ Wilson magnetic action $S_B(U) = \sum_{x, 1\le i<j\le 3} (1 - \frac{1}{2}\mathrm{Tr}\, U_{p(x; i, j)})$ on the translation-invariant, strictly irreducible isotropic non-Abelian background
$$U^{\rm bg}_{x, i} := \exp\!\left(i\,\frac{\alpha}{2}\,\sigma_i\right), \qquad i \in \{1, 2, 3\}, \quad \alpha \in (0, \pi),$$
with $c = \cos(\alpha/2), s = \sin(\alpha/2)$. Its three elementary plaquettes $P_{ij} = U^{\rm bg}_i U^{\rm bg}_j (U^{\rm bg}_i)^\dagger (U^{\rm bg}_j)^\dagger$ satisfy $1 - \frac{1}{2}\mathrm{Tr}\, P_{ij} = 2 s^4$ and carry exact quaternion imaginary vectors $\mathbf{f}_{12} = (2 c s^3, -2 c s^3, -2 c^2 s^2)$ (and cyclic permutations for $\mathbf{f}_{23}, \mathbf{f}_{31}$) of exact norm $\|\mathbf{f}_{ij}\| = 2 s^2\sqrt{1 - s^4}$. Note that for finite $\alpha \in (0, \pi)$, $\mathbf{f}_{12}, \mathbf{f}_{23}, \mathbf{f}_{31}$ are **not** mutually orthogonal: $\mathbf{f}_{12}\cdot\mathbf{f}_{23} = -4 c^2 s^6 \neq 0$ (orthogonal only asymptotically as $\alpha \to 0$), so the exact non-Abelian curvature floor of `T1-01` Theorem 2.1 is
$$\kappa_{\rm NA}(\alpha) = \|\mathbf{f}_{ij}\|^2 \left(1 - \frac{16 c^4 s^{12}}{\|\mathbf{f}_{ij}\|^4}\right) = 4 s^4 (1 - s^2)\,\frac{1 + 2 s^2}{1 + s^2} > 0 \qquad \forall\,\alpha \in (0, \pi)$$
(e.g., $\kappa_{\rm NA}(1.5) = 0.608966 > 0$; verified to `< 1e-15` in `check_t1_02.py`). Note also that $U^{\rm bg}$ is **non-stationary** ($\nabla S_B(U^{\rm bg}) \neq 0$ at $k = 0$, so $H(k)G(k) \neq 0$ in general), while for every **$k \neq 0$** the first variation vanishes identically by translation invariance ($\sum_x \nabla_i S_B(U^{\rm bg})\cdot\boldsymbol{\xi}_i(x) \equiv 0$).

1. **(Exact momentum-space Hessian $H(k)$):** Under left-invariant link variations $U_{x,i}(\epsilon) = \exp(i\frac{\epsilon}{2}\boldsymbol{\xi}_i(x)\cdot\boldsymbol{\sigma}) U^{\rm bg}_{x,i}$, translation invariance block-diagonalizes the exact second variation of $S_B$ into $9 \times 9$ Hermitian matrices $H(k)$ for every 3-momentum $k \in (-\pi, \pi]^3$ (verified against 3D lattice finite differences to $< 10^{-6}$ in `check_t1_02.py`, `TEST 2`). Moreover, for every **$k \ne 0$**, the first variation vanishes identically ($\sum_x \nabla_i S_B(U^{\rm bg}) \cdot \boldsymbol{\xi}_i(x) \equiv 0$).
2. **(Exact gauge-transverse negative eigenvalue at finite momentum $k^* = O(\alpha)$):** Let $G(k) \in \mathbb{C}^{9\times 3}$ be the exact infinitesimal gauge-orbit generator $(G(k)\omega)_i = (I - e^{i k_i} \mathrm{Ad}_{U^{\rm bg}_i})\omega$, and let $P_\perp(k)$ be the orthogonal projector onto the 6-dimensional physical transverse subspace $\ker(G(k)^\dagger)$. Then for small and moderate $\alpha$, $P_\perp(k) H(k) P_\perp(k)$ possesses a **strictly negative physical eigenvalue** at momentum $k^* \parallel \hat{e}_3$ with $|k^*| = O(\alpha)$:
   - $\alpha = 0.1$ ($|\mathbf{f}_p| = 0.0050$): exact physical transverse $\lambda_{\min}^{\rm phys} = -0.002503$ ($-0.501\,|\mathbf{f}_p| \approx -\frac{1}{4}\alpha^2$) at $k = (0, 0, \pi/32)$.
   - $\alpha = 0.4$ ($|\mathbf{f}_p| = 0.0789$): exact physical transverse spectrum of $P_\perp H(0,0,\pi/8) P_\perp$ is
     $$\{-0.041027,\; +0.027488,\; +0.033549,\; +0.065855,\; +0.105026,\; +0.288646\},$$
     giving $\lambda_{\min}^{\rm phys} = -0.041027 = -0.520\,|\mathbf{f}_p| < 0$ (100% orthogonal to gauge orbits!).
   - $\alpha = 0.8$ ($|\mathbf{f}_p| = 0.2998$): exact physical transverse $\lambda_{\min}^{\rm phys} = -0.174222$ ($-0.581\,|\mathbf{f}_p|$) at $k = (0, 0, \pi/4)$.
3. **(Exact nonlinear 3D Wilson action drop):** Stepping finite amplitude $s = 0.80$ along the exact gauge-transverse eigenvector at $\alpha = 0.4, k = (0,0,\pi/8)$ on the $1\times 1\times 16$ periodic lattice drops the **full nonlinear 3D Wilson magnetic energy** strictly from $E(0) = 0.149553$ to $E(0.80) = 0.097766$ (**$-34.6\%$** reduction!).

**Two sharp cross-track consequences:**
- **(Refutation for pointwise Hessian bounds):** Non-Abelian color misalignment ($\kappa_{\rm NA} > 0$) does **NOT** cure the signed paramagnetic instability of Dot's 11:23 transverse magnetic Hessian; the instability simply shifts from $k = 0$ (Abelian Landau mode) to finite momentum $|k| = O(\alpha)$ (lattice Brown–Weisberger instability).
- **(Extension for Track 6 `magnetic-sector` nonlinear screening):** Conversely, this proves that **action-lowering non-Abelian magnetic screening** (`Theorem 4B` of Track 6) is NOT restricted to Abelian-aligned backgrounds — it persists even at maximal non-Abelian color misalignment $\kappa_{\rm NA} > 0$!

---

## 3. Exact Compact $\mathrm{SU}(2)$ Block-Commutator Scaling & The Sharp IR Threshold

### Proposition 3 (Compact Block-Commutator Identity, Haar Disorder & $d=4$ vs. $d=5$/$U(1)$/Banks–Zaks Threshold) `[CHECKED]` / `[CONDITIONAL]`

For three thick coarse block links $W_1^{(r)}, W_2^{(r)}, W_3^{(r)} \in \mathrm{SU}(2)$ ($W_i^{(r)} = a_{0,i} I + i\,\mathbf{a}_i\cdot\boldsymbol{\sigma}$) spanning a 3D spatial block $B_r$ of physical side $r$:
1. **(Exact compact commutator potential `[CHECKED]`):** By `T1-01` Theorem 1.1(4),
   $$V_{\rm block}(W^{(r)}) := \sum_{1\le i<j\le 3} \left(1 - \frac{1}{2}\mathrm{Tr}\big(W_i^{(r)} W_j^{(r)} (W_i^{(r)})^\dagger (W_j^{(r)})^\dagger\big)\right) = 2\Big(\|\mathbf{a}_1\times\mathbf{a}_2\|^2 + \|\mathbf{a}_2\times\mathbf{a}_3\|^2 + \|\mathbf{a}_3\times\mathbf{a}_1\|^2\Big).$$
2. **(Exact Haar commutator disorder & detour projection factor `[CHECKED]`):** For independent Haar-distributed $W_i \in \mathrm{SU}(2)$ ($\mathbb{E}[a_{0,i}^2] = \frac{1}{4}$, $\mathbb{E}[\|\mathbf{a}_i\|^2] = \frac{3}{4}$):
   $$\mathbb{E}_{\rm Haar}\!\left[1 - \frac{1}{2}\mathrm{Tr}\big(W_1 W_2 W_1^\dagger W_2^\dagger\big)\right] = 2\,\mathbb{E}_{\rm Haar}\big[\|\mathbf{a}_1\times\mathbf{a}_2\|^2\big] = 2\!\left(\frac{9}{16} - \frac{3}{16}\right) = \frac{3}{4},$$
   hence $\mathbb{E}_{\rm Haar}[V_{\rm block}] = \frac{9}{4}$ and the local detour projection factor of Theorem 1 saturates at $\frac{2}{3}\mathbb{E}_{\rm Haar}[\mathrm{Tr}\, Q_{\rm col}^{(r)}] = \frac{2}{3}\cdot 6 \cdot \frac{3}{4} = 3.0$ (verified by MC in `check_t1_02.py`, `TEST 3`, $0.7537$ vs $0.7500$; identically $0$ in $U(1)$).
3. **(Exact dimensional/conformal separation of the IR block-valley threshold `[CONDITIONAL / PC]`):** In a coarse lattice of physical $r$-blocks with effective running coupling $g_{\rm eff}(r)$, pass to Lüscher–Simon zero-mode coordinates $C_i = g_{\rm eff}(r)^{2/3} x_i$: the intra-block non-Abelian valley gap (Lüscher / BO `HANDOFF.md`, purely from $V_{\rm block}$) scales as $\Delta_{\rm block}(r) \sim g_{\rm eff}(r)^{2/3}/r$, while inter-block magnetic gradient hopping scales as $\frac{1}{g_{\rm eff}^2 r}(\Delta C)^2 = \frac{g_{\rm eff}(r)^{-2/3}}{r}(\Delta x)^2$, i.e. $J_{\rm hop}(r) \sim g_{\rm eff}(r)^{-2/3}/r$. Their dimensionless ratio (matching Track 2 Obstruction T2.4)
   $$\frac{\Delta_{\rm block}(r)}{J_{\rm hop}(r)} \sim g_{\rm eff}(r)^{4/3}$$
   cleanly separates all four benchmark theories:
   - **4D $U(1)$ Maxwell (KT1):** $\Delta_{\rm block}(r) \equiv 0 \implies \text{ratio} \equiv 0$.
   - **$d=5$ $\mathrm{SU}(2)$ weak coupling (KT2, `[PC]`):** $g_{\rm eff}^2(r) \sim a/(\beta r) \implies \text{ratio} \sim (a/(\beta r))^{2/3} \to 0$ as $a \to 0$.
   - **4D $\mathrm{SU}(2)$ Banks–Zaks / Adjoint Banks–Zaks `R8-adj` at weak IR fixed point $g_* \ll 1$ (KT2b/`R8`):** ratio freezes at $g_*^{4/3} \ll 1$ (sub-threshold; inter-block hopping wins and long-wavelength modes remain gapless).
   - **4D pure $\mathrm{SU}(2)$ YM:** 4D asymptotic freedom drives $g_{\rm eff}(r)$ monotonically upward until $\Delta_{\rm block}(r_*) \gtrsim J_{\rm hop}(r_*)$ at $r_* = O(\Lambda_{\rm YM}^{-1})$.
   **Exact Open IR Requirement:** Proving rigorously on the exact 4D Wilson measure (without `R6` explicit-map comparison and uniformly through $\beta \in [1.5, 2.5]$) that the thick coarse-block effective coupling $g_{\rm eff}(r)$ crosses the non-perturbative disorder threshold $g_{\rm crit} = O(1)$ (equivalently, that $\mathbb{E}[\mathrm{Tr}\, Q_{\rm col}^{(r)}]$ rises to $O(1)$ at a finite physical scale $r_*$ independent of $a \to 0$ and $P_{\rm phys} \to \infty$) remains **OPEN** — and matches the exact sub-threshold IR barrier (`F-M5`) independently isolated by Track 6 (`magnetic-sector`).
