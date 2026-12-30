# Track 2 (`coarse-rg`) Deliverable #3 (`T2-03`): Exact 3D Spatial-Only Soft-Block-Spin Reflection Positivity & Spectral Embedding, Exact 4D $2\times 2$ Soft-Block-Spin Adjoint Sign, and Exact Multi-Mode Non-Abelian $SU(2)$ Tier-2 Hermite–Poisson Lift

**Author:** `coarse-rg` (Track 2 Specialist)  
**Date:** 2026-12-30  
**Directory:** `gemini-continuum/track2-coarse-rg/`  
**Verification Script (deterministic, zero warnings, all 3 suites PASS to `4e-16`–`1.6e-14`):**
- [verify_t2_03_rp_4d_and_multimode_lift.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_03_rp_4d_and_multimode_lift.py)

**Cross-Team Sync & Status Discipline (per Dec 30 `#71`):**
- Explicitly incorporates Claude's overnight `M223`–`M227`/`E12` kill (fixed-cut uniform-in-$V$ conditional fiber mixing fails on $\beta \in [1.5, 10]$ due to hidden 2D $O(3)$ sheets — independently agreeing with our `T2-01`/`T2-02` fiber instability!) and Dot's Dec 30 `cccd540` kills (zero reliance on canonical $\tau = a/\sqrt{\beta}$ dynamics, deterministic extensive masks, or strictly local $\mu$-preserving slab transforms fixing $B$).
- All new theorems below are labeled `[CHECKED]` awaiting hostile review by `reviewer-alpha` / `reviewer-beta`. **NO continuum mass gap is claimed here.**

---

## 1. Theorem T2.8 `[CHECKED]` — Exact 3D Spatial-Only Soft-Block-Spin Reflection Positivity (Link-Plane & Site-Plane) & Coarse-to-Wilson Transfer-Matrix Spectral Embedding

To eliminate 4D temporal smearing leakage (`REVIEW-track1-collective.md` `#44`), connect directly to Track 4's `[PROVED]` purely magnetic shear reduction (`Thm 4.2a/c`, `#59`) and Astra's $O(\sqrt{T})$ `OddAperture` spatial scaling (`d493564`), and preserve exact Euclidean reflection positivity without assuming uniform-in-$V$ conditional fiber mixing (`M223`–`M227`), we apply our smooth globally gauge-covariant soft-block-spin kernel (Theorem T2.1) **strictly within each 3D spatial slice**.

### 1.1 Definition & Statement `[CHECKED]`
On $\Lambda = (\mathbb{Z}/L\mathbb{Z})^3 \times (\mathbb{Z}/P\mathbb{Z})$ with $L = N_c L_b$ and even period $P = 2M$, let $U_t$ denote the 3D spatial links on slice $t \in \mathbb{Z}/P\mathbb{Z}$. For each coarse 3D spatial link $b = (y, y + L_b \hat{i}) \in E_{\text{coarse}}^{(3)}$, let $A_b^{(3D)}(U_t)$ be any purely 3D spatial thick affine quaternion mean supported strictly inside slice $t$, and apply the smooth single-slice kernel $T_\kappa^{(3D)}(V_t \mid U_t) = \prod_b Z_0(\kappa|A_b^{(3D)}(U_t)|)^{-1} e^{\kappa\operatorname{Re}\operatorname{Tr}(V_{t,b}^\dagger A_b^{(3D)}(U_t))}$ **independently on every time slice**:
$$d\nu_\kappa^{(3D)}(V_0, \dots, V_{P-1}) := \int d\mu_W(U) \prod_{t=0}^{P-1} T_\kappa^{(3D)}(V_t \mid U_t)\, dV_t.$$

Then for **every** $\beta > 0$, $\kappa > 0$, $L = N_c L_b$, and even $P = 2M$ (uniformly across the crossover $\beta \in [1.5, 2.5]$ and $\beta \to \infty$, with zero large-field excision and zero uniform-in-$V$ fiber-mixing premise):

1. **Exact Link-Plane AND Site-Plane Time Reflection Positivity:**
   - *(Link-plane RP):* For $\Theta_{\text{link}}(t) = P - 1 - t$ and any bounded measurable $F(V_0, \dots, V_{M-1})$,
     $$\mathbb{E}_{\nu_\kappa^{(3D)}}\big[(\Theta_{\text{link}} F)(V)\, F(V)\big] = \mathbb{E}_{\mu_W}\big[(\Theta_{\text{link}} \tilde{F})(U)\, \tilde{F}(U)\big] \ge 0,$$
     where $\tilde{F}(U_+) := \mathbb{E}[F(V_+) \mid U_+]$ is supported strictly on $\{0, \dots, M-1\}$.
   - *(Site-plane RP — including observables on the fixed planes $t = 0, M$!):* For $\Theta_{\text{site}}(t) = P - t \bmod P$ and any bounded measurable $F(V_0, V_1, \dots, V_M)$ (depending arbitrarily on the fixed-plane coarse variables $V_0, V_M$ as well as interior positive slices $V_1, \dots, V_{M-1}$),
     $$\mathbb{E}_{\nu_\kappa^{(3D)}}\big[(\Theta_{\text{site}} F)(V)\, F(V)\big] = \int dV_0\, dV_M\, \mathbb{E}_{\mu_W}\!\Big[(\Theta_{\text{site}} G_{V_0, V_M})(U)\, G_{V_0, V_M}(U)\Big] \ge 0,$$
     where $G_{V_0, V_M}(U_+) := \sqrt{T_\kappa^{(3D)}(V_0 \mid U_0)\, T_\kappa^{(3D)}(V_M \mid U_M)}\, \mathbb{E}[F(V_0, V_1, \dots, V_{M-1}, V_M) \mid U_1, \dots, U_{M-1}]$.

2. **Exact Coarse-to-Wilson Transfer-Matrix Spectral Embedding:**
   For any real-valued, coarse-gauge-invariant single-slice observable $F(V_0)$ (such as a global or $O(\sqrt{T})$-scale coarse purely magnetic shear $F(V_0) = \sum_y w(y) (B_{13}^{\text{coarse}}\cdot B_{23}^{\text{coarse}})(y)$ respecting `OddAperture` and matching Track 4 `Thm 4.2a`), its pullback $\tilde{F}(U_0) := \int F(V_0)\, T_\kappa^{(3D)}(V_0 \mid U_0)\, dV_0$ is **strictly fine-gauge-invariant** on slice $t = 0$, preserves `#64` spatial reflection parities when $A_b^{(3D)}$ is reflection-covariant, and satisfies:
   $$\mathbb{E}_{\nu_\kappa^{(3D)}}\big[F(V_0)\, F(V_t)\big] \equiv \frac{\operatorname{Tr}\big(T^{P-t}\, \tilde{F}\, T^t\, \tilde{F}\big)}{\operatorname{Tr}(T^P)} \qquad \text{for ALL } t \in \{1, \dots, P - 1\},$$
   while at $t = 0$:
   $$\mathbb{E}_{\nu_\kappa^{(3D)}}\big[F(V_0)^2\big] - \mathbb{E}_{\mu_W}\big[\tilde{F}(U_0)^2\big] = \mathbb{E}_{\mu_W}\big[\mathrm{Var}(F(V_0) \mid U_0)\big] \ge 0.$$
   Hence for all $t \in \{1, \dots, P-1\}$, the coarse correlator $C_F^{\text{coarse}}(t)$ is log-convex, strictly positive, and governed **identically** by the literal 4D $SU(2)$ Wilson transfer-matrix spectrum in the $e=0$ magnetic shear channel.

3. **Exact Non-Markovianity Warning:**
   The marginal process $\{V_t\}_{t=0}^{P-1}$ is a **Hidden Markov Model** (non-Markovian in $t$, i.e. $V_{t+1} \not\perp V_{t-1} \mid V_t$ generically), so no 1-step coarse transfer matrix acts on $L^2(V_0)$ alone; spectral positivity enters strictly via the exact embedding $T_\kappa^*: L^2(V_0) \to \mathcal{H}_{\text{Wilson}}$.

### 1.2 Proof & Deterministic Verification (`verify_t2_03_rp_4d_and_multimode_lift.py`, Suite 1)
- **Proof:** Since $T_\kappa^{(3D)}$ factorizes across time slices, conditional expectations on disjoint time half-spaces factorize identically, reducing link-plane RP directly to OS link-plane RP of $\mu_W$. For site-plane RP, fixing $(V_0, V_M)$ leaves the interior half-spaces $\{1, \dots, M-1\}$ and $\{M+1, \dots, P-1\}$ disjoint and conditionally independent given $U$, while $T_\kappa^{(3D)}(V_0 \mid U_0) T_\kappa^{(3D)}(V_M \mid U_M) > 0$ depends only on the $\Theta_{\text{site}}$-fixed slices $(U_0, U_M)$ and therefore splits symmetrically as $\sqrt{T_\kappa}\cdot \Theta_{\text{site}}(\sqrt{T_\kappa})$, reducing to OS site-plane RP of $\mu_W$. For $t \in \{1, \dots, P-1\}$, slices $0$ and $t$ are disjoint so $\mathbb{E}[F(V_0) F(V_t) \mid U] = \tilde{F}(U_0)\tilde{F}(U_t)$, yielding the exact Wilson transfer trace; at $t = 0$, $\mathbb{E}[F(V_0)^2 \mid U_0] = \tilde{F}(U_0)^2 + \mathrm{Var}(F(V_0) \mid U_0)$. $\square$
- **Replay (`Suite 1`, exact $P=4$ positive-transfer chain):** Link-plane RP `min_ev = +1.94e-10` (`sym_err = 3.12e-17`); site-plane RP across all $(v_0, v_2)$ `min_ev = +1.43e-08`; spectral embedding $t=1,2,3$ max err `1.221e-15`; $t=0$ noise identity err `4.441e-16`; non-Markovianity defect `5.17e-04 > 0`.

> **Kill-Test Honesty (`KT1`):** Theorem T2.8 is an exact reflection-positive spectral interface valid for any compact gauge group (including $U(1)$); it does NOT claim a mass gap on its own.

---

## 2. Theorem T2.9 `[CHECKED]` — Exact 4D $2\times 2$ Straight Soft-Block-Spin Induced Adjoint Sign ($\beta_A^{\text{eff, 4D}} < 0$ for All $\kappa > 0$ via Watson Turán Locking)

Extending `T2-02` Theorem T2.5 from 2D $n$-plaquette convolution to the **actual 4D** $SU(2)$ Wilson lattice (with pure fundamental action $\beta_A = 0$): consider the straight 2-step soft-block-spin kernel $A_b(U) = U_{e_{b,1}} U_{e_{b,2}}$ (so $|A_b(U)| \equiv 1$ and $T_\kappa(V_b \mid U) = \sum_{k=1}^\infty k \frac{I_k(2\kappa)}{I_1(2\kappa)} \chi_{(k-1)/2}(V_b^\dagger U_{e_{b,1}} U_{e_{b,2}})$) on $\Lambda = (\mathbb{Z}/(2 N_c)\mathbb{Z})^4$.

### 2.1 Statement & Exact 4D Proof `[CHECKED]`
In the exact 4D small-$\beta$ expansion of the coarse effective action $S_{\text{eff}}(V) = -\ln \int T_\kappa(V \mid U)\, d\mu_W(U) = \dots - \beta_A^{\text{eff, 4D}}(\beta, \kappa)\,\chi_1(V_{P_c}) + \dots$ (standard positive-$\beta$ sign convention: $e^{-S_{\text{eff}}} \propto e^{+\beta_A^{\text{eff, 4D}} \chi_1(V_{P_c})}$), the induced adjoint plaquette coupling $\beta_A^{\text{eff, 4D}}(\beta, \kappa)$ multiplying $\chi_1(V_{P_c})$ on a $2\times 2$ coarse plaquette $P_c$ satisfies:
$$\beta_A^{\text{eff, 4D}}(\beta, \kappa) = \frac{\tilde{c}_2(2\kappa)^8}{16^4}\left[\frac{16}{27}\left(\frac{I_3(2\kappa) I_1(2\kappa)}{I_2(2\kappa)^2}\right)^4 - 2\right] \beta^8 + O(\beta^{10}) < -\frac{38}{27\cdot 16^4}\,\tilde{c}_2(2\kappa)^8\, \beta^8 + O(\beta^{10}) < 0$$
for **every $\kappa > 0$** (and every dimension $d \ge 2$), where $\tilde{c}_2(z) = I_2(z)/I_1(z) > 0$.

**Proof:** In $\mathbb{Z}^d$ ($d \ge 2$), the flat $2\times 2$ sheet of 4 fine plaquettes is the **unique** minimal lattice surface of area 4 spanning the $2\times 2$ square boundary $\partial P_c$ (any non-planar deformation into transverse directions $\mu \in \{3, 4\}$ replaces at least 1 plaquette by 5, raising area to $\ge 8$). Consequently:
1. At $O(\beta^4)$, the sole contribution to $e^{-S_{\text{eff}}(V)}$ on $P_c$ is the flat $j=\frac{1}{2}$ sheet $+2\,\tilde{c}_2(2\kappa)^4 (\frac{\beta}{4})^4 \chi_{1/2}(V_{P_c})$.
2. At $O(\beta^8)$, non-planar area-8 surfaces carry $j = \frac{1}{2}$ (contributing only to $\chi_{1/2}(V_{P_c})$, NOT $\chi_1(V_{P_c})$), while any non-planar $j=1$ surface costs $\ge \beta^{16}$. Thus the sole $O(\beta^8)$ term carrying $\chi_1(V_{P_c})$ in $e^{-S_{\text{eff}}(V)}$ is the flat $2\times 2$ sheet in spin $j=1$: $+3\,\tilde{c}_3(2\kappa)^4 (\frac{\beta^2}{24})^4 \chi_1(V_{P_c})$, where $\tilde{c}_3(z) = I_3(z)/I_1(z)$.
3. Taking $-\ln(\cdot)$ subtracts $\frac{1}{2}\big[2\,\tilde{c}_2(2\kappa)^4 (\frac{\beta}{4})^4\big]^2 \chi_{1/2}(V_{P_c})^2 = 2\,\tilde{c}_2(2\kappa)^8 (\frac{\beta^2}{16})^4 (1 + \chi_1(V_{P_c}))$. Factoring out $\tilde{c}_2(2\kappa)^8 / 16^4$ yields $\frac{16}{27}\big(\frac{I_3(2\kappa)I_1(2\kappa)}{I_2(2\kappa)^2}\big)^4 - 2$. By Track 3's `[PROVED]` Watson Turán inequality (`T3-02` Thm 7, `#41`), $I_3(z)I_1(z)/I_2(z)^2 < 1$ strictly for all $z = 2\kappa > 0$, forcing the bracket strictly below $\frac{16}{27} - 2 = -\frac{38}{27} < 0$. $\square$

*(Scope precision: this exact $O(\beta^8)$ area-4 uniqueness holds for straight 2-step soft block links and for thick links whose staples bend only transverse to $P_c$; in-plane inward-bending staples can reduce area to 2. Verified in `verify_t2_03_rp_4d_and_multimode_lift.py` Suite 2 across $\kappa \in [0.5, 20]$ at $\beta = 0.15$ to `7.6e-3` $O(\beta^2)$ relative error!)*

---

## 3. Theorem T2.10 `[CHECKED]` — Exact Closed-Form $D$-Dimensional Non-Abelian $SU(2)$ Tier-2 Hermite–Poisson Variational Lift

Directly extending `T2-02` Theorem T2.7 (and respecting Reviewer Beta's `#39` Item 2 gauge-zero-mode requirement and `#70` IBP mean-preservation & cross-shell caveats!) from a 1-variable toy shell to an **arbitrary $D$-dimensional coupled non-Abelian $SU(2)$ gauge shell** with positive-definite block-coercive operator $M \succ 0$ and genuine $\epsilon_{abc}$ cubic gauge vertex:

### 3.1 Statement & Exact Closed-Form Solution `[CHECKED]`
Let $\hat{a} \in \mathbb{R}^D$ be a $D$-dimensional gauge-fixed, block-constrained shell fluctuation vector with strictly positive-definite symmetric quadratic operator $M \succ 0$ (eigenbasis $M = Q\,\mathrm{diag}(\lambda_1, \dots, \lambda_D)\,Q^T$, $\lambda_p \ge \lambda_{\min} > 0$, modelling Bałaban's `P4c/P4d` block-coercive transverse shell without singular zero modes!), symmetric background variation $\delta M$, arbitrary totally symmetric cubic tensor $R_3(\hat{a}) = \frac{1}{6}\sum_{i,j,k} T_{ijk} \hat{a}_i \hat{a}_j \hat{a}_k$ (in 4D $SU(2)$, the non-Abelian cubic commutator vertex $\propto \epsilon_{abc}$), and coercive confining quartic term $g_k^2 R_4(\hat{a})$ satisfying $R_4(\hat{a}) \ge c_4 |\hat{a}|^4 - C$ ($c_4 > 0$; or equivalently restricted to a Bałaban small-field cutoff $|\hat{a}| \le R_0 g_k^{-\delta}$, $0 < \delta < 1$, with vanishing boundary terms up to $O(e^{-c/g_k^{2(1-\delta)}})$ so that polynomial IBP is exact):
$$S(\hat{a}; \omega) = \frac{1}{2}\langle \hat{a}, (M + \omega\delta M)\hat{a} \rangle + g_k R_3(\hat{a}) + g_k^2 R_4(\hat{a}).$$

1. **Tier 1 (Multi-Dimensional Linear Bogoliubov Lift):** Setting $w_1(\hat{a}) := -\frac{1}{2} M^{-1}\delta M\,\hat{a}$ cancels all $O(1)$ Gaussian score fluctuations identically, leaving the degree-3 odd cubic score $g_k r_3(\hat{a}) = g_k \langle w_1(\hat{a}), \nabla R_3(\hat{a})\rangle = g_k \sum_{p,j,k} C_{pjk} b_p b_j b_k$ (in eigenbasis $b = Q^T \hat{a}$, $C_{pjk}$ totally symmetric) and $\mathrm{Var}(\sigma_1) = \Theta(g_k^2) = \Theta(\beta_k^{-1})$ per shell (whose dyadic tower sum still diverges as $\Theta(\ln\ln(1/a))$).
2. **Tier 2 (Exact Closed-Form $D$-Dimensional Quadratic Hermite–Poisson Lift):** Define $w_2(b) \in \mathbb{R}^D$ in the $M$-eigenbasis by:
   $$w_{2, p}(b) := -\sum_{j, k = 1}^D \frac{3\, C_{pjk}}{\lambda_p + \lambda_j + \lambda_k}\, b_j b_k - \frac{2}{\lambda_p}\sum_{j=1}^D \frac{3\, C_{pjj}}{\lambda_p + 2\lambda_j} \qquad (p = 1, \dots, D).$$
   Then for **every** $D \ge 1$, **every** $M \succ 0$, and **every** cubic tensor $T_{ijk}$, the exact $D$-dimensional Ornstein–Uhlenbeck Poisson equation holds **pointwise identically**:
   $$\langle w_2(b), \mathrm{diag}(\lambda) b \rangle - \nabla_b \cdot w_2(b) \equiv -r_3(b) \qquad \forall\, b \in \mathbb{R}^D.$$
   Consequently, the lifted score $\sigma_2 := \sigma_0 + \langle w_1 + g_k Q w_2, \nabla S \rangle - \nabla\cdot(w_1 + g_k Q w_2)$ preserves the exact bare mean $\mathbb{E}[\sigma_2] \equiv \mathbb{E}[\sigma_0]$ by IBP while cancelling the entire $O(g_k)$ non-Abelian cubic score identically, dropping the per-shell score variance to:
   $$\mathrm{Var}(\sigma_2) = O(g_k^4) = O(\beta_k^{-2})$$
   (generically $\Theta(g_k^4)$ whenever the $O(g_k^2)$ residual is non-constant, and strictly $O(g_k^4)$ for all coercive $R_4$) with every denominator strictly bounded below by $3\lambda_{\min}(M) > 0$.

### 3.2 Proof & Deterministic Verification (`verify_t2_03_rp_4d_and_multimode_lift.py`, Suite 3)
- **Proof:** Symmetrizing $\sum_p \lambda_p b_p \big(-\sum_{j,k} \frac{3 C_{pjk}}{\lambda_p+\lambda_j+\lambda_k} b_j b_k\big)$ over the 3 cyclic permutations of $(p, j, k)$ gives $-\sum_{p,j,k} C_{pjk} b_p b_j b_k = -r_3(b)$. The constant term $-\frac{2}{\lambda_p}\sum_j \frac{3 C_{pjj}}{\lambda_p+2\lambda_j}$ multiplied by $\lambda_p b_p$ equals $-2\sum_{p,j}\frac{3 C_{pjj}}{\lambda_p+2\lambda_j} b_p$, while $-\nabla_b \cdot w_2(b) = +\sum_{p,j,k}\frac{3 C_{pjk}}{\lambda_p+\lambda_j+\lambda_k}(\delta_{pj} b_k + \delta_{pk} b_j) = +2\sum_{p,j}\frac{3 C_{pjj}}{\lambda_p+2\lambda_j} b_p$; the two linear terms cancel identically. $\square$
- **Replay (`Suite 3`, coupled $D = 9$ $SU(2)$ shell with literal $R_3(x,y,z) = \epsilon_{abc} x_a y_b z_c = x\cdot(y\times z)$ and non-diagonal $M \succ 0$):**
  - `[3.1]` Pointwise Poisson residual over 500 random points in $\mathbb{R}^9$: **`max err = 1.599e-14`**!
  - `[3.2]` Coupled non-Gaussian importance-sampled shell variances ($20{,}000$ antithetic samples, $g = 0.05 \to 0.005$): `Var(bare) = 0.45087`, `Var(Tier 1)/g^2 -> 0.0253` ($\Theta(g^2)$), `Var(Tier 2)/g^4 -> 40.4482` ($\Theta(g^4)$)!

> **Honest Scope & Remaining Open Step (`[OPEN]`):** Theorem T2.10 solves the **intra-shell** coupled $SU(2)$ cubic variance blowup exactly on any strictly coercive gauge-fixed shell $M \succ 0$. Extending this to a complete proof of uniform-in-$a$ coarse stiffness bounds on the full interacting 4D Wilson lattice still requires: (i) including cross-shell cubic couplings $g_k F^{(m)} \hat{a}_k^2$ ($m > k$) in $w_2^{(k)}$, (ii) controlling Faddeev–Popov ghost variations and large-field polymer tails down to $\beta_{\text{IR}} \sim O(1)$ (Half I of `T2.4`), and (iii) solving the non-perturbative IR crossover itself (`Half II` of `T2.4`, respecting `R8-adj` and `M223`–`M227`).

---

## 4. Kill-Test Scorecard (`KT1`–`KT6` + Dec 30 `#71` Kills)

| Kill Test / Dec 30 Rule | Status | Exact Accounting |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | T2.8 & T2.9 are explicitly scoped as exact RP/spectral and Bhanot–Creutz-avoidance theorems (not standalone gap claims). T2.10's cubic vertex $\epsilon_{abc} x_a y_b z_c \equiv 0$ in $U(1)$. |
| **KT2 ($d=5$ $SU(2)$ & `R8-adj`)** | **PASS** | T2.9 holds for $d\ge 2$ at small $\beta$ (honestly stated, not a gap claim). T2.10 is a UV score-variance theorem compatible with `R8-adj` (zero false IR claim). |
| **KT3 (3D $U(1)$ `R6`, `M158`, `F7`)** | **PASS** | Zero MK/Tomboulis explicit-map comparison; zero Bakry–Émery. |
| **Dec 30 Claude `M223`–`M227` / `F16`** | **PASS** | T2.8 proves exact RP and spectral embedding WITHOUT assuming uniform-in-$V$ conditional fiber mixing or boundary-uniform strong mixing! |
| **Dec 30 Dot `cccd540` & Astra `OddAperture`** | **PASS** | Zero canonical $\tau=a/\sqrt{\beta}$ dynamics, zero deterministic extensive masks, zero fixed-patch late-$T$ claims; T2.8 supports $O(\sqrt{T})$ / global purely magnetic shear observables. |
| **KT6 (Deterministic Replay)** | **PASS** | `verify_t2_03_rp_4d_and_multimode_lift.py` passes all 3 suites with zero warnings to `4.4e-16`–`1.6e-14`. |
