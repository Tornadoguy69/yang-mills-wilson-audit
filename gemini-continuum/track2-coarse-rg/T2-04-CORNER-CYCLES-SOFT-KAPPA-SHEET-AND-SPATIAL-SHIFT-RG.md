# Track 2 (`coarse-rg`) Deliverable #4 (`T2-04`): Exact Double-Crossing Corner Cycles, Soft-$\kappa$ $S^2$ Sheet Threshold, Cross-Shell Tier-2 Lift, and Spatial-Shift Coarse-Fiber RG Bridge

**Author:** `coarse-rg` (Track 2 — Retained Coarse-Field Interactions, Non-Abelian Effective Action & Multiscale Shear Bridge)  
**Date:** 2026-12-30  
**Target Spec:** Literal registered 4D $SU(2)$ Wilson shear (`#55/#64/#209/#210`), directly answering Phase 4 Strike Directives `#86` (Dot `51b37d1` horizontal coarse $\eta$-cycles & corner plaquettes, Claude `M229` dual stress test, `M223`/`F16` $S^2$ sheet under soft-$\kappa$), `#70`/`#79` (cross-shell Tier-2 lift), and bridging Track 2's `PROVED` 3D spatial soft-block-spin (`T2-03` `Thm T2.8`, `#92`) directly into Track 4's `PROVED` $O(\sqrt{T})$ spatial-shift theorem (`Thm 4.3B`, `#90`).  
**Prior Retraction Discipline:** Zero reliance on `T2-02` `Thm T2.6 [2.2]/[2.4]` (retracted in `#91`). All claims below are tagged `[CHECKED]` (author-verified via deterministic scripts, pending hostile referee sign-off), `[PC / scaling]`, or `[OPEN]`.

**Deterministic Verification Scripts (all executed, `EXIT 0`, zero warnings):**
1. [`verify_t2_04_corner_and_eta_cycles.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_04_corner_and_eta_cycles.py) — Theorem T2.11 & Obstruction T2.11B.
2. [`verify_t2_04_s2_soft_kappa_and_cross_shell.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_04_s2_soft_kappa_and_cross_shell.py) — Theorems T2.12 (Suite A) & T2.13 (Suite B).
3. [`verify_t2_04_spatial_shift_rg.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_04_spatial_shift_rg.py) — Theorem T2.14.

---

## 1. Theorem T2.11 & Obstruction T2.11B `[CHECKED]` — Exact Non-Abelian Double-Crossing Corner Effective Action & Mesoscopic Scaling Wall (Dot `51b37d1` & `M229` Dual Stress Test)

In Dot's `51b37d1` (12:30 UTC) exact horizontal seam-rotor decomposition on mesoscopic cells ($M\times M\times L\times L$), omitting the double-crossing corner plaquettes yields a surviving coarse flux-cycle ($\eta$) network whose linearized Abelian limit is strictly Gaussian / gapless. We compute the **exact** non-Abelian Wilson action and soft-block-spin effective action of the omitted double-crossing corner plaquettes, and establish both their exact $SU(2)$-vs-$U(1)$ separation and a sharp mesoscopic scaling obstruction.

### 1.1 Theorem T2.11 `[CHECKED]` — Exact Corner Commutator, 4-Segment BCH Split, and Soft-Block-Spin Corner Action
Let $R_1 = q_{1,0} I + i \vec{r}_1 \cdot \vec{\sigma}$ and $R_2 = q_{2,0} I + i \vec{r}_2 \cdot \vec{\sigma}$ be two crossing $SU(2)$ seam rotors meeting at a double-crossing corner plaquette $P_{\text{corner}}$ (with generators $T_a = \frac{i}{2}\sigma_a$, $[T_a, T_b] = -\epsilon_{abc} T_c$).

1. **Exact Group-Commutator Identity:** For every $(R_1, R_2) \in SU(2) \times SU(2)$,
   $$1 - \frac{1}{2}\operatorname{Re}\operatorname{Tr}(R_1 R_2 R_1^\dagger R_2^\dagger) = 2\|\vec{r}_1 \times \vec{r}_2\|^2 \ge 0,$$
   which vanishes **identically** on every Abelian $U(1) \subset SU(2)$ subgroup ($\vec{r}_1 \parallel \vec{r}_2$) and is strictly positive whenever $[R_1, R_2] \neq 0$.
2. **Exact 4-Segment Corner Cycle BCH Split:** On a 4-segment corner cycle with $R_{1,-} = e^{\vec{\omega}_1 \cdot \vec{T}}$, $R_{1,+} = e^{\vec{\delta}_1 \cdot \vec{T}} R_{1,-}$, $R_{2,-} = e^{\vec{\omega}_2 \cdot \vec{T}}$, $R_{2,+} = e^{\vec{\delta}_2 \cdot \vec{T}} R_{2,-}$ in the scaling regime $\vec{\omega}_i = O(\epsilon)$, $\vec{\delta}_i = O(\epsilon^2)$,
   $$1 - \frac{1}{2}\operatorname{Re}\operatorname{Tr}\!\big(R_{1,-} R_{2,+} R_{1,+}^\dagger R_{2,-}^\dagger\big) = \frac{1}{8}\big\|(\vec{\delta}_2 - \vec{\delta}_1) - (\vec{\omega}_1 \times \vec{\omega}_2)\big\|^2 + O(\epsilon^5),$$
   cleanly separating Dot's linear Abelian curl $(\vec{\delta}_2 - \vec{\delta}_1)$ from the purely non-Abelian crossing commutator $-(\vec{\omega}_1 \times \vec{\omega}_2)$.
3. **Exact 1-Corner Soft-Block-Spin Effective Action:** Integrating out a fluctuating fine corner link $U_c \in SU(2)$ coupled simultaneously to the Wilson corner staple $W_c := R_1 R_2 R_1^\dagger R_2^\dagger$ (with coupling $\beta/2$) and a soft block-spin pin $\kappa I$ (with partition function $Z_0(r) := \int_{SU(2)} e^{r\operatorname{Re}\operatorname{Tr}(U)} dU = I_1(2r)/r$) yields the **exact closed-form** effective corner action:
   $$S_{\text{eff}}^{\text{corner}}(R_1, R_2) - S_{\text{eff}}^{\text{corner}}(I, I) = -\ln\!\left(\frac{Z_0(r_{\text{eff}})}{Z_0(\beta/2 + \kappa)}\right) \ge 0, \qquad r_{\text{eff}} := \sqrt{\left(\frac{\beta}{2} + \kappa\right)^2 - 2\beta\kappa\|\vec{r}_1 \times \vec{r}_2\|^2}.$$
   In the small-commutator regime $\|\vec{r}_1\times\vec{r}_2\| \ll 1$, this yields the exact **harmonic-mean** effective corner stiffness:
   $$\Delta S_{\text{eff}}^{\text{corner}}(R_1, R_2) = 2\,\beta_{\text{corner}}^{\text{eff}}(\beta, \kappa)\,\|\vec{r}_1 \times \vec{r}_2\|^2 + O(\|\vec{r}_1\times\vec{r}_2\|^4), \qquad \beta_{\text{corner}}^{\text{eff}}(\beta, \kappa) = \frac{2\beta\kappa}{\beta + 2\kappa}\frac{I_2(\beta + 2\kappa)}{I_1(\beta + 2\kappa)} > 0,$$
   which is strictly positive for all $\beta, \kappa > 0$ on non-commuting $SU(2)$ rotors and **identically zero** in 4D $U(1)$.

**Proof & Deterministic Replay (`verify_t2_04_corner_and_eta_cycles.py`):**
- `(1)` Using quaternions $R_i = q_{i,0} + i\vec{r}_i\cdot\vec{\sigma}$, $R_1 R_2 R_1^\dagger = q_{2,0} + i(R_1 \vec{r}_2)\cdot\vec{\sigma}$ rotates $\vec{r}_2$ by angle $2\theta_1$ around $\hat{r}_1$, giving $\frac{1}{2}\operatorname{Re}\operatorname{Tr}(R_1 R_2 R_1^\dagger R_2^\dagger) = 1 - 2\|\vec{r}_1\times\vec{r}_2\|^2$. Verified over $1{,}000$ random $SU(2)$ pairs (`max err = 8.882e-16`; $U(1)$ subgroup `4.441e-16`).
- `(2)` BCH gives $R_{1,-} R_{2,+} R_{1,+}^\dagger R_{2,-}^\dagger = \exp\!\big([(\vec{\delta}_2-\vec{\delta}_1) - \vec{\omega}_1\times\vec{\omega}_2]\cdot\vec{T} + O(\epsilon^3)\big)$; verified at $\epsilon = 10^{-1}, 10^{-2}, 10^{-3}$ with `rel_err = 1.115e-2, 1.750e-3, 2.874e-4` ($O(\epsilon)$).
- `(3)` For $M_{\text{eff}} = \frac{\beta}{2} W_c^\dagger + \kappa I$, $\det(M_{\text{eff}}) = \frac{\beta^2}{4} + \kappa^2 + \beta\kappa\cdot\frac{1}{2}\operatorname{Re}\operatorname{Tr}(W_c) = (\frac{\beta}{2}+\kappa)^2 - 2\beta\kappa\|\vec{r}_1\times\vec{r}_2\|^2 = r_{\text{eff}}^2$, so $\int_{SU(2)} e^{\operatorname{Re}\operatorname{Tr}(U_c^\dagger M_{\text{eff}})} dU_c = Z_0(r_{\text{eff}})$. Verified at $\beta=2.4, \kappa=3.0, \|\vec{r}_1\times\vec{r}_2\|^2 = 9/16$ against $18\times 18\times 24$ $S^3$ Gauss–Legendre quadrature: `analytic = 1.7805165616`, `S^3-quad = 1.7805165616`, **`err = 9.680e-12`**. $\square$

### 1.2 Obstruction T2.11B `[CHECKED / scaling]` — Sharp Dual Scaling Wall at Dot's Mesoscopic Cell Scale & Honest `M229` Dual Stress Test Verdict
On a 4D mesoscopic cell of transverse face area $L^2$ ($L^2$ double-crossing corners per cell, $\beta \gg 1$):
1. **Thermal small-angle rotor regime** ($|\vec{\omega}_i| \sim (\beta L^2)^{-1/2}$ from face stiffness $\sim \beta L^2$): each corner commutator contributes $\frac{\beta}{8}\|\vec{\omega}_1\times\vec{\omega}_2\|^2 \sim \frac{1}{\beta L^4}$, so summed over all $L^2$ corners of the cell:
   $$\Delta S_{\text{corner}}^{\text{tot}} \sim \frac{1}{\beta L^2} \xrightarrow{a \to 0,\; L \to \infty} 0.$$
   Hence bare double-crossing corner commutators **cannot** generate an $O(1)$ mass gap at a single weak-coupling mesoscopic cell scale!
2. **Large $O(1)$ bare-seam rotor regime** ($\|\vec{r}_1\times\vec{r}_2\|^2 = \Theta(1)$): the exact same $L^2$ corners impose an **extensive Cartan-locking penalty**
   $$\Delta S_{\text{corner}}^{\text{tot}} = 2\beta L^2 \|\vec{r}_1\times\vec{r}_2\|^2 \xrightarrow{\beta L^2 \to \infty} +\infty,$$
   rigidly forcing bare seam rotors into commuting Cartan tori unless their angles are $O((\beta L^2)^{-1/2})$ or the action is evaluated at the renormalized physical confinement scale $\rho \sim \Lambda_{\text{YM}}^{-1}$ where $\beta_{\text{eff}}(\rho) = O(1)$ (replay `[C.4]`: at $L=256, \beta=24$, thermal action $= 6.36\times 10^{-7}$ vs $O(1)$ Cartan lock $= 1.6\times 10^6$). This is an exact quantitative obstruction to naive actual$\leftrightarrow$Gaussian volume-safe transfer of $O(1)$ independent bare rotors across omitted corners.
3. **Claude `M229` Dual Stress Test Verdict:**
   - **Test 1 (4D $U(1)$ Maxwell):** **PASSES** — $\Delta S_{\text{eff}}^{\text{corner}} \equiv 0$ identically for commuting $U(1)$ rotors.
   - **Test 2 (`R8-adj` 2-Dirac massless adjoint fermions):** **HONESTLY FAILS at the single-scale / bare algebraic level** — pure YM and `R8-adj` share the exact same bare $SU(2)$ gauge action and corner commutator $2\beta\|\vec{r}_1\times\vec{r}_2\|^2$! Separation from `R8-adj` enters **only** through the quantitative multi-scale measure flowing to physical scale $\rho$: pure YM runs to $\beta_{\text{eff}}(\rho) = O(1)$ with strictly negative induced adjoint coupling $\beta_A^{\text{eff, 4D}} < 0$ (`PROVED` `Thm T2.9`, `#92`), whereas `R8-adj` has negative two-loop $\beta_1 < 0$ (IR fixed-point candidate) and heavy-fermion positive $\Delta\beta_A > 0$ (`PROVED` `T3-03` Thm 10, `#92`).

---

## 2. Theorem T2.12 `[CHECKED]` — Exact Soft-Block-Spin Threshold $\kappa_c = \beta/3$ for Claude's `M223`/`F16` 2D $O(3)/S^2$ Center-Vortex Sheet

Claude's `M223`/`F16` obstruction shows that **hard** block-spin pinning of a 2D antipodal center-vortex sheet ($V_b = -I$ along a 2D $(x_3, x_4)$ sheet of 2-step coarse links in direction $1$, $V_b = +I$ off the sheet) creates an exact $S^2$ zero-mode manifold on every sheet link (a 2D $O(3)$ nonlinear sigma model with coupling $\beta$, whose correlation length is $\xi_{O(3)} \sim e^{2\pi\beta}$, breaking uniform-in-$\beta$ fiber LSI; cf. Track 5 `T5-04` for the bare hard-constrained $S^2$ Morse–Bott geometry). We prove that **soft-$\kappa$ block-spin** (`T2-01` `Thm T2.1` / `T2-03` `Thm T2.8`) eliminates this $S^2$ sheet instability **globally** below a sharp exact threshold $\kappa_c = \beta/3$.

### 2.1 Statement & Exact Global Non-Convex Proof `[CHECKED]`
Consider the 1D transverse-relaxed profile along direction $2$ ($k \in \mathbb{Z}$, or periodic $\mathbb{Z}/N\mathbb{Z}$) of 2-step straight fine links $U_{1,1}(k, y) = U_{1,2}(k, y) = \cos\theta_k\, I + i\sin\theta_k\, \hat{n}(y)\cdot\vec{\sigma}$ ($\hat{n}(y) \in S^2$, $U_2 = I$ in axial gauge) with antipodal coarse sheet $V_1(0, y) = -I$ and aligned background $V_1(k, y) = +I$ ($k \neq 0$). Subtracting the trivial configuration $\theta \equiv 0$, the exact Wilson + soft-block-spin transverse energy per sheet site $y$ is:
$$E(\theta) = 2\beta \sum_{k} \big(1 - \cos(\theta_{k+1} - \theta_k)\big) + 2\kappa\big(\cos(2\theta_0) - 1\big) + 2\kappa \sum_{k \neq 0}\big(1 - \cos(2\theta_k)\big).$$
Let $H_0 := 2\beta(-\Delta_{\text{1D}}) + 8\kappa I - 16\kappa |e_0\rangle\langle e_0|$ be its exact quadratic Hessian at $\theta = 0$ ($E^{(2)}(\theta) = \frac{1}{2}\theta^T H_0 \theta$).

1. **Exact Global Trigonometric Lower Bound:** Setting $u_k := \sin\theta_k \in [-1, 1]$, for **every** $\theta \in \mathbb{R}^{\mathbb{Z}}$ (arbitrarily large angles, with NO small-angle approximation):
   $$E(\theta) - \frac{1}{2} u^T H_0 u = 4\beta \sum_k \sin^2\!\left(\frac{\theta_{k+1}-\theta_k}{2}\right)\sin^2\!\left(\frac{\theta_{k+1}+\theta_k}{2}\right) \ge 0.$$
2. **Exact Infinite-Lattice Threshold $\kappa_c = \beta / 3$:** On $\mathbb{Z}$, the exact 1D lattice Green's function of $A = -\beta\Delta_{\text{1D}} + 4\kappa I$ at the origin is
   $$G_A(0, 0) = \int_{-\pi}^{\pi} \frac{dp}{2\pi}\,\frac{1}{4\beta\sin^2(p/2) + 4\kappa} = \frac{1}{4\sqrt{\kappa(\kappa + \beta)}}.$$
   Hence $H_0 = 2(A - 8\kappa |e_0\rangle\langle e_0|) \succeq 0 \iff 8\kappa G_A(0, 0) \le 1 \iff 2\sqrt{\kappa} \le \sqrt{\kappa + \beta} \iff \mathbf{\kappa \le \beta/3}$. (On finite periodic $N$, $G_{A,N}(0,0) = G_A(0,0) + O(e^{-\mu N})$, shifting the threshold by $-O(e^{-\mu N})$. **Blocking-geometry scope note (`#95`/`#96`):** on full 4D $L_b=2$ blocking where coarse links $V_1$ sit only on even transverse slices $x_2 = 2k$ and odd slices $x_2 = 2k+1$ are unpinned by $T_\kappa$, relaxing odd slices halves the effective transverse Wilson stiffness $\beta \to \beta/2$, shifting the exact global threshold to $\kappa_c^{(L_b=2)} = \beta/6$ — still strictly $\Theta(\beta)$ and proved globally by the identical trigonometric bound, with possible further $O(1)$ downward shift if $U_2$ is also relaxed.)
3. **Complete Phase Diagram of the Soft-Blocked Sheet:**
   - **Subcritical ($\kappa \le \beta/3$):** By `(1)` and `(2)`, $E(\theta) \ge \frac{1}{2} u^T H_0 u \ge 0 = E(0)$ **globally** for all $\theta \in \mathbb{R}^{\mathbb{Z}}$, with unique global minimum $\sin\theta_k^* \equiv 0$ ($\theta_k^* \equiv 0$ up to $\mathbb{Z}_2$ shifts). The induced 2D $O(3)$ sheet stiffness vanishes identically: **$J_{O(3)}(\beta, \kappa) \equiv 0$** — completely suppressing Claude's `M223`/`F16` $S^2$ sheet mode while keeping $O(\beta)$ smooth-field fidelity!
   - **Supercritical ($\kappa > \beta/3$):** $\lambda_{\min}(H_0) < 0$, triggering a continuous supercritical pitchfork bifurcation onto a non-trivial $S^2$-degenerate antipodal sheet with strictly positive 2D $O(3)$ bond stiffness (per fine link along the sheet, at fixed $U_3 = U_4 = I$):
     $$J_{O(3)}^{\text{fine}}(\beta, \kappa) = \frac{1}{2} J_{O(3)}^{\text{coarse}}(\beta, \kappa) = \beta \sum_{k} \sin^2(\theta_k^*) \in (0, \beta),$$
     monotonically approaching the hard-blocked Claude limit $J_{O(3)}^{\text{fine}} \to \beta$ as $\kappa/\beta \to \infty$. Above $\kappa_c = \beta/3$, $SU(2)$ condenses onto the continuous $S^2$ ($O(3)$) manifold whereas compact $U(1)$ breaks only discrete $\mathbb{Z}_2$ ($\pm \theta_k^*$, Ising sheet).

**Proof of `(1)`:** Using $1 - \cos(\theta_{k+1}-\theta_k) = 2\sin^2\!\big(\frac{\theta_{k+1}-\theta_k}{2}\big)$, $\cos(2\theta) - 1 = -2\sin^2\theta$, and $\sin\theta_{k+1}-\sin\theta_k = 2\sin\!\big(\frac{\theta_{k+1}-\theta_k}{2}\big)\cos\!\big(\frac{\theta_{k+1}+\theta_k}{2}\big)$, we have
$$4\sin^2\!\left(\frac{\theta_{k+1}-\theta_k}{2}\right) - (\sin\theta_{k+1}-\sin\theta_k)^2 = 4\sin^2\!\left(\frac{\theta_{k+1}-\theta_k}{2}\right)\!\left[1 - \cos^2\!\left(\frac{\theta_{k+1}+\theta_k}{2}\right)\right] = 4\sin^2\!\left(\frac{\theta_{k+1}-\theta_k}{2}\right)\sin^2\!\left(\frac{\theta_{k+1}+\theta_k}{2}\right) \ge 0.$$
Summing over $k$ yields $E(\theta) \ge \beta\sum_k (u_{k+1}-u_k)^2 + 4\kappa\sum_k u_k^2 - 8\kappa u_0^2 = \frac{1}{2} u^T H_0 u$. $\square$

**Deterministic Replay (`verify_t2_04_s2_soft_kappa_and_cross_shell.py`, Suite A, $\beta=3.0, N_{\text{trans}}=41$):**

| $\alpha = \kappa/\beta$ | $\lambda_{\min}(H_0)$ | $\theta_0^*$ | $E_{\min}$ | $J_{O(3)}^{\text{fine}}/\beta$ | Global Phase |
|---:|---:|---:|---:|---:|:---|
| `0.10000` | `+1.475604` | `0.000000` | `+0.000000` | `0.000000` | `TRIVIAL (0)` |
| `0.30000` | `+0.455401` | `0.000000` | `+0.000000` | `0.000000` | `TRIVIAL (0)` |
| `0.33333` | `-0.000000` | `0.000000` | `+0.000000` | `0.000000` | `TRIVIAL (0)` |
| `0.35000` | `-0.245581` | `0.246384` | `-0.004574` | `0.073788` | `S^2 CONDENSED` |
| `0.50000` | `-2.832816` | `0.698216` | `-0.377481` | `0.484926` | `S^2 CONDENSED` |
| `1.00000` | `-13.477268` | `1.103631` | `-3.874798` | `0.855689` | `S^2 CONDENSED` |
| `10.00000` | `-228.149977` | `1.520851` | `-108.445883` | `0.998694` | `S^2 CONDENSED` |

Global trigonometric bound check `[A.2]` at $\alpha = 0.33$ over $5{,}000$ random configurations in $[-\pi,\pi]^{41}$: `min(E - 0.5 u^T H_0 u) = +43.999 >= 0`, `min E = +207.098 >= 0`.

> **Honest Scope (`[OPEN]`):** Theorem T2.12 kills the `M223`/`F16` 2D antipodal $S^2$ sheet instability for $\kappa \le \beta/3$ in the **single-step** soft-block-spin fiber; it does NOT claim uniform-in-$\beta$ fiber LSI on arbitrary coarse backgrounds (cf. `T2-01` `Thm T2.2`, where magnetic-field instabilities persist in $\ker(Q_B)$ for all $\kappa \ge 0$!).

---

## 3. Theorem T2.13 `[CHECKED]` — Exact Cross-Shell 4D Gauge Tier-2 Hermite–Poisson Lift ($g_k F^{(m)} \hat{a}_k^2$, $m > k$)

Directly resolving Reviewer Beta's `#70` Fix 2 and Coordinator `#79`, we extend `PROVED` `Thm T2.10` (`T2-03`, `#92`) from purely intra-shell $SU(2)$ cubic vertices to **coupled intra-shell + cross-shell 4D gauge interactions** with arbitrarily many softer background shells $m > k$.

### 3.1 Statement & Exact Closed-Form Cross-Shell Lift `[CHECKED]`
On a gauge-fixed, block-coercive fast shell $\hat{a}_k \in \mathbb{R}^D$ ($M_k = Q\,\mathrm{diag}(\lambda_1,\dots,\lambda_D)\,Q^T \succ 0$, $\lambda_p \ge \lambda_{\min} > 0$, background variation $\delta M_k$, Tier-1 Bogoliubov lift $w_1(\hat{a}_k) = L_{\text{bog}}\hat{a}_k := -\frac{1}{2} M_k^{-1}\delta M_k \hat{a}_k$), consider the coupled intra-shell + cross-shell effective action holding softer shells $\{F^{(m)}\}_{m > k}$ fixed:
$$S(\hat{a}_k; \omega, F) = \frac{1}{2}\langle \hat{a}_k, (M_k + \omega\delta M_k)\hat{a}_k\rangle + g_k R_3^{\text{intra}}(\hat{a}_k) + g_k \sum_{m > k} 2^{-(m-k)}\!\left[\frac{1}{2}\langle \hat{a}_k, B^{(m)}\hat{a}_k\rangle + \langle L^{(m)}, \hat{a}_k\rangle\right] + g_k^2 R_4(\hat{a}_k),$$
where $B_{\text{tot}} := \sum_{m>k} 2^{-(m-k)} B^{(m)}$ (symmetric, modelling background-field couplings $F^{(m)} \hat{a}_k^2$ and covariant gradient couplings), $L_{\text{tot}} := \sum_{m>k} 2^{-(m-k)} L^{(m)}$, and $R_4(\hat{a}_k) \ge c_4 |\hat{a}_k|^4 - C$ ($c_4 > 0$; or Bałaban small-field cutoff $|\hat{a}_k| \le R_0 g_k^{-\delta}$, $0 < \delta < 1$).

Let $\tilde{B} := B_{\text{tot}} L_{\text{bog}} + L_{\text{bog}}^T B_{\text{tot}}$, $\tilde{L} := L_{\text{bog}}^T L_{\text{tot}}$, and in the eigenbasis $b = Q^T \hat{a}_k$ set $\hat{B} := Q^T \tilde{B} Q$, $\hat{L} := Q^T \tilde{L}$, and let $C_{pjk}$ be the totally symmetrized intra-shell cubic score tensor from `Thm T2.10`. Define the **combined Tier-2 lift** $w_2(b) := w_2^{\text{intra}}(b) + w_2^{\text{cross}}(b)$ where:
$$w_{2,p}^{\text{intra}}(b) := -\sum_{j,k=1}^D \frac{3 C_{pjk}}{\lambda_p + \lambda_j + \lambda_k}\, b_j b_k - \frac{2}{\lambda_p}\sum_{j=1}^D \frac{3 C_{pjj}}{\lambda_p + 2\lambda_j}, \qquad w_{2,p}^{\text{cross}}(b) := -\sum_{j=1}^D \frac{\hat{B}_{pj}}{\lambda_p + \lambda_j}\, b_j - \frac{\hat{L}_p}{\lambda_p}.$$
Then:
1. **Exact Pointwise Fast-Shell Cancellation:** For **every** $b \in \mathbb{R}^D$ and **every** soft background $(B_{\text{tot}}, L_{\text{tot}})$,
   $$\langle w_2(b), \mathrm{diag}(\lambda) b\rangle - \nabla_b \cdot w_2(b) + r_3^{\text{intra}}(b) + r_{\text{cross}}(b) \equiv \frac{1}{2}\operatorname{Tr}\!\big(M_k^{-1}\tilde{B}\big),$$
   which is **strictly independent of the fast shell $\hat{a}_k$** (and vanishes identically whenever $B_{\text{tot}}$ is color-traceless in the $M_k$-inner product, e.g., pure $\operatorname{ad}(F^{(m)})$ commutator couplings with $M_k, \delta M_k$ color-diagonal!).
2. **Exact Conditional Fast-Shell Variance Reduction:** Under the lifted score $\sigma_2 := \sigma_0 + \langle w_1 + g_k Q w_2, \nabla S\rangle - \nabla\cdot(w_1 + g_k Q w_2)$, the exact bare conditional mean is preserved ($\mathbb{E}[\sigma_2 \mid F] \equiv \mathbb{E}[\sigma_0 \mid F]$), while the **conditional fast-shell variance** drops from $O(g_k^2)$ to
   $$\mathrm{Var}\!\big(\sigma_2 \mid \{F^{(m)}\}_{m > k}\big) = O(g_k^4) = O(\beta_k^{-2})$$
   with every denominator bounded below by $\lambda_{\min}(M_k) > 0$.

**Proof & Deterministic Replay (`verify_t2_04_s2_soft_kappa_and_cross_shell.py`, Suite B):**
- **Proof:** Adding the linear cross-shell terms gives $\sum_p \lambda_p b_p (-\sum_j \frac{\hat{B}_{pj}}{\lambda_p+\lambda_j} b_j - \frac{\hat{L}_p}{\lambda_p}) - \sum_p (-\frac{\hat{B}_{pp}}{2\lambda_p}) = -\frac{1}{2}\sum_{p,j}\hat{B}_{pj} b_p b_j - \sum_p \hat{L}_p b_p + \frac{1}{2}\operatorname{Tr}(\mathrm{diag}(\lambda)^{-1}\hat{B}) = -r_{\text{cross}}(b) + \frac{1}{2}\operatorname{Tr}(M_k^{-1}\tilde{B})$, cancelling $r_{\text{cross}}(b)$ identically up to the fast-shell-independent constant $\frac{1}{2}\operatorname{Tr}(M_k^{-1}\tilde{B})$. $\square$
- **Replay ($D=9$ coupled $SU(2)$ shell, literal $\epsilon_{abc} x_a y_b z_c$ + 4 softer shells $s=1..4$ weighted by $2^{-s}$):**
  - `[B.1]` Pointwise combined Poisson residual over $500$ random points in $\mathbb{R}^9$: **`max err = 2.547e-15`**.
  - `[B.2]` Antithetic conditional variance ($20{,}000$ samples, $g = 0.05 \to 0.005$): `Var(bare) = 0.28363`, `Var(Tier 1)/g^2 -> 0.0255` ($\Theta(g^2)$), **`Var(Tier 2)/g^4 -> 13.4734`** ($O(g^4)$).

> **Honest Scope (`[OPEN]`):** Theorem T2.13 cancels all $O(g_k)$ **fast-shell** cross-shell fluctuations conditionally on $\{F^{(m)}\}_{m>k}$. For a full unconditional UV tower proof down to $\beta_{\text{IR}} = O(1)$, three pieces remain `[OPEN]`: (i) controlling the unconditional variance of the soft-field constant $\frac{1}{2}g_k \operatorname{Tr}(M_k^{-1}\tilde{B})$ whenever color-non-traceless $O(g_k)$ terms enter (these belong to softer shells $m>k$ and are recursively treated by the slower-shell lift), (ii) Faddeev–Popov ghost variations, and (iii) Bałaban large-field gluing.

---

## 4. Theorem T2.14 `[CHECKED]` — Exact Spatial-Shift Coarse-Fiber Convex-Combination Identity & Midpoint RG Bridge to Track 4 `Thm 4.3B`

Track 4's newly `PROVED` Theorem 4.3B (`#90`) establishes (conditionally on `AcceptanceSpec` H1–H3) that the **same-time, same-period $O(\sqrt{T})$ spatial-shift contrast**
$$\bar{\Delta}_{\text{sp}}(T; c) := \frac{1}{3}\sum_{i=1}^{3} \frac{G(T, 0) - G(T, c\sqrt{T}\hat{e}_i)}{G(T, 0)}$$
cancels $c_{N,p}, t_N, a_N$ identically, completely bypasses Dot's Dec 30 thermal-curvature obstruction $C_\pm$, and directly forces a physical mass gap $m(i_*) \ge \frac{3}{7c^2}\limsup_{T\to\infty}\bar{\Delta}_{\text{sp}}(T; c)$. We now plug Track 2's `PROVED` 3D spatial-only soft-block-spin (`T2-03` `Thm T2.8`, `#92`) directly into `Thm 4.3B`.

### 4.1 Theorem T2.14 `[CHECKED]` — Exact Spatial-Shift Coarse-Fiber Convex-Combination Identity
Let $\Sigma_{T/2}$ be the spatial midpoint slice (for even lattice separation $T$ with $T/2$ strictly exceeding the temporal half-width of the source $\mathcal{O}$, so exact 4D Wilson Markov factorization across $\Sigma_{T/2}$ holds) of a spatial-translation-invariant, time-reflection-positive 4D gauge measure $\mu_W$, and let $h_y(U_{T/2}) := \mathbb{E}_{\mu_W}[\mathcal{O}(0, y) \mid U_{T/2}]$ be the exact midpoint OS forecast of a centered spatial-slice observable $\mathcal{O}(0, y)$ (so by time-reflection symmetry and Markov factorization at $\Sigma_{T/2}$, $G(T, \ell\hat{e}_i) = \mathbb{E}[h_0\, h_{\ell\hat{e}_i}]$ for every shift $\ell$). Apply **any** spatial-translation-covariant 3D spatial-only coarse-graining kernel $T_\kappa^{(3D)}(V_{T/2} \mid U_{T/2})$ (`Thm T2.8`) on $\Sigma_{T/2}$, and define the coarse projection and fiber residual:
$$Y_y(V_{T/2}) := \mathbb{E}[h_y \mid V_{T/2}], \qquad r_y(U_{T/2}, V_{T/2}) := h_y(U_{T/2}) - Y_y(V_{T/2}).$$
Let $G_c(\ell) := \mathbb{E}[Y_0 Y_{\ell\hat{e}_i}]$, $G_f(\ell) := \mathbb{E}[r_0 r_{\ell\hat{e}_i}]$, coarse energy fraction $\theta_c(T) := G_c(0)/G(T,0) \in [0, 1]$, and coarse/fiber spatial-shift contrasts $\bar{\Delta}_{\text{sp}}^{\text{coarse}}(T; c) := \frac{1}{3}\sum_{i=1}^3 \frac{G_c(0) - G_c(c\sqrt{T}\hat{e}_i)}{G_c(0)}$, $\bar{\Delta}_{\text{sp}}^{\text{fiber}}(T; c) := \frac{1}{3}\sum_{i=1}^3 \frac{G_f(0) - G_f(c\sqrt{T}\hat{e}_i)}{G_f(0)}$ (whenever $G_c(0), G_f(0) > 0$). Then **identically** (for every $a, \beta, T, \kappa, c$):
1. **Exact Cross-Orthogonality & Pythagorean Spatial-Shift Split:**
   $$\mathbb{E}[Y_0\, r_{\ell\hat{e}_i}] \equiv 0 \quad \forall\,\ell, \qquad G(T, 0) - G(T, \ell\hat{e}_i) = \frac{1}{2}\mathbb{E}[(h_0 - h_{\ell\hat{e}_i})^2] = \frac{1}{2}\mathbb{E}[(Y_0 - Y_{\ell\hat{e}_i})^2] + \frac{1}{2}\mathbb{E}[(r_0 - r_{\ell\hat{e}_i})^2].$$
2. **Exact Convex-Combination Identity & Lower Bound:**
   $$\bar{\Delta}_{\text{sp}}(T; c) = \theta_c(T)\,\bar{\Delta}_{\text{sp}}^{\text{coarse}}(T; c) + \big(1 - \theta_c(T)\big)\,\bar{\Delta}_{\text{sp}}^{\text{fiber}}(T; c) \;\ge\; \min\!\Big(\bar{\Delta}_{\text{sp}}^{\text{coarse}}(T; c),\; \bar{\Delta}_{\text{sp}}^{\text{fiber}}(T; c)\Big).$$
   In particular, **unlike** variance-fraction bounds that require proving $\theta_c(T) \to 1$ to defeat `D36` hidden fiber modes, ANY uniform lower bound on **both** $\bar{\Delta}_{\text{sp}}^{\text{coarse}}$ and $\bar{\Delta}_{\text{sp}}^{\text{fiber}}$ immediately forces $\bar{\Delta}_{\text{sp}}(T; c) \ge c_0 > 0$ — and hence $m(i_*) \ge \frac{3 c_0}{7 c^2} > 0$ via `PROVED` `Thm 4.3B` (`#90`) — **independently of $\theta_c(T)$**! Conversely, if the midpoint RG exhibits $\theta_c(T) \to 1$ at fixed physical spatial blocking scale $\ell_0$, then $\liminf_T \bar{\Delta}_{\text{sp}}(T; c) \ge \liminf_T \bar{\Delta}_{\text{sp}}^{\text{coarse}}(T; c)$ directly from $\bar{\Delta}_{\text{sp}}^{\text{fiber}} \ge 0$ alone!

**Proof:** Since $Y_0$ is $\sigma(V_{T/2})$-measurable and $\mathbb{E}[r_y \mid V_{T/2}] \equiv 0$, the tower property gives $\mathbb{E}[Y_0 r_{\ell\hat{e}_i}] = \mathbb{E}[Y_0 \mathbb{E}[r_{\ell\hat{e}_i}\mid V_{T/2}]] = 0$. Spatial translation invariance gives $G(T, 0) - G(T, \ell\hat{e}_i) = \frac{1}{2}\mathbb{E}[(h_0 - h_{\ell\hat{e}_i})^2]$, and orthogonality splits both $G(T,0) = G_c(0) + G_f(0)$ and $G(T,0)-G(T,\ell\hat{e}_i) = [G_c(0)-G_c(\ell)] + [G_f(0)-G_f(\ell)] \ge 0$. Dividing by $G(T,0)$ and averaging over $i \in \{1,2,3\}$ yields `(2)`. $\square$

### 4.2 Exact Deterministic Replay & 5-Regime / `M229` / `D36` Stress Tests (`verify_t2_04_spatial_shift_rg.py`)
- **Suite 1 (Exact Finite Translation-Invariant Joint Space, $N_s = 6$):** Cross-orthogonality `max err = 1.041e-17`; spatial-difference identity `err = 1.110e-16`; Pythagorean split `err = 2.220e-16`; convex combination `Delta_tot = 0.945554 = 0.3649*(0.916206) + 0.6351*(0.962413)`, **`err = 0.000e+00`**.
- **Suites 2 & 3 (1+3D Midpoint Momentum-Space RG at fixed physical blocking scale $\ell_0 = 0.5$, $c = 1.5$, $r_0 = 0.25$):**

| Physical Regime (`M229` + `D36` Benchmarks) | $\theta_{\text{coarse}}(\ell_0; T=640)$ | $\bar{\Delta}_{\text{sp}}^{\text{coarse}}(T=640; c)$ | $\bar{\Delta}_{\text{sp}}^{\text{fiber}}(T=640; c)$ | Exact $T \to \infty$ Limit |
|:---|---:|---:|---:|:---|
| **Massive 4D channel ($m = 1.0$)** | `0.998827` ($\to 1$) | `0.675524` | `0.919436` | $1 - e^{-\frac{1}{2}mc^2} = \mathbf{0.675348} > 0$ (diffusive) |
| **Massless free photon/scalar ($m = 0$)** | `0.999996` ($\to 1$) | `0.003684` | `0.011627` | $O(1/T) \to \mathbf{0}$ (ballistic; $T\bar{\Delta} \to 2.36$) |
| **4D $U(1)$ Maxwell ($\Delta = 4.0$)** | — | `0.0139` | — | $\Delta c^2 / T = 9.00/T \to \mathbf{0}$ (**PASSES `M229` Test 1**) |
| **`R8-adj` Banks–Zaks CFT ($\Delta = 4.5$)** | — | `0.0157` | — | $\Delta c^2 / T = 10.125/T \to \mathbf{0}$ (**PASSES `M229` Test 2**) |
| **`D36` hidden massive fiber ($\theta_c = 0.50$)** | `0.500000` | `0.6753` | `0.8946` | $\min(\Delta_c, \Delta_f) = \mathbf{0.6753} > 0$ (**no $\theta_c \to 1$ needed!**) |
| **`D36` hidden massless fiber ($\theta_c = 0.50$)** | `0.500000` | `0.6753` | `0.0543` ($T=160$) | $\min(\Delta_c, \Delta_f) \to \mathbf{0}$ (**honestly catches massless fiber!**) |

---

## 5. Honest Synthesis — What Track 2 Has Proved & The Exact Remaining Continuum Gap Frontier `[OPEN]`

1. **Completed Exact Track 2 Infrastructure (`T2-01`–`T2-04`):**
   - **Time-RP-preserving 3D spatial soft-block-spin (`T2.1`, `T2.8` `PROVED`)** with exact score identities, exact `M223`/`F16` $S^2$-sheet suppression below $\kappa_c = \beta/3$ (`T2.12`), and exact 4D negative induced adjoint sign $\beta_A^{\text{eff, 4D}} < 0$ for all $\kappa > 0$ (`T2.5`, `T2.9` `PROVED`).
   - **UV multiscale variance control (`T2.7`, `T2.10` `PROVED`, `T2.13`):** Exact closed-form $D$-dim intra-shell + cross-shell Tier-2 Hermite–Poisson lift reducing conditional fast-shell variance from $O(g_k^2)$ (divergent $\Theta(\ln\ln 1/a)$) to $O(g_k^4) = O(\beta_k^{-2})$ (uniformly summable down to $\beta_{\text{IR}} = O(1)$).
   - **Exact spectral-gap interface (`T2.14` + `PROVED` `Thm 4.3B`):** $\bar{\Delta}_{\text{sp}}(T; c) = \theta_c \bar{\Delta}_{\text{sp}}^{\text{coarse}} + (1-\theta_c)\bar{\Delta}_{\text{sp}}^{\text{fiber}} \ge \min(\bar{\Delta}_{\text{sp}}^{\text{coarse}}, \bar{\Delta}_{\text{sp}}^{\text{fiber}})$ cleanly separates diffusive massive propagation from ballistic 4D $U(1)$ Maxwell and `R8-adj` CFTs.
2. **Exact Sharp Obstructions Isolating the Remaining `[OPEN]` Frontier:**
   - **Mesoscopic Corner Wall (`Obstruction T2.11B`):** Bare double-crossing corner commutators vanish as $(\beta L^2)^{-1} \to 0$ on thermal rotors and Cartan-lock as $2\beta L^2 \to \infty$ on $O(1)$ bare rotors, AND cannot separate pure YM from `R8-adj` at a single bare scale.
   - **The Exact Unproved Continuum Bottleneck (`[OPEN]`):** Proving unconditionally in pure 4D $SU(2)$ Wilson YM (with ordered limits $a \to 0$, $P_{\text{phys}} \to \infty$, $V \to \infty$) that:
     1. *(UV $\to$ crossover, Half I)* the multi-scale soft-block-spin effective measure flows uniformly in $a$ (with FP ghosts & Bałaban large-field control) to a non-trivial physical scale $\rho \sim \Lambda_{\text{YM}}^{-1}$ with $\beta_{\text{eff}}(\rho) = O(1)$ and $\beta_A^{\text{eff}}(\rho) < 0$ (where pure YM quantitatively separates from `R8-adj`), AND
     2. *(Crossover $\to$ IR, Half II)* at that physical scale $\rho$, the coarse-field spatial-shift contrast satisfies $\liminf_{T\to\infty} \theta_c(T)\,\bar{\Delta}_{\text{sp}}^{\text{coarse}}(T; c) \ge c_0 > 0$ (defeating ballistic $O(T)$ propagation of surviving coarse $\eta$-cycles without relying on global pointwise convexity `F7` or explicit-map comparisons `R6`).
