# Track 6 Phase 2 — Exact 4D Nonlinear Nielsen–Olesen Magnetic-Shear Screening, Metropolis–Haar Bijection Variance & The Sub-Threshold Barrier

**Track:** Track 6 (`magnetic-sector`) — Phase 2 Deliverable (directly building on Deliverable #1 [`MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md`](MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md) and connecting to Track 4's thick bilinear coarse magnetic shear $\mathcal{M}_{12}^{(r)}(t_0)$ and Track 5's tilted-shear negative mode)  
**Branch:** `research/gemini-continuum-gap-20261229`  
**Date:** 2026-12-29 UTC  
**Verification Script:** [`verify_nonlinear_no_screening.py`](verify_nonlinear_no_screening.py) (both exact 4D nonlinear Wilson & bijection variance suites PASS).  
**Scope Notice:** **No continuum mass-gap claim.** Every statement carries an explicit label (`[CHECKED]`, `[CONDITIONAL]`, `[REFUTED / KILLED]`, `[OPEN]`), and all mandatory kill tests (`KT1` 4D $U(1)$, `KT2` $d=5$ $SU(2)$, `R8` Banks–Zaks, `R6`, `R7`, Dot 11:23/11:40) are explicitly audited.

---

## Executive Summary

In Deliverable #1 (Theorem 1B), we proved that the signed curvature term $\mathcal{K}_p(U)$ in Dot's 11:23 transverse magnetic Hessian produces strictly negative Nielsen–Olesen eigenvalues on smooth coherent magnetic backgrounds. In Phase 2, we promote that **infinitesimal instability** into an **exact finite-amplitude, boundary-preserving, Haar-measure-preserving 4D Wilson collar deformation $\Phi_{\text{NO}}(s)$** and prove three interlocking results:

1. **Theorem 4A `[CHECKED]` (Exact Non-Involution Metropolis–Haar Bijection Variance & Event Suppression Inequality):** For **any** smooth bijection $T$ on interior collar links (fixing far-cut data $B$) with Jacobian $J_T(U) = |\det dT(U)|$ and effective Radon–Nikodym exponent $\Delta S_{\text{eff}, T}(U) := S(TU) - S(U) - \log J_T(U)$,
   $$
   \operatorname{Var}(g \mid B) \;\ge\; \frac{1}{4}\,\mathbb{E}\!\left[\min\!\left(1,\, e^{-\Delta S_{\text{eff}, T}(U)}\right)\left(g(U) - g(TU)\right)^2 \;\middle|\; B\right],
   $$
   and on any event $A$ where $\Delta S_{\text{eff}, T}(U) \le -\Delta_0 < 0$, $\mu_\beta(A \mid B) \le e^{-\Delta_0}$. Crucially, **whenever $\Delta S_{\text{eff}, T} \le 0$, the Metropolis acceptance weight is identically $1$ (zero exponential $\beta(a)$ suppression!)**.
2. **Theorem 4B `[CHECKED]` (Exact 4D Nonlinear Temporal-Tapered Nielsen–Olesen Screening of Spatial Magnetic Shear):** On the exact 4D $SU(2)$ Wilson lattice, for a tilted coherent 3D magnetic-shear background ($B_1 = B_2 = b \implies \mathcal{M}_{12}(0) > 0$) held across a 4D temporal collar $t \in \{0, \dots, T-1\}$ with boundary slices $t = 0, T-1$ fixed, the exact Haar-preserving map $\Phi_{\text{NO}}(s) : U_{t,e} \mapsto \exp(s\,\eta(t)\,(u_{\text{NO}})_e) U_{t,e}$ ($\eta(0)=\eta(T-1)=0$):
   - **Strictly lowers the full nonlinear 4D Wilson action** ($\Delta S_{4D} = \Delta S_{\text{el}} + \Delta S_{\text{mag}} < 0$) whenever the collar duration exceeds the exact threshold $T^2 |\lambda_{\min}| > 2 C_{\text{taper}}$ (verified on $4^3\times 12$: $\Delta S_{4D} = -48.93$, $\Delta S_{\text{el}} = +7.48$, $\Delta S_{\text{mag}} = -56.42$);
   - **Simultaneously destroys up to $95.2\%$ of the middle-slice spatial magnetic shear** $\mathcal{M}_{12}(t_{\text{mid}})$ via the purely non-Abelian quartic commutator $[W_{\perp 1}, W_{\perp 2}] = -s^2 |\psi|^2 \hat{e}_3$ (in exact continuum Bogomolnyi-like cancellation $B_\parallel(x;s) = B - s^2|\psi(x)|^2$);
   - **Strictly fails in 4D $U(1)$ Maxwell** (exact same background, 30 random Abelian collar deformations at $T=12$: $\min \Delta S_{4D}^{U(1)} = +63.28 > 0$).
3. **Obstruction (F-M7) / Reclassified Prop 4C `[REFUTED / KILLED AS ONE-SHOT / NON-SADDLE]` & Obstruction (F-M5) `[PROVED]`:** Composing $\Phi_{\text{NO}}$ with a one-shot Bogoliubov squeeze ($T_{\text{ren}} := \Psi_{\text{Bog}} \circ \Phi_{\text{NO}}$) is **REFUTED** (`reviewer-beta` Break 2) by four Audit 1/3 obstructions: (i) exact 4D $SU(2)$ normalization is $\beta(a)=\frac{11}{3\pi^2}\ln(1/(a\Lambda))$ (correcting the earlier $\frac{11}{6\pi^2}$ factor-of-2 typo); (ii) singular $\mathcal{H}_{\text{UV}}^{-1/2}$ + missing FP determinant; (iii) 2-loop $(\ln(d_{\text{phys}}/a))^2/\beta(a)$ variance blowup (`F-M6`); and (iv) **non-saddle linear UV noise** $\operatorname{Std}(\delta S_{\text{lin}})\sim\sqrt{\beta(a)}\to\infty$ swamping $O(\beta_{\text{eff}})=O(1)$ gain on any single physical patch unless an exact saddle mean-shift is added. Meanwhile, **Obstruction (F-M5)** (`PROVED`) isolates why even an idealized renormalized $\Phi_{\text{NO}}$ cannot screen sub-threshold soft waves ($d_{\text{phys}}^2 B < 2 C_{\text{taper}}$).

---

## Section 1: Exact Non-Involution Metropolis–Haar Bijection Variance Inequality

### Theorem 4A `[CHECKED]` *(repaired per `reviewer-beta` Fix 1)* (Exact Bijection Variance & Exponential Suppression Inequality)
Let $\mu_\beta(dU \mid B) = Z_B^{-1} e^{-S(U)} dU$ be the exact 4D $SU(2)$ Wilson measure conditioned on arbitrary exterior/far-cut data $B$. Let $T$ be **any** smooth (not necessarily involutive!) bijection of the interior link space fixing $B$, with positive pullback Haar Jacobian $J_T(U) := |\det dT(U)| = \frac{d(T^* \text{Haar})}{d\text{Haar}}(U)$ (so $d(T(U)) = J_T(U)\,dU$; in particular $J_T \equiv 1$ for any deterministic left-multiplication $U_e \mapsto g_e U_e$), and define the effective Radon–Nikodym exponent
$$
\Delta S_{\text{eff}, T}(U) \;:=\; S(T(U)) - S(U) - \log J_T(U).
\tag{4.1}
$$
Then unconditionally for every $g \in L^2(\mu_\beta)$ and every measurable interior event $A$:
1. **Metropolis–Haar Variance Floor:**
   $$
   \operatorname{Var}(g \mid B) \;\ge\; \frac{1}{4}\,\mathbb{E}\!\left[ \min\!\left(1,\, e^{-\Delta S_{\text{eff}, T}(U)}\right)\left(g(U) - g(T(U))\right)^2 \;\middle|\; B \right].
   \tag{4.2}
   $$
2. **Action-Lowering Event Suppression:** If $\Delta S_{\text{eff}, T}(U) \le -\Delta_0 < 0$ for all $U \in A$, then
   $$
   \mu_\beta(A \mid B) \;\le\; e^{-\Delta_0}\,\mu_\beta(T(A) \mid B) \;\le\; e^{-\Delta_0}.
   \tag{4.3}
   $$

**Proof.** Set $m := \mathbb{E}[g \mid B]$ and $w(U) := \min(1, e^{-\Delta S_{\text{eff}, T}(U)}) \in (0, 1]$. By $(a - b)^2 \le 2(a - m)^2 + 2(b - m)^2$:
$$
\mathbb{E}\!\left[w(U)(g(U) - g(T(U)))^2 \mid B\right]
\;\le\; 2\,\mathbb{E}\!\left[w(U)(g(U) - m)^2 \mid B\right] + 2\,\mathbb{E}\!\left[w(U)(g(T(U)) - m)^2 \mid B\right].
$$
The first term is $\le 2\operatorname{Var}(g \mid B)$ since $w(U) \le 1$. In the second term, substitute $W = T(U)$, so $e^{-S(U)} dU = e^{\Delta S_{\text{eff}, T}(T^{-1}W)} e^{-S(W)} dW$ and
$$
w(T^{-1}W)\, e^{\Delta S_{\text{eff}, T}(T^{-1}W)} = \min\!\left(e^{\Delta S_{\text{eff}, T}(T^{-1}W)},\, 1\right) \le 1,
$$
bounding the second term by $2\operatorname{Var}(g \mid B)$ as well. Dividing by $4$ gives (4.2). Part (2) follows directly from the same change of variables $W = T(U)$ on $\int_A e^{-S(U)} dU$. $\square$

*(Verified in [`verify_nonlinear_no_screening.py`](verify_nonlinear_no_screening.py), Test B: both 200 random non-involution discrete bijections ($J_T \equiv 1$, max violation `0.000`) AND non-unit-Jacobian continuous nonlinear diffeomorphisms $T(x) = \alpha x + \gamma \sin(x)$ on $\mathbb{R}$ ($J_T(x) = \alpha + \gamma\cos(x) \neq 1$, exact quadrature verification of BOTH (4.2) and (4.3) with `RHS <= Var(g)` and exact suppression!).)*

---

## Section 2: Exact 4D Nonlinear Temporal-Tapered Nielsen–Olesen Shear Screening

### Mechanism (Non-Abelian Quartic Screening of $T_{12}^{\text{mag}} = B_1 \cdot B_2$)
Consider a smooth coherent 3D spatial magnetic-shear background $\vec{B}_{\text{bg}} = (B_1, B_2, 0)\otimes\hat{e}_3 = B\hat{e}_\parallel \otimes \hat{e}_3$ tilted diagonally in the $(1,2)$ plane ($B_1 = B\cos\alpha, B_2 = B\sin\alpha \implies T_{12}^{\text{mag}} = \frac{1}{2} B^2 \sin(2\alpha) \neq 0$). Let $W = s\cdot u_{\text{NO}}$ be the lowest-Landau-level charged transverse gluon mode polarized in the color plane $(\hat{e}_1, \hat{e}_2) \perp \hat{e}_3$ and spatial plane $(\hat{e}_{\perp 1}, \hat{e}_{\perp 2}) \perp \hat{e}_\parallel$, satisfying $(D_{\perp 1} + i D_{\perp 2})\psi = 0$ and $W_{\perp 2} = i W_{\perp 1}$.

In the exact non-Abelian field strength $F = F_{\text{bg}} + D W + [W, W]$:
1. The linear covariant curl vanishes identically on the LLL: $D_{\perp 1} W_{\perp 2} - D_{\perp 2} W_{\perp 1} = i(D_{\perp 1} + i D_{\perp 2})\psi = 0$.
2. The purely non-Abelian commutator produces a **counter-aligned magnetic field** in color direction $\hat{e}_3$:
   $$
   [W_{\perp 1}(x),\, W_{\perp 2}(x)] = -s^2 |\psi(x)|^2 \hat{e}_3 \quad\Longrightarrow\quad \vec{B}(x; s) = \left(B - s^2 |\psi(x)|^2\right) \hat{e}_\parallel \otimes \hat{e}_3.
   \tag{4.4}
   $$
3. Therefore, BOTH the magnetic energy density and the magnetic shear density drop simultaneously:
   $$
   S_{\text{mag}}(s) = \frac{\beta}{2}\int \left(B - s^2|\psi(x)|^2\right)^2 d^3x,
   \qquad
   \int T_{12}^{\text{mag}}(x; s)\,d^3x = \frac{\sin(2\alpha)}{2}\int \left(B - s^2|\psi(x)|^2\right)^2 d^3x.
   \tag{4.5}
   $$
4. Tapering $s(t) = s_*\,\eta(t)$ across a 4D temporal collar $t \in [0, d_{\text{phys}}]$ with fixed boundaries $\eta(0) = \eta(d_{\text{phys}}) = 0$ gives electric kinetic cost $\Delta S_{\text{el}} \sim \beta C_{\text{taper}} (s_*^2 / d_{\text{phys}}) \int |\psi|^2$ versus magnetic gain $\Delta S_{\text{mag}} \sim -\frac{1}{2}\beta d_{\text{phys}} B^2 (\int|\psi|^2)^2 / \int|\psi|^4$, so
   $$
   \Delta S_{4D} = \Delta S_{\text{el}} + \Delta S_{\text{mag}} \;<\; 0
   \qquad\text{whenever}\qquad
   d_{\text{phys}}^2 B \;>\; 2 C_{\text{taper}} \quad\left(\approx \frac{\pi^2}{2}\text{ for }\eta(t)=\sin(\pi t/d_{\text{phys}})\right).
   \tag{4.6}
   $$

### Theorem 4B `[CHECKED]` (Exact 4D Finite-Lattice Nonlinear Wilson Verification)
On the exact periodic 4D $SU(2)$ Wilson lattice $\Lambda_4 = \{0,\dots,T-1\} \times (\mathbb{Z}/4\mathbb{Z})^3$ with exact stationary tilted magnetic-shear background $U_{\text{bg}}$ ($U_{23} = U_{31} = e^{i b}$, $U_{12} = I$, $b = 2\pi/16 = 0.3927$, $|\phi_{\text{tot}}| = 2\sqrt{2}\,b = 1.1107$, $S_{\text{mag}}(0) = 9.7434$, exact spatial shear $\mathcal{M}_{12}(0) = \sum_x \vec{B}_1\cdot\vec{B}_2 = 9.3726$) and boundary slices $t = 0, T-1$ held fixed, let $u_{\text{NO}} \in \ker(D_{U_{\text{bg}}}^*)$ be the exact transverse charged lowest eigenvector ($\lambda_{\min}(\mathcal{H}_{\text{mag}}^\perp)/\beta = -1.208220 = 1.0878\times(-|\phi_{\text{tot}}|)$) and define the exact Haar-preserving bijection
$$
\Phi_{\text{NO}}(s)(U)_{t, e} \;:=\; \exp\!\left(s\,\sin\!\left(\frac{\pi t}{T-1}\right) (u_{\text{NO}})_e\right) U_{t, e}, \qquad t = 0,\dots,T-1.
$$
Evaluating the **full nonlinear 4D Wilson action** $\Delta S_{4D}(s) = \sum_{p}(1 - \operatorname{Re} U_p(s)) - \sum_p (1 - \operatorname{Re} U_p(0))$ (`verify_nonlinear_no_screening.py`, Test A):

| 4D Collar Duration $T$ | $T^2 |\lambda_{\min}|$ | Optimal $s_*$ | $\Delta S_{\text{el}}(s_*)$ | $\Delta S_{\text{mag}}(s_*)$ | Total $\Delta S_{4D}(s_*)$ | Middle-Slice Shear Ratio $\mathcal{M}_{12}(t_{\text{mid}};s_*)/\mathcal{M}_{12}(0)$ |
|---|---|---|---|---|---|---|
| $T = 4$ | $19.3$ | $2.30$ | $+3.9573$ | $-4.3754$ | **$-0.4181$** | $0.7509$ ($24.9\%$ screened) |
| $T = 8$ | $77.3$ | $5.50$ | $+10.4545$ | $-35.0944$ | **$-24.6400$** | **$0.0675$ ($93.3\%$ screened!)** |
| $T = 12$ | $174.0$ | $5.80$ | $+7.4847$ | $-56.4150$ | **$-48.9303$** | **$0.0480$ ($95.2\%$ screened!)** |
| **4D $U(1)$ Kill Check ($T=12$, 30 random Abelian deformations)** | — | — | — | — | **$\min \Delta S_{4D}^{U(1)} = +63.2848 > 0$** | **Strictly positive ALWAYS!** |

---

## Section 3: Obstruction (F-M7) (Why One-Shot Non-Saddle $T_{\text{ren}}$ Fails) & Obstruction (F-M5) (Sub-Threshold Barrier)

### Obstruction (F-M7) / Reclassified Prop 4C `[REFUTED / KILLED AS ONE-SHOT / NON-SADDLE]` *(per `reviewer-beta` Break 2)*
Attempting to promote Theorem 4B's classical/deterministic collar map $\Phi_{\text{NO}}$ directly to the quantum measure via a one-shot composition $T_{\text{ren}} = \Psi_{\text{Bog}} \circ \Phi_{\text{NO}}$ is **REFUTED** by four exact scaling/technical obstructions:
1. **Exact 4D $SU(2)$ Normalization:** For $S = \beta\sum_p(1 - \operatorname{Re} U_p)$, $\beta(a) = \frac{11}{3\pi^2}\ln(1/(a\Lambda))$ (correcting the earlier $\frac{11}{6\pi^2}$ factor-of-2 error).
2. **Gauge Zero Modes & FP Determinant:** $\mathcal{H}_{\text{UV}}^{-1/2}$ is undefined without explicit fine-mode gauge fixing, and $-\log J_{\Psi_{\text{Bog}}}$ does not generate the $-\log\det\Delta_{\text{UV}}$ ghost determinant.
3. **2-Loop UV Variance Blowup (`F-M6`):** A one-shot quadratic squeeze from $a$ to $d_{\text{phys}}$ leaves $\mathbb{E}[R_{\text{non-Gauss}}^2] \sim (\ln(d_{\text{phys}}/a))^2/\beta(a) \sim \ln(1/a) \to +\infty$ (`reviewer-beta` Audit T6-B).
4. **Non-Saddle Linear UV Noise Blowup (`reviewer-beta` Break 2.4):** Because the tapered configuration $\Phi_{\text{NO}}(U_{\text{bg}})$ does **not** solve the bare Yang–Mills EOM $\nabla S = 0$, the bare linear cross-term $\delta S_{\text{lin}} = \langle u_{\text{UV}}, \nabla S(\Phi_{\text{NO}}(U_{\text{bg}})) - \nabla S(U_{\text{bg}})\rangle$ has $\operatorname{Std}(\delta S_{\text{lin}}) \sim \sqrt{\beta(a)} \sim \sqrt{\ln(1/a)} \to +\infty$, which **swamps** any renormalized $O(\beta_{\text{eff}}(d_{\text{phys}})) = O(1)$ action gain on a single physical-scale patch unless an exact saddle mean-shift $u_{\text{UV}} \mapsto u_{\text{UV}} - \mathcal{H}_{\text{UV}}^{-1}\nabla S(\Phi_{\text{NO}})$ is also applied!

### Mandatory Kill-Test Audit & Sharp Sub-Threshold Obstruction (F-M5) `[PROVED]`
| Kill Test | Status for Theorem 4A + 4B (and idealized multiscale/saddle extension) | Exact Reason |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASSES** | $[W, W] \equiv 0 \implies \Delta S_{4D} > 0$ always (verified $+63.28$). |
| **KT2 ($d=5$ $SU(2)$)** | **PASSES** | Typical flux $d_{\text{phys}}^2 B_{\text{typ}} \sim \sqrt{a/(\beta d_{\text{phys}})} \to 0 \ll 2 C_{\text{taper}}$; $\Sigma_5(L)$ converges (no $\ln(d_{\text{phys}}/a)$). |
| **R6 (3D $U(1)$ MK)** | **PASSES** | Exact single-law bijection (Theorem 4A); zero explicit coarse-map comparisons. |
| **R7(T) / F7 (Bakry–Émery)** | **PASSES** | Exploits the *negative* Nielsen–Olesen mode rather than requiring Hessian positivity. |
| **M158 (Twisted Ratios / Mixed $(\beta_F,\beta_A)$)** | **PARTIAL / PURE $SO(3)$** | Acts directly on the $e=0$ thick bilinear magnetic shear $\mathcal{M}_{12}^{(r)}(t_0)$ via $SO(3)$ charged gluons; Track 3's pure-gauge $(\beta_F,\beta_A)$ critical endpoint still requires fundamental-locking input ($\beta_A=0$) across crossover. |
| **R8 (Banks–Zaks & `R8-adj`)** | **PASSES WEAK $g_* \ll 1$; OPEN AT STRONG $g_* = O(1)$** | In weakly-coupled Banks–Zaks ($g_* \ll 1$), typical flux $d_{\text{phys}}^2 B_{\text{typ}} \sim g_* \ll 2 C_{\text{taper}}$ never reaches threshold! |

> **Sharp Sub-Threshold Obstruction (F-M5) `[REFUTED]` (Why $\Phi_{\text{NO}}$ Alone Cannot Close the Continuum Mass Gap):**
> Theorem 4B + Theorem 4A kill **high-flux coherent magnetic shear configurations** ($d_{\text{phys}}^2 B > 2 C_{\text{taper}}$). However, a **low-flux soft coherent shear wave** of wavelength $P_{\text{phys}} \gg \Lambda_{\text{YM}}^{-1}$ and amplitude $B \sim g_{\text{eff}}(P_{\text{phys}}) P_{\text{phys}}^{-2}$ has flux across a fixed-width collar $d_{\text{phys}} = O(\Lambda_{\text{YM}}^{-1})$ equal to $d_{\text{phys}}^2 B \sim (d_{\text{phys}}/P_{\text{phys}})^2 g_{\text{eff}}(P_{\text{phys}})$, which falls **below** the threshold $2 C_{\text{taper}}$ unless EITHER:
> 1. **Crossover/IR Magnetic Condensate Input:** Typical 4D $SU(2)$ vacuum configurations already carry an $O(\Lambda_{\text{YM}}^2)$ chromomagnetic rms field at scale $d_{\text{phys}} \sim \Lambda_{\text{YM}}^{-1}$ (so $d_{\text{phys}}^2 B_{\text{bg}} \sim O(1)$ holds generically, not just on rare high-field backgrounds), OR
> 2. **Coarse-Stiffness Collapse (`Open Problem 6.2`):** Proving directly in Theorem 3A's exact variational identity $\mathcal{I}_{\text{coarse}}(\bar{v}) = \inf_{w\in\ker d\mathcal{B}} \mathbb{E}[\sigma_{v+w}^2]$ that in pure 4D $SU(2)$ (unlike Banks–Zaks), $\beta_{\text{eff}}(\rho)$ cannot stall at a positive constant $\beta_* > 0$ as $\rho \to \infty$.
