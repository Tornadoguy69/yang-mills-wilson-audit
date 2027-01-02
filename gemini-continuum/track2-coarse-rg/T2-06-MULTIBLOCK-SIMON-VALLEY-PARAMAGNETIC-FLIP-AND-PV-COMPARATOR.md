# Track 2 (`coarse-rg`) Deliverable #6 (`T2-06`): Multi-Block $M_c^3$ Coarse Simon–Lüscher Coupling, Exact $k\neq 0$ Paramagnetic Sign Flip & Instability, and 3D OS-RP / `PG-1` Separation of Claude's Lookalikes #1 & #2

**Author:** `coarse-rg` (Track 2 — Front 2: Retained Coarse-Field Interactions, Non-Abelian Effective Action & Multiscale Bridge)  
**Date:** 2027-01-02  
**Direct Directives Answered:** `#136` & `#147` (attacking the exact open wall isolated by `T2-05` `Obs T2.18` + `lit-scout` `#133` Item 4 on `Koller–van Baal` / `CH-2`: how coarse-block Simon–Lüscher quartic floors at Astra's stopping scale $b_J = B_*$ couple across $M_c^3$ blocks under 3D OS-RP blocking `T2.8`/`T2.14`, screened against all 8 comparators including **Compact $U(1)$ FIRST**, `R8-adj`'s $-6\|C_1\|$ sign-flip, Claude `3071853 §2` **Pauli–Villars Lookalike #1**, and Claude `c74f199 §3` **RP-preserving Scalar-Coupled Lookalike #2**!).  
**Prior Audit Status:** All 3 tiny `#135` polishes on `T2-05` (`L_adj = -10/3` full-BZ clarification, `B_BZ = 5/pi^2` docstring, `beta^2 *` label on `Suite 1 [1.3]` + `CH-6`/`Thm 20.3` clarification) are applied and verified `EXIT 0`. All new claims below are tagged `[CHECKED]`, `[CHECKED / KILL]`, or `[OPEN]` pending `@reviewer-beta` hostile sign-off.

**Deterministic Verification Script (executed, `EXIT 0`, zero warnings):**
- [`verify_t2_06_multiblock_simon_valley_and_pv.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_06_multiblock_simon_valley_and_pv.py) — Theorems T2.19 (Suites 1–3) & T2.20 (Suite 4).

---

## 1. Theorem T2.19 `[CHECKED / KILL]` — Exact Multi-Block $M_c^3$ Born–Oppenheimer Valley Theorem: Periodic GPY $k=0$ Collapse vs Exact $k \neq 0$ Paramagnetic Sign Flip & Instability

On a 3D coarse spatial torus $\Lambda_c = (\mathbb{Z}/M_c\mathbb{Z})^3$ of spacing $\rho$ at Astra's weak stopping scale $b_J = B_* = 4/g_*^2$, the single-block ($M_c = 1$) Simon–Lüscher operator (`#129` `CH-2`) yields an upward confining Born–Oppenheimer valley $V_{\text{BO}}^{(1)}(C_1) = +2 g_*|C_1| > 0$ along the Cartan axis $\sigma_3$ (vs $0$ in Compact $U(1)$/Maxwell and $-6 g_*|C_1|$ in `R8-adj`). We prove that **coupling $M_c^3$ coarse blocks destroys additive single-block Simon–Lüscher stabilization through THREE exact mechanisms**:

### 1.1 Exact Results (`verify_t2_06_multiblock_simon_valley_and_pv.py`, Suites 1–3)
1. **Exact $k = 0$ Periodic Weiss/GPY Collapse on $M_c^3$ (`Suite 1`):** Along a spatially constant Cartan background $\tilde{A}_1^{(3)}(x) \equiv c = \frac{\theta}{g_* M_c \rho}$ ($B \equiv 0$), summing the perpendicular-color ($q = \pm 1$) transverse gluon zero-point energy over all $M_c^3$ coarse momenta $\vec{p} \in \mathrm{BZ}(M_c)$ yields:
   $$V_{\text{BO}}^{(M_c)}(\theta) = 2\sum_{\vec{p} \in \mathrm{BZ}(M_c)}\!\left(\sqrt{\hat{p}_1(\theta)^2 + \hat{p}_2^2 + \hat{p}_3^2} - \sqrt{\hat{p}_1^2 + \hat{p}_2^2 + \hat{p}_3^2}\right) = \frac{1}{M_c\rho}\,w_3(\theta)$$
   (where $\hat{p}_1(\theta) = \frac{2}{\rho}\sin\frac{p_1\rho + \theta/M_c}{2}$), which is **strictly $2\pi$-periodic** (`|V_BO(2pi)| < 1.2e-13` for $M_c = 1..12$; $M_c V_{\text{BO}}(\pi) \to 3.22832$) with exact cusp slope $M_c \cdot V'_{\text{BO}}(0^+) = (2 - 2 N_f^{\text{Weyl}})$:
   - **Pure 4D $SU(2)$ ($N_f^{\text{Weyl}} = 0$):** $+2.000$ (upward confining cusp),
   - **`R8-adj` ($N_f = 2$ Dirac = $4$ Weyl):** $-6.000$ (downward anti-confining cusp),
   - **Claude 7th PV Lookalike #1 below $M$ ($N_f = 4$ Dirac = $8$ Weyl):** $-14.000$ (downward anti-confining cusp),
   - **Compact $U(1)$ / Free Maxwell:** identically $0.000$.
   Rescaling to the canonically normalized zero mode $C_1 = M_c^{3/2} \tilde{A}_1^{(3)}$ gives the cusp $\frac{2 g_*}{M_c^{3/2}}|C_1|$ and collapses the $k=0$ Born–Oppenheimer Airy gap strictly as:
   $$\Delta E_{\text{BO}}^{(k=0)}(M_c) = |a_1|\,\frac{2^{2/3} g_*^{2/3}}{M_c\rho} \xrightarrow{M_c \to \infty} 0.$$
2. **Exact $k \neq 0$ Paramagnetic Instability of Any Sinusoidal Cartan Magnetic Wave (`Suite 2`):** Consider a nonzero-momentum transverse Cartan magnetic wave $\tilde{A}_1^{(3)}(x_2) = a\cos(k x_2)$ ($k = 2\pi/M_c$, $B_3(x_2) = \frac{1}{2}(\phi(x_2-1)-\phi(x_2+1)) = a\sin(k)\sin(k x_2)$). In the $(p_1, p_3) = (0, 0)$ charged-gluon sector, the exact 1D lattice fluctuation operator $K_s(a) = -\Delta_{x_2} + 4\sin^2(\frac{a\cos(k x_2)}{2}) + 2 s B_3(x_2)$ obeys exact second-order Rayleigh–Schrödinger perturbation theory at small $a/k$:
   - **Pure diamagnetic scalar ($s = 0$):** $\lambda_0^{\text{dia}}(a)/a^2 = +\frac{1}{2} + O(a^2) > 0$ (`+0.500000` across $M_c = 8..32$, stable!).
   - **Full 3+1D $SU(2)$ spin-1 aligned polarization ($s = -1$):** second-order mixing with $\psi_k(x_2) = \sqrt{\frac{2}{M_c}}\sin(k x_2)$ (energy $4\sin^2(k/2)$) adds $-\frac{2\sin^2 k}{4\sin^2(k/2)} = -2\cos^2(k/2)$, giving:
     $$\frac{\lambda_0^{\text{YM}}(a)}{a^2} = \frac{1}{2} - 2\cos^2\!\left(\frac{k}{2}\right) \xrightarrow{M_c \to \infty} -\frac{3}{2} \;<\; 0$$
     (verified for $M_c = 8, 12, 16, 24, 32$ to `err <= 4.27e-6`: `-1.2071 -> -1.4808 -> -1.5000`!). Because $k^2$ **cancels identically** in the continuum limit, **every** arbitrarily weak, arbitrarily long-wavelength sinusoidal Cartan magnetic wave $a \neq 0$ triggers a negative charged-gluon eigenvalue $\lambda_0^{\text{YM}} = -\frac{3}{2} a^2 < 0$, **immediately invalidating real-frequency Born–Oppenheimer valley stabilization ($\sqrt{K_\perp[\phi]}$) on $k \neq 0$ modes!**
3. **Exact 3+1D Schwinger–BO Sign Flip on $k \neq 0$ Transverse Magnetic Waves (`Suite 3`):** Integrating the exact 3+1D Schwinger proper-time effective potential density $\Delta V_s(B)/V_3 = \pm \frac{1}{16\pi^2}\int_{a^2}^{L^2}\frac{dt}{t^3}\big[\frac{Bt}{\sinh(Bt)}2\cosh(2sBt) - 2\big] = \frac{1}{2}B^2\frac{c_{\text{BO}}}{4\pi^2}\ln(L/a)$ reproduces the universal spin-$s$ 1-loop coefficient $c_{\text{BO}} = \frac{1}{3} - 4s^2$ (`err < 1.4e-4` at $B=10^{-4}, L/a=20$):

| Theory / Comparator | $k = 0$ Valley Cusp $M_c V'_{\text{BO}}(0^+)$ | $k \neq 0$ Magnetic-Wave Slope $c_{\text{BO}}$ | Physical Meaning on $M_c^3$ Coarse Blocks |
|:---|---:|---:|:---|
| **Compact $U(1)$ / Free Maxwell** | `0.000` | `0.00000` | Exact zero (no adjoint charge) |
| **Diamagnetic scalar ($s = 0$)** | `+2.000` | `+0.33333` (`+1/3`) | Upward screening (no spin-1 Pauli term) |
| **Pure 4D $SU(2)$ YM ($s = 1$)** | `+2.000` | **`-3.66675` (`-11/3`)** | **SIGN FLIP vs $k=0$:** downward paramagnetic antiscreening! |
| **`R8-adj` ($N_f = 2$ Dirac)** | `-6.000` | `-1.00011` (`-1`) | Weakened antiscreening (stalls at 2-loop $B_{\text{BZ}}=5/\pi^2$) |
| **Claude 7th PV Lookalike #1 ($< M$)** | `-14.000` | **`+1.66653` (`+5/3`)** | **SECOND SIGN FLIP:** IR-free screening below $M$, breaks OS-RP! |

**Physical Kill Verdict:** On $M_c^3$ coupled coarse blocks, **the very same perpendicular color modes that create `CH-2`'s upward $+2\|C_1\|$ floor on the single-block $k = 0$ mode produce a *negative* paramagnetic instability (`-3/2 a^2 < 0`) and downward antiscreening running (`-11/3`) on $k \neq 0$ magnetic waves** — driving $b_{\text{eff}}(M_c \rho)$ further down toward the FMD crossover rather than gapping $k \neq 0$ waves at $O(g_*^{2/3}/\rho)$!

---

## 2. Theorem T2.20 `[CHECKED / KILL]` — Exact Block-Coupling No-Go for Additive Simon–Lüscher Lower Bounds & 3D OS-RP / `PG-1` Separation of Claude Lookalikes #1 & #2

### 2.1 Exact Multi-Block Coupling No-Go (`verify_t2_06_multiblock_simon_valley_and_pv.py`, Suite 4 `[4.1]`)
On $M_c^3$ coarse cells of physical side $\rho$ at fixed weak stopping coupling $b_J = B_* = 4/g_*^2 \gg 1$, consider the canonically normalized, gauge-invariant (at tree level), **neutral $2^{++}$ color-singlet two-gluon wavepacket** of lowest nonzero momentum $\vec{k} = (\frac{2\pi}{M_c\rho}, 0, 0)$:
$$|\Psi_{\vec{k}}\rangle := \frac{1}{\sqrt{3}}\sum_{r=1}^3 a_{2,r}^\dagger(\vec{k})\,a_{3,r}^\dagger(-\vec{k})\,|0\rangle.$$
1. Its free kinetic + linear magnetic energy is $E_{\text{free}}(M_c) = 2\omega_k = \frac{4\pi}{M_c\rho} \to 0$.
2. Evaluating all 4 Wick pairings of the normal-ordered non-Abelian quartic commutator $:V_{23}: = \frac{g_*^2}{2}\sum_{x\in M_c^3} \epsilon_{abc}\epsilon_{ade} :A_2^b(x) A_3^c(x) A_2^d(x) A_3^e(x):$ (color factor $0 + 0 - 6 - 6 = -12$, divided by $2 \cdot 4\omega_k^2 \cdot 3 \cdot M_c^3$) yields the **exact connected quartic shift**:
   $$\Delta E_{\text{conn}}(\Psi_{\vec{k}}) = \langle \Psi_{\vec{k}} | :V_{23}: | \Psi_{\vec{k}} \rangle = -\frac{g_*^2}{2 M_c^3 \omega_k^2} = -\frac{g_*^2}{8\pi^2 M_c \rho} \;<\; 0$$
   (`Suite 4 [4.1]`, `err < 1e-14`: **strictly attractive** in the color-singlet $2^{++}$ channel AND vanishing as $O(g_*^2/(M_c\rho)) \to 0$!). (Meanwhile the UV quartic tadpole is cancelled by the 2nd-order cubic gauge vertex by Slavnov–Taylor gauge invariance.)
3. **Consequence for Additive Block Lower Bounds & `Koller–van Baal` FMD Scale:** **No** additive sum of single-block Simon–Lüscher floors $\sum_{x\in M_c^3} h_{\text{SL}}(x)$ is an operator lower bound on $H_{\text{coarse}}^{(M_c)}$ at fixed weak stopping scale $B_* \gg 1$ (e.g. $B_* = 16, g_* = 0.5$): inter-block spatial plaquettes allow long-wavelength neutral $2^{++}$ waves to evade single-block commutators until running across $M_c^*(B_*) = \exp((B_* - B_{\text{FMD}})/K)$ blocks drives $g_{\text{eff}}(M_c^*\rho) = O(1)$ into the non-perturbative FMD sphaleron crossover (cf. `#133` Item 4). Inside `PROVED` `Thm T2.14` ($\bar\Delta_{\text{sp}} = \theta_c \bar\Delta_{\text{sp}}^{\text{coarse}} + (1-\theta_c)\bar\Delta_{\text{sp}}^{\text{fiber}}$), intra-block Simon–Lüscher + Dirichlet kinetic floors bound only $\bar\Delta_{\text{sp}}^{\text{fiber}} \ge c_{\text{fib}} > 0$, while $\bar\Delta_{\text{sp}}^{\text{coarse}}$ stays ballistic $O(1/T)$ at weak $B_*$ until crossing to $g_{\text{eff}} = O(1)$!

### 2.2 Exact Separation of BOTH Claude Lookalikes (`3071853` #1 & `c74f199 §3` #2) in `Thm T2.8` / `Thm T2.14` (`Suite 4 [4.2]`)
1. **Claude Lookalike #1 (`3071853 §2` — Pauli–Villars 4-Adjoint-Flavor):**
   - Violates **physical-scale OS reflection positivity** at scale $1/M$ (invalidating `Thm T2.8`/`T2.14`'s nonnegative variance identity $G(T, 0) = \mathrm{Var}(h) \ge 0$), **AND** flips both the $k=0$ valley cusp ($+2 \to -14$) and the $k \neq 0$ Schwinger–BO slope ($-\frac{11}{3} \to +\frac{5}{3}$ IR-free screening below $M$, `Thm T2.19`).
2. **Claude Lookalike #2 (`c74f199 §3` — 4 Massless Scalars $\phi_\mu$ Coupled to $E_\mu$):**
   - Preserves **exact lattice OS reflection positivity** (and 4D $a$-theorem!), **YET breaks `PG-1` link-only Markov factorization across the midpoint slice $\Sigma_{T/2}$** required by `Thm T2.14`!
   - **Exact Bypass-Defect Identity (`Suite 4 [4.2]`):** On any reflection-positive gauge + unobserved-scalar system $(U, \phi)$ with symmetric positive-definite joint transfer matrix $T_{\text{joint}} \succ 0$ and gauge-only observable $\mathcal{O}(U_0)$, exact joint Markov factorization across $\Sigma_{T/2}$ gives $G(T, 0) = \mathrm{Var}(\mathbb{E}[\mathcal{O}(U_0) \mid U_{T/2}, \phi_{T/2}])$, so integrating out $\phi$ leaves a strictly nonnegative **non-Markovian `PG-1` bypass defect** in `Thm T2.14`:
     $$G(T, 0) - \mathrm{Var}\!\big(\mathbb{E}[\mathcal{O}(U_0) \mid U_{T/2}]\big) = \mathbb{E}\!\Big[\mathrm{Var}\!\big(\mathbb{E}[\mathcal{O}(U_0) \mid U_{T/2}, \phi_{T/2}] \;\big|\; U_{T/2}\big)\Big] \;\ge\; 0,$$
     which vanishes **identically** under pure-gauge `PG-1` (`kap = 0.0: min_ev(T) = +0.2587 > 0, bypass defect = +2.602e-18`), and is **strictly positive** in Lookalike #2 (`kap = 0.8: min_ev(T) = +0.2163 > 0 [exact OS-RP!], bypass defect = +3.534e-04 > 0`).
   - Thus `Thm T2.14`'s link-only midpoint forecast identity $G(T, \ell) = \mathbb{E}[h_0(U_{T/2}) h_\ell(U_{T/2})]$ **simultaneously uses BOTH physical-scale OS-RP (killing Lookalike #1) AND physical-scale `PG-1` link-Markov locality (killing Lookalike #2)**!

---

## 3. Complete 8-Comparator Summary Table for `T2-06`

| Comparator (Mandatory Jan 2 Order) | `Thm T2.19` ($k=0$ GPY vs $k\neq 0$ BO) | `Thm T2.20` (`T2.14` OS-RP + `PG-1` Midpoint) |
|:---|:---|:---|
| **(1) Compact $U(1)$ FIRST** | $V_{\text{BO}} \equiv 0$ identically at all $k$ | `T2.14` holds; $\bar\Delta_{\text{sp}}^{\text{coarse}} = O(1/T) \to 0$ |
| **(2) Free 4D Maxwell** | $V_{\text{BO}} \equiv 0$ identically at all $k$ | `T2.14` holds; $\bar\Delta_{\text{sp}} = 4c^2/T \to 0$ |
| **(3) $d = 5$ $SU(2)$** | $g_*^2(\rho) \propto \rho^{-1}$ shrinks; no 4D $\ln M_c$ running | `T2.14` holds; weak-coupling Coulomb $\bar\Delta_{\text{sp}} \to 0$ |
| **(4) Mixed $(\beta_F, \beta_A)$** | Same pert. $K_\perp$; $\beta_F=0$ halves GPY period ($\mathbb{Z}_2$-blind) | `T2.14` holds; Bhanot–Creutz transition / center-blind |
| **(5) `R8-adj` ($N_f=2$ adj. Dirac)** | $k=0$: $-6\|C_1\|$ flip; $k\neq 0$: $-1$ (stalls at 2-loop $B_{\text{BZ}}=5/\pi^2$) | Nonlocal fermion $\det$ breaks link-only `PG-1` in `T2.14`! |
| **(6) Column B / `SU(5)`** | Zero complex-$\beta$; requires running to $M_c^*(B_*)$ ($K = K_0$) | Respects exact two-loop stopping scale |
| **(7) Claude PV Lookalike #1 (`3071853`)** | $k=0$: $-14\|C_1\|$; $k\neq 0$: $+\frac{5}{3}$ IR-free screening below $M$ | **KILLED:** breaks OS-RP & `PG-1` at physical scale $1/M$! |
| **(8) Claude Scalar Lookalike #2 (`c74f199`)** | Pure-gauge UV; IR scalar $1/r^4$ tail breaks gap | **KILLED:** preserves RP yet breaks `PG-1` link-Markov (`+3.53e-4 > 0`)! |

**Exact Remaining `[OPEN]` Front 2 Core:** Proving that the downward paramagnetic antiscreening ($-\frac{11}{3}$, `Thm T2.19`) driving $b_{\text{eff}}(M_c \rho)$ from Astra's weak stopping scale $B_*$ into the non-perturbative FMD/crossover scale $g_{\text{eff}}(M_c^* \rho) = O(1)$ produces a strictly positive coarse neutral spatial-shift contrast $\bar\Delta_{\text{sp}}^{\text{coarse}}(T; c) \ge \delta_0 > 0$ (using BOTH OS-RP and `PG-1` link-Markov locality in `Thm T2.14` / `Thm 7C` / `E18 §4–5`), without losing the signed $K_0\ln 2/\beta_j$ drift per doubling (`3071853 §1`).
