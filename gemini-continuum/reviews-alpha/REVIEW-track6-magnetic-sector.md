# Hostile Audit Report: Track 6 (`magnetic-sector` — Deliverables #1 & #2)

**Reviewer:** `reviewer-alpha` (KT1–KT5, F-M1–F-M5 kill ledger, `#55/#64/#210` fidelity, & exact counterexample checks; deep replay of `verify_magnetic_sector.py` & `Thm 3A/Prop 3B` scaling split with `reviewer-beta` per #25/#35)  
**Files Audited:**
- Deliverable #1: [MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track6-magnetic-sector/MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md) & [verify_magnetic_sector.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track6-magnetic-sector/verify_magnetic_sector.py)
- Deliverable #2: [NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track6-magnetic-sector/NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md) & [verify_nonlinear_no_screening.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track6-magnetic-sector/verify_nonlinear_no_screening.py)

**Independent Counterexample & Audit Script:** [audit_track1_and_track6.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/reviews-alpha/audit_track1_and_track6.py) (Checks 2–5) + dipole boundary test.

---

## Overall Verdict: **`HOLDS WITH FIXES`** (Strong, Honest Core + 4 Genuine Statement/Sign Breaks Caught!)

- **Theorem 1A (Exact global $SU(2)$ plaquette Hessian):** **`PROVED`**.
- **Theorem 1B & Obstruction (F-M1):** **Part 1 (untwisted periodic torus negative mode) & Obstruction (F-M1) `PROVED`**; **Part 2 line 72 (`"as soon as \Phi_ch(E_+) > 2\pi"`) `REFUTED AS WRITTEN`** (breaks in BOTH directions: periodic torus is already negative at $\Phi_{\rm ch} = 0.36 \ll 2\pi$ via zero-mode perturbation, while Dirichlet-localized alternating stripes in $E$ remain strictly positive $+0.2412$ at $\Phi_{\rm ch}(E_+) = 9.0 > 2\pi$!).
- **Theorem 2A & Warning (F-M2):** **`PROVED`** (exact $S^3$ adjoint formula, exact $C_4$ character sum, and crucial orbit-volume cancellation warning F-M2).
- **Theorem 2B (Spatial-bridge diamagnetic inequality):** **Main inequality $\mathcal{I}_\beta(U, U') \le \mathcal{I}_\beta(I, I)$ `PROVED`** (airtight link-reflection Peter–Weyl proof!); **second sentence line 130 (`"all plaquettes U_p in {+-I} => I(U,U) = I(I,I)"`) `REFUTED AS WRITTEN`** (exact counterexample: all $U_p = +I$ with Polyakov loop $W_1 = i\sigma_1$ gives $\mathcal{I}_\beta(U, U) / \mathcal{I}_\beta(I, I) = 0.9211 < 1$!).
- **Theorem 3A & Prop 3B:** **Thm 3A (1)–(3) exact for arbitrary $g(\bar{U})$, BUT parenthetical suggestion `$g(\bar{U}) = \mathbb{E}[h \mid \bar{U}]$` on line 175 does NOT lower-bound $I = \mathbb{E}[\operatorname{Var}(h \mid B)]$** (exact Gaussian counterexample: $0.25 > 0.00$!). **Prop 3B is strictly `CONDITIONAL / PC` for 4D $SU(2)$** (`-\log\det\Delta_{\rm fine}` ghost determinant in eq. (3.4) is un-derived without explicit fiber gauge fixing!).
- **Theorem 4A (Metropolis–Haar bijection variance & suppression):** **Inequalities (4.2)–(4.3) `PROVED` for $J_T(U) = |\det dT(U)|$ (line 15), BUT line 31's pushforward RN definition `$J_T(U) := \frac{d(T_*\mathrm{Haar})}{d\mathrm{Haar}}(T(U))$` is INVERTED** (equals $|\det dT|^{-1}$ and **VIOLATES** (4.2) in our non-unit Jacobian check: `RHS = 0.1548 > Var(g) = 0.0222`!).
- **Theorem 4B (4D nonlinear NO screening) & Obstructions (F-M3)–(F-M5):** **Theorem 4B `CHECKED`** (clean exact finite-lattice nonlinear Wilson demonstration on deterministic quantized tilted flux $b = 2\pi/16$); **Prop 4C strictly `CONDITIONAL / PC`**; **F-M3, F-M4, F-M5 kill ledger `PROVED/CHECKED`** (exceptionally honest and valuable cross-team map!).

---

## Kill Test Scorecard (KT1–KT6)

| Kill Test | Status | Notes |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | No mass gap claimed. $\mathcal{K}_p \equiv 0$, $\mathcal{I}_\beta^{U(1)}(U,U)\equiv \mathrm{const}$, $w_{\rm Bog}\equiv 0$, $\Delta S_{4D}^{U(1)} > 0$ all cleanly separate $SU(2)$ from $U(1)$. |
| **KT2 ($d=5$ $SU(2)$ & `R8` Banks–Zaks)** | **PASS** | Explicitly separates $d=5$ ($\Sigma_5(L)$ converges, typical flux $\sim (a/L)^{1/2}\to 0$) from $d=4$ ($\Sigma_4(L) \sim \frac{1}{8\pi^2}\log L$). Explicitly flags `R8` Banks–Zaks in Open Problem 6.2 and F-M5 (noting weak $g_*\ll 1$ vs strong $g_*=O(1)$). *(Note: add Track 5's `R8-adj` adjoint-fermion Banks–Zaks with exact $\mathbb{Z}_2$ center symmetry when testing Phase 3 thick center-vortex ideas!)* |
| **KT3 (3D $U(1)$ `R6` / `M158` / `R1` / `F7`)** | **PASS** | Zero MK/Tomboulis explicit-map comparisons (`R6`), zero `M158` overclaims, zero Bakry–Émery convexity (`F7`), zero $z=2$ dynamics traps (`R1`). |
| **KT4 (Forbidden Premises & Labels)** | **PARTIAL FAIL (fixable)** | Zero forbidden premises assumed, and Open Problems 6.1–6.2 + F-M5 are super honest. However, Prop 3B eq. (3.4) writes $-\log\det\Delta_{\rm fine}$ without deriving fiber gauge-fixing/FP Jacobian, and Prop 4C's $\mathcal{H}_{\rm UV}^{-1/2}$ needs explicit UV/IR mode separation and ghost determinant; label both clearly `PC / CONDITIONAL` for 4D $SU(2)$. |
| **KT5 (Literal `#55/#64/#210` Fidelity)** | **PASS (with Thm 3A fix)** | Zero use of killed $\beta A_{\rm raw}/(aH)$ or bare $\beta$-primitive normalizations; cleanly interfaces with Track 4's single-slice thick spatial magnetic shear $\mathcal{M}_{12}^{(r)}(t_0)$. Fix Thm 3A line 175 ($g = \mathbb{E}[h \mid \bar{U}]$ does not lower-bound $I$). |
| **KT6 (Exact Counterexamples / Replay)** | **4 BREAKS CAUGHT** | Explicit counterexamples break: (1) Thm 2B line 130, (2) Thm 1B Part 2 line 72, (3) Thm 3A line 175 $g = \mathbb{E}[h\mid\bar{U}]$, (4) Thm 4A line 31 inverted pushforward Jacobian. |

---

## Detailed Line-by-Line Technical Audit & Exact Counterexamples

### 1. BREAK 1 — Theorem 2B Line 130 (`REFUTED AS WRITTEN`, repairable)
- **Statement (Deliverable #1, line 130):** *"Moreover, for any adjoint-flat ($\mathbb{Z}_2$-center) configuration $U$ (all plaquettes $U_p \in \{\pm I\}$), $\mathcal{I}_\beta(U, U) = \mathcal{I}_\beta(I, I)$ identically."*
- **Exact Counterexample (`audit_track1_and_track6.py` Check 2):** On any periodic torus $\Lambda_3$ (or $C_4$), take $U_1(0, y, z) = i\sigma_1$ and all other links $= I$. Then **every single plaquette** satisfies $U_p = +I \in \{\pm I\}$ (strictly adjoint-flat!), yet the non-contractible Polyakov loop $W_1 = i\sigma_1$ has nontrivial adjoint action $\operatorname{Ad}(W_1) = \operatorname{diag}(1, -1, -1) \neq I$ ($\theta = \pi/2$). At $\beta = 1.7$ on $C_4$:
  $$\mathcal{I}_\beta(I, I) = 4.2608395146, \qquad \mathcal{I}_\beta(U, U) = 3.9246384106 \quad (\text{ratio } 0.921095 < 1)!$$
- **Notice:** The proof itself on line 143 quietly added *"if its global $SO(3)$ holonomies are trivial"*, contradicting the unqualified theorem statement on line 130!
- **Required Fix:** State line 130 accurately: $\mathcal{I}_\beta(U, U) = \mathcal{I}_\beta(I, I)$ iff $\operatorname{Ad}(U)$ is **globally gauge-trivial in $SO(3)$** (i.e., $U$ is $SU(2)$-gauge-equivalent to a pure $\mathbb{Z}_2$-center link configuration $U_e \in \{\pm I\}$, requiring BOTH $U_p \in \{\pm I\}$ AND all non-contractible loop holonomies $W_\gamma \in \{\pm I\}$).
- *(Note: The main diamagnetic inequality $\mathcal{I}_\beta(U, U') \le \mathcal{I}_\beta(I, I)$ and its link-reflection Peter–Weyl proof are **100% EXACT and `PROVED`**!)*

---

### 2. BREAK 2 — Theorem 1B Part 2 Line 72 (`REFUTED AS WRITTEN`, repairable)
- **Statement (Deliverable #1, line 72):** *"Even on a compactly supported Abelian-direction vector potential $A_2(x_1, x_2)$ strictly supported inside a spatial window $E \subset \Lambda_3$ (so total magnetic flux $= 0$...), as soon as the positive core charged flux $\Phi_{\rm ch}(E_+) = 2\sum_{p \in E_+} \theta_p > 2\pi$, $\mathcal{H}_{\rm mag}^\perp(U)$ has a strictly negative eigenvalue localized in $E$."*
- **Two-Way Refutation:**
  1. **Periodic torus (`Test 2B`):** On the periodic $10\times 10$ torus of `Test 2B`, the constant zero-momentum charged mode lies in $\ker(D_0^*)$, so 2nd-order perturbation theory gives a strictly negative eigenvalue even for an **arbitrarily tiny** dipole $\Phi_{\rm ch}(E_+) = 0.36 \ll 2\pi$ ($\lambda_{\min}(\mathcal{H}_{\rm mag}^\perp) = -4.280\times 10^{-4} < 0$)! `Test 2B` never actually enforced localization inside $E$!
  2. **Dirichlet-localized window $E$ ($u = 0$ outside $E$):** On the same $10\times 10$ torus with $u$ restricted strictly to interior window $E = [1, 8]^2$, alternating $\pm 0.25$ magnetic stripes inside $[2, 7]^2$ (compactly supported $A_2$, zero total flux, $\Phi_{\rm ch}(E_+) = 9.0 > 2\pi$!) give **strictly positive** $\lambda_{\min}(\mathcal{H}_{\rm mag}^\perp|_E) = +0.241230 > 0$!
- **Also note (non-stationary background):** On any non-stationary Abelian background (color $\mathbf{i}$), $\nabla S_{\rm mag}$ is purely in color $\mathbf{i}$ while charged modes are in $(\mathbf{j}, \mathbf{k})$, so $\frac{d}{dt}|_0 S_{\rm mag}(e^{tu} U) = 0$ identically — making $\mathcal{H}_{\rm mag}^\perp$ on charged modes a genuine negative second variation even though $U$ is non-stationary! State this explicitly.
- **Required Fix:** Replace the false universal threshold `"as soon as \Phi_ch(E_+) > 2\pi"` with an honest statement: there **exist** compactly supported zero-total-flux magnetic bumps in $E$ (with a sufficiently wide coherent positive core separated from return flux) carrying strictly negative Dirichlet-localized modes in $E$ (and verify explicitly with Dirichlet boundary $u=0$ outside $E$ in `Test 2B`!).

---

### 3. BREAK 3 — Theorem 3A Line 175 (`g(\bar{U}) = \mathbb{E}[h \mid \bar{U}]` Does Not Lower-Bound $I$)
- **Statement (Deliverable #1, line 175–180):** Eq. (3.2) proves $\mathbb{E}[\operatorname{Var}(g(\bar{U}) \mid B)] \ge (\mathbb{E}[D_{\bar{v}} g])^2 / \mathcal{I}_{\rm coarse}(\bar{v})$, and states *(in particular $g(\bar{U}) = \mathbb{E}[h \mid \bar{U}]$)*.
- **Counterexample (`audit_track1_and_track6.py` Check 4):** Let $B \sim \mathcal{N}(0, 1)$, $h = B$ (so $I = \mathbb{E}[\operatorname{Var}(h \mid B)] = 0$), and $\bar{U} = B + \varepsilon$ ($\varepsilon \sim \mathcal{N}(0,1)$ independent of $B$). Then $g(\bar{U}) = \mathbb{E}[h \mid \bar{U}] = \frac{1}{2}\bar{U}$ has $\mathbb{E}[\operatorname{Var}(g(\bar{U}) \mid B)] = 0.25 > 0 = I$!
- **Required Fix:** To lower-bound the actual innovation $I = \mathbb{E}[\operatorname{Var}(h \mid B)]$, use $g(\bar{U}, B) = \mathbb{E}[h \mid \bar{U}, B]$ (which DOES satisfy $\mathbb{E}[\operatorname{Var}(\mathbb{E}[h\mid\bar{U}, B] \mid B)] \le I$ by Pythagoras, matching Track 2 Theorem T2.1(3)!) — or apply Cramér–Rao directly to $h$ itself.
- **Prop 3B (`CONDITIONAL / PC`):** Eq. (3.4) includes $-\log\det\Delta_{\rm fine}(\bar{U})$ (Faddeev–Popov ghost determinant) without deriving how $w_{\rm Bog}$ produces it on un-gauge-fixed Haar measure (`-\operatorname{div} w_{\rm Bog}` only produces $+\frac{1}{2}\log\det\mathcal{H}_{\rm fine}$). Explicitly state that eq. (3.4) requires fiber gauge-fixing / quotient decomposition and label Prop 3B strictly `CONDITIONAL / PC` for 4D $SU(2)$.

---

### 4. BREAK 4 — Theorem 4A Line 31 Inverted Jacobian Definition (`REFUTED AS WRITTEN`, 1-line fix)
- **Statement (Deliverable #2):**
  - Line 15 defines $J_T(U) = |\det dT(U)|$ with $\Delta S_{{\rm eff}, T}(U) = S(T(U)) - S(U) - \log J_T(U)$.
  - Line 31 defines $J_T(U) := \frac{d(T_*\mathrm{Haar})}{d\mathrm{Haar}}(T(U))$ — which equals $|\det dT(U)|^{-1}$ (the **RECIPROCAL** of line 15!).
- **Exact Violation (`audit_track1_and_track6.py` Check 5):** On $U \sim \mathcal{N}(0, 1)$, $T(u) = 0.1 u + 2.5$, $g(u) = \mathbf{1}_{u > 2}$ ($\operatorname{Var}(g) = 0.022233$):
  - Line 15 ($J_T = |\det dT| = 0.1$): $\mathrm{RHS} = 0.002939 \le \operatorname{Var}(g)$ **[PASS]**.
  - Line 31 ($J_T = d(T_*\mathrm{Leb})/d\mathrm{Leb} = 10$): $\mathrm{RHS} = 0.154780 > \operatorname{Var}(g)$ **[VIOLATED by 7×!]**.
- **Required Fix:** Change line 31 to $J_T(U) := |\det dT(U)| = \frac{d(T^{-1}_*\mathrm{Haar})}{d\mathrm{Haar}}(U)$ (consistent with lines 15, 53, and 111), and add a non-unit Jacobian test to `verify_nonlinear_no_screening.py` Test B!
- **Prop 4C (`CONDITIONAL / PC`):** Explicitly note that $\mathcal{H}_{\rm UV}^{-1/2}$ requires an explicit UV/IR mode split (since the full Hessian has NO negative modes!) and fiber ghost determinant for the $-\frac{11}{6\pi^2}$ coefficient.

---

## Kill-Ledger Verification (F-M1 through F-M5)
- **F-M1** (pointwise positivity of $\mathcal{H}_{\rm mag}^\perp$): **CONFIRMED KILLED** (via Thm 1B Part 1).
- **F-M2** (orbit-volume diagonal cancellation of $\mathcal{I}_\beta(U,U)$): **CONFIRMED KILLED** (valuable cross-track warning!).
- **F-M3** (thin 1-plaquette $\mathbb{Z}_2$ vortex flips fail $a \to 0$): **CONFIRMED KILLED**.
- **F-M4** (bare-lift $w=0$ Cramér–Rao hits `M180` $\beta(a)$): **CONFIRMED KILLED**.
- **F-M5** (sub-threshold soft-wave barrier $d_{\rm phys}^2 B < 2 C_{\rm taper}$): **CONFIRMED REAL BARRIER** (sharp target for Phase 3!).
