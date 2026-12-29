# Hostile Audit Report: Track 4 (`shear-spectral`)

**Reviewer:** `reviewer-alpha`  
**Files Audited:**
- [EXACT-SPEC-SHEET-55-64-209-210.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track4-shear-spectral/EXACT-SPEC-SHEET-55-64-209-210.md)
- [SHEAR-NORMALIZATION-FISHER-AND-HESSIAN.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track4-shear-spectral/SHEAR-NORMALIZATION-FISHER-AND-HESSIAN.md)
- [verify_track4_identities.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track4-shear-spectral/verify_track4_identities.py)

**Independent Counterexample & Replay Script:** [audit_track4.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/reviews-alpha/audit_track4.py)

---

## Overall Verdict: **`HOLDS WITH FIXES`**

- **Exact Spec Sheet (`#55/#64/#209/#210/#236` & `E1`–`E4` audit):** **`HOLDS WITH MINOR LABEL FIXES`** (`CHECKED`).
- **Lemma 1.1 & Cor 1.2 (Double-odd spatial RP):** **`PROVED`**.
- **Theorem 1.3 (Disjoint-box variance floor):** **`HOLDS WITH FIXES`** (two genuine proof gaps: un-transported perturbation on random spanning tree + false $B_j \subset I_1\times\dots\times I_k$ claim for $k < 4$).
- **Corollary 1.4 (Raw-linear overlap table):** **`CONDITIONAL / HOLDS WITH FIXES`** ($k=4$ and Dot's $\beta A_{\text{raw}}/(aH)$ hold conditionally on `AcceptanceSpec`; conflates 4D $Z = \beta A_{\text{raw}}/(aH)$ with $k=2$ prefix; $k < 4$ numerator assumes unproved pointwise 2-point boundedness).
- **Prop 2.1, Prop 2.2, Theorem 2.3 (Weitzenböck + Buffer-projected Fisher bound):** **`PROVED` (with 1 dimensional typo fix on line 118 and 2 wording clarifications)**.
- **Theorem 3.1 (SU(2) magnetic Hessian):** **General formula + items (1),(3) `PROVED`; item (2) lines 136–137 `REFUTED AS WRITTEN`** (explicit counterexample in `audit_track4.py` Check 1; exact repair via trace cyclicity provided below).

---

## Kill Test Scorecard (KT1–KT6)

| Kill Test | Status | Notes |
|---|---|---|
| **KT1 (4D U(1) Maxwell)** | **PASS (honest scope)** | No gap claimed. Correctly flags that Thm 1.3, Mechanism A ($\Theta(1)$ overlap), and Thm 2.3 ($I_V \ll \beta\Delta$) hold in 4D U(1), and isolates $\vec{C}_p\cdot\vec{u}_p$ as purely non-Abelian. |
| **KT2 ($d=5$ SU(2) / R8)** | **PASS (honest scope)** | No gap claimed; algebraic identities are explicitly scoped as non-gap interface / regularity lemmas. |
| **KT3 (3D U(1) R6 / M158 / R1 / F7)** | **PASS** | Zero explicit-map comparisons, zero M158 overclaims, zero dynamics $z=2$ traps. |
| **KT4 (Forbidden Premises & Labels)** | **PARTIAL FAIL (fixable)** | Cor 1.4 depends on full `AcceptanceSpec` (`8e404f1`), which Dot 11:40 explicitly marks unproved/conditional; Summary Ledger line 154 drops the `CONDITIONAL` tag. Spec Sheet cites external Lean/PR formulas (`t_N`, `RegLocalNondegen.md`, `#55/#64`) without separating `C` (external) from `V` (re-proved here). |
| **KT5 (Literal `#55/#64/#210` Fidelity)** | **PASS (with Cor 1.4 fix)** | Preserves `localSection G 4` classical-choice contract (`#236`), strict ordered limits, and Dot 11:40 subpower calibration; catches conflation of 4D $Z = \beta A_{\text{raw}}/(aH)$ with $k=2$ prefix. |
| **KT6 (Exact Counterexamples / Replay)** | **4 BREAKS CAUGHT** | Exact counterexamples break Thm 3.1 lines 136–137, Thm 1.3 Step 3 un-transported $v$, Thm 1.3 line 47 ($k<4$), and Thm 2.3 line 118 ($1/d_0^2 \to 1/d_0$). Thm 2.3 inequality itself **PASSES** exact compact non-Gaussian periodic-ring check to $3.44\times 10^{-15}$. |

---

## Detailed Line-by-Line Technical Audit

### 1. BREAK 1 — Theorem 3.1 Item (2) (Lines 135–137): **`REFUTED AS WRITTEN`**

The main identity $a_p''(0) = u_0 |\vec{\Sigma}_p|^2 + \vec{C}_p(\xi)\cdot\vec{u}_p$ with $\vec{C}_p(\xi) = -2\sum_{i<j}(\vec{v}_i\times\vec{v}_j)$ is **100% exact** (`PROVED`), as are items (1) and (3).

**However, item (2) lines 136–137 are FALSE as written:**
- Line 136 asserts: *"If $\xi$ is parallel-transported along $\hat\nu$ ($\vec{v}_3 = -\vec{v}_1$), then $\vec{C}_p(\xi) \equiv 0$ identically!"*
- **Exact Refutation:** True parallel transport of $\xi_1$ from $x$ to $x+\hat\nu$ along the link $U_4 = U(x, x+\hat\nu)$ is $\xi_3 = U_4^\dagger \xi_1 U_4$. Substituting into $X_3 = -P_{123} \xi_3 P_{123}^\dagger$ (where $P_{123} = U_1 U_2 U_3^\dagger = U_p U_4$) yields:
  $$X_3 = -(U_p U_4)(U_4^\dagger \xi_1 U_4)(U_4^\dagger U_p^\dagger) = -U_p \xi_1 U_p^\dagger \neq -\xi_1.$$
  Therefore $\vec{v}_3 = -R(U_p)\vec{v}_1 \neq -\vec{v}_1$, and the curvature term does **NOT** vanish:
  $$\vec{C}_p(\xi)\cdot\vec{u}_p = -2(\vec{v}_1 \times \vec{v}_3)\cdot\vec{u}_p = -4 u_0 |\vec{u}_p \times \vec{v}_1|^2 \neq 0!$$
  In `verify_track4_identities.py` line 127, Track 4 instead set `xi3_par = P123^\dagger X1 P123` (transporting around the **3-link staple** $P_{123}$, NOT along $\hat\nu$ — which cannot even be done consistently on adjacent plaquettes sharing $e_3$!).
- **Exact Replay (`audit_track4.py` Check 1):** Across 200 Haar-random $SU(2)$ plaquettes with true $\hat\nu$-parallel transport $\xi_3 = U_4^\dagger \xi_1 U_4$:
  - $\max |\vec{C}_p\cdot\vec{u}_p| = 14.2198$ (decisively refuting line 136).
  - Exact identity $\vec{C}_p\cdot\vec{u}_p = -4 u_0 |\vec{u}_p\times\vec{v}_1|^2$ matches to $4.44\times 10^{-15}$.
- **Required Repair (and exact identity for Track 6 / Dot 11:23):** Write any single-orientation deformation as $\xi_3 = U_4^\dagger(\xi_1 + \tilde\delta) U_4$. By trace cyclicity, $\operatorname{Tr}(U_p(s)) = \operatorname{Tr}(e^{-s(\xi_1+\tilde\delta)} e^{s\xi_1} U_p)$, whose exact second derivative is:
  $$a_p''(0) = u_0 |\vec{\tilde\delta}|^2 + 2(\vec{\tilde\delta} \times \vec{\xi}_1)\cdot \vec{u}_p$$
  (verified to $1.07\times 10^{-9}$ in `audit_track4.py` Check 1).
  - For a pure **scalar taper along $\hat\nu$** ($\tilde\delta = (\beta-\alpha)\xi_1$), $\vec{\tilde\delta}\times\vec{\xi}_1 = 0$, so the **total** Hessian reduces to $u_0(\alpha-\beta)^2|\vec{\xi}_1|^2$ because $-4 u_0 \alpha\beta |\vec{u}_p\times\vec{\xi}_1|^2$ cancels the matching piece inside $u_0|\vec{\Sigma}_p|^2$!
  - For a **non-collinear** transverse variation (e.g., $\xi$ transported along time $\hat 0$ instead of $\hat\nu$, giving $\tilde\delta \sim [F_{0\nu}, \xi_1] \perp \xi_1$), $2(\vec{\tilde\delta}\times\vec{\xi}_1)\cdot\vec{u}_p$ does **NOT** cancel — recovering Dot 11:23's exact signed transverse magnetic curvature!
  - Line 137 must also be corrected: individually $\vec{C}_p\cdot\vec{u}_p = -4 u_0 |\vec{u}_p\times\vec{v}_1|^2 + O(a|\xi||D_\nu\xi||\vec{u}_p|)$ is $O(|\vec{u}_p|^2)$, NOT $O(a|\xi||D_\nu\xi||\vec{u}_p|)$; only the *combined* remainder $2(\vec{\tilde\delta}\times\vec{\xi}_1)\cdot\vec{u}_p$ has that form.

---

### 2. BREAK 2 — Theorem 1.3 Proof Gaps (Lines 36–48): **`HOLDS WITH FIXES`**

1. **Un-transported perturbation in Step 3 (Line 45):**
   - Line 45 holds a spanning tree fixed in $\mathcal{G}_{\text{ext}}$ (at its random Haar values, NOT gauge-fixed to $I$) and applies left-multiplication $U_e \mapsto \exp(\pm v_e/\sqrt{\beta}) U_e$ with a *fixed* $v_e$.
   - In the tree-fixed gauge (via the random $\mathcal{G}_{\text{ext}}$-measurable vertex holonomies $g_x \in SU(2)$), this shifts links by $g_x v_e g_x^\dagger$ — randomly rotated at each site! In `audit_track4.py` Check 2, for the double-odd centered shear on a diagonal pair, the un-transported sum becomes $-\frac{1}{2}(R_1 e_1)\cdot(R_2 e_1)$ with Haar mean $0$ (takes both signs), breaking $\bar{Q}_2(v) \neq 0$!
   - **Fix:** Explicitly conjugate $v_e$ by the $\mathcal{G}_{\text{ext}}$-measurable spanning-tree parallel transport $g_x$ inside $B_j$: $U_e \mapsto \exp(\pm g_x^{-1} v_e g_x / \sqrt{\beta}) U_e$. Because $g_x$ depends ONLY on the held spanning-tree links in $\mathcal{G}_{\text{ext}}$, this remains conditionally Haar-preserving and produces the exact smooth perturbation $v$ in tree-fixed gauge!
2. **False geometric inclusion for $k < 4$ box indicators (Lines 37, 47):**
   - Line 47 claims: *"For a box indicator $w = \mathbf{1}_{I_1 \times \dots \times I_k}$, all interior tiles $B_j \subset I_1 \times \dots \times I_k$ have $w(y) \equiv \lambda$ identically."*
   - **Break:** $B_j$ is a 4D ball of radius $R_* + 2R_0 + 2 \ge 3$. A $k$-dimensional box indicator with $k \in \{0, 1, 2, 3\}$ has thickness $1$ in the $4-k$ transverse directions, so $B_j \subset I_1 \times \dots \times I_k$ is **geometrically impossible**! The perturbation instead hits only the slice-restricted sum $\bar{Q}_2^{(k)}(v) := \sum_{y \in \mathbb{Z}^k \times \{0\}^{4-k}} Q_2^{(y)}(v)$, which Step 1 never proved nonzero!
   - **Fix:** Either (a) prove $\bar{Q}_2^{(k)}(v) \neq 0$ for each $k \in \{0, 1, 2, 3\}$ (e.g., for $k=1$ along any coordinate axis, take smooth $A_0(X) = (X_1 + X_2)\eta(X/R_*)$ so $(\partial_1 A_0)(\partial_2 A_0) = \eta^2 > 0$ on the axis; by `Sound`, the $k$-slice sum is $R_*^{k-2}\int_{\mathbb{R}^k} F_{10}F_{20} + O(R_*^{k-3}) \neq 0$ for sufficiently large fixed $R_*$), OR (b) restrict Theorem 1.3 to $k=4$ smooth weights (and cite `RegLocalNondegen.md` for $k=0$).

---

### 3. BREAK 3 — Corollary 1.4 (Lines 50–67): **`CONDITIONAL / HOLDS WITH FIXES`**

1. **Conflation of 4D $Z = \beta A_{\text{raw}}/(aH)$ with $k=2$ 2D prefix (Lines 52–54, 61):**
   - $A_{\text{raw}} = \sum_o h(ao) P_q(o)$ is a **4D smooth smear** ($k=4$, true bare norm $\Theta(a^{-2}\beta^{-1})$), NOT a $k=2$ 2D rectangular prefix (bare norm $\Theta(a^{-1}\beta^{-1})$).
   - Dot 11:40's $O(a^{3-o(1)})$ vanishing overlap for $Z = \beta A_{\text{raw}}/(aH)$ comes from normalizing the 4D smear $A_{\text{raw}}$ by the weak scale $aH/\beta \asymp a^{-3}/\beta$ (losing $a^{-1}$ relative to $\|A_{\text{raw}}\|_2 \asymp a^{-2}/\beta$). Separate the $Z = \beta A_{\text{raw}}/(aH)$ row ($k=4$ at weak normalization $aH/\beta$) from the $k=2$ prefix $R_{I_1, I_2}$ row!
2. **Unproved pointwise/slice covariance numerator for $k < 4$ (Line 55):**
   - For $k=4$ (4D smooth smear $A_{\text{raw}}$), RP Cauchy $|\mathbb{E}[\hat{h}\cdot A_{\text{raw}}]| \le \sqrt{B_{\text{raw}}(t) F_{\text{raw}}}$ uses ONLY 4D-smeared accepted arity-2 convergence ($B_{\text{reg}}(t) < \infty$). So $k=4$'s $O(a^{2-o(1)})$ ceiling (and Dot's $O(a^{3-o(1)})$ for $Z$) is genuinely proved given `AcceptanceSpec` + fixed Thm 1.3.
   - For $k \in \{0, 1, 2, 3\}$, asserting $|\mathbb{E}[\hat{h}\cdot O_{k,\text{reg}}]| = O(a^{4-k})$ assumes a uniform-in-$a$ pointwise or lower-dimensional separated covariance bound $|\mathbb{E}[\hat{h}\cdot O(x)]| \le C$, which does **NOT** follow from 4D-smeared accepted arity-2 convergence alone! Explicitly state this extra uniform separated-pointwise regularity assumption for $k < 4$.
3. **Summary Ledger label (Line 154):** Must label Corollary 1.4 `CONDITIONAL` on full `AcceptanceSpec` (`8e404f1` subpower calibration + arity-2 convergence), consistent with Dot 11:40 UTC.

---

### 4. Section 2 (Prop 2.1, Prop 2.2, Theorem 2.3): **`PROVED` (with 1 Dimensional Typo Fix)**

- **Theorem 2.3 (`PROVED`):** The exact buffer-projected Fisher bound
  $$I_V(v) = \mathbb{E}\!\left[\frac{(D_v V(X))^2}{V(X)}\right] \le \mathbb{E}\!\left[(h(Y) - m(X))^2 \bar\psi_v(X, Y)^2\right]$$
  is **100% rigorous and exact** on the actual 4D SU(2) Wilson measure (even without $\operatorname{div}_{\text{Haar}} v = 0$, since $v$ differentiates the conditioning variable $X$). Independently verified on a compact non-Gaussian periodic $U(1)$ ring with **two** buffer arcs $Z = (Z_L, Z_R)$ in `audit_track4.py` Check 4 (identity error $3.44\times 10^{-15}$, $I_V = 0.2637 \le \mathrm{RHS} = 1.0135$).
- **Required fixes:**
  1. **Dimensional typo on line 118:** For a smooth macroscopic unit-$\ell^2$ cut vector $v$ in 4D free Maxwell, exact 3D Fourier integration (`audit_track4.py` Check 3) gives $\operatorname{Var}(\bar\psi_v) = \beta a \int \frac{d^3p}{(2\pi)^3} |\hat{\tilde v}(p)|^2 \frac{p e^{-p d_0}}{\sinh(p d_0)} \le \frac{\beta a}{d_0} \|v\|_{\ell^2}^2 = O(\beta a / d_0)$ (dimensionless $a/d_0$), **NOT** $O(\beta a / d_0^2)$! Fix $d_0^2 \to d_0$ (the UV suppression $o(\beta\Delta)$ survives!).
  2. **Wording clarifications:** (a) On compact $SU(2)^{|E|}$ with $e^{-A_W} > 0$, nonconstant $h(Y)$ forces $\min_X V(X) > 0$, making $f = \sqrt{V} \in C^\infty$ everywhere (justifying Prop 2.1 IBP without boundary issues at $V=0$); (b) on the periodic `#64/#210` torus, $A_{\text{int}}(X, Z)$ contains **both** temporal layers adjacent to $X$ (both arcs of $Z$).

---

### 5. Exact Spec Sheet (`EXACT-SPEC-SHEET-55-64-209-210.md`): **`CHECKED` (Minor Label Hygiene)**

- Accurate, well-structured, and aligned with `#55/#64/#209/#210/#236`, Dot 11:40 UTC (`8e404f1`), and Claude `E1`–`E4`/`M156`/`X78`.
- `#210` finite-circle remainder identity $B(t) - B(m) = \sum_{j=1}^{L-1} j F(t+jb) + \frac{L}{2} F(m)$ independently verified in exact rational arithmetic (`audit_track4.py` Check 5).
- **Minor fix:** Explicitly tag external Lean/PR inputs not re-proved in this workspace (`t_N` formula on line 19, `#36`/`RegLocalNondegen.md` on line 40, and `#55/#64` $m \ge \frac{1}{2} m_{12}$ on line 88/111) as `C (pinned Lean/PR)` rather than `PROVED` without qualification.

---

## Independent Replay Output (`audit_track4.py`)

```text
=== CHECK 1: Theorem 3.1 single-orientation parallel-transport break ===
  [BREAK CONFIRMED] True nu-parallel transport (xi3 = U4^dag xi1 U4): max |C_p . u_p| = 14.2198 (NOT 0! Line 136 false!).
  Exact formula C_p . u_p = -4 u0 |u_p x v1|^2 verified: max_err = 4.44e-15.
  Exact trace-cyclicity single-orient Hessian u0|delta|^2 + 2(delta x xi1).u_p: max_err = 1.07e-09, non-collinear curv max = 7.5121.

=== CHECK 2: Theorem 1.3 Step 3 un-transported perturbation break ===
  Double-odd centered shear sum under un-transported perturbation: mean = -0.0094 (exact Haar expectation = 0.0000; takes BOTH signs!).

=== CHECK 3: Theorem 2.3 exact 4D Maxwell scaling of Var(psi_bar_v) ===
  d0=0.05: d0 * Var/(beta*a)=0.9448, d0^2 * Var/(beta*a)=0.0472
  [DIMENSIONAL TYPO CONFIRMED] Line 118 claims O(beta a / d0^2), true bound is O(beta a / d0)!

=== CHECK 4: Theorem 2.3 on compact non-Gaussian U(1) ring X -- (Z_L, Z_R) -- Y ===
  Periodic ring identity max|dV - E[(h-m)^2 psi_bar|X]| = 3.44e-15
  I_V = 2.636724e-01 <= RHS = 1.013518e+00 (ratio = 0.2602)

=== CHECK 5: Exact rational check of #210 finite-circle identity ===
  [PASS] Exact rational identity B(t) - B(m) = sum j F(t+jb) + (L/2) F(m) verified.
```
