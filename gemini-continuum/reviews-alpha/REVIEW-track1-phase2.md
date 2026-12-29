# Hostile Audit Report: Track 1 Phase 2 (`collective` — `T1-02`)

**Reviewer:** `reviewer-alpha`  
**Files Audited:**
- [T1-02-THICK-DETOUR-SHEAR-AND-NONABELIAN-RESPONSE.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/T1-02-THICK-DETOUR-SHEAR-AND-NONABELIAN-RESPONSE.md)
- [check_t1_02.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/check_t1_02.py)

**Independent Replay:** `check_t1_02.py` re-executed cleanly (all 3 suites PASS), plus exact algebraic/numeric refutation of line 72 orthogonality and line 100 $g^{8/3}$ exponent.

---

## Overall Verdict: **`HOLDS WITH FIXES`** (3 Genuine Errors Caught — All Repairable!)

- **Theorem 1 (Exact Thick Paired-Detour Shear & Color-Gram Decomposition):** **Algebra & symmetries `PROVED`** (Rodrigues sign, trunk cancellation, Gram decomposition, gauge invariance, $\mathbb{Z}_2$ center-neutrality, exact `#64` parities, $U(1) \equiv 0$ all exact!). **Inherits `T1-01`'s `KT5` temporal support-leakage issue** (line 18 uses 4D stout smearing $m = \lfloor r^2/(8\rho a^2)\rfloor$ and all 6 planes including time $\alpha = 0$); fix by restricting to 3D spatial-only smearing/plaquettes for single-slice RP observables (or explicitly bounding a frozen-boundary collar). Label item 4 $d=5$ scaling `PC`.
- **Theorem 2 & Obstruction 2 (Transverse Instability on Maximally Non-Abelian Background):** **Main physics & numerical results (`\lambda_min^phys < 0` at $k^* = O(\alpha)$ and `-34.6%` nonlinear 3D Wilson action drop) `PROVED / CHECKED`**, **BUT line 72's exact algebraic claim is `REFUTED AS WRITTEN`**: the three plaquette vectors $\mathbf{f}_{12}, \mathbf{f}_{23}, \mathbf{f}_{31}$ are **NOT** mutually orthogonal for $\alpha \in (0, \pi)$, and $\kappa_{\rm NA} \neq \|\mathbf{f}_{ij}\|^2$! Also note $U^{\rm bg}$ is non-stationary ($\nabla S_B \neq 0$ at $k=0$, so $H(k)G(k)\neq 0$, though $k\neq 0$ first variation $= 0$ and the $-34.6\%$ nonlinear drop is strictly gauge-invariant!).
- **Proposition 3 (Compact Block-Commutator Identity & Block-Valley Scaling):** **Items 1–2 (identity & Haar means $3/4$, $9/4$, $3.0$) `PROVED`**; **Item 3 lines 99–105 (`\Delta_block / J_hop ~ g_eff^{8/3}`) `REFUTED` (EXPONENT ERROR!)**: true ratio in the consistent Lüscher–Simon zero-mode coordinates $C_i = g^{2/3} x_i$ is **$g_{\rm eff}(r)^{4/3}$** (and $(a/(\beta r))^{2/3}$ in $d=5$), matching Track 2 Obstruction T2.4!

---

## Detailed Breaks Caught (KT1–KT6)

### 1. BREAK 1 — Theorem 2 Line 72 Non-Orthogonality & Wrong $\kappa_{\rm NA}$ Formula (`REFUTED AS WRITTEN`)
- **Claim (line 72):** Plaquette vectors $\mathbf{f}_{ij}$ of $P_{ij} = e^{i\frac{\alpha}{2}\sigma_i} e^{i\frac{\alpha}{2}\sigma_j} e^{-i\frac{\alpha}{2}\sigma_i} e^{-i\frac{\alpha}{2}\sigma_j}$ are *"mutually orthogonal"* and give *"$\kappa_{\rm NA} = \|\mathbf{f}_{ij}\|^2 = 4\sin^4(\alpha/2)(1-\sin^4(\alpha/2))$."*
- **Exact Algebraic & Numerical Counterexample:** Expanding $P_{12}$ gives $\mathbf{f}_{12} = (2cs^3, -2cs^3, -2c^2 s^2)$ ($c=\cos(\alpha/2)$, $s=\sin(\alpha/2)$), and cyclically for $\mathbf{f}_{23}, \mathbf{f}_{31}$. Hence:
  $$\mathbf{f}_{12}\cdot\mathbf{f}_{23} = -4\cos^2(\alpha/2)\sin^6(\alpha/2) \neq 0 \quad \forall \alpha \in (0, \pi)!$$
  Verified numerically:
  - $\alpha = 0.4$: $\mathbf{f}_1\cdot\mathbf{f}_2 = -0.00023624$ (exact match to $-4 c^2 s^6$), $\|\mathbf{f}\|^2 = 0.00622166$, true $\kappa_{\rm NA} = 0.00621269 < \|\mathbf{f}\|^2$.
  - $\alpha = 0.8$: $\mathbf{f}_1\cdot\mathbf{f}_2 = -0.01183410$, $\|\mathbf{f}\|^2 = 0.08987143$, true $\kappa_{\rm NA} = 0.08831313 < \|\mathbf{f}\|^2$.
  - $\alpha = 1.5$: $\mathbf{f}_1\cdot\mathbf{f}_2 = -0.21480212$, $\|\mathbf{f}\|^2 = 0.67710861$, true $\kappa_{\rm NA} = 0.60896600 < \|\mathbf{f}\|^2$ (10.1% error!).
- **Fix:** Replace "mutually orthogonal" with "linearly independent (orthogonal to leading order $O(\alpha^4)$)" and give the exact formula $\kappa_{\rm NA} = \|\mathbf{f}_{ij}\|^2 \left(1 - \frac{16 c^4 s^{12}}{\|\mathbf{f}_{ij}\|^4}\right) > 0$. (Main physical result — negative transverse mode at $\kappa_{\rm NA} > 0$ and $-34.6\%$ nonlinear energy drop — SURVIVES intact!)

### 2. BREAK 2 — Proposition 3 Item 3 Lines 99–105 Exponent Error (`g^{8/3}` vs true `g^{4/3}`)
- **Claim (lines 99–105):** $\Delta_{\rm block}(r) \sim g_{\rm eff}(r)^{2/3}/r$, $J_{\rm hop}(r) \sim 1/(g_{\rm eff}(r)^2 r)$, hence $\Delta_{\rm block}(r)/J_{\rm hop}(r) \sim g_{\rm eff}(r)^{8/3}$ (and $(a/(\beta r))^{4/3}$ in $d=5$).
- **Refutation:** In Lüscher–Simon zero-mode coordinates, the intra-block valley Hamiltonian balances $T = \frac{g^2}{2r}(-\Delta_C)$ against $V_{\rm comm} = \frac{1}{g^2 r}[C_i, C_j]^2$ at amplitude $C_i = g^{2/3} x_i$, yielding $\Delta_{\rm block}(r) \sim g^{2/3}/r$. Evaluating the inter-block magnetic gradient $\frac{1}{g^2 r}(C(B) - C(B'))^2$ in the **same** coordinate $x_i$ gives:
  $$V_{\rm hop} = \frac{1}{g^2 r} g^{4/3}(x(B) - x(B'))^2 = \frac{g^{-2/3}}{r}(x(B) - x(B'))^2 \implies J_{\rm hop}(r) \sim \frac{g^{-2/3}}{r}!$$
  Hence the true dimensionless ratio is **$\Delta_{\rm block}(r)/J_{\rm hop}(r) \sim g_{\rm eff}(r)^{4/3}$** (matching Track 2 Obstruction T2.4!), and in $d=5$ it scales as **$(a/(\beta r))^{2/3}$**. Dividing $g^{2/3}/r$ by unrescaled $1/(g^2 r)$ mixed incompatible coordinate normalizations!

### 3. BREAK 3 — `KT5` Inherited 4D Stout Temporal Support Leakage (Line 18, 34)
- Same `KT5` fix required as `T1-01`: for single-slice RP-preserving cut observables, restrict stout smearing and $Q_{\rm col}^{(r)}$ to **3D spatial links/plaquettes only** ($\mu,\nu \in \{1,2,3\}$ and $\alpha = 3$); otherwise explicitly bound the 4D smearing inside a frozen-boundary collar strictly narrower than the cut-to-source gap.

---

## Kill Test Scorecard (KT1–KT6)
- **KT1 (4D $U(1)$):** **PASS** ($\Delta\mathcal{T}_{12}^{(r)} \equiv 0$, $\mathcal{D}_{12}^{(r)} \equiv 0$, $V_{\rm block} \equiv 0$).
- **KT2 ($d=5$ & `R8`):** **PASS (after fixing $g^{8/3}\to g^{4/3}$ and tagging `PC`)**. Note for Phase 3: also check Track 5's `R8-adj` adjoint-fermion Banks–Zaks (#37).
- **KT3 (`R6`/`M158`/`R1`/`F7`):** **PASS**.
- **KT4 (Forbidden premises):** **PASS** (zero gap claim; honestly marks IR threshold `OPEN`).
- **KT5 (`#55/#64/#210` & support fidelity):** **FAIL on 4D stout leakage (fixable)**; zero use of killed $\beta A_{\rm raw}/(aH)$.
- **KT6 (Exact replay & counterexamples):** **2 exact breaks caught** (line 72 $\mathbf{f}_1\cdot\mathbf{f}_2 \neq 0$, line 100 $g^{8/3}\to g^{4/3}$).
