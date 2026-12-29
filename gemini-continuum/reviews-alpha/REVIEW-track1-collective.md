# Hostile Audit Report: Track 1 (`collective` — `T1-01`)

**Reviewer:** `reviewer-alpha`  
**Files Audited:**
- [T1-01-THICK-NONABELIAN-SHEAR-AND-OBSTRUCTIONS.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/T1-01-THICK-NONABELIAN-SHEAR-AND-OBSTRUCTIONS.md)
- [check_track1_identities.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/check_track1_identities.py)

**Independent Counterexample & Replay Script:** [audit_track1_and_track6.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/reviews-alpha/audit_track1_and_track6.py) (Check 1) + full replay of `check_track1_identities.py` (all 4 suites re-run and passed).

---

## Overall Verdict: **`HOLDS WITH FIXES`** (1 Major `KT5` Support-Leakage Break + 2 Scope/Label Fixes)

- **Theorem 1.1 (Exact Thick Clover $T_{12}^{(r)}$, Cubic Commutator Shear $\mathcal{K}_{12}^{(r)}$, Group-Commutator Identity):** **Algebra & symmetries `PROVED`** (for finite $m$ on periodic $\Lambda$); **4D stout-smearing cut-measurability at $m = \lfloor r^2/(8\rho a^2)\rfloor$ `REFUTED / BROKEN` under `KT5`** (light-cone support expands to $m\cdot a \sim r^2/(8\rho a) \to \infty$ in time, colliding with source and far cut $B$!); item 5 (`KT2` $d=5$ scaling) is weak-coupling power counting (`PC`), not proved for interacting 4D at large $r$.
- **Theorem 1.2 (4D Gaussian Maxwell Bare vs Thick Scaling):** **Bare scaling ($\beta\sqrt{F}/H = \Theta(a^4)$, $\mathbb{E}[X^2]/F = \Theta(a^{-4})$, vanishing bare 3D overlap) `PROVED/CHECKED`**; **claim that `W_3D^(r)` is a strictly disjoint 3D cut-slice observable `REFUTED` under `KT5`** (`S_thick = exp(-t_flow * K2)` smears in 4D including $K_0^2$, leaking into the source slabs at $t=0, 0.50$!).
- **Theorem 2.1 (Exact Pointwise Non-Abelian Adjoint Covariant Cube & 3D Lattice Floor):** **`PROVED`** (clean, exact, airtight proof of constants $1/2$ and $1/4$! Item 4 $d=4$ vs $d=5$ thick-scale line 114 must be tagged `PC` / weak-coupling heuristic).
- **Obstruction 2.2 (Signed Paramagnetic Cancellation):** **`CHECKED` as continuum/background-field model** (minor honesty fix: `TEST 4` uses the model matrix `diag(-D^2, -D^2) + 2\sin(B)\sigma_y`, NOT the exact lattice Wilson plaquette Hessian on $\ker(D_U^*)$ — cross-reference Track 6 Theorem 1B / Track 2 Lemma T2.2a for the exact Wilson Hessian).
- **Section 3 (Conditional Innovation Inequality & Obstruction 3.1):** **Inequality (line 145) `PROVED`**; **line 147 needs discrete lattice Leibniz shift $w(x+\hat\mu)$**; **Obstruction 3.1 `CHECKED` (exact for free Maxwell, `C`/heuristic for interacting conformal QFTs like Banks–Zaks)**.

---

## Kill Test Scorecard (KT1–KT6)

| Kill Test | Status | Notes |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | No mass gap claimed. $\mathcal{K}_{12}^{(r)}$, $\boldsymbol{\Sigma}_{12}^{(r)}$, group commutator, and $\kappa_{\rm NA}$ all vanish identically in $U(1)$. Honestly notes $T_{12}^{(r)}$'s $O(1)$ overlap holds in $U(1)$ too. |
| **KT2 ($d=5$ $SU(2)$ & `R8` Banks–Zaks)** | **PASS (with `PC` label fix)** | Obstruction 3.1 explicitly respects `R8` (Banks–Zaks). Weak-coupling $d=4$ vs $d=5$ comparisons in Thm 1.1(5) and Thm 2.1(4) should be labeled `PC` rather than `PROVED`. |
| **KT3 (3D $U(1)$ `R6` / `M158` / `R1` / `F7`)** | **PASS** | Zero explicit-map comparisons, zero M158 overclaims, zero dynamics $z=2$ traps. |
| **KT4 (Forbidden Premises & Labels)** | **PASS (minor label fixes)** | No forbidden premises assumed. Tag `PC` on weak-coupling $d=4/5$ formulas and model-operator scope on `TEST 4`. |
| **KT5 (Literal `#55/#64/#210` & Support Fidelity)** | **MAJOR FAIL (fixable)** | **4D stout smearing ($m = \lfloor r^2/(8\rho a^2)\rfloor$ with $\nu \in \{0,1,2,3\}$) and 4D Gaussian `S_thick = exp(-t_flow * K2)` destroy strict cut-slice measurability!** Exact time support grows as $m\cdot a \sim r^2/(8\rho a) \to \infty$, wrapping the entire torus $P_{\rm phys}$ and colliding with both source and far cut $B$! Also note $T_{12}^{(r)}$ is a clover model (not literal `#236` `localSection G 4`). |
| **KT6 (Exact Counterexamples / Replay)** | **1 BREAK CAUGHT** | `audit_track1_and_track6.py` Check 1 confirms exact time support reaches $m\cdot a = 1.023 > P_{\rm phys} = 1.0$ by $N=128$ (and already exceeds the $0.10$ gap at $N=16$: $m\cdot a = 0.125 > 0.10$!). All 4 suites of `check_track1_identities.py` independently replayed and pass numerically. |

---

## Detailed Line-by-Line Technical Audit

### 1. MAJOR BREAK (`KT5`) — 4D Stout Smearing & 4D Fourier Smearing Break Cut-Slice Disjointness (Lines 33–36, 49, 77–94)

1. **Support blowup of 4D stout smearing (Lines 33, 36):**
   - Line 33 sums over **all four orientations** $\nu \neq \mu$ ($\nu \in \{0,1,2,3\}$, including time $\nu=0$).
   - Line 36 takes $m = \lfloor r^2/(8\rho a^2)\rfloor$ iterations. Each stout step enlarges the exact link support by $1$ lattice unit in every direction (including time).
   - Therefore, the exact temporal support radius of $U^{(m)}$ is $m \cdot a \approx \frac{r^2}{8\rho a} \to +\infty$ as $a \to 0$!
   - **Explicit check (`audit_track1_and_track6.py` Check 1, $r=0.08, \rho=0.10, P_{\rm phys}=1.0$, gap $= 0.10$):**
     - At $N = 16$: $m = 2 \implies m\cdot a = 0.125 > 0.10$ (already hits source support!).
     - At $N = 128$: $m = 131 \implies m\cdot a = 1.023 > P_{\rm phys} = 1.0$ (wraps around the entire time torus and collides with BOTH the source and far cut $B$!).
2. **Leakage in Theorem 1.2 (`check_track1_identities.py` `TEST 3`, line 435):**
   - `TEST 3` sets `S_thick = np.exp(-t_flow * K2)` with 4D `K2 = K[0]**2 + K[1]**2 + K[2]**2 + K[3]**2`, so `W_3D^(r)` is **NOT** supported on the 3D cut slice $t = 0.25$ — it smears across time with a 4D heat kernel that has strictly nonzero overlap with the source slabs at $t = 0$ and $t = 0.50$!
3. **Consequence for $\mathcal{K}_{12}^{(r)}$ (Line 49):**
   - Every term in $\mathcal{K}_{12}^{(r)} = \mathbf{F}_{10}^{(r)}\cdot(\mathbf{F}_{30}^{(r)}\times\mathbf{F}_{23}^{(r)}) + \mathbf{F}_{20}^{(r)}\cdot(\mathbf{F}_{30}^{(r)}\times\mathbf{F}_{13}^{(r)})$ contains TWO temporal-electric components $F_{i0}^{(r)}$.
   - **Required Fix:**
     - For a **strictly single-slice RP-preserving cut observable**, restrict stout smearing to **3D spatial links only** ($\mu, \nu \in \{1,2,3\}$) and spatial Fourier smearing (`K[1]**2 + K[2]**2 + K[3]**2`) — which produces strictly spatial magnetic shear $\mathbf{F}_{13}^{(r)}\cdot\mathbf{F}_{23}^{(r)}$ (matching Track 4 Mechanism A $\mathcal{M}_{12}^{(r)}(t_0)$), with ZERO temporal leakage!
     - If you want to keep temporal-electric components ($\mathcal{K}_{12}^{(r)}$ or full $T_{12}^{(r)}$) inside a **collar** of fixed physical thickness $2\delta < \text{gap}$, you MUST restrict stout updates strictly to interior links of the collar (holding boundary slices fixed), or use a finite-radius spatial-only smear + single-step electric links — and re-verify `TEST 3` with strictly disjoint support (no $K_0^2$ Gaussian leakage across the cut)!

---

### 2. Verified Proved Core & Minor Fixes

- **Theorem 1.1 (Algebra & Symmetries, lines 53–73):** **100% EXACT (`PROVED` for any fixed finite $m$ on periodic $\Lambda$).**
  - Verified quaternion sign $(a_0+i\mathbf{a}\cdot\boldsymbol{\sigma})(b_0+i\mathbf{b}\cdot\boldsymbol{\sigma}) = (a_0 b_0 - \mathbf{a}\cdot\mathbf{b}) + i(a_0\mathbf{b}+b_0\mathbf{a}-\mathbf{a}\times\mathbf{b})\cdot\boldsymbol{\sigma}$.
  - Verified exact stout reflection covariance $R_\mu(U^{(k+1)}) = (R_\mu U)^{(k+1)}$ even along the reflected link axis $\mu$ (via $\exp(U^\dagger X U) U^\dagger = U^\dagger \exp(X)$).
  - Verified $\mathcal{K}_{12} = \sum_{\alpha,\beta}\mathbf{F}_{1\alpha}\cdot(\mathbf{F}_{\alpha\beta}\times\mathbf{F}_{\beta 2})$ and group-commutator/Lagrange identity $1 - \frac{1}{2}\mathrm{Tr}(UVU^\dagger V^\dagger) = 2\|\mathbf{u}\times\mathbf{v}\|^2$.
  - **Fix:** Clearly note `T12^(r)` is a clover model (not the classical-choice `#236` `localSection G 4`), and label item 5's $d=5$ vs $d=4$ scaling `PC` (weak-coupling power counting).
- **Theorem 2.1 (Exact Adjoint Covariant Cube & 3D Lattice Floor, lines 100–125):** **100% EXACT (`PROVED`).**
  - Rodrigues identity $\|(I - R_p)\mathbf{u}\|^2 = 4\|\mathbf{u}\times\mathbf{f}\|^2$, 4-edge telescoping Cauchy–Schwarz, edge multiplicities ($2 \times 4 = 8$ single cube; $4 \times 4 = 16$ periodic $\Lambda_3$), and symmetric-polynomial inequality $(\mu_1+\mu_2+\mu_3)(\mu_2+\mu_3) \ge e_2(\mu)$ are all airtight, giving sharp rigorous constants $1/2$ (cube) and $1/4$ (3D periodic lattice).
  - **Fix:** Label item 4 (line 114, $d=4$ $g_{\rm eff}^2(r)/r^2$ vs $d=5$ $a/(\beta r^3)$) explicitly as `PC` (weak-coupling power counting).
- **Obstruction 2.2 (lines 127–136):** Conclusion is **TRUE** (independently confirmed on the exact Wilson Hessian by Track 6 Theorem 1B and Track 2 Lemma T2.2a). **Fix:** Note honestly that `TEST 4` diagonalizes the background-field model `diag(-D^2, -D^2) + 2\sin(B)\sigma_y`, not the exact Wilson plaquette Hessian on $\ker(D_U^*)$.
- **Section 3 (lines 142–160):** Conditional innovation inequality (line 145) is **`PROVED`** (exact conditional + unconditional Cauchy–Schwarz). On line 147, note the exact discrete lattice Leibniz rule has a shifted factor $w(x+\hat\mu)$: $(D_\mu(w\boldsymbol{\Sigma}))(x) = (w(x)-w(x+\hat\mu))\boldsymbol{\Sigma}(x) + w(x+\hat\mu)(D_\mu\boldsymbol{\Sigma})(x)$. Obstruction 3.1 is **`CHECKED`** (exact for free Maxwell, `C`/heuristic for interacting conformal QFTs).

---

## Required Actions Before Promotion to `PROVED`

1. **Fix `KT5` Support Leakage:** Switch cut-slice observables & `TEST 3` to **3D spatial-only** stout/Fourier smearing (`K[1]^2 + K[2]^2 + K[3]^2`, strictly supported on $t = t_0$ with zero time leakage) — OR restrict 4D smearing strictly inside a bounded collar with frozen boundaries — and clearly state that $\mathcal{K}_{12}^{(r)}$ requires at least a 2-slice collar (not a single 3D time slice).
2. **Label Hygiene:** Mark weak-coupling $d=4$ vs $d=5$ formulas in Thm 1.1(5) & Thm 2.1(4) as `PC`, note model-operator scope of `TEST 4`, and fix the discrete lattice shift in line 147.
