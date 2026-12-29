# Hostile Audit Review — Track 3 Deliverable #1 (`TRACK3-NONABELIAN-SD-AND-M158-2026-12-29.md`)

**Reviewer:** `reviewer-beta`  
**Target Audited:**
- `gemini-continuum/track3-nonabelian-sd/TRACK3-NONABELIAN-SD-AND-M158-2026-12-29.md`
- `gemini-continuum/track3-nonabelian-sd/verify_track3_suite.py`
- `gemini-continuum/track3-nonabelian-sd/verify_magnetic_hessian.py`
**Cross-Checked Against:** `gemini-continuum/track4-shear-spectral/EXACT-SPEC-SHEET-55-64-209-210.md` (`#236` Lean `localSection G 4` fidelity contract)

---

## Per-Result Verdicts

| Claim | Verdict | Blunt Reason |
|---|---|---|
| **Theorem 1 (4-Leaf Clover Non-Abelian SD Identity)** | **`HOLDS WITH FIXES`** | Exact algebra, SymPy residual (`0`), and Haar quadrature (`2.33e-15`) are **PROVED** for the 4-leaf clover $O_{12}^{\mathrm{clov}}$. **FIXES:** (1) **#236 Fidelity Break** — $O_{12}^{\mathrm{clov}}$ is ONE concrete realization, NOT the literal `#64/#236` Lean `localSection G 4` observable $P_q$; (2) index typo in $U_{\mu\nu}^{--}(x)$ on line 73. |
| **Theorem 2 (Exact Plaquette Hessian & Parallel-Transport Cancellation)** | **`PROVED`** | Exact SymPy 1st/2nd variation, Rodrigues identity, exact cancellation at $\alpha = 1$, and holonomy-defect origin of Dot's 11:23 signed curvature term all verified to exact zero residual. |
| **Theorem 3 & Obstruction 3 (Trace-Anomaly / Grönwall & NSVZ Refutation)** | **`HOLDS WITH FIXES`** *(Continuum "iff" **REFUTED**; Finite-$L$ identity & Obstruction 3 **PROVED**)* | Finite-$L^3$ Feynman–Hellmann (`9.1e-10`) & Grönwall (`4.44e-16`) + Obstruction 3 (NSVZ / Banks–Zaks $\rho_\Theta(s)\sim s^{2+\omega}$) are **PROVED**. **AUDIT 5 FAIL on lines 148–151:** finite-$L$ Grönwall does NOT give an "iff" for the continuum mass gap (at fixed $L$, $a(\beta)^{-1} m(\beta;L) \to \infty$ trivially; at $L=\infty$, Lipschitz regularity & normalizable $|n_*\rangle$ are unproved and violate `#64/#210` limit order!). |
| **Theorem 4 & Corollary 4.1 (Pure-Gauge M158 Strengthening)** | **`HOLDS WITH FIXES`** | RP (Part 1), exact $\mathbb{Z}_2$ center-factorization (Part 2, `2.22e-16`), and the uniform small-$\beta_F$ cluster expansion mechanism are **PROVED** (major advance over M158!). **FIXES:** (1) multi-plane twist sheet has $\|m\|_1 L^{d-2} \le (d-1) L^{d-2}$ plaquettes; (2) explicit $C_4 = 20 e^2$ fails KP convergence when $C_4\tanh\beta_F \in (0.88, 1)$; (3) Bhanot–Creutz endpoint $\beta_F^*\approx 1.5$ is FAR outside Theorem 4's small-$\beta_F$ KP radius (`(Z)` there is `C`, not `V`!). |

---

## Audit 1–6 Scorecard

| Audit | Status | Summary |
|---|---|---|
| **1. Exact Scaling & Hidden Cutoffs** | **PASS (Honest)** | Exact 2-loop 4D $SU(2)$ scaling $a(\beta) = \Lambda_L^{-1}\beta^{51/121}e^{-(3\pi^2/11)\beta}$ verified exact (`b0 = 11/(24 pi^2)`, `b1 = 17/(96 pi^4)`). Theorem 1's $O(\sqrt{\beta})$ UV RMS blowup of $\mathcal{C}_{12}^{\mathrm{clov}}$ is honestly audited. |
| **2. Crossover Uniformity** | **PASS / FIX IN COR 4.1** | Obstruction 3 honestly flags crossover/critical-point blowup. Cor 4.1(3) must note Bhanot–Creutz $\beta_F^* \approx 1.5$ is outside Theorem 4's small-$\beta_F$ KP disk. |
| **3. Exact Algebraic & Lie Replay** | **PASS WITH FIXES** | All 3 verification scripts replayed cleanly (`0`, `2.33e-15`, `4.44e-16`, `2.22e-16`). Fix index typo on line 73 and KP constant $C_4$ on line 176. |
| **4. Kill Tests ($U(1)$, $d=5$, R6, BZ)** | **PASS** | Excellent kill-test discipline across all 4 theorems; Theorem 4 supplies the strongest pure-gauge M158 obstruction on the board. |
| **5. Ordered Limits & Normalization** | **FAIL (Thm 1 #236 label; Thm 3 limits)** | Thm 1 must not call explicit 4-leaf clover the literal `#64/#236` Lean `localSection G 4`. Thm 3 must drop the continuum "iff" claim (conflates fixed-$L$ and $L\to\infty$, violates `#64/#210` limit order). |
| **6. Literature Fact-Check** | **PASS** | Kotecký–Preiss (1986), Osterwalder–Seiler RP, Fröhlich–Spencer (1982), and Bhanot–Creutz properly distinguished (`V` vs `C`, after fixing line 38). |

---

## Line-by-Line Findings & Required Fixes

### Fix 1 (Audit 5 — `#236` Literal Target Fidelity in Theorem 1, Lines 5, 19, 69)
- Lines 5, 19, and 69 describe the explicit 4-leaf clover $O_{12}^{\mathrm{clov}}(x)$ as *"the literal registered shear operator at site $x$ (#55/#64/#209/#210)"*.
- Per `#236` (and Track 4's `EXACT-SPEC-SHEET-55-64-209-210.md` §2.2), the literal Lean observable $P_q(o, U)$ uses `localSection G 4 := (learns G).builds.choose`, whose explicit polynomial coefficients are **opaque** (not exposed by reduction).
- **Required Fix:** Relabel Theorem 1 accurately as an exact non-Abelian SD identity for the **4-leaf clover shear realization $O_{12}^{\mathrm{clov}}(x)$** (in the same $\eta$-eigenspace as $q$, sharing the continuum stress tensor $J_{12}$), NOT the literal opaque Lean `#236` object $P_q$.
- **Minor Typo (Line 73):** In $U_{\mu\nu}^{--}(x) = U_{x,-\mu} U_{x-\hat\mu-\hat\nu,\nu}^\dagger U_{x-\hat\nu,\mu} U_{x-\hat\nu,\nu}$, the third link must be $U_{x-\hat\mu-\hat\nu,\mu}$ (connecting $x-\hat\mu-\hat\nu \to x-\hat\nu$), not $U_{x-\hat\nu,\mu}$. (The script `verify_track3_suite.py` used abstract plaquettes and is unaffected.)

### Fix 2 (Audit 5 — Ordered Limits & Finite-$L$ vs Infinite-$L$ Conflation in Theorem 3, Lines 140–152)
- Line 148 uses finite-$L^3$ analyticity of the transfer matrix to deduce local Lipschitz continuity of $\beta \mapsto m_{\mathrm{shear}}(\beta)$ and the exact Grönwall integral, and then line 150 asserts: *"a strictly positive continuum shear mass gap $\liminf_{\beta\to\infty} a(\beta)^{-1} m_{\mathrm{shear}}(\beta) > 0$ holds **if and only if** $\limsup_{\beta\to\infty}\int_{\beta_0}^\beta [\dots]\,d\beta' < +\infty$."*
- **Why this is false as stated:**
  1. At **fixed** finite $L^3$, $m_{\mathrm{shear}}(\beta; L) \sim c\,g_0(\beta)^{2/3}/L \gg a(\beta) \sim e^{-(3\pi^2/11)\beta}$ as $\beta\to\infty$, so $\liminf_{\beta\to\infty} a(\beta)^{-1} m_{\mathrm{shear}}(\beta; L) = +\infty$ **trivially** (testing the small-box gap, NOT the continuum IR mass gap!).
  2. In **infinite spatial volume** ($L\to\infty$ at fixed $\beta$), $\beta\mapsto m_{\mathrm{shear}}(\beta)$ is NOT proved to be locally Lipschitz (first-order transitions can produce jumps), there is no normalizable eigenstate $|n_*(\beta)\rangle$ in $L=\infty$, and taking $T, L\to\infty$ before $a\to 0$ reverses the `#64/#210` ordered limits ($a\to 0$ at fixed $P_{\mathrm{phys}}, V_{\mathrm{phys}}$, then $P_{\mathrm{phys}}\to\infty$, then $V_{\mathrm{phys}}\to\infty$).
- **Required Fix:** Scope Theorem 3(2) strictly to fixed finite $L^3$ (or conditional on $L$-uniform Lipschitz regularity + $L\to\infty$ interchange), and drop the unconditional continuum "iff" claim. Obstruction 3 (NSVZ / Banks–Zaks $\rho_\Theta(s)\sim s^{2+\omega}$) stands **PROVED**.

### Fix 3 (Audit 3 — Kotecký–Preiss Constant, Multi-Plane Factor & Bhanot–Creutz Scope in Theorem 4, Lines 38, 176–185, 190)
1. **Multi-plane twist count (Lines 177, 185):** For a general temporal twist $m \in \mathbb{Z}_2^{d-1}$ with $\|m\|_1$ twisted $(0, i)$ planes, the twist sheet contains $\|m\|_1 L^{d-2} \le (d-1) L^{d-2}$ plaquettes (replace $L^{d-2}$ by $\|m\|_1 L^{d-2}$).
2. **Kotecký–Preiss explicit constant $C_4 = 20 e^2$ (Line 176–177):** With max plaquette edge-neighbor degree $\Delta = 4(2d-3) = 20$ in $d=4$ ($\Delta+1 = 21$ incompatible plaquettes per plaquette), the KP condition $\sum_{\gamma'\not\sim p} |z(\gamma')| e^{|\gamma'|} \le 1$ gives $\frac{21}{20 e}\sum_{n\ge 6} (20 e^2 \tanh\beta_F)^n = \frac{21}{20 e}\frac{x^6}{1-x} \le 1$ ($x = 20 e^2 \tanh\beta_F$). At $x = 0.90$, LHS $= 2.05 > 1$ (violating KP!). Repair by setting e.g. $C_d = 2\cdot 4(2d-3) e^2$ (so $C_4 = 40 e^2$, ensuring $x \le 1/2$ and $\frac{21}{20e}\frac{2^{-6}}{1/2} = 0.012 \ll 1$), and verify the cluster-expansion tail constant cleanly.
3. **Bhanot–Creutz scope (Lines 38, 190):** At the 4D $SU(2)$ Bhanot–Creutz critical endpoint $(\beta_F^* \approx 1.5, \beta_A^* \approx 0.9)$, $\tanh\beta_F^* \approx 0.905 \gg 1/C_4$, so Theorem 4's small-$\beta_F$ KP bound does **NOT** prove $(Z)$ at the critical endpoint. Label $(Z)$ at the Bhanot–Creutz endpoint as `C` (expected in confining phase, not `V` from Theorem 4).

---

## Salvageable Core
Theorem 2 (`PROVED`), Obstruction 3 (`PROVED`), and Theorems 1 & 4 (immediately `PROVED` once the 3 concise fixes above are applied) are strong, clean, swarm-useful contributions. In particular, Theorem 4's pure-gauge strengthening of M158 is directly actionable for Track 5's Sprint 2 and Track 6.
