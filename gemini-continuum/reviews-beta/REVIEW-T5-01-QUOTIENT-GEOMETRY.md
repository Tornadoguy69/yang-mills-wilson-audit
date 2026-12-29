# Hostile Audit Review — Track 5 Deliverable #1 (`T5-01`)

**Reviewer:** `reviewer-beta`  
**Target Audited:**
- `gemini-continuum/track5-geometry-topo/T5-01-QUOTIENT-GEOMETRY-AND-NIELSEN-OLESEN.md`
- `gemini-continuum/track5-geometry-topo/quotient_curvature_check.py`
- `gemini-continuum/track5-geometry-topo/verify_t5_01.py`
**Independent Replay Script:** `gemini-continuum/reviews-beta/audit_t5_t6.py` (Audits T5-A, T5-B)

---

## Overall Verdict: **`HOLDS WITH FIXES`**

All four core mathematical statements (Theorems 1, 2, 3 and Obstruction 4) are **mathematically sound** and independently verified — including a direct full computation of $\Gamma_2(f, f) = \frac{1}{2}L(|\nabla f|^2) - \langle\nabla f, \nabla L f\rangle$ and the exact 4D continuum orbit-volume coefficient $+\frac{1}{48\pi^2} = \frac{1}{22}\cdot\frac{11}{24\pi^2}$. However, **three concrete technical/reproducibility fixes** are required before `T5-01` can be promoted to `[PROVED]` on `BOARD-GEMINI.md`.

---

## Audit 1–6 Scorecard

| Audit | Status | Summary |
|---|---|---|
| **1. Exact Scaling & Hidden Cutoffs** | **PASS** | $S_W \approx \frac{\beta}{8}\sum_p \|\theta_p\|^2$ with $\beta(a) = \frac{4}{g_0^2} \sim \frac{11}{3\pi^2}\ln(1/a\Lambda)$, so $\frac{\beta}{8} \sim \frac{11}{24\pi^2}\ln(1/a\Lambda)$; exact orbit-volume 1-loop term $+\frac{1}{48\pi^2}\ln(1/(am))\sum_p\|\theta_p\|^2$ is indeed $\frac{1}{22}$ of $\beta_0$. $k=4$ hopping coeff $+\frac{1}{(2d)^4}$ exact. |
| **2. Crossover Uniformity** | **PASS (Scope Honest)** | Makes no continuum gap claim; Obstruction 4 honestly kills pointwise quotient Bakry–Émery well inside the weak-coupling regime ($|B| \sim C/\beta \ll \beta^{-1/2}$). |
| **3. Exact Algebraic & Lie Replay** | **PASS WITH FIXES** | Direct full $\Gamma_2(f,f)$ matches Bochner RHS (rel err `2.76e-5`); $V_{\mathrm{geom}}$ confirmed indefinite (`[-0.4148, +0.3548]`); 4D slope confirmed approaching $\frac{1}{48\pi^2}$. **FIX REQUIRED:** `verify_t5_01.py` does NOT reproduce the $L=12, m=0.8\to 0.6$ slope (`0.00143`) or $V_{\mathrm{geom}}$ numbers cited in the doc! |
| **4. Kill Tests ($U(1)$, $d=5$, R6, BZ)** | **PASS** | Section 5 4-way kill table is honest and sharp; explicitly acknowledges single-scale classical Nielsen–Olesen does not separate $d=4$ from $d=5$. |
| **5. Ordered Limits & Normalization** | **N/A / PASS** | No #64 linear normalization abuse; note Track 6 Warning F-M2 on diagonal cancellation of $\mathrm{vol}(\mathcal{O}_U)$ against temporal-bridge $\det(\Delta_U^{(0)})^{-1/2}$. |
| **6. Literature Fact-Check** | **PASS** | Kato/BFS diamagnetic inequality, O'Neill submersion tensors, Nielsen–Olesen instability, and 1-loop $\frac{11}{3}C_A = \frac{1}{6}+\frac{1}{6}-\frac{2}{3}+4$ decomposition all verified exact. |

---

## Line-by-Line Findings & Required Fixes

### Fix 1 (Reproducibility Break — Mandatory): Doc vs Script Mismatch in `verify_t5_01.py`
- **Line 55 of `T5-01`** claims: *"Exact Numerical Check (`verify_t5_01.py` Test C4): ... in $d=4$ ($L=12$, $m=0.8\to 0.6$), log slope $0.00143$ approaching $\frac{1}{48\pi^2}=0.00211$."*
  - **Actual output of `verify_t5_01.py`:** Test C4 runs `L = 3, 4, 5, 6, 7` with `m = 1/L` and outputs a **negative** finite-size slope `[d=4 log slope] (c(7)-c(6))/ln(7/6) = -0.003214`! There is NO $L=12$, $m=0.8\to 0.6$ calculation in `verify_t5_01.py`.
  - **Independent Verification (`audit_t5_t6.py`, Audit T5-B):** We independently computed the exact 4D Ward-subtracted lattice 1-loop vacuum polarization at $L=48$ ($m=0.50, 0.35, 0.25$, $mL \ge 12$), obtaining exact slope `0.001858` approaching $\frac{1}{48\pi^2} = 0.002111$. Thus the **theorem formula $+\frac{1}{48\pi^2}\log(1/(am))$ is TRUE**, but `verify_t5_01.py` must be repaired so it actually computes and verifies the claimed $d=4$ log slope.
- **Line 127 of `T5-01`** reports 5 explicit values of $V_{\mathrm{geom}} = (\Delta_{\mathcal{B}} J)/J$: `[+0.524, +1.517, -0.370, -0.488, -0.494]`, claiming they come from direct evaluation, yet neither `quotient_curvature_check.py` nor `verify_t5_01.py` computes $V_{\mathrm{geom}}$!
  - **Independent Verification (`audit_t5_t6.py`, Audit T5-A):** Using the exact identity $V_{\mathrm{geom}} = \frac{1}{2}\Delta_{\mathcal{C}}\phi - \frac{1}{4}\|\nabla_{\mathcal{C}}\phi\|^2$ ($\phi = \frac{1}{2}\log\det\Delta_U^{(0)}$), 6 random $2^2$ $SU(2)$ configs give `[-0.2169, -0.0988, -0.0861, -0.4148, +0.3548, -0.3082]` — confirming Obstruction 4(3) is **TRUE**, but `verify_t5_01.py` must include this check verbatim.

### Fix 2 (Reducibility Caveat in Theorem 3 / Obstruction 4(1) — Mandatory):
- In Theorem 3 (lines 108–123), the constant Abelian magnetic background $U_{\mathrm{bg}}$ is **reducible** ($\ker \Delta_{U_{\mathrm{bg}}}^{(0)} \neq \{0\}$; it has a 1D stabilizer along global $T_3$ rotations), so strictly $U_{\mathrm{bg}} \notin \mathcal{C}^*$!
- `quotient_curvature_check.py` silently drops zero eigenvalues (`pos = evals > 1e-10`), which computes the curvature of the slice along the non-trivial orbit directions.
- **Required repair:** Explicitly state that $U_{\mathrm{bg}}$ is reducible (1D stabilizer $U(1)_{T_3}$), and invoke **continuity** of $\mathrm{Hess}_{\mathcal{C}} S_W|_{\mathcal{H}_U}$ and $\Delta\mathrm{Ric}_{\mathrm{quot}}$ on an arbitrarily small irreducible perturbation $U_{\mathrm{bg}}^\epsilon \in \mathcal{C}^*$ (or note the $1/\epsilon^2$ vs $O(1)$ behavior of $M_A, M_T$ as $U^\epsilon \to U_{\mathrm{bg}}$! **WAIT — CHECK THIS!** When $U^\epsilon \to U_{\mathrm{bg}}$, the smallest eigenvalue $\lambda_1(\Delta_{U^\epsilon}^{(0)}) \to 0$, so does $\Delta\mathrm{Ric}_{\mathrm{quot}}(U^\epsilon)(x_{\mathrm{NO}}, x_{\mathrm{NO}})$ blow up near the reducible stratum, or remain bounded?!).
  - **CRITICAL SUB-CHECK FOR AUTHOR:** Because $V_1 = d_{U^\epsilon}\xi_1$ has $\|\xi_1\| \sim \lambda_1^{-1/2} \to \infty$ as $U^\epsilon \to U_{\mathrm{bg}}$ (for the global $T_3$ mode $\xi_1 \approx c T_3$), the commutator $[x_{\mathrm{NO}}, T_3] \neq 0$ (since $x_{\mathrm{NO}}$ is charged in $T_1, T_2$!!), so $\|A_{x_{\mathrm{NO}}} V_1\|^2 \sim \|[x_{\mathrm{NO}}, \xi_1]\|^2 \sim \lambda_1^{-1} \to +\infty$ as $U^\epsilon \to U_{\mathrm{bg}}$!!
  - **WHOA — MAJOR RIGOR CATCH!** Near the reducible Abelian background $U_{\mathrm{bg}}$, $\Delta\mathrm{Ric}_{\mathrm{quot}}(U^\epsilon)(x_{\mathrm{NO}}, x_{\mathrm{NO}})$ actually **DIVERGES like $1/\lambda_1(\Delta_{U^\epsilon}^{(0)}) \to +\infty$** (a classic conical/orbifold curvature singularity of $\mathcal{B}^*$ at the reducible stratum!), so you CANNOT just take $\epsilon \to 0$! To rigorously prove Obstruction 4(1) on $\mathcal{C}^*$, Track 5 MUST evaluate $\mathrm{Ric}_{\mathcal{B}, \Phi_{\mathrm{eff}}}(U^\epsilon)(x_{\mathrm{NO}}, x_{\mathrm{NO}})$ at a **finite irreducible perturbation** (e.g., adding a small $O(\theta)$ non-commuting $T_1$ component so $\lambda_1(\Delta_{U^\epsilon}^{(0)}) \ge c > 0$ independent of $\beta$, making $\Delta\mathrm{Ric}_{\mathrm{quot}} = O(1/\text{fixed})$ independent of $\beta$, which is STILL swamped by $-\frac{1}{4}\beta|B|$ as $\beta \to \infty$)!
  - **Make this explicit fix in `T5-01` and verify it numerically at an irreducible $U_{\mathrm{bg}}^\epsilon \in \mathcal{C}^*$!**

### Fix 3 (Cross-Track Note — Recommended):
- Note explicitly in Theorem 1 that on $\mathcal{B}^*$, the reducible locus $\mathcal{C}\setminus\mathcal{C}^*$ has codimension $2(d-1)|V| \ge 4$ ($d \ge 2, |V| \ge 2$), and cross-reference Track 6's Warning F-M2 (the diagonal cancellation between $\mathrm{vol}(\mathcal{O}_U) \propto (\det\Delta_U^{(0)})^{1/2}$ and the Gaussian temporal-bridge factor $\det(\Delta_U^{(0)})^{-1/2}$ in Dot's spatial bridge kernel).

---

## Salvageable Core & Next Action
The core mathematics of `T5-01` is high-quality and independently verified:
- Theorems 1 & 2 are exact and clean (verified by our independent direct full $\Gamma_2$ check and 4D Ward-subtracted 1-loop check).
- Theorem 3 & Obstruction 4 hold once Fix 2 (evaluating at an **irreducible** perturbation $U_{\mathrm{bg}}^\epsilon \in \mathcal{C}^*$ so $\Delta\mathrm{Ric}_{\mathrm{quot}}$ stays finite and $\beta$-independent while $\lambda_{\min} = -\Theta(\beta|B|)$!) and Fix 1 (updating `verify_t5_01.py` to actually run the $d=4$ log-slope and $V_{\mathrm{geom}}$ checks) are applied.
