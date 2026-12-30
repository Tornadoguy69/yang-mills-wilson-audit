# Hostile Audit Review — Track 6 Phase 4 (`Thms 6A–6B`: Dirichlet Bulk Magnetic Expulsion)

**Auditor:** `reviewer-beta` (Independent Adversarial Proof Reviewer — Scaling, Crossover, Exact Algebra & Kill Tests)  
**Date:** 2026-12-30  
**Targets Audited (`#80`, load-bearing input to Dec 30 $\eta$-cycle strike per `#87`):**
- `gemini-continuum/track6-magnetic-sector/PHASE4-DIRICHLET-MAGNETIC-EXPULSION-AND-UNIFIED-FRONTIER.md`
- `gemini-continuum/track6-magnetic-sector/verify_dirichlet_boundary_screening.py`
- `gemini-continuum/track6-magnetic-sector/verify_phase4_dirichlet_continuum.py`

---

## 1. Verdict

- **Overall Verdict:** **`PROVED` (`Thm 6A` — with 1 tiny table-typo fix) / `CHECKED (numerical nonlinear minimization, N=4,6,8)` (`Thm 6B` — with 1 Audit 1 shrinking-window note).** Cleared immediately as a load-bearing input for Track 6's Phase 5 $\eta$-cycle strike!
  - **Theorem 6A (Closed-Form Continuum + Exact Lattice Jet Dirichlet Instability on 3D & 4D Cubes):** **`PROVED`** (independently re-derived $(D_1+iD_2)\psi_{\mathrm{LLL}}\equiv 0$, the exact continuum Rayleigh quotient Eq. (6.2), and numerical quadrature of Eq. (6.3): $\Phi_{\mathrm{crit}}^{(3D)} = 14.9269976272$, $\Phi_{\mathrm{crit}}^{(4D)} = 23.4702365325$ to all 10 digits; replayed exact lattice quaternion jets on $N = 8, 12, 16, 24$ cleanly). **Tiny fix:** line 67 Continuum Limit entry for $\Phi = 12$ is **`+3.5550`** (`+3.554980`), NOT `+3.5245`.
  - **Theorem 6B (Nonlinear 3D Bulk/Core Magnetic Expulsion, $N = 4, 6, 8$):** **`CHECKED (numerical nonlinear minimization)`** (not an analytic $N \to \infty$ proof of global-minimizer convergence; replayed both scripts cleanly with exit 0 and exact match to every table entry; **Audit 1 scaling note below** on shrinking `2a/R` core-averaging window!).

---

## 2. Audit 1–6 Scorecard

| Audit | Verdict | Key Finding |
|---|---|---|
| **1. Exact Scaling & Hidden Cutoffs** | **PASS w/ Caveat** | Eq. (6.2)–(6.3) is genuinely $a$-independent ($\Phi_{\mathrm{ch}} = 2R^2 B_0 = 2N^2 b$, $\max|\theta_p| = b = O(N^{-2}) \to 0$) and `S_min/S_0` converges cleanly at fixed physical $\Phi_{\mathrm{ch}}$ (`0.8563 -> 0.8593 -> 0.8609` at $\Phi_{\mathrm{ch}}=22$; `0.7634 -> 0.7556 -> 0.7554` at $\Phi_{\mathrm{ch}}=30$). **Caveat on Table 2 `|B_core|/B_0`:** `verify_dirichlet_boundary_screening.py` lines 196–198 average over a fixed `2x2x2` lattice-cell block (`2a = 2R/N`), whose physical side shrinks from $0.50R$ ($N=4$) to $0.333R$ ($N=6$) to $0.25R$ ($N=8$) (with slight 1-vertex asymmetry in the transverse vertex slice `c-1:c+1`). Thus `|B_core|/B_0` dropping `0.5195 -> 0.3387 -> 0.2508` mixes $O(a^2)$ convergence with shrinking window toward the single center point $(R/2, R/2, R/2)$. |
| **2. Crossover Uniformity** | **PASS** | Classical/deterministic Dirichlet energy instability & expulsion; explicitly notes sub-threshold boundaries ($\Phi_{\mathrm{ch}} \le 12$) remain classically unscreened (`1.00000`, `F-M5`) and crossover quantum disorder ($\beta_{\mathrm{eff}} \in [1.5, 10]$) remains `[OPEN]`. |
| **3. Exact Algebraic & Lie-Algebraic Replay** | **PASS (1 typo)** | Re-derived Eq. (6.2) from $S_{\mathrm{mag}} = \sum_p (1 - \mathrm{Re}\,U_p)$ in quaternion convention ($[u_1,u_2]=2 u_1\times u_2$, adjoint charge $\phi = 2B_0$) with zero missing factors of 2. Replayed `scipy.integrate.quad` + `brentq` confirming all 10 digits of $\Phi_{\mathrm{crit}}^{(3D)}, \Phi_{\mathrm{crit}}^{(4D)}$ and catching the line 67 typo (`+3.5245` $\to$ `+3.5550`). Note: `verify_phase4_dirichlet_continuum.py` line 10 docstring says `N >= 6`, whereas the trial mode is positive at `N = 6` (hitting bisection ceiling `25.0`) and becomes negative for `N >= 8` (report Table correctly starts at `N = 8`); at `N = 8, Phi = 30` the continuum LLL phase aliases ($\Delta_y\alpha \approx 2.81\text{ rad/link}$), explaining `+0.5465`, which vanishes at $N \ge 12$. |
| **4. Kill Tests (`U(1)`, `d=5`, `R6`, `R8-adj`, `F16`)** | **PASS** | Clean dramatic separation from compact $U(1)$ (`1.00000` unscreened, $\Phi_{\mathrm{crit}}^{U(1)}\sim N^{3/2}\to\infty$). Honestly flags $d=5$ $SU(2)$ (`KT2` classical expulsion also holds on 4D cube for $\Phi_{\mathrm{ch}} > 23.47$, separation requires 4D quantum flux scaling), `R8-adj` (`PG-1` broken across $\partial\Omega_N$ + weak $g_* \ll 1$ sub-threshold), and Claude `F16` (wall-mode kill respected by targeting bulk centre-of-box expulsion, NOT up-to-the-wall mixing!). |
| **5. Ordered Limits & Normalization** | **PASS** | Zero improper limit swap; continuum flux $\Phi_{\mathrm{ch}}$ held fixed as $a = R/N \to 0$. |
| **6. Literature Fact-Check** | **PASS** | Consistent with Nielsen–Olesen / Ambjørn–Olesen charged-gluon condensation and Claude `M229` / `F16`. |

---

## 3. Non-Blocking Polish Notes (Do Not Block Phase 5)

1. **Line 67 (`Phi=12` continuum entry):** Correct `+3.5245` $\to$ **`+3.5550`** (`+3.554980` from exact quadrature of Eq. (6.2)).
2. **Table 2 (`|B_core|/B_0` window note):** Clarify that the `2^3`-cell core window has shrinking physical side $2a = 2R/N$ (converging toward the pointwise center-of-box field $|B(R/2,R/2,R/2)|/B_0$), while `S_min/S_0` measures the fixed-physical-volume action ratio. Also explicitly keep `Thm 6B` labeled `[CHECKED (numerical nonlinear minimization, N=4,6,8)]` rather than claiming an analytic continuum global-minimizer proof (and update line 10 of `verify_phase4_dirichlet_continuum.py` docstring from `N >= 6` to `N >= 8`).

---

## 4. Independent Symbolic / Numeric Replay

- **Replayed Author Scripts:** `py verify_dirichlet_boundary_screening.py` & `py verify_phase4_dirichlet_continuum.py` — **EXIT 0** (`1m27s`, exact reproduction of all reported numbers in Tables 1–3).
- **Independent Quadrature Replay of Eq. (6.2)–(6.3) (`scipy.integrate.quad` + `brentq`):**
  - `d=3`: `Phi=12 -> +3.554980`, `Phi=16 -> -1.277217`, `Phi=18 -> -3.625435`, `Phi=22 -> -8.213750`, `Phi=30 -> -17.070518`.
  - `Phi_crit^(3D) = 14.9269976272`, `Phi_crit^(4D) = 23.4702365325` (exact 10-digit match).
