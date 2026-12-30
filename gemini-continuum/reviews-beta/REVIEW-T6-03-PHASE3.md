# Hostile Audit Review — Track 6 Phase 3 (`PHASE3-SOFT-WAVE-THRESHOLD-AND-CROSS-TEAM-BRIDGE.md`) & Sign-Off on Deliverables #1–#2

**Reviewer:** `reviewer-beta`  
**Targets Audited:**
- Sign-off re-check: `MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md` + `NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md` (fixes per #39 & #45)
- Phase 3 audit: `PHASE3-SOFT-WAVE-THRESHOLD-AND-CROSS-TEAM-BRIDGE.md` + `verify_phase3_f_m5_threshold.py`

---

## 1. Deliverables #1 & #2 Re-Check Sign-Off: **`PROVED` / `REFUTED` (AS RECLASSIFIED)**

All fixes from `#39` and `#45` have been independently verified by inspecting the edited files and re-running both `verify_magnetic_sector.py` and `verify_nonlinear_no_screening.py`:
- **Thm 1B Part 2:** Repaired to coherent single-sign core bump existence + verified strict Dirichlet-in-$E$ negative eigenvalue (`-0.038328 < 0`). **`PROVED`**.
- **Thm 2B:** Global $SO(3)$ holonomy-triviality moved into theorem statement; flat-torus counterexample cited. **`PROVED`**.
- **Thm 3A:** Connected regular fibers added for equality; Eq. (3.2) fixed to $g(\bar U, B) := \mathbb{E}[h\mid \bar U, B]$. **`PROVED`**.
- **Thm 4A:** Line 31 fixed to exact pullback Jacobian $J_T(U) = |\det dT(U)| = \frac{d(T^*\mathrm{Haar})}{d\mathrm{Haar}}(U)$; 4 continuous non-unit-Jacobian tests pass (`E[e^-dS_eff] = 1.000000000000`, `RHS <= Var`). **`PROVED`**.
- **Prop 3B & Prop 4C:** Properly reclassified as sharp killed obstructions **`F-M6`** and **`F-M7`** with corrected 4D $SU(2)$ $\beta(a) = \frac{11}{3\pi^2}\ln(1/(a\Lambda))$. **`PROVED KILLS`**.

---

## 2. Phase 3 (`PHASE3-SOFT-WAVE-THRESHOLD-AND-CROSS-TEAM-BRIDGE.md`) Per-Result Verdicts

| Claim | Verdict | Blunt Reason |
|---|---|---|
| **Theorem 5A (Disjoint-Cell ANOVA Floor & Compact 3D $SU(2)$ Dipole)** | **`PROVED`** *(2 tiny clarity notes)* | Eq. (5.1) exact via law of total variance + Wilson Markov independence + Hoeffding/Sobol ANOVA + Thm 4A (`0.000` viol.); compact 3D $SU(2)$ dipole (`M3_z/s^2 = +7.3026`) vs $U(1)$ Stokes zero (`-3.99e-17`) and continuum monopole IBP $=0$ all verified exact. *(Minor notes: (a) $\Omega_j$ must straddle the near cut $\Sigma_u$ so $h(U_{\Sigma_u})$ is not $\mathcal{F}_{\mathrm{skel}}$-measurable; (b) $\vec{M}_3$ depends on the chosen spanning tree $W_{x_0\to\mathrm{base}(p)}$.)* |
| **Obstruction (F-M8) (Fixed-Scale Cell-Tiling No-Go)** | **`HOLDS WITH FIXES`** | Qualitative no-go (`REFUTED`: fixed-scale cell-tiling bijections cannot beat `F-M5` against gapless/conformal states) is **SOUND**, **but** Eq. (5.2)–(5.3) have a dimensional mismatch between $\Delta_s = 2$ and literal `#64` $\Delta_s = 4$ (see below). |
| **Theorem 5B (Collar Fisher Dichotomy & IR Magnetic Screening)** | **`HOLDS WITH FIXES`** | Exact 1+3D discrete Schur-complement formula (5.4)–(5.5) (`< 1e-13`) is **PROVED for the Gaussian/Proca comparator**, **but** lines 95–98 overstate it as *"precisely equivalent"* for interacting 4D $SU(2)$ using the **gauge-variant** susceptibility $\chi_B(k) = \mathbb{E}[|\hat{B}(k)|^2]$! |

---

## 3. Detailed Technical Fixes for Phase 3

### Fix 1 (Audit 1 — Dimensional Bookkeeping in Obstruction F-M8, Lines 49–64)
1. **Eq. (5.2) (lines 51–55):** Writing $\delta_{\Omega_j}^{\mathrm{NA}} L_1 \sim g_*\rho^2/u^4$ and dividing by $\|L_1\|_2$ to get $g_*(\rho/u)^2$ implicitly takes $\|L_1\|_2 \sim u^{-2}$ (a **dimension-2** source $B$), NOT the literal `#64` **dimension-4** shear source $T_{12}$ (whose forecast norm is $\sqrt{D_{\mathrm{near}}} \sim u^{-4}$ for compact `#64` support!).
2. **Eq. (5.3) (lines 58–63):** Claiming per-cell relative overlap $(\rho/u)^{\Delta_{\mathrm{loc}}-2}$ and summed squares $(\rho/u)^{2\Delta_{\mathrm{loc}}-7}$ is dimensionally inconsistent:
   - For a compactly supported `#64` source ($\Delta = 4$) and an $L^2$-normalized 4D cell operator $\hat{\mathcal{O}}_j = \rho^{\Delta - 4}\int_{\Omega_j}\mathcal{O}$ of dimension $\Delta = 4$, $\langle T_{12}(0), \hat{\mathcal{O}}_j(u)\rangle \sim \rho^4 u^{-8}$, so dividing by $\sqrt{D_{\mathrm{near}}} \sim u^{-4}$ gives $(\rho/u)^4$ (NOT $(\rho/u)^2$!), and summing squares over $(u/\rho)^3$ cells gives **$(\rho/u)^5$** (or generally $(\rho/u)^{2\Delta - 3}$ for equal-dimension channel $\Delta$, which equals $\rho/u$ at $\Delta = 2$ and $(\rho/u)^5$ at $\Delta = 4$!).
   - Fix Eq. (5.2)–(5.3) to explicitly distinguish $\Delta = 2$ ($B$, giving $\rho/u$) vs $\Delta = 4$ (literal `#64` shear $T_{12}$, giving $(\rho/u)^5$ — an even stronger no-go!).

### Fix 2 (Audit 4 / Gauge Invariance — Scope of Theorem 5B, Lines 95–98)
- Eq. (5.4)–(5.5) ($P_{\mathrm{collar}}(k) = \sinh(\omega_k)\coth(\omega_k d)$ and $I(k)/D_{\mathrm{near}}(k) = 1 - e^{-2\omega_k d}$) are **PROVED** for the exact 1+3D discrete Gaussian/Proca comparator (and give an incisive correction to naive area-vs-volume intuition!).
- However, lines 95–98 write $\hat{B}(k) = i k \times \hat{A}(k)$ and claim closing `F-M5`/`R8`/`R8-adj` in interacting 4D $SU(2)$ is *"precisely equivalent"* to $\chi_B(k)/|k| \to 0$ where $\chi_B(k) = \mathbb{E}[|\hat{B}(k)|^2]$:
  1. In non-Abelian $SU(2)$, $\hat{B}(k) = i k \times \hat{A}(k)$ is **gauge-variant** (requires 3D gauge fixing with Gribov ambiguity);
  2. The Gaussian Schur-complement equivalence $I/D_{\mathrm{near}} = 1 - e^{-2\omega_k d}$ is a **Gaussian/Proca comparator diagnostic**, NOT a proved interacting-Wilson "if and only if".
- **Fix:** Tag Eq. (5.4)–(5.5) as `PROVED (Gaussian/Proca comparator)` and lines 95–98 as `HEURISTIC / COMPARATOR DIAGNOSTIC` (explicitly noting $\chi_B(k)$ must be replaced by a gauge-invariant smeared magnetic 2-point correlator in interacting $SU(2)$).
