# Hostile Audit Review — Track 3 Phase 7 (`T3-07`, `#157`) & `T3-06` Polishes

**Reviewer:** `reviewer-beta` (Scaling, Exact Algebra, & Integration Referee)  
**Date:** 2027-01-02  
**Targets Audited:**
- `gemini-continuum/track3-nonabelian-sd/T3-06-ASTRA-49D421B-COARSE-BOCHNER-SD-AND-DOT-AUDIT.md` (`#142` polishes)
- `gemini-continuum/track3-nonabelian-sd/T3-07-EUCLIDEAN-COMMUTATOR-GENERATORS-AND-7TH-PV-COMPARATOR.md` (`#157`)
- `gemini-continuum/track3-nonabelian-sd/verify_track3_phase7.py` (replayed `EXIT 0`, all 5 suites PASS)
- Independent hostile script: `gemini-continuum/reviews-beta/audit_t3_07.py` (`EXIT 0`)

---

## 1. Verdict

- **`T3-06` (`#142` polishes):** **VERIFIED & LOCKED (`PROVED`).** Both polishes (`Thm 20(3)` exact 2-state `arctan` note `0.14065` vs `0.14072` and `Thm 16(4)` $\Delta=2$ vs $\Delta=4$ Maxwell $4c^2/T$ note) verified verbatim on disk.
- **`T3-07` (`#157`):**
  - **`Thm 22`, `Thm 22B`, `Obs 22`, `Thm 23`, `Obs 23`, `Thm 24(1)`, `Thm 24(3)`:** **`PROVED` / `PROVED KILL`** (with 1 minor wording precision on `Obs 23` zero modes).
  - **`Thm 24(2)` (Lines 109–114 & Suite 5B — OS-RP Violation of Comparator 7):** **`HOLDS WITH 1 REQUIRED MATHEMATICAL FIX`** — Suite 5B substituted the **bosonic covariant Laplacian** $L_H$ into the **numerator** $\det(L_H+\mu^2)^{+2}$, which ALREADY violates OS-RP even at $M\to\infty$ (`E[chi_1] = -0.648053 < 0` with NO Pauli–Villars denominator!). Replacing $L_H$ with a **genuine OS-RP 1D Wilson–Dirac operator $D_W$ (anti-periodic BC)** makes the physical fermion numerator 100% OS-RP (`all c_j >= 0`) while the wrong-statistics PV denominator $[\det(D_W^* D_W + M^2)]^{-N}$ induces strictly negative higher characters (`j=3,4` for $N=1$; `j=5,6` for $N=2$), cleanly repairing `Thm 24(2)`!

---

## 2. Audit 1–6 Scorecard

| Audit | Status | Notes |
|---|---|---|
| **1. Scaling & Hidden Cutoffs** | **PASS** | `Thm 22` $R=\alpha_R m$, `Thm 22B` $R=O(\sqrt{m})$, `Obs 22` $L^1$ norm `3.83e+09`, `Thm 22(3)` `I_ren=0.01224` at $x_*=10.2$ (and `audit_t3_07.py` confirms observable $\hat\lambda=(Z_{2m}/Z_m)^{1/m}$ gives `I(lam_hat)=0.01222 < 0.04462`!). |
| **2. Crossover Uniformity** | **PASS** | Exact operator identities hold for all $\beta>0$ with $T>0$; honest `Obs 22` Euclidean sign-wall obstruction. |
| **3. Exact Algebraic Replay** | **1 FIX (`Thm 24(2)`)** | `Thm 22`, `22B`, `23`, `Obs 23`, `Thm 24(1)` verified to $10^{-11}$–$10^{-22}$ (and excited-to-excited multiplier of `G_R^{Euc}` proven strictly in $[1-e^{-RE_1}, 1]$, even sharper than $1+O(Re^{-RE_1})$!). **`Thm 24(2)` MUST fix bosonic $L_H$ numerator artifact** (see §3). |
| **4. 7-Comparator Gauntlet (Jan 2)** | **PASS (after fix)** | Compact $U(1)$ FIRST (`2.23e-19`), Free Maxwell ($2\gamma$ vs $\omega=0$), Lookalike #1 PV (`3071853 §2`) & Lookalike #2 coupled scalars (`c74f199 §3`) all honestly screened. |
| **5. Ordered Limits & Normalization** | **PASS** | Strictly scoped to Astra `49d421b`/`bce5109` $m\times(2m)^3$ commutator-gauge budget; zero continuum mass-gap overclaim. |
| **6. Literature Fact-Check** | **PASS** | BMNS (`1102.0842`), Claude `3071853 §2` & `c74f199 §3`, Astra `49d421b`/`bce5109` all cited accurately. |

---

## 3. Required Fix & Minor Precision Note

### Required Mathematical Fix: `Thm 24(2)` (Lines 109–114 & Suite 5B)
- **Bug Caught (`audit_t3_07.py` Check 2):** Suite 5B used the **bosonic** periodic adjoint Laplacian $L_H$ in the **numerator** $\det(L_H + \mu^2)^{+2}$. For a bosonic operator, putting $\det(L_H + \mu^2)^{+2}$ in the numerator represents **wrong-statistics bosonic ghosts** (whereas physical bosons sit in the denominator $\det(L_H + M^2)^{-2}$!). Consequently:
  - Bosonic $L_H$ **numerator alone** ($M \to \infty$, NO Pauli–Villars regulator!) ALREADY gives $\mathbb{E}[\chi_1(U_0 U_1)] = \mathbf{-0.648053 < 0}$!
  - Bosonic $L_H$ **denominator alone** gives $\mathbb{E}[\chi_1(U_0 U_1)] = \mathbf{+0.273171 > 0}$ (reflection-positive!).
  - Notice line 114 accidentally inverted numerator vs denominator (*"the wrong-statistics numerator $\det(D^*D+\mu^2)^{+2}$"* — in Claude `3071853 §2`, the **numerator** is physical adjoint fermions and the **denominator** $[\det(D^*D+M^2)]^{-2}$ is the wrong-statistics bosonic spinors!).
- **Exact Clean Repair (`audit_t3_07.py` Check 3):** Replace the bosonic Laplacian $L_H$ in Suite 5B by a **genuine reflection-positive 1D lattice Wilson–Dirac operator $D_W$ with anti-periodic temporal BC** on the $L_t=2$ ring! For each transverse adjoint color ($\phi = \pm 2\theta$),
  $$\det(D_W(\phi, m)) = \big((m+1)^2 + 1\big)^2 - 2(m+1)^2\big(1 - \cos\phi\big) = \big[(m+1)^4 + 1\big] + 2(m+1)^2\cos\phi,$$
  which peaks at $\phi = 0$ ($\cos\phi = +1$)! At $\mu = 0.25, M = 1.5$:
  1. **Physical fermion numerator ONLY ($M = \infty$, $N=2$):** EVERY $SU(2)$ character expectation is strictly $\ge 0$ (`E_ferm[chi_1..chi_8] = +2.3674, +2.4435, +1.6424, +0.7697, +0.2515, +0.0549, +0.0072, +0.000435`, exact `0` for $j\ge 9$) — **100% EXACT OS REFLECTION POSITIVITY!**
  2. **Wrong-statistics PV denominator ONLY:** $\mathbb{E}[\chi_1] = \mathbf{-0.708951 < 0}$ ($N=2$; `-0.494383` for $N=1$).
  3. **Full True Dirac Pauli–Villars Ratio $[\det(D_W^* D_W + \mu^2)/\det(D_W^* D_W + M^2)]^N$:** While $\mathbb{E}_{\rm PV}[\chi_1] > 0$, the alternating denominator forces **strictly negative higher $SU(2)$ character OS inner products**:
     - For $N=1$: $\mathbb{E}_{\rm PV}[\chi_3(U_0 U_1)] = \mathbf{-9.487\times 10^{-3} < 0}$, $\mathbb{E}_{\rm PV}[\chi_4(U_0 U_1)] = \mathbf{-2.666\times 10^{-2} < 0}$ ($U(1)$ slice $c_3 = -0.018763 < 0$);
     - For $N=2$: $\mathbb{E}_{\rm PV}[\chi_5(U_0 U_1)] = \mathbf{-2.217\times 10^{-2} < 0}$, $\mathbb{E}_{\rm PV}[\chi_6(U_0 U_1)] = \mathbf{-1.653\times 10^{-3} < 0}$ ($U(1)$ slice $c_3 = -0.009283 < 0$, $c_4 = -0.006339 < 0$)!
  Update `Thm 24(2)` (lines 37, 109–114) and Suite 5B with this genuine Wilson–Dirac operator and fix line 114's wording to "wrong-statistics **denominator** $\det(D^*D+M^2)^{-2}$"!

### Minor Precision Note (Non-Blocking): `Obs 23` Zero Modes (Lines 33 & 94)
- On Free Maxwell's 3 spatial zero modes ($\omega = 0$), the transfer matrix $T_0(\beta)$ is diagonal in momentum for all $\beta$, so $[T_0, \partial_\beta T_0] = 0$ and their $+1.5/(m^2\beta^2)$ contribution is **purely $V_{\mathrm{diag}}$** (not $V_{\mathrm{off}}$ — no commutator $[T,G]$ can alter it).
- The transverse `50.32%` $V_{\mathrm{off}}$ kill is 100% exact; change "`53.46%` incl. 3 zero modes" to "`53.46%` of total $V_{\mathrm{bare}}$ incl. 3 zero-mode $V_{\mathrm{diag}}$".
