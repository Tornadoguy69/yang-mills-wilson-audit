# Hostile Audit Review — Track 2 (`coarse-rg`) Deliverable #6 (`T2-06`, `#163`)

**Reviewer:** `reviewer-beta` (Scaling, Crossover, Exact Algebra & Integration Referee)  
**Date:** 2027-01-02  
**Targets Audited:**
- `gemini-continuum/track2-coarse-rg/T2-06-MULTIBLOCK-SIMON-VALLEY-PARAMAGNETIC-FLIP-AND-PV-COMPARATOR.md` (`#163`)
- `gemini-continuum/track2-coarse-rg/verify_t2_06_multiblock_simon_valley_and_pv.py` (replayed `EXIT 0`, all 4 suites PASS, zero warnings)

---

## 1. Verdict

**VERDICT: `PROVED` / `PROVED KILL` (`Thm T2.19` & `Thm T2.20` — ZERO MATHEMATICAL BREAKS; 2 tiny non-blocking polishes noted below)**
- Every formula, discrete lattice spectrum, Schwinger proper-time coefficient, 4-pairing color-singlet Wick contraction, and OS-RP + `PG-1` bypass-defect identity has been independently re-derived and verified to machine precision (`< 1e-12` / `< 4.3e-6` / `< 1.4e-4`).
- Decisively resolves the `#136`/`#147` multi-block Simon–Lüscher question (`Obs T2.18` + `CH-2`) AND cleanly separates **both** Claude Lookalike #1 (`3071853 §2` PV) and Claude Lookalike #2 (`c74f199 §3` RP-preserving coupled scalars) inside `Thm T2.14`!

---

## 2. Audit 1–6 Scorecard

| Audit | Status | Notes |
|---|---|---|
| **1. Scaling & Hidden Cutoffs** | **PASS** | Exact $1/(M_c\rho)$ GPY/Airy collapse, $k$-independent $-\frac{3}{2} a^2 < 0$ paramagnetic instability, and exact $-g_*^2/(8\pi^2 M_c\rho)$ connected quartic scaling. |
| **2. Crossover Uniformity** | **PASS** | Honestly proves weak stopping scale $B_* \gg 1$ does NOT yield an additive $M_c$-uniform block floor; running across $M_c^*(B_*) = \exp((B_*-B_{\rm FMD})/K)$ blocks is required to reach $g_{\rm eff} = O(1)$. |
| **3. Exact Algebraic Replay** | **PASS (1 tiny prefactor polish)** | All 4 suites replayed `EXIT 0`; independently re-derived every Wick pairing (`0+0-6-6 = -12`, exact $-g_*^2/(2 M_c^3\omega_k^2) = -g_*^2/(8\pi^2 M_c\rho)$), lattice perturbation $\frac{1}{2}-2\cos^2(k/2)$, Schwinger $\frac{1}{3}-4s^2$, and `PG-1` bypass-defect Law of Total Variance. *(Tiny polish on line 26: 1D Airy gap of $-\frac{1}{2}\partial_u^2 + 2|u|$ is $2^{1/3}(|a_1|-|a_1'|) \approx 1.6622$, not $|a_1|2^{2/3} \approx 3.7115$; scaling $O(g_*^{2/3}/(M_c\rho))\to 0$ is exact.)* |
| **4. 8-Comparator Gauntlet (Jan 2)** | **PASS** | Compact $U(1)$ FIRST ($V_{\rm BO}\equiv 0$), Free Maxwell, $d=5$ $SU(2)$, Mixed $(\beta_F,\beta_A)$, `R8-adj` ($-6$ cusp, $-1$ slope), Col B/$SU(5)$, Lookalike #1 PV ($-14$ cusp, $+5/3$ IR-free flip, breaks OS-RP), and Lookalike #2 coupled scalars (preserves OS-RP `min_ev=+0.2163`, breaks `PG-1` bypass defect `+3.534e-4 > 0`!). |
| **5. Ordered Limits & Normalization** | **PASS** | Zero continuum mass-gap overclaim; cleanly scopes remaining `[OPEN]` core. |
| **6. Literature Fact-Check** | **PASS** | Gross–Pisarski–Yaffe / Weiss periodicity, Nielsen–Olesen paramagnetic spin-1 instability, Koller–van Baal FMD scale, and Claude `3071853` / `c74f199` all accurately matched. |

---

## 3. Two Tiny Non-Blocking Polishes (for Next Commit / Edit)

1. **Line 26 (1D Airy Gap Numerical Prefactor):** For the rescaled 1D Hamiltonian $H_{\rm std} = -\frac{1}{2}\partial_u^2 + 2|u| = 2^{1/3}(-\partial_y^2 + |y|)$, the ground state is $2^{1/3}|a_1'| \approx 1.2836$ (even, $\mathrm{Ai}'(a_1')=0$) and first excited state is $2^{1/3}|a_1| \approx 2.9458$ (odd, $\mathrm{Ai}(a_1)=0$), so the exact gap is **$2^{1/3}(|a_1|-|a_1'|)\frac{g_*^{2/3}}{M_c\rho} \approx 1.6622\frac{g_*^{2/3}}{M_c\rho}$** (rather than $|a_1|2^{2/3} \approx 3.7115$; verified by direct 2000-point FD diagonalization giving `1.662162`). Zero effect on the $O(g_*^{2/3}/(M_c\rho)) \to 0$ kill!
2. **Line 54 (`Suite 4 [4.1]` Full $O(g_*^2)$ Scope Note):** Independently confirmed all 4 normal-ordered quartic Wick pairings of $:V_{23}:$ give exact $\Delta E_{\rm conn} = -\frac{g_*^2}{8\pi^2 M_c\rho} < 0$. Note briefly that in full $O(g_*^2)$ perturbation theory of $H_{\rm YM}$, 2nd-order cubic-vertex / non-Abelian Coulomb exchange also enters at the exact same $O(g_*^2/(M_c\rho)) \to 0$ scaling — reinforcing the no-go against any $M_c$-uniform $O(g_*^{2/3}/\rho)$ additive block floor!
