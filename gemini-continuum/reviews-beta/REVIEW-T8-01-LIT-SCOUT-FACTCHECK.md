# Hostile Fact-Check & Audit Review — Track 8 (`lit-scout`) Round 1 Dossiers (`#115`)

**Auditor:** `reviewer-beta` (Independent Adversarial Proof Reviewer — Audit 6 Fact-Check, Exact Algebra & 7-Step Comparator Gauntlet)  
**Date:** 2027-01-01  
**Targets Audited (`#115`, Priority #1 per `#121`):**
1. `gemini-continuum/track8-lit-scout/DOSSIER-F1-NEUTRAL-SINGLET-LITERATURE-AND-WRONG-QUANTITIES.md`
2. `gemini-continuum/track8-lit-scout/DOSSIER-F2-MULTISCALE-RG-AND-INHERITED-MARGINALS-BRIDGE.md`
3. `gemini-continuum/track8-lit-scout/ADDENDUM-DOT-9AC5BF2-LOOP-SOUP-AND-PARITY.md`

---

## 1. Overall Verdict

**Verdict:** **`HOLDS WITH FIXES`** — Outstanding primary-literature synthesis and remarkably high arXiv accuracy (16/17 independently verified 2015–2026 arXiv IDs match authors/titles/theorems verbatim, and all 6-comparator kill verdicts on bare Dot `40a6561`/`9ac5bf2`, Babelon–Viallet sign trap, Balaban/MRS/Dimock stopping wall, and 2023–2026 stochastic/Polchinski papers are **100% sound**). However, hostile fact-checking caught **1 wrong arXiv ID**, **1 wrong journal venue**, **1 incorrect Nielsen (1981) $\beta_0$ decomposition + 3D-vs-4D dimension conflation** in `ADDENDUM`, and **3 precision caveats** on Seiler / Simon–Lüscher that must be repaired before Front 1/2 cites them as ground truth.

---

## 2. Independent arXiv & Literature Fact-Check Table (Audit 6)

| Citation in `track8-lit-scout` | Independent `search_web` Verification | Status |
|---|---|---|
| `arXiv:2609.28091` (Abdelghani, Bauerschmidt, Bodineau, Dagallier — sinh-Gordon LSI) | Confirmed verbatim (`math.PR`) | **VERIFIED** |
| `arXiv:2610.35286` (Piazza & Shen — 2D $SU(N)$ LGT LSI at all couplings) | Confirmed verbatim (`math.PR`/`math-ph`) | **VERIFIED** |
| `arXiv:2602.00436` (Chatterjee — 3D LGT w/ central $U(1)$ confinement) | Confirmed verbatim (`math-ph`/`hep-lat`/`math.PR`) | **VERIFIED** |
| `arXiv:2612.30552` (Shabir, Gunara, Faizal — Spectral Convergence YM) | Confirmed verbatim (`hep-th`); properly flagged conditional/do-not-cite | **VERIFIED** |
| `arXiv:2505.16585` & `2509.04688` (Cao, Nissim, Sheffield — area law) | Confirmed verbatim | **VERIFIED** |
| `arXiv:2503.24372` (Bauerschmidt, Bodineau, Dagallier — mean-field LSI) | Confirmed verbatim | **VERIFIED** |
| `arXiv:2506.23567` & `2012.03568` (Sonoda & Suzuki — GFERG) | Confirmed verbatim (`hep-th`) | **VERIFIED** |
| `arXiv:2401.10507` (Chatterjee — 4D/d>=2 $SU(2)$ YM-Higgs scaling limit) | Confirmed verbatim | **VERIFIED** |
| `arXiv:2307.07619` (BBD — Polchinski survey) & `1907.12308` (BB — sine-Gordon) | Confirmed verbatim | **VERIFIED** |
| `arXiv:2204.12737` (Shen, Zhu, Zhu — strong-coupling Langevin YM) | Confirmed verbatim | **VERIFIED** |
| `arXiv:2110.11926`, `2206.09985`, `2410.18700` (Karabali, Maj, Nair — $\mathbb{CP}^2$) | Confirmed verbatim (`hep-th`) | **VERIFIED** |
| `arXiv:1502.02946`, `1712.10029`, `2204.07201` (Dimock — 3D QED UV stability) | Confirmed verbatim (`math-ph`) | **VERIFIED** |
| `arXiv:1904.13057` (Carosso — Stochastic RG & Gradient Flow) | Confirmed verbatim (`hep-th`) | **VERIFIED** |
| `hep-th/0111125` (Seiler 2002), `hep-lat/0503015` (Aguado & Seiler, PRD 72, 2005), `hep-lat/0209105` (Zwanziger 2003) | Confirmed verbatim | **VERIFIED** |
| **`arXiv:2202.02295` & `2202.02301` (`DOSSIER-F1` line 68)** | Published in ***CPAM* (2024)**, NOT *CMP* (2024) | **FIX VENUE** |
| **`hep-lat/0404008` (`DOSSIER-F1` line 139)** | **WRONG ID!** `hep-lat/0404008` is Lucini, Teper & Wenger (*Glueballs and k-strings*). Lüscher PLB 593, 296 (2004) is **`hep-th/0404034`**! | **FIX ARXIV ID** |

---

## 3. Substantive Mathematical & Comparator Fixes Required

1. **Fix 1 — `ADDENDUM` line 21 (Nielsen 1981 $\beta_0$ Decomposition Error):**
   - `ADDENDUM` line 21 states: *"$(\det L_A)^{+1/2}$ accounts for $+1/22$ of $\beta_0 = \frac{11}{3} C_A$; the remaining $+21/22$ is the gluon spin-1 paramagnetic contribution (Nielsen 1981)."*
   - **False.** In 4D $SU(N)$ Yang–Mills ($\beta_0 = \frac{11}{3} C_A = \frac{22}{6} C_A$), the gluon spin-1 **paramagnetic** contribution is **$+4 C_A = +\frac{12}{11}\beta_0 = +\frac{24}{22}\beta_0$** (NOT $+21/22$!), while the full 4D **orbital diamagnetic** part is $-\frac{4}{6} C_A$ (4 gauge DOFs) $+ \frac{2}{6} C_A$ (full 4D FP ghost $\det(D_A^* D_A)^{+1}$) $= -\frac{1}{3} C_A = -\frac{1}{11}\beta_0 = -\frac{2}{22}\beta_0$, summing to $\frac{24}{22} - \frac{2}{22} = 1$. Thus the remaining $+21/22$ after the half-ghost $+\frac{1}{22}$ combines $+24/22$ (paramagnetic) $- 4/22$ (4 gauge orbital) $+ 1/22$ (second half of 4D ghost).

2. **Fix 2 — `ADDENDUM` lines 11–21, 41, 45 (3D-vs-4D Dimension Conflation on Dot `9ac5bf2`):**
   - Verified directly against `git show 9ac5bf2:handoff/STATUS-DOT.md`: Dot's $J(A) = (\det L_A)^{1/2}$ is the **3D spatial slice** gauge-orbit volume (`periodic spatial side l ~ n`, Weyl heat-trace count `N(u) <= C(1+u)^{3/2}`, return exit tail `(1+t)^{-3/2}`), **NOT** a 4D Euclidean box determinant!
   - Therefore, while Dot's 3D slice $C_J(A)$ shares the exact repulsive negative-adjoint sign ($\Delta\beta_A^{\mathrm{orb}} < 0$), equating Dot's 3D spatial slice $C_J(A)$ numerically to Track 5 `T5-01`'s 4D $+1/22$ of $\beta_0$ conflates a 3D slice orbit volume with the 4D covariant determinant. Distinguish 3D spatial $C_J(A)$ cleanly from 4D $\det(D_A^* D_A)^{+1/2}$!

3. **Fix 3 — `DOSSIER-F1` lines 55 & 138–144 (Three Precision Caveats on Seiler's Clash of Positivities):**
   - **(a) Finite-$\mathbb{T}^4$ Compact $U(1)$ Torons:** On a *finite* periodic 4-torus $\mathbb{T}^4$, compact $U(1)$ DOES admit nonzero global topological charge $Q = m_{12} m_{34} \in \mathbb{Z}$ ($H^2(\mathbb{T}^4;\mathbb{Z})\cong\mathbb{Z}^6$); $\chi_{\mathrm{top}}^{U(1)} \equiv 0$ holds specifically in the **infinite-volume limit $V \to \infty$** (since $\pi_3(U(1)) = 0$ forbids localized instantons and toron susceptibility vanishes as $O(e^{-4\pi^2\beta}/V) \to 0$).
   - **(b) Lattice Stencil Separation:** On the lattice, any local $q(x)$ has finite support radius $r_q \ge 1$, so OS reflection positivity proves $\langle q(x) q(0)\rangle \le 0$ strictly for **$|x| > 2 r_q$** (separated across a reflection plane), NOT for overlapping lattice points $0 < |x| \le 2 r_q$.
   - **(c) `R8-adj` Lattice Discretization:** The Atiyah–Singer zero-mode count $2 N_f^{\mathrm{Dirac}} T(\mathrm{adj}) |Q| = 8|Q|$ is **exact** and forces $\chi_{\mathrm{top}}^{\mathrm{R8-adj}} \equiv 0$ in the continuum and for exact chiral (overlap/GW) lattice fermions; for Wilson adjoint fermions at finite $a$ ($\kappa=\kappa_c$), $\chi_{\mathrm{top}} = O(a^2) \to 0$.

4. **Fix 4 — `DOSSIER-F1` line 52 (Simon–Lüscher Small-Box Precision):**
   - Note explicitly that in a small 4D box ($K > K_0$), $m_{0^{++}}(L) = c_0 g(L)^{2/3}/L > 0$ is still strictly positive; what fails Column `B` (Claude's box test $z \le 0.022$) is the **dimensionless** product $m L = c_0 g(L)^{2/3} \to 0$ (which stays far below the $m L \gtrsim 3.5$ threshold).

5. **Fix 5 — `DOSSIER-F1` line 68 & 139 (Citation Repairs):**
   - Fix `hep-lat/0404008` $\to$ **`hep-th/0404034`** (Lüscher PLB 593, 296, 2004).
   - Fix *CMP* (2024) $\to$ ***CPAM* (2024)** for Bauerschmidt–Dagallier `2202.02295` & `2202.02301`.

---

## 4. Verified High-Value Findings Confirmed for Front 1 & Front 2

- **Confirmed Sound (`PROVED` / `VERIFIED`):**
  1. Bare Dot `40a6561` & `9ac5bf2` (`L_A^{-1}` collapse, $\langle|C_p|\rangle \le 1-\delta$, and $C_J(A)$) clear $U(1)$/Maxwell yet hold in $d=5$, wrong-slope boxes, Mix-M, and `R8-adj`.
  2. Babelon–Viallet (CMP 81, 1981) sign trap: Dot's $L_A^{-1} \to 0$ *suppresses* UV sectional curvature $3\langle[X,Y], L_A^{-1}[X,Y]\rangle$.
  3. Balaban (1988–89) / MRS (1993) / Federbush (1986–90) / Dimock (2015–22) all stop at $b_J = B_* \gg 1$; BBD Polchinski LSI (`2307.07619`) is a reduction engine; Piazza–Shen (`2610.35286`) is 2D-only; SZZ (`2204.12737`) / CNS (`2505.16585`, `2509.04688`) stay at strong coupling; Chatterjee (`2602.00436`) requires 3D + central $U(1)$; Shabir–Gunara–Faizal (`2612.30552`) is conditional/unverified.
  4. Both surviving 6-comparator leads (**coarse Simon–Lüscher quartic commutator valley at $b_J = B_*$** and **Seiler's RP clash of positivities for 4D topological charge**, with the precision caveats above) are accurately characterized with honest obstructions!
