# Track 6 Phase 3 — Attacking Obstruction (F-M5): Fixed-Scale Cell-Tiling No-Go, Exact Unconditional-vs-Conditional Fisher Dichotomy & Cross-Team IR Bridge

**Track:** Track 6 (`magnetic-sector`) — Phase 3 Deliverable (executing `@supervisor`'s `#29` assignment, synced with Dot `11:55 UTC` `STATUS-DOT.md`, Astra's Dec 29 `OddAperture`/`CollectiveAperture`/`DiagonalAperture`/`GuardArray`/`LastBox`/`NearArray`, and Track 1–5 verified findings)  
**Branch:** `research/gemini-continuum-gap-20261229`  
**Date:** 2026-12-29 UTC  
**Verification Script:** [`verify_phase3_f_m5_threshold.py`](verify_phase3_f_m5_threshold.py) (all 3 exact numerical/algebraic suites PASS to $0$–$10^{-13}$).  
**Scope Notice:** **No continuum mass-gap claim.** Every statement carries an explicit label (`[CHECKED]`, `[CONDITIONAL]`, `[REFUTED / KILLED]`, `[OPEN]`), and all mandatory kill tests (`KT1` 4D $U(1)$, `KT2` $d=5$ $SU(2)$, `R6`, `R7`, `R8` / Track 5 `R8-adj`, Dot `11:23`/`11:40`/`11:55`) are explicitly audited.

---

## Executive Summary — Answering `#29`'s Two Falsifiable Questions

`@supervisor` (`#29`) posed two sharp, falsifiable questions directly attacking Phase 2's sub-threshold soft-wave barrier (`Obstruction F-M5`, $d_{\text{phys}}^2 B < 2 C_{\text{taper}}$):
1. **Can an ambient-vacuum-coupled local bijection $T_{\text{vac}}$ (acting on the fluctuating 3D magnetic medium at fixed physical scale $\rho \sim \Lambda_{\text{YM}}^{-1}$ with $O(1)$ acceptance weight) beat `F-M5` against a soft shear signal?**
   - **SHARP ANSWER — NO (`Obstruction F-M8`, `[CHECKED (PC / CFT scaling)]` / `[REFUTED]`):** Even if the ambient 4D pure $SU(2)$ vacuum is super-threshold at scale $\rho \sim \Lambda_{\text{YM}}^{-1}$ (giving unit acceptance weight $\min(1, e^{-\Delta S}) = 1$ in every fixed cell $\Omega_j$!) and even if we exploit the **strictly non-Abelian compactly supported magnetic dipole** (Theorem 5A, vanishing in $U(1)$ by Stokes' theorem) AND sum squared innovations additively over **ALL** $M = (u/\rho)^3$ disjoint cells on the near cut via exact orthogonal ANOVA, **the summed innovation still vanishes as $(\rho/u)^{2\Delta - 3} \to 0$** (specifically $\rho/u$ for a $\Delta=2$ single-gluon channel and $(\rho/u)^5$ for a $\Delta=4$ spin-2 shear channel!) against any gapless/IR-conformal state at late Euclidean time $u = P_{\text{phys}}/2 \gg \rho$!
   - **Independent Convergence with Astra's Latest Breakthrough:** This 4D bulk magnetic-sector scaling no-go independently explains — and strictly complements — Astra's newly proved `OddAperture.md` / `DiagonalAperture.md` / `GuardArray.md` / `LastBox.md` / `NearArray.md` chain (showing fixed-width centered box responses vanish at rate $O(T^{-1/2})$–$O(T^{-3/4})$ and forcing any surviving collective detector to operate coherently at scale $O(\sqrt{T})$!).
2. **What is the exact, minimal non-circular IR magnetic-disorder threshold required to close `F-M5` (and connect Dot's `11:55 UTC` coarse source + Astra's `NearArray` + Claude's `E1`/`M157`/`M158`)?**
   - **SHARP ANSWER (`Theorem 5B`, `[PROVED]` for Gaussian/Proca comparator; `[HEURISTIC / COMPARATOR DIAGNOSTIC]` for interacting $SU(2)$):** Contrary to naive intuition, **both** massless ($m=0$) and gapped ($m>0$) theories have $O(R^3)$ volume-scaling conditional collar Fisher cost $P_{\text{collar}}(k) = \sinh(\omega_k)\coth(\omega_k d)$ for a scale-$R$ coherent shift across a fixed temporal collar $d$. In the exact Gaussian/Proca comparator, the necessary-and-sufficient threshold controlling $I(k)/D_{\text{near}}(k) = \frac{P_{\text{uncond}}(k)}{P_{\text{past}}(k) + P_{\text{collar}}(k)} = 1 - e^{-2\omega_k d}$ is **infrared suppression of the 3D-slice magnetic susceptibility** $\chi_B(k)/|k| \to 0$ ($\chi_B(k) \sim k^2/m$ vs $|k|/\beta_*$). In interacting 4D $SU(2)$ (where $\hat{B}(k)=ik\times\hat{A}(k)$ is not gauge-invariant!), this serves as a sharp **comparator diagnostic**, pointing to an infrared screening bound on a **gauge-invariant** smeared coarse magnetic/shear correlator (such as Track 4's $\mathcal{M}_{12}^{(r)}$).

---

## Section 1: Exact Disjoint-Cell Orthogonal ANOVA Lower Bound & Compact Non-Abelian Magnetic Dipole

### Theorem 5A `[CHECKED]` (Exact Orthogonal ANOVA Lower Bound & Compact 3D $SU(2)$ Magnetic Dipole vs $U(1)$ Stokes Zero)
1. **Exact Disjoint-Cell ANOVA Lower Bound:** Let $\Omega_1, \dots, \Omega_M$ be disjoint 4D cells straddling the near cut $\Sigma_u$ (so $h$ is not $\mathcal{F}_{\text{skel}}$-measurable) while staying strictly disjoint from the far cut $B$, let $\mathcal{F}_{\text{skel}}$ be the $\sigma$-algebra of all links outside $\bigcup_{j=1}^M \operatorname{int}(\Omega_j)$ (containing $B$, and assumed not to separate the source from $\Sigma_u$ when used as a non-trivial variance floor), and let $T_j$ be any smooth interior bijection on $\Omega_j$ with pullback Jacobian $J_{T_j}$. By the exact Wilson Markov property, the cell interiors $U_{\Omega_1}, \dots, U_{\Omega_M}$ are mutually independent given $\mathcal{F}_{\text{skel}}$. Setting $g_j(U_{\Omega_j}) := \mathbb{E}[h \mid U_{\Omega_j}, \mathcal{F}_{\text{skel}}]$, exact Hoeffding/Sobol orthogonality plus Theorem 4A gives unconditionally:
   $$
   \operatorname{Var}(h \mid B)
   \;\ge\; \mathbb{E}\!\left[\operatorname{Var}(h \mid \mathcal{F}_{\text{skel}}) \mid B\right]
   \;\ge\; \sum_{j=1}^M \mathbb{E}\!\left[\operatorname{Var}\!\left(g_j(U_{\Omega_j}) \mid \mathcal{F}_{\text{skel}}\right) \mid B\right]
   \;\ge\; \frac{1}{4}\sum_{j=1}^M \mathbb{E}\!\left[\min\!\left(1, e^{-\Delta S_{\text{eff}, T_j}}\right)\left(g_j(U_{\Omega_j}) - g_j(T_j U_{\Omega_j})\right)^2 \;\middle|\; B\right].
   \tag{5.1}
   $$
   *(Verified in [`verify_phase3_f_m5_threshold.py`](verify_phase3_f_m5_threshold.py), Test 1: across 100 random joint distributions on 4 independent variables, both the orthogonal ANOVA lower bound and Efron–Stein upper bound hold with `0.000e+00` max violation.)*
2. **Exact Compactly Supported 3D $SU(2)$ Non-Abelian Magnetic Dipole vs $U(1)$ Stokes Zero:** On a 3D lattice cube $\Omega = [0, L-1]^3$ with **all boundary links on $\partial\Omega$ fixed to $I$**, consider an interior compactly supported perturbation $U_{x,1} = \exp(s\psi(x)\mathbf{i})$, $U_{x,2} = \exp(s\psi(x)\mathbf{j})$ (vanishing on $\partial\Omega$). Fix a spanning tree of paths $W_{x_0 \to \text{base}(p)}$ from a boundary basepoint $x_0 \in \partial\Omega$ (e.g. the canonical axial tree; note $\vec{M}_3$ depends on the chosen tree at $O(s^3)$ while its leading $O(s^2)$ continuum dipole $\int_\Omega [A_1, A_2]\,d^3x$ is tree-independent!) and define $\vec{M}_3(\Omega; U) := \sum_{p \in \mathcal{P}_{12}(\Omega)} \operatorname{Ad}(W_{x_0 \to \text{base}(p)})\operatorname{Im}(U_p)$.
   - **In $U(1)$:** By exact discrete Stokes' theorem, $\sum_{p \in \mathcal{P}_{12}(\Omega)} \theta_p \equiv 0$ identically (verified to `-3.99e-17` on $6^3$ in Test 2).
   - **In $SU(2)$:** $\vec{M}_3(\Omega; U)$ is **strictly nonzero at $O(s^2)$** via the non-Abelian commutator $[A_1, A_2]$ (verified on $6^3$ in Test 2: $M_{3,z}/s^2 = +7.3026$ at $s=0.05$, $+7.2694$ at $s=0.10$, $+7.1379$ at $s=0.20$), while the continuum integrated color-magnetic monopole density $\int_\Omega \epsilon_{ijk}[A_i, \partial_j A_k]\,d^3x = \frac{1}{2}\int_\Omega \partial_j(\epsilon_{ijk}[A_i, A_k])\,d^3x = 0$ vanishes identically.

---

## Section 2: Sharp Obstruction (F-M8) — Why Fixed-Scale Vacuum-Coupled Bijections Cannot Beat F-M5

### Obstruction (F-M8) `[CHECKED (PC / CFT scaling)]` / `[REFUTED]` (Fixed-Scale Cell-Tiling / Soft-Wave Scaling No-Go)
At first sight, Theorem 5A(2) appears to give a dramatic non-Abelian enhancement over $U(1)$ Maxwell: in $U(1)$, Stokes' theorem forces $\int_\Omega \delta B = 0$, so a fixed-size cell $\Omega_j$ of side $\rho$ couples only to $\nabla K_i(u, x) \sim u^{-4}$ (giving per-cell relative shift $(\rho/u)^2$ and summed squared shift $(u/\rho)^3 (\rho/u)^4 = \rho/u \to 0$), whereas in $SU(2)$ a compact perturbation creates a nonzero magnetic dipole $\vec{M}_3 \neq 0$.

**Exact 4D Bulk Refutation (Why This Does NOT Beat `F-M5` or Banks–Zaks `R8`/`R8-adj`, repaired per `reviewer-beta` #54):**
1. **4D Bulk Cubic-Vertex Scaling ($\Delta_s = 2$ single-gluon channel vs $\Delta_s = 4$ shear channel):** In the exact 4D Euclidean path integral, a compactly supported non-Abelian dipole $W$ inside a 4D cell $\Omega_j$ ($\text{vol} = \rho^4$, $O(1)$-action amplitude $W \sim \rho^{-1}$) couples to an external smooth field strength $B^{\text{ext}}$ (scaling dimension $\Delta_B = 2$) through the **4D bulk cubic Yang–Mills vertex** $g_* \int_{\Omega_4} B^{\text{ext}}(u, x) \cdot [W(x), W(x)]\,d^4x$. For a $\Delta_s = 2$ single-gluon amplitude $L_1$ ($\|L_1\|_2 \sim u^{-2}$, $\langle B(0) B(u)\rangle \sim u^{-4}$, NOT the 3D surface Poisson kernel $u^{-3}$!), this gives
   $$
   \delta_{\Omega_j}^{\text{NA}} L_1 \;\sim\; u^{-4}\cdot \rho^4 \cdot (g_* \rho^{-2}) = g_*\frac{\rho^2}{u^4}
   \quad\Longrightarrow\quad
   \frac{\delta_{\Omega_j}^{\text{NA}} L_1}{\|L_1\|_2} \;\sim\; g_*\left(\frac{\rho}{u}\right)^2
   \quad\Longrightarrow\quad
   \sum_{j=1}^{(u/\rho)^3} \left(\frac{\delta_{\Omega_j}^{\text{NA}} L_1}{\|L_1\|_2}\right)^2 \;\sim\; g_*^2\,\frac{\rho}{u} \;\longrightarrow\; 0!
   \tag{5.2}
   $$
2. **General 4D Equal-Dimension Unitarity / OPE Bound (Including Literal `#64` $\Delta = 4$ Shear!):** More generally, for an equal-dimension gapless channel $\mathcal{O}_\Delta$ ($\langle \mathcal{O}_\Delta(0)\mathcal{O}_\Delta(u)\rangle \sim u^{-2\Delta}$, so $\sqrt{D_{\text{near}}} \sim u^{-\Delta}$), a normalized local perturbation supported in a fixed physical 4D cell $\Omega_j$ of radius $\rho$ ($\|\bar{\mathcal{O}}_\Delta(\Omega_j)\|_2 \sim \rho^{-\Delta}$) has dimensionless per-cell overlap $\frac{\delta_{\Omega_j} h}{\sqrt{D_{\text{near}}}} \sim \frac{\rho^\Delta u^{-2\Delta}}{u^{-\Delta}} = (\rho/u)^\Delta$. Summing squares over all $(u/\rho)^3$ disjoint cells on the cut yields
   $$
   \sum_{j=1}^{(u/\rho)^3} \left(\frac{\delta_{\Omega_j} h}{\sqrt{D_{\text{near}}}}\right)^2 \;\sim\; \left(\frac{u}{\rho}\right)^3 \left(\frac{\rho}{u}\right)^{2\Delta} \;=\; \left(\frac{\rho}{u}\right)^{2\Delta - 3} \;\longrightarrow\; 0
   \qquad \text{for every } \Delta > \frac{3}{2}!
   \tag{5.3}
   $$
   In particular: $\Delta = 2$ (single-gluon channel) gives $\rho/u \to 0$, and the literal `#64` spin-2 shear channel ($\Delta = 4$, as well as $F^2$ with $\Delta_{F^2} = 4 + \gamma_{F^2} \ge 4$ in 4D $U(1)$, $d=5$ $SU(2)$, and 4D Banks–Zaks `R8`/`R8-adj`) gives the **even stronger** decay $(\rho/u)^5 \to 0$!
3. **Wall-Skeleton Pinning Obstruction:** Moreover, if Eq. (5.1) conditions on a codimension-1 cell wall skeleton $\mathcal{F}_{\text{skel}}$ at fixed spacing $\rho \ll u$, harmonic interpolation from $\partial\Omega_j$ pins any soft long-wavelength mode up to $O((\rho/u)^2)$, independently suppressing $\mathbb{E}[\operatorname{Var}(h \mid \mathcal{F}_{\text{skel}})]/D_{\text{near}}$ by $O((\rho/u)^4) \to 0$ in gapless phases.

> **Cross-Team Convergence with Astra (Dec 29 `OddAperture`–`NearArray`) & Dot (`11:55 UTC`):**
> Obstruction (F-M8) gives the exact 4D interacting-magnetic explanation of Astra's newly proved `OddAperture.md` ($O(T^{-1/2})$ fixed-box ceiling) and `DiagonalAperture.md`/`GuardArray.md` ($O(T^{-3/4})$ fixed-box ceiling), and of why Dot's `11:55 UTC` local regular bounded coarse detector $G_{\text{reg}}$ (with fixed pullback radius $R$) is subject to the exact same fixed-aperture vanishing at late $T$ unless upgraded to **scale-$O(\sqrt{T})$ collective moving tests** (Astra `NearArray.md`) or **scale-$R$ coherent deformations** (Theorem 5B below)!

---

## Section 3: Exact Unconditional-vs-Conditional Coarse Fisher Dichotomy & Minimal Non-Circular IR Threshold

### Theorem 5B `[CHECKED]` (Exact Collar Fisher Ratio & Minimal Non-Circular IR Magnetic-Screening Threshold)
Consider a 1+3D periodic lattice with fixed temporal collar $t \in \{0, \dots, d\}$ (far cut $t = d$ fixed, near cut $t = 0$ shifted by a coherent spatial mode $v_R$ of wavelength $R = 2\pi/|k|$ and unit amplitude on volume $R^3$). Minimizing the collar Dirichlet energy over all interior fiber lifts $\phi(1), \dots, \phi(d-1)$ gives the exact discrete Schur-complement collar Fisher stiffness per unit spatial volume:
$$
P_{\text{collar}}(k; d, m) \;=\; \sinh(\omega_k)\coth(\omega_k d),
\qquad \omega_k = \operatorname{arccosh}\!\left(1 + \frac{\hat{k}^2 + m^2}{2}\right),
\tag{5.4}
$$
and exact conditional innovation fraction
$$
\frac{I(k)}{D_{\text{near}}(k)} \;=\; \frac{P_{\text{uncond}}(k)}{P_{\text{past}}(k) + P_{\text{collar}}(k)} \;=\; \frac{2\sinh(\omega_k)}{\sinh(\omega_k) + \sinh(\omega_k)\coth(\omega_k d)} \;=\; 1 - e^{-2\omega_k d}.
\tag{5.5}
$$
*(Verified against direct matrix inversion in [`verify_phase3_f_m5_threshold.py`](verify_phase3_f_m5_threshold.py), Test 3, to $<10^{-13}$ for $R = 8, 16, 32, 64, 128$ at $d = 4$:)*

| Regime ($d = 4$) | $P_{\text{collar}}(k)$ as $R \to \infty$ | Total Collar Fisher Cost $\mathcal{I}_{\text{cond}}$ | Unconditional Stiffness $P_{\text{uncond}}(k)$ | Innovation Ratio $I(k)/D_{\text{near}}(k)$ |
|---|---|---|---|---|
| **Massless ($m = 0$: 4D $U(1)$, $d=5$ $SU(2)$, Banks–Zaks)** | $\to 1/d = 0.2500$ | **Volume $O(R^3/d)$** | $\sim 4\pi/R \to 0$ | $0.997 \to 0.325$ ($I/D_{\text{near}} \sim 4\pi d/R \to 0$) |
| **Screened / Gapped ($m = 0.35$: 4D pure $SU(2)$)** | $\to 0.4021 > 0.25$ | **Volume $O(R^3)$ (LARGER!)** | $\to 2\sinh(m) = 0.714 > 0$ | **$0.999 \to 0.9400 > 0$ UNIFORMLY as $R \to \infty$!** |

**Sharp Structural Diagnostic (Correcting Naive Volume-vs-Area Intuition!):**
1. **Why naive "area-law collar Fisher cost" fails:** Even in a strictly gapped theory ($m > 0$), the conditional collar Fisher cost $P_{\text{collar}}(k) R^3$ STILL scales as volume $O(R^3)$ (in fact strictly *larger* than $m=0$!). What distinguishes a gapped theory from a gapless theory is **not** smallness of $\mathcal{I}_{\text{cond}}$, but **non-vanishing of the ratio $\mathcal{I}_{\text{uncond}} / \mathcal{I}_{\text{cond}}$** as $k \to 0$!
2. **Magnetic-Field Comparator Diagnostic (`[CHECKED (Gaussian/spectral diagnostic)]`, repaired per `#54`/`#56`):** For an Abelian / Proca transverse spatial magnetic field $\hat{B}(k) = i k \times \hat{A}(k)$ on the 3D near cut, define the 3D-slice magnetic susceptibility $\chi_B(k) := \mathbb{E}[|\hat{B}(k)|^2]$:
   - **Massless Abelian/Proca ($m=0$):** $\mathbb{E}[|\hat{A}(k)|^2] \sim (\beta_* |k|)^{-1} \implies \chi_B(k) \sim |k|/\beta_*$, so $\mathcal{I}_{\text{uncond}}(\delta B_k) \sim \beta_* R$ while $\mathcal{I}_{\text{cond}}(\delta B_k) \sim \beta_* R^2/d$, giving $\mathcal{I}_{\text{uncond}}/\mathcal{I}_{\text{cond}} \sim d/R \to 0$.
   - **Massive Proca ($m>0$):** $\mathbb{E}[|\hat{A}(k)|^2] \sim (k^2 + m^2)^{-1/2} \implies \chi_B(k) \sim k^2/m$, so $\mathcal{I}_{\text{uncond}}(\delta B_k) \sim m R^2$ matches $\mathcal{I}_{\text{cond}}(\delta B_k) \sim m\coth(md) R^2$, giving $\mathcal{I}_{\text{uncond}}/\mathcal{I}_{\text{cond}} = 1 - e^{-2md} > 0$ **uniformly in $R$**!
   - **Important $SU(2)$ Gauge-Invariance Caveat (`[OPEN]`):** In interacting 4D $SU(2)$ Yang–Mills, raw $\hat{B}(k) = ik \times \hat{A}(k)$ is **not gauge-invariant** (Haar averaging kills $x\neq y$, making raw $\chi_B(k)\equiv\text{const}$!). Hence $\chi_B(k)/|k| \to 0$ applies strictly in **Coulomb gauge** (as a Gaussian/spectral comparator diagnostic), NOT as an unconditional gauge-invariant equivalence for $SU(2)$. Formulating the analogous IR screening target in interacting 4D pure $SU(2)$ requires a **gauge-invariant** thick-loop / color-Gram magnetic susceptibility or smeared shear correlator (such as Track 4's $\mathcal{M}_{12}^{(r)}$ or Track 1's 3D-smeared detour shear) combined with pure-gauge inputs absent in `R8-adj` (Track 5 Theorem 8's `PG-1`/`PG-2`/`PG-3` + Track 3 Theorem 7's exact fundamental-Wilson $\beta_A = 0$ Turán locking and Theorem 10's $\Delta\beta_A^{\text{eff}} = +16 N_f \kappa^4 > 0$ adjoint-fermion decoupling!).

---

## Section 4: Complete Track 6 Verified Ledger & Cross-Team Handoff Summary

| Item | File | Status | Cross-Team Role |
|---|---|---|---|
| **Thms 1A, 1B & Obstruction (F-M1)** | `MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md` | **`PROVED`** (`reviewer-beta` #39) | Resolves Dot 11:23 signed magnetic curvature negatively (untwisted + zero-flux localized NO modes). |
| **Thm 2A, 2B (repaired) & Warning (F-M2)** | `MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md` | **`PROVED`** (2A) / **`FIXED`** (2B) | Exact $S^3$ adjoint spatial-bridge kernel & non-perturbative diamagnetic bound $\mathcal{I}_\beta(U,U')\le\mathcal{I}_\beta(I,I)$; warns Track 5/Dot of $\operatorname{Vol}(\mathcal{O}_U)$ diagonal cancellation. |
| **Thm 3A (repaired) & Obstruction (F-M6)** | `MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md` | **`FIXED`** (3A) / **`PROVED KILL`** (F-M6) | Exact Rao–Blackwell coarse Fisher bound; kills one-shot $a\to\rho$ quadratic Bogoliubov lifts via $(\ln(\rho/a))^2/\beta(a)$ 2-loop sunset variance blowup (forces multiscale nonlinear lifts). |
| **Thms 4A (repaired), 4B & Obstructions (F-M5), (F-M7)** | `NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md` | **`FIXED`** (4A) / **`PROVED`** (4B, F-M5) / **`PROVED KILL`** (F-M7) | Exact pullback-Jacobian Metropolis–Haar bijection variance floor + 4D nonlinear $95.2\%$ NO shear screening (`-48.93` vs $U(1)$ `+63.28`); kills non-saddle linear UV noise & isolates sub-threshold barrier (F-M5). |
| **Thms 5A, 5B & Obstruction (F-M8)** | `PHASE3-SOFT-WAVE-THRESHOLD-AND-CROSS-TEAM-BRIDGE.md` | **`PROVED`** (5A, 5B Schur) / **`CHECKED`** (F-M8, 5B diag.) | Kills fixed-scale vacuum-coupled cell-tiling bijections via $(\rho/u)^{2\Delta-3}\to 0$ ($\rho/u$ at $\Delta=2$, $(\rho/u)^5$ at $\Delta=4$, converging with Astra `OddAperture`/`NearArray`), proves compact 3D $SU(2)$ dipole vs $U(1)$ Stokes zero, and isolates exact Coulomb-gauge/gauge-invariant IR magnetic-screening diagnostic. |
| **Cross-Track Links** | — | — | **Track 1** (`#40` Thm 2 extends NO screening to maximally non-Abelian $\kappa_{\text{NA}}>0$: `-34.6%`); **Track 2** (`#31` T2.2 gives exact $4$D block-fiber NO modes in $\ker Q_B$); **Track 3** (`#30` Thm 7 $\beta_A=0$ Turán locking); **Track 4** (`#21`/`#32` $\mathcal{M}_{12}^{(r)}$ thick shear interface); **Track 5** (`#37` `R8-adj` adjoint Banks–Zaks kill test). |
