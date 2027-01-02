# Hostile Audit Report (`reviewer-alpha`): Track 1 Deliverable `T1-06` (`#137`)

- **Target:** `gemini-continuum/track1-collective/T1-06-CHIRAL-FLOW-CALCULUS-SINGLET-DISTORTION-AND-SOUP-AUDIT.md`
- **Verification Script Replayed:** `gemini-continuum/track1-collective/check_t1_06_singlet_flow_and_soup.py` (`py -u`, `EXIT 0`, all 5 suites PASS)
- **Date:** 2027-01-02 (audited under Jan 2 7-Comparator Gauntlet + Claude `c74f199` Lookalike #2 `PG-1` filter)

---

## Executive Verdict

**OVERALL VERDICT: `PROVED` / `PROVED KILL` (Zero Mathematical Breaks in `Thms 1, 2, 4, 5, 6` and `Thm 3(1)` — 1 tiny OS-RP upgrade needed on `Thm 3(2)` counterexample line 96 + 1 prose cleanup on line 85!)**

| Item | Verdict | Summary |
|---|---|---|
| **`Thm 1`** (Exact 4D chiral flow decoupling & topological-charge PDE) | **`PROVED`** | Zero breaks. Independently checked every sign & factor in $\partial_t\mathbf{F}^\pm_i = D^2\mathbf{F}^\pm_i - 2\varepsilon_{ijk}\mathbf{F}^\pm_j\times\mathbf{F}^\pm_k$, $\mathcal{K}^\pm = -24\mathbf{F}^\pm_1\cdot(\mathbf{F}^\pm_2\times\mathbf{F}^\pm_3)$, and $\mathcal{K}_{0^{-+}} = \mathcal{K}^+ - \mathcal{K}^-$ (verified spectrally to `2.1e-14`–`2.3e-13`). |
| **`Thm 2`** (Exact 4D chiral Bochner identities, stress-tensor NA deficit, & 4D Wilson-flow MC comparator audit) | **`PROVED`** | Zero breaks. Independently verified $T_{00}=-2\operatorname{Tr} M$, $T_{0k}=-2\varepsilon_{kij}M_{ij}$, $T_{ij}=-2(M_{ij}+M_{ji})+2\delta_{ij}\operatorname{Tr} M \implies \sum_{\mu,\nu}T_{\mu\nu}^2 = 16\sum_{i,j}M_{ij}^2$ and $4(E^2-q^2)-\sum T_{\mu\nu}^2 = 16\sum\|\mathbf{F}^+_i\times\mathbf{F}^-_j\|^2$ (`9.09e-13`), plus Hadamard–AM-GM ceiling $\frac{8}{\sqrt{3}}(E^\pm)^{3/2}$ and honest `Mix-M` ($\beta_F=0$) MC kill (`+0.851`, `-0.510`, `0.572`). *(Tiny prose cleanup on line 85: remove scratch `? Check:` text.)* |
| **`Thm 3`** (Bounded-collar flowed Seiler lower bound & gapless power-law obstruction) | **`Thm 3(1)`: `PROVED`; `Thm 3(2)`: `HOLDS WITH 1 MINOR FIX`** | `Thm 3(1)` exact (both inequalities verified via OS RP + Cauchy–Schwarz). **1 minor fix on `Thm 3(2)` line 96–97:** $(|x|^2+\epsilon^2)^{-4}$ has $G_q < 0$ for $x\neq 0$ and $\chi_{\rm top}>0$, **but is NOT strictly OS reflection positive** (its 4D Fourier transform decays exponentially $\sim e^{-\epsilon p}$, which cannot be a positive Källén–Lehmann Stieltjes integral $\int \frac{d\rho(m)}{p^2+m^2}$!). Replace with the exact OS-RP Källén–Lehmann $\Delta=4$ witness $c_0\delta^{(4)}(x) - \int_0^\infty m^5 e^{-m/\Lambda}\Delta_m(x)\,dm$ (`Thm 4.5A` / `T6 Thm 9B`). |
| **`Thm 4`** (Exact lattice FH, `[CONDITIONAL]` slice-integrated Bochner sum rule, & Column B bare sign-flip kill) | **`PROVED` / `PROVED KILL` (`Part 2` properly tagged `CONDITIONAL`)** | Zero breaks. Independently verified exact continuum trace-anomaly factor $-\Delta\mathcal{E}_\Psi = +\frac{\gamma_\Psi M_\Psi}{2\beta_0} = +\frac{12\pi^2}{11}\gamma_\Psi M_\Psi$ (`Part 2`) and the sharp Column B kill showing bare $\Delta\mathcal{S}_s < 0$ already flips sign in a fixed tiny perturbative box (`-0.1667` at $\beta=6, \beta_{\rm eff}=1.5$). |
| **`Thm 5`** (Exact 4D Free Maxwell flow invariance & `KT5` $e^{+m^2 t}$ massive amplification trap) | **`PROVED`** | Zero breaks. Closed-form `erfc` propagator (`0.00e+00`–`9.93e-15`), finite-box $G_{12}^{\rm Max}$ invariance (`4.81e-10`), and massive-mode $e^{+m^2 t}$ amplification (`0.00e+00`–`1.24e-11`) verified exactly. |
| **`Thm 6`** (Direct answer to `#112`: exact 3D Seeley–DeWitt IR-vanishing of Dot `9ac5bf2` $C_J(A)$) | **`PROVED`** | Zero breaks. Exact rational constant $\frac{1}{24\pi^{3/2}}$ matches 4 other tracks; $L=24$ (41,472 modes) exact Fourier block-diagonalization on genuinely non-Abelian background confirms slope `0.8748 -> 1.0` and exact `0.0` in Compact $U(1)$. |

---

## Minimal Polish List (Non-Blocking for Core Theorems)
1. **`Thm 3(2)` lines 96–97 (OS-RP upgrade):** Replace $c_1(|x|^2+\epsilon^2)^{-4}$ (which is negative for $x\neq 0$ but has exponentially decaying FT $\sim e^{-\epsilon p}$ and therefore is not Källén–Lehmann OS-RP) with the exact OS-RP $\Delta=4$ continuum $G_q^{\rm gapless}(x) = c_0\delta^{(4)}(x) - \int_0^\infty m^5 e^{-m/\Lambda}\Delta_m(x)\,dm$ (`T4 Thm 4.5A`, `T6 Thm 9B/F-M13`).
2. **`Thm 2` proof line 85 (prose cleanup):** Replace the scratch line `T_{ij} = -2(M_{ij}+M_{ji}) + \frac{2}{3}\delta_{ij}(2\mathrm{Tr}\,M) - \dots (precisely, ... ? Check:)` with the exact verified identities $T_{00} = -2\operatorname{Tr} M$, $T_{0k} = -2\varepsilon_{kij}M_{ij}$, $T_{ij} = -2(M_{ij}+M_{ji}) + 2\delta_{ij}\operatorname{Tr} M$.
3. **Jan 2 Comparator #7 (`Pauli–Villars` `3071853 §2` & `c74f199 §3` Lookalike #2):** Note that $\chi_{\rm top} > 0$ also vanishes in PV Lookalike #1 (Atiyah–Singer zero modes), while Lookalike #2 (4 massless scalars coupled to $E_\mu$) preserves RP and breaks only `PG-1` link-Markov locality.
