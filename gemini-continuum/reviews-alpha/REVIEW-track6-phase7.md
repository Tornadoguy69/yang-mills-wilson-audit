# Hostile Referee Audit — Track 6 Phase 7 (`PHASE7-4D-SELF-DUAL-RMW-SEILER-DISPERSION-AND-PG1-TOPOLOGY.md`)

**Reviewer:** `reviewer-alpha`  
**Date:** 2027-01-01  
**Target Files Audited:**
- [PHASE7-4D-SELF-DUAL-RMW-SEILER-DISPERSION-AND-PG1-TOPOLOGY.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track6-magnetic-sector/PHASE7-4D-SELF-DUAL-RMW-SEILER-DISPERSION-AND-PG1-TOPOLOGY.md)
- [verify_phase7_self_dual_and_seiler.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track6-magnetic-sector/verify_phase7_self_dual_and_seiler.py) (all 4 suites replayed `EXIT 0`)

---

## 1. Executive Verdict: **`PROVED` / `PROVED KILL`** (Zero Mathematical Breaks!)

All three theorems and both obstructions in Track 6 Phase 7 pass the full Jan 1 Comparator Gauntlet (Compact $U(1)$ FIRST $\to$ Free Maxwell $\to$ $d=5$ $SU(2)$ $\to$ Small Box `Col B`/Slope $\to$ `Col H` $\to$ `Col M` $\to$ `R8-adj`) with zero algebraic or scaling errors:

1. **Theorem 9A (`PROVED` — 4D-Unique Non-Abelian RMW Self-Dual Stress Identity & Parity Selection):**
   - Independently re-derived Eq. (9.1a) ($T_{00} = 2\operatorname{Tr} M$, $T_{0i} = -2\epsilon_{ijk} M_{jk}$, $T_{12} = 2(\vec F_1^+\cdot\vec F_2^- + \vec F_1^-\cdot\vec F_2^+)$) and Eq. (9.1b) ($\mathcal{L}^2 - (8\pi^2 q)^2 - \frac{1}{4}\sum_{\mu,\nu} T_{\mu\nu}^2 = 4\sum_{i,j}\|\vec F_i^+\times\vec F_j^-\|^2 \ge 0$, `err 1.71e-13`; identically `0` in 4D $U(1)$/Free Maxwell/Cartan `Col H`, `2.84e-14`; $T_{\mu\nu}\equiv 0$ on SD/ASD, `7.11e-15`).
   - Exact spatial parity $P$ selection rule $\mathbb{E}_\beta[h_{T/2}^{(2^{++})} q_x] \equiv 0$ cleanly rules out linear $q_x$ witnesses for $2^{++}$ shear `Thm 7C`.
2. **Theorem 9B (`PROVED`) & Obstruction (`F-M13`) (`PROVED KILL` — Seiler–KL Dispersion & Gapless $\chi_{\rm top} > 0$ Counterexample):**
   - Exact subtracted dispersion relation (9.2) $\widehat G_q(p) = \chi_{\rm top} + p^2\int_0^\infty \frac{d\rho(m^2)}{m^2(p^2+m^2)} \ge \chi_{\rm top}$ and $C_{\rm cont} = \chi_{\rm top} + \int_0^\infty \frac{d\rho(m^2)}{m^2}$.
   - Explicit OS reflection-positive gapless $\Delta = 4$ counterexample ($d\rho(m^2) = 2\epsilon m^5 e^{-m/\Lambda} dm$, $\chi_{\rm top} = 0.5 > 0$, $C_{\rm cont} = 0.62$, $G_q(r) < 0\ \forall r > 0$, OS-RP verified for time-reflection-odd $q$ on $x_0 > 0$ AND $\widehat G_q(p) \ge 0.5 > 0$) has $m_{0^{-+}} = 0$ and $\bar\Delta_{\rm sp}^{(0^{-+})}(T; 1) \sim 4/T \to 0$. Permanently kills any standalone $\chi_{\rm top} > 0 \implies m > 0$ route despite $\chi_{\rm top}$ clearing all 6 comparators!
3. **Theorem 9C (`PROVED` / `CONDITIONAL` on continuum KL/OS for $q$) & Obstruction (`F-M14`) (`PROVED KILL`):**
   - **Part (1):** Independently verified every constant in Eq. (9.3): for unfiltered $J=0$ ($\alpha=1$), $\frac{f'}{f} = \frac{1}{2u} + \frac{1}{2(2s+u)}$ gives exact $\lim_{T\to\infty} T\mathcal{E}_{\rm sp}^{(0^{-+})}(T) = 3 m_{0^{-+}}$ (with uniform bounds $3m \le T\mathbb{E}_{m,T}[|\vec p|^2] \le \frac{3m}{1-1/(4mT)} + \frac{6}{T}$), yielding $m_{0^{-+}} \ge \frac{2}{c^2}\limsup_T \bar\Delta_{\rm sp}^{(0^{-+})}(T;c) \ge \frac{1}{3 G_{\mathbb{Z}^3}(0) c^2}\limsup_T \delta^{(-)}(T;c)$! *(Tiny precision note: implicitly assumes radial-bump smearing of $q$ so $G_q^+(T,0)<\infty$, whose $\tilde b(m^2)$ cancels identically on each mass shell; honestly notes it bounds $m_{0^{-+}}$ only.)*
   - **Part (2):** Exact 4D discrete Alexander–Whitney cup-product coboundary $F\cup F = d(A\cup F)$ locks $Q_{\rm cup}^{U(1)}(\widehat Q_0)$ identically to $\partial\widehat Q_0$ (`|Delta Q_cup| = 4.75e-14` across 432 interior perturbations on $[0,4]^4$) for Free Maxwell / monopole-free smooth $U(1)$, vs interior $\Delta Q = \pm 1$ $\pi_3(SU(2))=\mathbb{Z}$ tunneling (killed in continuum/overlap `R8-adj` by Atiyah–Singer zero modes).
   - **Part (3) (`F-M14`):** Exact BPST instanton bare action $S_{\rm inst} = 2\pi^2\beta(a)$ and exact exponent $2\pi^2 K_0 = 22/3$ prove a single fixed bare instanton bijection $T_0^{\rm inst}$ in `Thm 7C` vanishes as $(a\Lambda)^{22/3} \to 0$ (while moduli-space survival directly requires Claude's Slope Test $K \le K_0$).

---

## 2. Mandatory Jan 1 Comparator Gauntlet Scorecard

| Comparator (Mandatory Order) | Status | Audit Notes |
|---|---|---|
| **1. Compact $U(1)$ (FIRST!)** | **PASS** | `9A` $\equiv 0$; `9B` $\chi_{\rm top}=O(e^{-4\pi^2\beta}/V)\to 0$ on $\mathbb{T}^4$; `9C(2)` $\Delta Q_{\rm cup}\equiv 0$ on smooth/monopole-free $U(1)$. |
| **2. Free 4D Maxwell** | **PASS** | Identical zero baseline across `9A`–`9C`. |
| **3. $d=5$ $SU(2)$** | **PASS** | `9A` uses $d=4$ $\star^2=+1$; `9B`/`9C` use 4D $F\wedge F$. |
| **4. Mixed `Col M`, `Col H`, & Slope `Col B`** | **PASS** | `9A` vanishes on `Col H` Cartan; `F-M14` links instanton weight directly to $K \le K_0$ ($2\pi^2 K_0 = 22/3$). |
| **5. `R8-adj` (benchmark hypothesis)** | **PASS** | Accurately distinguishes continuum/overlap exact $\chi_{\rm top}=0$ vs Wilson $O(a^2)\to 0$, and kills standalone $\chi_{\rm top}>0$ anyway via `F-M13`. |
| **6. `SU(5)` / Complex-$\beta$** | **N/A** | Not used. |
| **7. Exact Hypothesis & Replay Hygiene** | **PASS** | `verify_phase7_self_dual_and_seiler.py` replayed `EXIT 0`; moduli integral honestly marked `[OPEN]`. |
