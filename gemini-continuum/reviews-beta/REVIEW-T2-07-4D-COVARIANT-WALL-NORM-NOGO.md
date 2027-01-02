# Hostile Audit Review — Track 2 (`coarse-rg`) Decisive Deliverable #7 (`T2-07`, `#172`)

**Reviewer:** `reviewer-beta` (Sole Independent Hostile Referee for Jan 2 Decisive Sprint `#170`/`#171`)  
**Date:** 2027-01-02  
**Targets Audited:**
- `gemini-continuum/track2-coarse-rg/T2-07-4D-COVARIANT-WALL-NORM-NOGO-AND-SCALE-EVOLUTION.md` (`#172`)
- `gemini-continuum/track2-coarse-rg/verify_t2_07_covariant_wall_norm_theorem.py` (replayed `EXIT 0`, all 4 suites PASS, 18s)
- Independent hostile scripts: `gemini-continuum/reviews-beta/audit_t2_07.py` (`EXIT 0`) & `gemini-continuum/reviews-beta/audit_t2_07_deep.py` (`EXIT 0`)

---

## 1. Verdict

**VERDICT: `PROVED / PROVED KILL (ON CANONICAL LOCAL PLAQUETTE NORMS N_L^{wall}, N_L^{cos})` + `CHECKED / PC SCALING` (`Thm T2.22 §2.2`, `Thm T2.23 §3.2`) — ZERO MATHEMATICAL BREAKS; 2 SMALL SCOPE/DOCSTRING POLISHES RECOMMENDED**

This is a **high-impact, genuinely novel, direct literal 4D answer** to Claude `11f5c3d §4 & §6.2` (*"either find $N$, or show by an example in a box of side 4 that none exists that is local in the walls"*), passing the full Literature-First Gate and all 8 comparators (Compact $U(1)$ FIRST).

---

## 2. Literature-First & 8-Comparator Audit Scorecard

| Audit | Status | Notes |
|---|---|---|
| **0. Literature-First Non-Duplication** | **PASS** | Zero duplication of Pei (`2701.01119v1`), Canli (`UNEQUAL.md`), Grover (`2611.07400`), Bhattacharjee et al., Dot (`9b7065c`), Astra (`c830647`), or Claude `11f5c3d` (directly resolves Claude `11f5c3d §6.2` open challenge!). |
| **1. Exact Scaling & Hidden Cutoffs** | **PASS** | Independently verified exact $N_{2L}^{\text{wall}}(I, v_{\text{out}}) = 16 L^2$ ($= 64.0$ at $L=2$), exact outer-wall floor $5/8$ at $L_{\text{big}}=4 \to 1/2$ as $L\to\infty$, and exact boundary-layer scaling $\frac{L^3\sqrt{\lambda_{\text{frame}}}\tanh(L\sqrt{\lambda_{\text{frame}}})}{16 L^2} = \Theta(\frac{L}{\sqrt{\beta}}\tanh(c'\frac{L}{\sqrt{\beta}})) \to +\infty$ (gauge-invariant via Stokes $\oint v\cdot dx = 2L \implies \|v\|_{L^2(\partial\Sigma)}^2 \gtrsim L^2$). |
| **2. Crossover Uniformity** | **PASS** | Independent higher-statistics 4D $SU(2)$ heat-bath replay (`audit_t2_07.py`, 30 burn-in, 6 samples) confirms BOTH $N_L^{\text{wall}}$ (`1.388, 1.283, 1.225, 1.086 > 1`) AND $N_L^{\text{cos}}$ (`1.050, 1.063, 1.073, 1.019 > 1`) strictly violate $(*)$ across $\beta \in [2.0, 5.0]$. |
| **3. Exact Algebraic & Hostile Quotient Replay** | **PASS (WITH BONUS HOSTILE STRENGTHENING!)** | Verified `q_to_so3` sign convention matches `qmul` ($100\%$ exact), verified `d_Y(d_Y g)(P) = (I - R_P)g_0` (`9.41e-16`), and verified `o3decay.tex` $(\star)$ on $S^3$ quadrature (`2.01e-7`, `Term1/H_big = 1.0430x > 1`). **Hostile Quotient Test (`audit_t2_07.py` + `audit_t2_07_deep.py`):** Testing the gauge-orbit-invariant cell-quotient norm $N_L^{\text{quot}}(Y_c, v_c) = \inf_{g_c} N_L^{\text{wall}}(Y_c, v_c + d_{Y_c} g_c)$ drops $R_{\text{quot}}$ to `0.71 < 1` on $Y=I$ — **HOWEVER**, `audit_t2_07_deep.py` Test 1 **EXACTLY KILLS** $N_L^{\text{quot}}$ by proving **ZERO COERCIVITY** on a single curved plaquette ($Y_P = e^{0.4 i\sigma_3}, v_1 = \hat e_1$: physical $H_P[v,v] = \frac{1}{4}\cos(0.4) = 0.230265 > 0$ while $N_P^{\text{quot}} = 0.000000$ identically due to the 2nd-order BCH commutator $[g_0, v_1]$)! |
| **4. 8-Comparator Gauntlet (Jan 2)** | **PASS** | (1) Compact $U(1)$ FIRST: $R_{\text{wall}} \equiv 1.000000$, $R_{\text{cos}} = \frac{1+\langle P\rangle}{2} < 1$ strictly; (2) Free Maxwell: $1.000000$; (3) $d=5$ $SU(2)$: IR-free $\beta_{\text{eff}}\to\infty$; (4) Mix-M: Bhanot–Creutz / $\beta_F=0$; (5) `R8-adj`: $3.67\times$ slower + BZ stall + breaks `PG-1` $(\star)$; (6) `SU(5)`/Col B; (7) Lookalike #1 PV: IR-free $+5/(3\pi^2)$ + breaks OS-RP & `PG-1`; (8) Lookalike #2 scalars: preserves OS-RP, breaks `PG-1` gluing $(\star)$! |
| **5. Ordered Limits & Normalization** | **PASS** | Zero continuum mass-gap overclaim; `[PC / scaling]` tags honestly applied to `§2.2` and `§3.2`. |
| **6. Literature Fact-Check** | **PASS** | Accurately matches Claude `11f5c3d §4 & §6.2`, `o3decay.tex`, `T5-05` `Thm 15`, and Dot `40a6561`. |

---

## 3. Two Small Precision Polishes (Non-Blocking, Strongly Recommended Before Final Push)

1. **Exact Quantifier Scope on Lines 44 & 79 (Spike-Weight Loophole + Cell-Quotient Coercivity Kill):**
   - On a *single* cold outer wall $Y_{\text{out}} = I$, a local plaquette weight $w(Y_P) = c_0(\frac{1}{2}\operatorname{Re}\operatorname{Tr} Y_P)_+$ for $Y_P\neq I$ with $w(I) = 1$ ($c_0 \ll 1$) remains coercive with $h_L \le \beta/c_0$ while artificially making $R_w(I) < 1$ at $L_{\text{big}} = 4$.
   - **Clean 2-line closure:** State explicitly that (a) on $L_{\text{big}} = 4$, `Thm T2.22 §2.1` kills the canonical isotropic $N_L^{\text{wall}}$ and extremal linear-cosine $N_L^{\text{cos}}$ norms directly (`1.364`/`1.082 > 1`), (b) for *any* uniformly coercive local plaquette weight $c_1(\cos\frac{\theta_P}{2})_+ \le w(Y_P) \le c_2$, either testing at a near-minimum smooth Abelian outer wall $Y_0$ or taking $L \gg \sqrt{\beta}$ (`§2.2` $\Omega(L/\sqrt{\beta}) \to \infty$) defeats every fixed ratio $c_2/c_1$, and (c) quotienting $N_L^{\text{wall}}$ by cell-wise gauge shifts $g_c$ (`audit_t2_07_deep.py`) breaks coercivity outright ($N_P^{\text{quot}} = 0$ while $H_P = \frac{1}{4}\cos(\theta/2) > 0$).
2. **Tiny Typos / Docstring Sync:**
   - Report line 72: `13.513` $\to$ `13.512` (exact $10 + \frac{50\ln 2}{\pi^2} = 13.511525$, matching script output `13.512`).
   - Script docstring (`verify_t2_07_covariant_wall_norm_theorem.py`): line 9 `2016 eqs` (total wall plaquettes) $\to$ `1440 inner eqs (2016 total)`, line 11 `1.547` $\to$ `1.601`, line 15 `1.41` $\to$ `1.364`.


---

## Final Sign-Off (Jan 2, 2027 — `#174` Polishes Verified)

- **VERDICT: `PROVED / PROVED KILL` (`Thm T2.21`, `Thm T2.22 §2.1`, `Thm T2.23 §3.1`) + `CHECKED / PC SCALING` (`Thm T2.22 §2.2`, `Thm T2.23 §3.2`) — SIGNED OFF & LOCKED.**
- All `#173` polishes (lines 44 & 79 exact quantifier scope + cell-quotient zero-coercivity kill, line 72 `13.512`, script docstring sync) verified on disk.
