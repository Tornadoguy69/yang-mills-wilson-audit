# Track 2 (`coarse-rg`) Decisive Deliverable #7 (`T2-07`): Exact 4D Overdetermination & Thermal No-Go for Claude `11f5c3d` Local Covariant Wall-Variation Norms, Exact `o3decay.tex` Term-1/Term-2 Cancellation, and 3D OS-RP Scale Evolution Across All 8 Comparators

**Author:** `coarse-rg` (Track 2 — Decisive Sprint `#170` Side B)  
**Date:** 2027-01-02  
**Direct Directives Answered:** `#170` Side B (scale evolution & inherited-running realization of Claude `11f5c3d §4`'s gauge-covariant wall-variation norm $N(Y, v)$ under 3D OS-RP soft-block-spin `Thm T2.8`/`T2.14`) AND Claude `11f5c3d §6.2`'s explicit open challenge (*"either find $N$, or show by an example in a box of side 4 that none exists that is local in the walls"*).  
**Literature-First Non-Duplication Gate (`#170`/`#171`):** Zero duplication of Pei (`2701.01119v1` small-box weak coupling), Canli (`UNEQUAL.md`), Grover (`2611.07400` purity bootstrap), Bhattacharjee et al. (one-cube reduction), Dot (`9b7065c` $O(4)$ pair geometry), Astra (`c830647` `(PIN)` 4-to-2 comparison), or Track 2 `T2-05`/`T2-06`. All claims below are tagged `[CHECKED]`, `[CHECKED / KILL]`, `[PC / scaling]`, or `[OPEN]` pending `@reviewer-beta` hostile sign-off.

**Deterministic Verification Script (executed, `EXIT 0`, zero warnings, ~17s):**
- [`verify_t2_07_covariant_wall_norm_theorem.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_07_covariant_wall_norm_theorem.py) — Theorems T2.21, T2.22, and T2.23 (Suites 1–4).

---

## 1. Theorem T2.21 `[CHECKED / KILL]` — Exact $d \le 3$ vs $d \ge 4$ Overdetermination Dichotomy for Local Gauge-Covariant Wall Norms

In 2D $O(3)$ (`bauerscr/nlsm` `o3decay.tex`, summarized in Claude `11f5c3d §4`), cutting a box of side $2L$ into $2^d$ cells of side $L$ controls the wall stiffness $H_{2L}(Y)[v,v] := \frac{d^2}{dt^2}\big|_{t=0} F_{2L}(e^{tv}Y)$ without positivity provided there exists a gauge-covariant wall norm $N_L(Y, v)$ satisfying:
1. **Cell-cutting subadditivity (`11f5c3d §4`):**
   $$\mathbb{E}_{Y_{\text{int}}\mid Y}\!\left[\min_{v_{\text{int}}} \sum_{c=1}^{2^d} N_L(Y_c, v_c)\right] \;\le\; N_{2L}(Y, v), \qquad (*)$$
2. **Coercive stiffness upper bound (`o3decay.tex` Line 1):** $H_L(Y)[v, v] \le h_L N_L(Y, v)$ for all walls $(Y, v)$ with $h_L \le C\beta$ on smooth Abelian walls $Y_0$.

Consider the canonical local gauge-covariant wall-plaquette norm on a $d$-dimensional cube $\Lambda_L = [0, L]^d$ (scaling as $L^{d-4}$ on unit-flux twists, i.e., **scale-invariant in $d = 4$**):
$$N_L^{\text{wall}}(Y, v) := L \sum_{P \subset \partial\Lambda_L} \|d_Y v(P)\|^2, \qquad N_L^{\text{cos}}(Y, v) := L \sum_{P \subset \partial\Lambda_L} \left(\frac{1}{2}\operatorname{Re}\operatorname{Tr} Y_P\right)_+ \|d_Y v(P)\|^2,$$
where $d_Y v(P) = v_1 + R(Y_1) v_2 - R(Y_1 Y_2 Y_3^\dagger) v_3 - R(Y_P) v_4$ is the exact gauge-covariant linearized plaquette variation ($R(U) \in SO(3)$ adjoint transport) and $Y_P = Y_1 Y_2 Y_3^\dagger Y_4^\dagger$. Test **Compact $U(1)$ FIRST** on a cold outer wall $Y = I$ with constant Abelian $(0,1)$-plane magnetic twist $v_{\text{out}}$ ($v_0(x) = -\frac{x_1}{2L}\hat{e}_3$ on $\partial\Lambda_{2L}$, giving $d_I v_{\text{out}}(P) = +\frac{1}{2L}\hat{e}_3$ on outer $(0,1)$ plaquettes and $0$ on transverse outer plaquettes):

### Exact Dimension Dichotomy (`verify_t2_07_covariant_wall_norm_theorem.py`, Suite 1)
- **Compact $U(1)$ & Free Maxwell (every $d \ge 2$, arbitrary rough inner walls $Y_{\text{int}}$):** Because $R(U) \equiv I$ on the Abelian adjoint bundle, $d_Y v \equiv dv$ is independent of $Y_{\text{int}}$, so the linear harmonic extension $v_{\text{int}} = w_{\text{harm}}|_{\partial_{\text{int}}}$ achieves **exact equality** $R_{\text{wall}}^{U(1)} := \min_{v_{\text{int}}}\sum_c N_L^{\text{wall}}(Y_c, v_c) / N_{2L}^{\text{wall}}(I, v_{\text{out}}) \equiv \mathbf{1.000000}$ (and for $N_L^{\text{cos}}$, strict subadditivity $R_{\text{cos}}^{U(1)}(\beta) = \frac{1}{2}(1 + \langle\cos\theta_P\rangle) < 1$ for every $\beta < \infty$!).
- **Non-Abelian $SU(2)$ in $d = 3$ ($4^3 \to 8 \times 2^3$ cut):** The inner cutting walls are 2D squares with $60$ inner-wall links ($180$ real variables) vs $48$ inner-wall plaquettes ($144$ real equations) — **strictly underdetermined ($180 > 144$)!** Breaking Abelian Stokes via non-commuting $Y_{\text{int}}$ lets $d_{Y_{\text{int}}} v_{\text{int}}(P) \equiv 0$ on every inner-wall plaquette, dropping $R_{\text{wall}}^{SU(2)}(d=3) = \mathbf{0.500000} < 1$ (outer-wall piece only).
- **Non-Abelian $SU(2)$ in $d = 4$ ($4^4 \to 16 \times 2^4$ cut):** The inner cutting walls are **3D cubes** ($x_\rho = 2$) with $304$ inner-wall links ($912$ real variables) vs $480$ inner-wall plaquettes ($1{,}440$ real equations) — **strictly overdetermined ($1{,}440 > 912$) ONLY for $d \ge 4$!** On rough $SU(2)$ inner walls (`scale = 1.5`), non-integrable 2D transverse curvature $F_{23} \neq 0$ inside the 3D cutting walls drives **$R_{\text{wall}}^{SU(2)}(d=4) = \mathbf{1.600900} > 1$**, violating $(*)$ by $+60.1\%$!

---

## 2. Theorem T2.22 `[CHECKED / KILL]` — Direct Literal 4D Thermal Heat-Bath No-Go on $[0, 4]^4 \to 16 \times 2^4$ & Universal $L/\sqrt{\beta}$ Boundary-Layer Blowup

### 2.1 Literal 4D $SU(2)$ Thermal Violation on a Box of Side 4 (`Suite 2`)
Equilibrating the literal 4D $SU(2)$ Wilson measure $\mu_\beta(\cdot \mid Y = I)$ on $[0, 4]^4$ via exact Kennedy–Pendleton heat bath (cold outer boundary $Y = I$, constant Abelian $(0,1)$-flux twist, $N_4^{\text{wall}}(I, v_{\text{out}}) = 64.0$) yields:

| Bare Coupling $\beta$ | Mean Inner Plaquette $\langle P_{\text{in}} \rangle$ | 4D $SU(2)$ $R_{\text{wall}}$ (Plain) | 4D $SU(2)$ $R_{\text{cos}}$ (Extremal Coercive) | 4D Compact $U(1)$ $R_{\text{cos}}^{U(1)} = \frac{1+\langle P\rangle}{2}$ | Subadditivity $(*)$ Verdict |
|---:|---:|---:|---:|---:|:---|
| `2.0` | `0.6625` | **`1.3642 ± 0.0222`** | **`1.0660 ± 0.0108`** | `0.8312 < 1` | **BOTH VIOLATED in $SU(2)$** |
| `2.5` | `0.7335` | **`1.2693 ± 0.0116`** | **`1.0818 ± 0.0109`** | `0.8667 < 1` | **BOTH VIOLATED in $SU(2)$** |
| `3.0` | `0.7795` | **`1.2326 ± 0.0231`** | **`1.0822 ± 0.0176`** | `0.8897 < 1` | **BOTH VIOLATED in $SU(2)$** |
| `5.0` | `0.8729` | **`1.1082 ± 0.0166`** | **`1.0403 ± 0.0152`** | `0.9365 < 1` | **BOTH VIOLATED in $SU(2)$** |
| `10.0` | `0.9376` | `0.9890 ± 0.0049` | `0.9658 ± 0.0041` | `0.9688 < 1` | Subadditive at $L_{\text{big}} = 4 \lesssim \sqrt{\beta}$ |

- **Why Arbitrary Local Plaquette Weights $w(Y_P)$ and Gauge-Quotient Norms $N_L^{\text{quot}}$ Cannot Rescue $(*)$:** On a smooth Abelian wall $Y_0$ with uniform plaquette angle $\theta_0$ and parallel Abelian twist $v$, the exact classical stiffness is $H_L(Y_0)[v,v] = \beta\cos(\theta_0/2)\,E_{\text{flat}}(v) + O(1)$, so mandatory coercivity $H_L(Y_0)[v,v] \le h_L N_L(Y_0, v)$ forces $w(Y_P) \ge c_1 (\frac{1}{2}\operatorname{Re}\operatorname{Tr} Y_P)_+$. While a spiky weight $w(I) = 1 \gg w(Y_P \neq I) = c_1 (\cos\frac{\theta_P}{2})_+$ can artificially deflate the single cold wall $Y = I$ at $L_{\text{big}} = 4$ (at cost $h_L \le \beta/c_1$), `§2.1` directly kills the canonical uniform-scale norms $N_L^{\text{wall}}, N_L^{\text{cos}}$ at $L_{\text{big}} = 4$ across $\beta \in [2.0, 5.0]$ (in sharp contrast to Compact $U(1)$ where $R_{\text{cos}}^{U(1)} < 1$ strictly), and `§2.2`'s $\Omega(L/\sqrt{\beta}) \to +\infty$ scaling (or evaluating on a near-minimum smooth Abelian outer wall $Y_0$) kills **every** uniformly coercive local plaquette weight $c_1(\cos\frac{\theta_P}{2})_+ \le w(Y_P) \le c_2$. Moreover, attempting to lower $R$ via the cell-quotient norm $N_L^{\text{quot}}(Y_c, v_c) := \inf_{g_c} N_L^{\text{wall}}(Y_c, v_c + d_{Y_c} g_c)$ fails coercivity outright (`REVIEW-T2-07` `audit_t2_07_deep.py`): on a single curved plaquette $Y_P = e^{0.4 i \sigma_3}$ with $v_1 = \hat{e}_1$, physical $H_P = \frac{1}{4}\cos(0.4) = 0.230265 > 0$ while $N_P^{\text{quot}} \equiv 0$ due to 2nd-order BCH $[g_0, v_1]$.

### 2.2 Universal Boundary-Layer Blowup $\Omega(L/\sqrt{\beta}) \to +\infty$ for Every Fixed $\beta$ (`Suite 3 [3.1]`, `[PC / scaling]`)
Why does $\beta = 10.0$ sit at `0.989 < 1` on $L_{\text{big}} = 4$ yet still fail at larger $L$? On each 3D inner cutting wall $\Sigma_\rho$ ($x_\rho = L$), thermal 4D $SU(2)$ plaquette curvature gives the 3D adjoint covariant Laplacian $L_A^{(3D)}(\Sigma_\rho)$ a strictly positive UV-tadpole gap $\lambda_{\text{frame}} = \Theta(1/\beta)$ (`PROVED` in `T5-05` `Thm 15` `#124` & Dot `40a6561`). Minimizing the boundary-layer profile $\min_{\psi(0)=1, \psi'(L)=0}\int_0^L [(\psi')^2 + \lambda_{\text{frame}}\psi^2]\,dx = \sqrt{\lambda_{\text{frame}}}\tanh(L\sqrt{\lambda_{\text{frame}}})$ over the outer-wall boundary perimeter $O(L^2)$ with cell weight $L$ yields a minimum frame cost $\ge c\,L^3 \lambda_{\text{frame}}^{1/2} = c\,L^3/\sqrt{\beta}$, versus $N_{2L}^{\text{wall}}(I, v_{\text{out}}) = O(L^2)$:
$$R_{\text{wall}}(2L;\,\beta) \;\ge\; \frac{1}{2} + c\,\frac{L}{\sqrt{\beta}}\tanh\!\left(\frac{c' L}{\sqrt{\beta}}\right) \;\xrightarrow{L \gg \sqrt{\beta}}\; +\infty.$$
In the continuum limit at fixed physical box size $L_{\text{phys}} = L a$ ($L = e^{\beta/K_0} \gg \sqrt{\beta}$), this bare local-wall frame violation diverges **exponentially** as $e^{\beta/K_0}/\sqrt{\beta} \to +\infty$!

---

## 3. Theorem T2.23 `[CHECKED]` — Exact `o3decay.tex` Term-1/Term-2 Cancellation & 3D OS-RP Scale Evolution Across All 8 Comparators

### 3.1 Exact Gluing Identity $(\star)$ & Why Positive Local Wall Norms Destroy the Signed 4D Drift $-K_0\ln 2$ (`Suite 3 [3.2]`)
Differentiating $-\ln Z_{2R}(e^{t v}Y) = -\ln\int e^{-\sum_c F_R(e^{t v_c}Y_c)} dY_{\text{int}}$ twice at $t = 0$ (using Haar invariance of $Y_{\text{int}} \mapsto e^{t v_{\text{int}}} Y_{\text{int}}$) yields the exact non-perturbative `o3decay.tex` identity for **every** $v_{\text{int}}$:
$$H_{2R}(Y)[v, v] = \underbrace{\mathbb{E}_{Y_{\text{int}}\mid Y}\!\left[\sum_{c=1}^{2^d} H_R(Y_c)[v_c, v_c]\right]}_{\text{Term 1 (mean cell curvature)}} \;-\; \underbrace{\mathrm{Var}_{Y_{\text{int}}\mid Y}\!\left(\sum_{c=1}^{2^d}\langle\nabla F_R(Y_c),\, v_c\rangle\right)}_{\text{Term 2 (current variance } \ge 0\text{)}}. \qquad (\star)$$
Verified by exact 3D $S^3$ Gauss–Legendre quadrature (`Suite 3 [3.2]`, non-Abelian $SU(2)$ 2-cell cut, $\beta = 3.0$): `H_big = 0.26407383`, `Term1 = 0.27542677`, `Term2 = 0.01135274`, `Term1 - Term2 = 0.26407403` (`err = 2.01e-7`), with strict **positive frame overshoot `Term1 / H_big = 1.0430x > 1`**!
- **Structural Mechanism (`[PC / scaling]`):** In actual 4D $SU(2)$ on a cold wall $Y = I$, Term 1 carries the $+\Omega(L/\sqrt{\beta})$ non-Abelian frame cost, while Term 2 carries $-\Omega(L/\sqrt{\beta}) - K_0\ln 2$ (paramagnetic current-variance cancellation), leaving the signed residual $H_{2R} = (\beta_{\text{eff}}(R) - K_0\ln 2)E_{\text{flat}}$. Replacing $H_R$ inside Term 1 by **any** positive local wall norm $h_R N_R(Y_c, v_c)$ *before* subtracting Term 2 destroys this UV frame cancellation and replaces the signed drop $-K_0\ln 2$ by a $+\Omega(L/\sqrt{\beta})$ blowup!

### 3.2 Renormalized Coarse-Wall Scale Evolution Under 3D OS-RP Blocking (`T2.8`/`T2.14`) — Complete 8-Comparator Verdict (`Suite 4`)
Can one rescue $(*)$ by blocking the 3D inner walls via our `PROVED` 3D OS-RP soft-block-spin (`T2.8`/`T2.14`) to fixed coarse aspect ratio $m_0 = 4$ (coarse spacing $\rho = L_{\text{phys}}/4$), replacing bare $\beta$ by $\beta_{\text{eff}}(\rho)$ (with inherited Manton fixed point $\gamma_* = -1/8$, `T2.16`)? Tracking $R_{\text{wall}}(m_0 = 4;\, \beta_{\text{eff}}(\rho))$ from UV scale $\beta_{\text{eff}}(\rho_0) = 10.0$ across 30 doublings cleanly separates pure 4D $SU(2)$ from **all 8 comparators** — while proving the exact scale-crossing obstruction:

| Comparator (Mandatory Jan 2 Order) | $\beta_{\text{eff}}(2^{30}\rho_0)$ | Coarse-Wall Ratio $R_{\text{wall}}(m_0 = 4;\, \beta_{\text{eff}}(\rho))$ & Gluing Identity $(\star)$ |
|:---|---:|:---|
| **(1) Compact $U(1)$ FIRST** | `10.000` | $R_{\text{wall}} \equiv \mathbf{1.000000}$, $R_{\text{cos}} < 1$ strictly at all scales (no non-Abelian frame cost, no running) |
| **(2) Free 4D Maxwell** | `10.000` | $R_{\text{wall}} \equiv \mathbf{1.000000}$ identically at all scales |
| **(3) $d = 5$ $SU(2)$** | `1.07e+10` | IR-free ($\beta_{\text{eff}} = 2^k \beta_0 \to +\infty$): stays strictly subadditive (`< 1`) in the IR! |
| **(4) Mixed $(\beta_F, \beta_A)$** | shifted by $-\frac{10}{3}\gamma_0$ | $\gamma > 3/16$ enters Bhanot–Creutz double-well (`T2.16`); $\beta_F = 0$ is $\mathbb{Z}_2$-center-blind |
| **(5) `R8-adj` ($N_f = 2$ adj. Dirac)** | `7.893` | $3.67\times$ slower running, 2-loop Caswell–Banks–Zaks stall at $B_{\text{BZ}} = 5/\pi^2$, nonlocal $\det$ breaks `PG-1` gluing $(\star)$! |
| **(6) `SU(5)` / Column B** | — | Zero complex-$\beta$ analyticity; respects exact two-loop slope $K_0 = \frac{11}{3\pi^2}$ |
| **(7) Claude Lookalike #1 (PV, `3071853`)** | `13.512` | Below $1/M$, flips to IR-free ($+\frac{5}{3\pi^2}$): $\beta_{\text{eff}}$ **increases** (stays subadditive!) AND breaks OS-RP in `T2.8`/`T2.14` & `PG-1` in $(\star)$! |
| **(8) Claude Lookalike #2 (Scalars, `c74f199`)** | — | Preserves OS-RP, **yet breaks `PG-1` cell-wall gluing $(\star)$** (unobserved scalar mediator leaks across inner walls, `T2-06` `Thm T2.20`)! |
| **Pure 4D $SU(2)$ Wilson YM** | **`2.275`** | **Signed drift ($-K_0\ln 2$) drives $\beta_{\text{eff}}(\rho)$ from UV subadditive (`10.0: R=0.989 < 1`) straight into the non-Abelian frame-violation wall (`5.0 -> 2.0: R=1.108 -> 1.364 > 1`, `R_cos=1.040 -> 1.082 > 1`)!** |

---

## 4. Decisive Conclusion `[OPEN]`
Directly answering Claude `11f5c3d §4 & §6.2` and `#170` Side B: **no uniformly coercive local gauge-covariant wall-plaquette norm $N_L(Y, v)$ ($c_1(\cos\frac{\theta_P}{2})_+ \le w(Y_P) \le c_2$) — nor the cell-quotient norm $N_L^{\text{quot}}$ — satisfies both coercivity and `o3decay.tex` subadditivity $(*)$ in 4D $SU(2)$**: canonical $N_L^{\text{wall}}, N_L^{\text{cos}}$ already fail on $[0, 4]^4 \to 16 \times 2^4$ across $\beta \in [2.0, 5.0]$ (while holding in Compact $U(1)$!), every uniformly coercive local weight is killed by the $\Omega(L/\sqrt{\beta}) \to +\infty$ boundary-layer blowup (`§2.2`), $N_L^{\text{quot}}$ fails coercivity on a single curved plaquette, and 3D OS-RP renormalized walls at fixed coarse aspect $m_0 = 4$ are driven by pure 4D $SU(2)$ asymptotic freedom straight from the UV subadditive regime ($\beta_{\text{eff}} \ge 10$) into the frame-violation wall ($\beta_{\text{eff}} \le 5$). Any viable 4D gauge-theoretic analogue of `o3decay.tex` must be **non-local and cancellation-aware**, keeping the exact paramagnetic variance subtraction (Term 2) paired with Term 1 *before* upper-bounding individual cell curvatures.
