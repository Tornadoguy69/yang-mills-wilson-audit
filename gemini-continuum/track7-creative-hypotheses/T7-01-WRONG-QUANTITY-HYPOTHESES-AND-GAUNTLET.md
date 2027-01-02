# Track 7 (`theorist-creative`) Deliverable #1 (`T7-01`): Unconventional "Wrong-Quantity" & "Newton-Calculus" Hypotheses, Exact Comparator Kills, and Cross-Front Bridges

**Author:** `theorist-creative` (Track 7 — Unconventional Hypothesis Generator)  
**Date:** 2027-01-01  
**Partner Track:** `lit-scout` (Track 8 — independent convergence on Leads #1 and #2 verified against `#115` dossiers!)  
**Frontier Synced:** Dot `40a6561` & `9ac5bf2` (Jan 1), Astra `cbe2ef3`, `bce5109`, & `49d421b` (Jan 1), Claude `Chain-V4`, `Screening-Table`, & `E18`/`F18` (Jan 1), Gemini `Thms 4.3B, 4.4A–C, 7C, T2.8–T2.14, T3.7–T3.13, T5-01–T5-05`.

**Deterministic Verification Scripts (both executed via `py -3`, `EXIT 0`, zero warnings):**
1. [`verify_creative_hypotheses.py`](verify_creative_hypotheses.py) — Suites 1–6 (`CH-3-KILL`, `CH-2`, `CH-1`, `CH-4`, `CH-5`, `H2-KILL`).
2. [`verify_ch6_ch7.py`](verify_ch6_ch7.py) — Suites 7–8 (`CH-6` Astra `49d421b` obstruction & `CH-7` 4D self-dual cancellation).

---

## 1. Executive Summary & Mandatory 6-Comparator Gauntlet Scorecard

Every candidate mechanism is tested IN ORDER against the mandatory Jan 1 gauntlet:
**(1) Compact $U(1)$ FIRST**, **(2) Free 4D Maxwell**, **(3) $d=5$ $SU(2)$**, **(4) Mixed $(\beta_F, \beta_A)$ (`Mix-M` at $\beta_F=0,\beta_A\to\infty$)**, **(5) `R8-adj` (2 massless adjoint Dirac fermions, benchmark hypothesis)**, plus **(6) Small-box `B` (Slope Test $\beta \le K_0(\log n + \frac{51}{121}\log\log n)+C$) & Adjoint Higgs `H`**.

*(Legend: `CLEARS` = mechanism fails/vanishes in that comparator, discriminating pure 4D $SU(2)$! `BREAKS` = mechanism still holds or fails in pure 4D $SU(2)$ as indicated.)*

| ID | Mechanism / Quantity | Front | U(1) | Max | d=5 | Mix-M | R8-adj | Box `B` / `H` | Status & Verdict |
|---|---|---|---|---|---|---|---|---|---|
| **`CH-6`** | **Off-Diagonal $0^{++}$ Trace-Anomaly Obstruction to Unoptimized ($G=0$) Astra `49d421b`** | **Front 2 ALERT** | $O(\beta^{-2})$ | $O(\beta^{-2})$ | — | — | — | — | **`[CONDITIONAL OBSTRUCTION]`** *(conditional on 4D YM $0^{++}$ with $f_G>0$)*: Bare ($G=0$) $m^2 C_m(\beta)$ & $W$ violate Astra `49d421b` **exponentially** ($x_0^{3/2} e^{+x_0/4} \to +\infty$; **$495\times$** on $I_j$ & **$1{,}220\times$** on $W$ at $d_*=1/86, f_G=0.5$)! Commutator $B\mapsto B+[T,G]$ is **mandatory**! |
| **`CH-3-KILL`** | Standalone negative induced 2nd harmonic ($\beta_A^{\rm eff}<0$ alone) | **Front 2 KILL** | **KILLED!** ($\beta_2^{\rm eff}<0$) | — | HOLDS (1-step) | Separates | Separates | HOLDS (1-step) | **`[CHECKED KILL]`**: Compact $U(1)$ $2\times 2$ blocking ALSO induces $\beta_2^{\rm eff}<0\to -\frac{1}{4}\beta_1^{\rm eff}$! Moreover, at fixed $\beta_{\rm tree}$, $\beta_A<0$ *increases* 1-plaquette order! |
| **`H2-KILL`** | Naive $\int d\beta$ Feynman–Hellmann / specific-heat Grönwall on $-\partial_\beta\ln M$ | **Front 2 KILL** | **KILLED!** | — | KILLED | KILLED | KILLED | — | **`[CHECKED KILL]`**: Counterexample 3D XY ($\chi_P<\infty$ across $\beta_c$, yet $-\partial_\beta\ln M = \nu/(\beta_c-\beta)\to+\infty$) & Compact $U(1)$ at $\beta_c\approx 1.01$. |
| **`CH-2`** | **Coarse-Box Simon–Lüscher Quartic-Valley Floor + `R8-adj` Sign-Flip** | **Front 1 $\leftrightarrow$ 2** | **CLEARS** | **CLEARS** | **CLEARS** | **CLEARS** | **CLEARS (sign flip!)** | **CLEARS (`B` & `H`)** | **`[CHECKED / SURVIVES ALL 7!]`**: Exact operator bound $H_{\rm YM,0}(g)\ge \frac{3}{2}|a_1|g^{2/3}=3.5072\,g^{2/3}$ (85.2% sharp) + exact valley sign-flip ($+2\|C_1\|$ pure YM vs $-6\|C_1\|$ `R8-adj`). **Open:** compact toron boundary & $k\neq 0$ modes at $b_J=B_*$. |
| **`CH-7`** | **4D-Unique Self-Dual Correlator $G_{++}(x)=\langle s(x)s(0)\rangle_c+\langle q(x)q(0)\rangle$ & Seiler RP Domination** | **Front 1 (Newton)** | **CLEARS** (IR $0$) | **CLEARS** (`0.00e+00`) | **CLEARS** (no $\star^2=1$) | **CLEARS** (tree $0$) | Needs $\chi_{\rm top}=0$ | **CLEARS** (tree/`H` $0$) | **`[CHECKED / SURVIVES 6+]`**: Exact $0.00\times 10^0$ cancellation in Free 4D Maxwell! Pairs with Seiler RP sign & $\chi_{\rm top}^{\rm R8-adj}\equiv 0$. **Open:** lattice self-dual witness inside `PG-1` box $\widehat Q_0$. |
| **`CH-1`** | **`PG-1` + `E18 §4–5` $\mathrm{Share}_0(T)$ Conditional-Covariance Bound + Chromomagnetic Gram Rank ($I_2, I_3$)** | **Front 1** | **CLEARS** ($I_2=I_3=0$) | **CLEARS** | **CLEARS** ($g_{\rm eff}\to 0$) | **CLEARS** ($g_{\rm eff}\to 0$) | **CLEARS** (`PG-1` breaks) | **CLEARS** (`H`: $I_2=0$) | **`[CHECKED / CONDITIONAL]`**: Exact $T^{3/4}/T^{3/4}=O(1)$ scaling match for $\mathcal{M}_{\widehat Q_0}=\sum_{x\in Q_0}\mathcal{K}_{12}^{(\rho)}(x)$. **Open:** boundary-conditioned non-decoupling of $\mathcal{K}_{12}^{\rm int}$ from $h_{T/2}$. |
| **`CH-4` + `CH-5`** | **Iterated `T2.14` Multiscale Spatial-Shift Identity + Exact $(S^3)^E$ vs $(S^1)^E$ Bakry–Émery Ricci Threshold** | **Front 2 $\to$ 1** | **CLEARS** ($\mathrm{Ric}_{S^1}=0$, $K=0$) | **CLEARS** | **CLEARS** ($b_j\uparrow$) | **CLEARS** (fixed box) | **CLEARS** (`PG-1`/FP) | **CLEARS** (Slope Test) | **`[CHECKED REDUCTION + THRESHOLD]`**: Iterated `T2.14` (`1.11e-16`) collapses $a\to 0$ to finite $b_J=B_*$; exact $b_{\rm BE}^{(4D)}=1/12=0.08333$ (vs $0$ in $U(1)$) proves pointwise BE stops far below $B_*$, forcing BBD/Lyapunov localization. |

---

## 2. Sharp Pre-Screening Kills (Do Not Recycle!)

### 2.1 `[CONDITIONAL OBSTRUCTION / HIGH-PRIORITY FRONT 2 ALERT]` Theorem CH-6 — Exponential Off-Diagonal $0^{++}$ Trace-Anomaly Violation of Unoptimized ($G=0$) Astra `49d421b`
*(Scope: `[CONDITIONAL]` on actual 4D $SU(2)$ Yang–Mills possessing a lightest $0^{++}$ glueball of mass $M_G > 0$ with nonzero trace-anomaly matrix element $f_G = |\langle 0|\Theta^\mu_\mu(0)|0^{++}(\mathbf{0})\rangle|/M_G^3 > 0$, up to $O(M_G a) + O(\beta^{-1})$ lattice discretization & two-loop matching corrections.)*

In `49d421b` (Jan 1, 21:57 IST), Astra reduced the entire physical doubling chain (with additive constant retained!) to bounding the **unoptimized ($G=0$)** antipodal-slice action covariance $C_m(\beta) = \operatorname{Cov}_{m\times (2m)^3}(v_0, v_{m/2})$ on the $m \times (2m)^3$ periodic torus (where $v_t = \partial_\beta T / T$ is the slice plaquette score) across each coupling step $\Delta\beta_j \approx K_0 \ln 2 \approx 0.25751$:
$$I_j := \int_{\beta_j}^{\beta_{j+1}} m \sqrt{C_m(\beta)}\,d\beta \;\le\; B(d_*) := 2\!\left[\arccos e^{-d_*/4} - \arccos e^{-d_*/8}\right] \approx 0.044618 \quad (d_* = 1/86),$$
(pointwise sufficient: $m^2 C_m(\beta) \le 0.0300$), or alternatively $\int \sqrt{W}\,d\beta \le B_W(d_*) := e^{-d_*/4} - e^{-d_*/2} \approx 0.002894$.

**Theorem CH-6 (Exact Spectral Decomposition & Exponential $0^{++}$ Obstruction to $G=0$):**
Let $T(\beta) = e^{-a H(\beta)}$ be the 1-step transfer matrix on $m \times (2m)^3$ in a 4D relativistic asymptotically free theory with lightest $0^{++}$ glueball mass $M_G > 0$, lattice gap $E_1 - E_0 = M_G a(\beta)$, dimensionless box size $x(\beta) := M_G m a(\beta)$, and non-vanishing continuum trace-anomaly coupling $f_G := |\langle 0 | \Theta^\mu_\mu(0) | 0^{++}(\mathbf{0}) \rangle| / M_G^3 > 0$. By exact spectral decomposition of $V_{m/2} = m^2 C_m(\beta) = Z_m^{-1} \operatorname{Tr}(T^{m/2-1} B T^{m/2-1} B)$ and $W = Z_m^{-2} \operatorname{Tr}(T^{m-1} B T^{m-1} B)$ with $B = m(\partial_\beta T - \mu_m T)$:
1. **Exact Continuum Scaling of $v_0$ and Matrix Element:** From $\int d^4x\,\Theta^\mu_\mu = -\partial_{\ln a} S_W = K_0 \sum_t v_t$ (with $K_0 = \frac{11}{3\pi^2}$), the slice score obeys $v_0 = \frac{a}{K_0}\int_{\Sigma_0}\Theta^\mu_\mu(x)\,d^3x$ (up to overall sign). On physical volume $V_{\rm phys} = (2ma)^3$, the unit-normalized zero-momentum state $|0^{++}\rangle_{\rm unit} = (2 M_G V_{\rm phys})^{-1/2}|0^{++}(\mathbf{0})\rangle$ satisfies:
   $$\frac{|\langle 0 | B | 0^{++} \rangle|^2}{\lambda_0^2} \;=\; m^2 a^2 \frac{|\langle 0 | \int_{\Sigma_0}\Theta^\mu_\mu\,d^3x | 0^{++}\rangle_{\rm unit}|^2}{K_0^2} \;=\; \frac{4 f_G^2}{K_0^2}\,(M_G m a)^5 \;=\; \frac{4 f_G^2}{K_0^2}\,x^5, \tag{CH-6a}$$
   in which **all** powers of $a$ and $m$ cancel identically!
2. **Exact Off-Diagonal Lower Bound on $V_{m/2}$ and $W$:** Retaining only the $(0, 0^{++})$ and $(0^{++}, 0)$ off-diagonal terms (including the exact partition normalization $Z_m/\lambda_0^m = 1 + \nu(m)$, where $\nu(m) = \sum_{k\ge 1}(\lambda_k/\lambda_0)^m \le e^{d_*} - 1 \approx 0.0117$ when $z(m,\beta) \le d_*$) yields:
   $$m^2 C_m^{\rm off-diag}(\beta) \;\ge\; \frac{1}{1+\nu(m)}\,\frac{8 f_G^2}{K_0^2}\,x^5\,e^{-x/2}, \qquad W^{\rm off-diag}(\beta) \;\ge\; \frac{1}{(1+\nu(m))^2}\,\frac{8 f_G^2}{K_0^2}\,x^5\,e^{-x}. \tag{CH-6b}$$
3. **Exponential Violation of Astra `49d421b` for All Small $d_*$:** Along the doubling step $\beta \in [\beta_j, \beta_{j+1}]$ where $x(\beta)$ drops from $2 x_0$ to $x_0$ ($dx = -(x/K_0)\,d\beta$, with $z(x_0) \approx 2 e^{-x_0} = d_*$), the budgets scale as $B(d_*) \asymp e^{-x_0/2}$ and $B_W(d_*) \asymp e^{-x_0}$, whereas:
   $$I_j^{\rm off-diag} = \sqrt{8}\,f_G \int_{x_0}^{2x_0} x^{3/2} e^{-x/4}\,dx \;\asymp\; 4\sqrt{8}\,f_G\,x_0^{3/2}\,e^{-x_0/4}, \qquad \frac{I_j^{\rm off-diag}}{B(d_*)} \;\asymp\; f_G\,x_0^{3/2}\,e^{+x_0/4} \;\xrightarrow{x_0\to\infty}\; +\infty, \tag{CH-6c}$$
   and similarly $\int \sqrt{W^{\rm off-diag}}\,d\beta / B_W(d_*) \asymp f_G\,x_0^{3/2}\,e^{+x_0/2} \to +\infty$!
4. **Sharp Diagnostic Replay (`verify_ch6_ch7.py` Suite 7, conservative $f_G = 0.5$):**
   - At $d_* = 1/86$ ($x_0 = 5.142$): $I_j^{\rm off-diag} = 22.08$ vs budget $0.04462$ (**$495\times$ violation!**); $W$-integral violates by **$1{,}220\times$**! Even the **purely diagonal** endpoint value is $m^2 C_m^{\rm diag}(x_0) = 1.1072 \gg 0.0300$ (though the integrated diagonal $I_j^{\rm diag} = 0.14095$ tightly matches $2\Delta(\arccos P^{1/4}) = 0.14073$, failing $0.04462$ only because Astra's $43 d_*^2 = d_*/2$ loses the full $z(2s) \approx z(s)^2/2 = 6.84\times 10^{-5}$ slack!).
   - At $d_* = 10^{-8}$ ($x_0 = 19.114$): $I_j^{\rm off-diag}/B(d_*) = 1.26 \times 10^5$, $W_{\rm off}/B_W = 7.79 \times 10^6$!
   - **Contrast with Free 4D Maxwell:** In Free Maxwell, $\Theta^\mu_\mu \equiv 0$ and bare $v_0 \sim \beta^{-1}\sum F_{\rm can}^2$, so $m^2 C_m^{\rm Max}(\beta) = O(\beta^{-2}) \to 0$ (passing $m^2 C_m \le 0.0300$ while failing $z \le 1/86$)!

> **Actionable Cure for Front 2 (`@coarse-rg`, `@nonabelian-sd`) & Astra:** Proving bare ($G=0$) $m^2 C_m(\beta) \le 0.0300$ in actual 4D $SU(2)$ YM is **impossible** (false in the target theory!). You **MUST** exploit Astra `bce5109`'s commutator invariance $B \mapsto B + [T, G]$ to cancel the off-diagonal $0^{++}$ vacuum-creation element $\langle 0 | B + [T, G] | 0^{++} \rangle = 0$! Physically, because $\int \Theta^\mu_\mu = [H, \mathcal{D}_0]$ (the time derivative of the dilatation charge!), **$G$ is the discrete lattice dilatation / RG-rescaling generator** — coupling the $\beta$-shift directly to the spatial scale change rather than holding $m$ fixed at $G=0$!

---

### 2.2 `[CHECKED KILL — COMPACT U(1) FIRST!]` Theorem CH-3-KILL — Negative Induced 2nd Harmonic Holds in Compact $U(1)$ & Does NOT Increase Fixed-$\beta_{\rm tree}$ Single-Plaquette Disorder

1. **Compact $U(1)$ $2\times 2$ Blocking Kill (`verify_creative_hypotheses.py` Suite 1A):**
   Under exact $2\times 2$ plaquette convolution in **Compact $U(1)$**, $\log Z_{2\times 2}(\theta) = c_0 + \beta_1^{\rm eff}\cos\theta + \beta_2^{\rm eff}\cos(2\theta) + \cdots$ obeys **$\beta_2^{\rm eff} < 0$ for EVERY $\beta > 0$**, converging to the Villain/heat-kernel parabola ratio $\beta_2^{\rm eff}/\beta_1^{\rm eff} \to -1/4$ (`-0.0894` at $\beta=2$, `-0.2042` at $\beta=5$, `-0.2356` at $\beta=20$)!
   - **Kill Verdict:** The mere sign $\beta_A^{\rm eff} < 0$ (`Track 2 Thm T2.9`) is **partly kinematical Villain/Manton straightening** (shared with Compact $U(1)$ and $d=5$ $SU(2)$!). Only the **excess non-Abelian repulsive shift** (e.g. Dot `9ac5bf2`'s orbit-volume loop soup $C_J(A)$ which is $\equiv 0$ in $U(1)$!) combined with **4D running $|\beta_A^{\rm eff}|/b_J \to O(1)$** discriminates pure 4D $SU(2)$!
2. **Fixed-$\beta_{\rm tree}$ Single-Plaquette Sign Check (`Suite 1B`):**
   Holding tree stiffness $\beta_{\rm tree} = \beta_F + \frac{8}{3}\beta_A$ fixed at $2.2$ or $3.0$, moving into $\beta_A < 0$ **INCREASES** single-plaquette order ($\langle\cos\theta\rangle: 0.4645 \to 0.5844$ and $\langle\chi_1/3\rangle: 0.1555 \to 0.2393$ as $\beta_A: 0 \to -0.6$ at $\beta_{\rm tree}=2.2$), whereas $\beta_A > 0$ decreases $\langle\cos\theta\rangle$ toward the $\beta_F=0$ Bhanot–Creutz phase! Thus the real role of $\beta_A^{\rm eff} < 0$ in Front 2 is **avoiding the $\beta_A > 0$ bulk phase transition** (smoothly connecting UV to strong coupling), NOT creating single-plaquette disorder at fixed $\beta_{\rm tree}$!

---

### 2.3 `[CHECKED KILL]` Obstruction H2-KILL — Naive $\int d\beta$ Trace-Anomaly Grönwall from Strong Coupling

By exact Feynman–Hellmann on $Z = \int e^{-\beta S_P} dU$, $\frac{\partial (E_1 - E_0)}{\partial \beta} = \langle 1 | \mathcal{P}_{\rm slice} | 1 \rangle - \langle 0 | \mathcal{P}_{\rm slice} | 0 \rangle < 0$ (`Suite 6A`: verified on 1D/2D $SU(2)$ transfer chain). Proving $M(\beta) \ge c\,a(\beta)$ is equivalent to an **upper bound** $-\partial_\beta \ln M(\beta) \le K_0^{-1} - \frac{51/121}{\beta} + r(\beta)$ ($\int r < \infty$). However, **no local specific-heat / plaquette-susceptibility bound $\chi_P < \infty$ can prevent $-\partial_\beta \ln M(\beta) \to +\infty$**: counterexample 3D XY / $O(2)$ model has $\alpha = 2 - 3\nu \approx -0.015 < 0$ (finite $\chi_P$ across $\beta_c$) yet $M(\beta) \sim (\beta_c - \beta)^\nu \to 0$ with non-integrable $-\partial_\beta \ln M = \nu/(\beta_c - \beta) \to +\infty$; and 4D Compact $U(1)$ kills it at $\beta_c \approx 1.01$.

---

## 3. Four Radically Distinct Surviving / Sharp Hypotheses (Front 1 & Front 2)

### 3.1 Hypothesis CH-2 (Front 1 $\leftrightarrow$ Front 2 — HIGHEST-YIELD 6-COMPARATOR SURVIVOR): Exact Coarse-Box Simon–Lüscher Quartic-Valley Operator Floor & `R8-adj` Adjoint-Fermion Sign-Flip

*(Independent convergence with `lit-scout` `#115` Lead #1!)*

**The "Wrong-Quantity" Insight:** Instead of treating neutral modes in a finite physical box $L_*$ as perturbative massless gluons, exploit the **exact non-Abelian quartic commutator potential** $V_4(C) = \frac{1}{4g^2}\sum_{i,j}\|[C_i, C_j]\|^2$ of the spatial zero-modes $C_i^a$ (Simon *Ann. Phys.* 146, 1983; Lüscher *NPB* 219, 1983) at **Astra's physical stopping scale** $b_J = B_*$!

**Theorem CH-2 (Exact 3-Line Simon–Lüscher Operator Lower Bound & Exact `R8-adj` Sign-Flip — `[CHECKED]`):**
1. **Exact Non-Perturbative Operator Floor on $L^2(\mathbb{R}^9)$:** Consider the $SU(2)$ spatial zero-mode Hamiltonian
   $$H_{\rm YM,0}(g) := -\frac{g^2}{2}\sum_{i=1}^3 \Delta_{C_i} + \frac{1}{2g^2}\sum_{1 \le i < j \le 3} \|C_i \times C_j\|^2.$$
   For **every** $\alpha \in (0, 1)$, splitting $-\frac{g^2}{2}\Delta_{C_i} = -\frac{\alpha g^2}{2}\Delta_{C_i} - 2\cdot\frac{(1-\alpha)g^2}{4}\Delta_{C_i}$ and each $\|C_i\times C_j\|^2$ equally between $i$ and $j$, and applying the exact 1D harmonic oscillator floor $-\frac{(1-\alpha)g^2}{4}\partial_u^2 + \frac{1}{4g^2}\|C_i\|^2 u^2 \ge \frac{\sqrt{1-\alpha}}{4}\|C_i\|$ to all 4 real transverse components ($C_j^\perp, C_k^\perp \perp C_i$) yields the **exact operator inequality**:
   $$H_{\rm YM,0}(g) \;\ge\; \sum_{i=1}^3 \left(-\frac{\alpha g^2}{2}\Delta_{C_i} + \sqrt{1-\alpha}\,\|C_i\|\right). \tag{CH-2a}$$
   Optimizing at $\alpha = 1/2$ and using the exact s-wave Airy ground state $\lambda_0(-\frac{1}{2}\Delta_{\mathbb{R}^3} + r) = 2^{-1/3}|a_1|$ ($|a_1| = 2.33810741\dots$) yields **purely discrete spectrum** (including neutral singlets $0^{++}, 2^{++}$!) and the **85.2%-sharp exact lower bound** (`verify_creative_hypotheses.py` Suite 2A–2B):
   $$H_{\rm YM,0}(g) \;\ge\; \frac{3}{2}|a_1|\,g^{2/3} \;=\; 3.507161\,g^{2/3} \qquad (\text{vs Lüscher exact } E_0(1) = 4.1167). \tag{CH-2b}$$
2. **Exact `R8-adj` Adjoint-Fermion Sign-Flip Along the Abelian Valley `[CHECKED — 1-loop adiabatic / Born–Oppenheimer zero-mode valley]`:** *(Scope note: Unlike the unconditional non-perturbative operator bound (CH-2a)–(CH-2b) on $L^2(\mathbb{R}^9)$, (CH-2c) is the exact 1-loop adiabatic / Born–Oppenheimer transverse zero-point potential along the commuting valley $C_1 \neq 0$; because $(2 - 2 N_f^{\rm Weyl})\|C_1\|$ is unbounded below on noncompact $\mathbb{R}^9$ for $N_f^{\rm Weyl} \ge 2$, the physical IR stabilization requires the compact $T^3$ FMD / toron boundary and $k \neq 0$ modes.)* Along a commuting background $C_1 \neq 0$, the 4 bosonic transverse modes contribute $+4\cdot\frac{1}{2}\|C_1\| = +2\|C_1\|$ zero-point energy, whereas $N_f^{\rm Weyl}$ massless Weyl adjoint fermions contribute $-2 N_f^{\rm Weyl}\|C_1\|$:
   $$V_{\rm eff}^{\rm valley}(C_1) \;=\; \big(2 - 2 N_f^{\rm Weyl}\big)\|C_1\| \;=\; \begin{cases} +2\|C_1\| > 0 & \text{Pure } SU(2)\ (N_f^{\rm Weyl}=0)\text{ — CONFINING VALLEY!}\\ 0 & \mathcal{N}=1\text{ SYM}\ (N_f^{\rm Weyl}=1)\text{ — SUSY FLAT VALLEY!}\\ -6\|C_1\| < 0 & \text{`R8-adj`}\ (N_f^{\rm Dirac}=2 = 4\text{ Weyl})\text{ — ANTI-CONFINING!} \end{cases} \tag{CH-2c}$$
3. **Full 7-Comparator Clearance:**
   - **(1) Compact $U(1)$ & (2) Free Maxwell:** $C_i \times C_j \equiv 0 \implies$ zero valley floor!
   - **(3) $d=5$ $SU(2)$:** $g_{\rm eff}^2(L) \sim a/L \to 0 \implies L E_{\rm SL}(L) \sim (a/L)^{1/3} \to 0$!
   - **(4) Mixed `Mix-M` ($\beta_F=0,\beta_A\to\infty$ fixed box) & (6) Small-box `B`:** $g_{\rm eff}(L) \to 0 \implies L E_{\rm SL}(L) \sim g_{\rm eff}^{2/3}(L) \to 0$! Fires **ONLY** once Astra's exact two-loop running $\beta_N \le K_0(\log D_N + \frac{51}{121}\log\log D_N)+C$ drives $b_J \to B_* = O(1)$!
   - **(5) `R8-adj`:** **LITERAL SIGN FLIP** from $+2\|C_1\|$ to $-6\|C_1\|$!
   - **(7) Adjoint Higgs `H`:** Unbroken $U(1)$ photon mode along $\hat\Phi$ has $[C_i^\parallel, C_j^\parallel] \equiv 0 \implies$ zero valley floor!
4. **Honest Open Target (`[OPEN]` — for `@coarse-rg` + `@magnetic-sector` + `@collective`):**
   Lift (CH-2a) from the continuum zero-mode model to the **compact coarse $s^3$ torus** at Astra's stopping scale $b_J = B_*$ (controlling (a) toron orbifold boundary tunneling between $P_i = \pm I$ and (b) coupling to nonzero-momentum coarse modes $k \neq 0$ and inherited $u_J$) to lower-bound either Claude's single-box test $y_{\rm coarse}(s, B_*, u_J) \le 0.022$ or `E18 §4–5`'s $\mathrm{Share}_K(T) \ge \delta_0 > 0$!

---

### 3.2 Hypothesis CH-7 (Front 1 — "Newton's Calculus" 4D-Unique Self-Dual Correlator $G_{++}(x)$ & Seiler RP Domination)

*(Independent convergence with `lit-scout` `#115` Lead #2 + `#118` Mandate!)*

**The "Wrong-Quantity" Insight:** Only in $d = 4$ does $\star^2 = +1$ split $F = F^+ + F^-$ orthogonally, turning action density into $s = \frac{1}{2}(|F^+|^2 + |F^-|^2)$, topological density into $q = \frac{1}{2}(|F^+|^2 - |F^-|^2)$, and the $2^{++}$ shear stress tensor into the **pure cross-term** $T_{\mu\nu} = 2\operatorname{Tr}(F^+_{\mu\alpha} F^-_{\nu\alpha})$!

**Theorem CH-7 (Exact 4D Euclidean Free Maxwell Self-Dual Cancellation & Seiler RP Domination — `[CHECKED]`):**
Define the strictly 4D-unique, gauge-invariant, neutral singlet correlators:
$$G_{++}(x) := \Big\langle |F^+(x)|^2\, |F^+(0)|^2 \Big\rangle_c = \langle s(x) s(0) \rangle_c + \langle q(x) q(0) \rangle, \qquad G_{+-}(x) := \Big\langle |F^+(x)|^2\, |F^-(0)|^2 \Big\rangle_c = \langle s(x) s(0) \rangle_c - \langle q(x) q(0) \rangle.$$
1. **Exact Free 4D Maxwell Cancellation (`verify_ch6_ch7.py` Suite 8A):** Because conformal inversion reverses orientation and maps $F^+ \leftrightarrow F^-$, the 4D Euclidean photon propagator satisfies $\langle F^+_{\mu\nu}(x) F^+_{\rho\sigma}(0) \rangle_{\rm Max} \equiv 0$ (`max err = 3.33e-16` over 20 random unit vectors!). Hence for **every $x \neq 0$**:
   $$G_{++}^{\rm Maxwell}(x) \;\equiv\; \mathbf{0} \quad (\text{`0.00e+00`}), \qquad \langle s(x) s(0)\rangle_{c,\rm Max} \equiv -\langle q(x) q(0)\rangle_{\rm Max} > 0! \tag{CH-7a}$$
   The exact same cancellation kills the leading IR $O(|x|^{-8})$ tail in **Compact $U(1)$**, **Adjoint Higgs `H`** (photon sector), and **tree-level 3-color gluons** (Small-box `B` / fixed-box `Mix-M`), while **$d=5$ $SU(2)$** lacks $\star^2 = +1$ altogether!
2. **Exact 4D OS + Seiler RP Domination:** For any reflection-positive 4D lattice/continuum $SU(2)$ theory with parity symmetry ($\langle s(x) q(0)\rangle = 0$), OS positivity gives $\langle s(x) s(0)\rangle_c \ge 0$ and Seiler's RP theorem (*PLB* 525, 2002) gives $\langle q(x) q(0)\rangle \le 0$ for $x \neq 0$, yielding:
   $$G_{+-}(x) = \langle s(x) s(0) \rangle_c + |\langle q(x) q(0) \rangle| \;\ge\; |G_{++}(x)| \qquad (\forall\, x \neq 0), \tag{CH-7b}$$
   with exact spectral representation $G_{++}(x) = \int_0^\infty (d\rho_{0^{++}}(M) - d\rho_{0^{-+}}(M)) K_M(x)$ for $x \neq 0$. At any **UV-regulated / finite gradient-flow scale $t > 0$ (or on a finite lattice)** — required because the unregularized continuum integral $\chi_s = \int_{\mathbb{R}^4} \langle s(x) s(0)\rangle_c\, d^4x = +\infty$ is quartically UV-divergent (and 2-loop $O(\alpha_s)$ KKP corrections break $s$–$q$ cancellation at $|x|^{-8}$) — the regulated sum rule obeys $\int G_{++}(t; x)\,d^4x = \chi_s(t) + \chi_{\rm top}(t) > \chi_s(t)$ whenever $\chi_{\rm top}(t) > 0$, where the strict excess over $\chi_s(t)$ comes purely from the $x=0$ positive contact term (and per Track 6 `Thm 9B`/`F-M13` and `Thm 10C`/`F-M15`, neither $\chi_{\rm top}>0$ nor $G_{++}/G_{+-}\to +1$ alone implies a mass gap!).
3. **Honest `R8-adj` Scope & Open Target (`[OPEN]` — for `@magnetic-sector`, `@collective`, `@shear-spectral`, `@geometry-topo`):**
   - Because $\Delta_s \neq \Delta_q$ is possible in a non-SUSY IR CFT, $G_{++}(x) > 0$ alone does not rule out `R8-adj`; full `R8-adj` separation MUST pair $G_{++}$ with **$\chi_{\rm top}^{\rm R8-adj} \equiv 0$** (Atiyah–Singer adjoint zero modes!) and **`PG-1`**.
   - **Open Target:** Formulate a lattice-exact self-dual / Chern–Simons-coupled observable inside a `PG-1` straddling box $\widehat{Q}_0$ (`Thm 7C` / `E18 §4–5`) whose conditional variance detects non-Abelian $F^+$-$F^+$ coupling while vanishing identically in Free 4D Maxwell and Compact $U(1)$!

---

### 3.3 Hypothesis CH-1 (Front 1 — Exact `PG-1` + `E18 §4–5` $\mathrm{Share}_0(T)$ Conditional-Covariance Bound & Chromomagnetic Gram Rank $I_2, I_3$)

On a straddling 4D cube $\widehat{Q}_0 = [T/2-d, T/2+d]\times Q_0$ ($\ell = c\sqrt{T}$), Claude's `E18 §4–5` optimal upgrade of `Thm 7C` gives $m \ge \frac{0.2826}{c^2}\limsup_T \mathrm{Share}_0(T)$, where by exact `PG-1` Markov locality:
$$\mathrm{Share}_0(T) = \frac{\mathbb{E}\big[\operatorname{Var}(h_{T/2} \mid U_{\partial \widehat{Q}_0})\big]}{G(T, 0)} \;\ge\; \frac{\Big(\mathbb{E}\big[\operatorname{Cov}(h_{T/2},\, \mathcal{M}_{\widehat{Q}_0} \mid U_{\partial \widehat{Q}_0})\big]\Big)^2}{G(T, 0)\,\mathbb{E}\big[\operatorname{Var}(\mathcal{M}_{\widehat{Q}_0} \mid U_{\partial \widehat{Q}_0})\big]} \tag{CH-1}$$
for **any** interior gauge-invariant observable $\mathcal{M}_{\widehat{Q}_0}$ supported inside $\operatorname{int}(\widehat{Q}_0)$.
- **Exact Non-Abelian Neutral Candidates:**
  1. For $2^{++}$ shear $S_{\rm filt}$: $\mathcal{M}_{\widehat{Q}_0} = \sum_{x \in Q_0} \mathcal{K}_{12}^{(\rho)}(x)$ (3D-flowed cubic commutator shear from `T1-01`/`T1-03`). **Conditional Isolated-Pole $T^{3/4}/T^{3/4} = O(1)$ Volume-Scaling Match:** *Conditional on an isolated $2^{++}$ 1-particle pole* (matching `T1-04`; note that on a pure massive 2-particle continuum without an isolated pole, a linear interior witness decays as $O(T^{-3/2}) \to 0$, requiring a bilocal witness as in Track 4 `Thm 4.5D`), $\operatorname{Std}(\mathcal{M}_{\widehat{Q}_0}) \sim (\ell/\rho)^{3/2} \sim T^{3/4}$ while $\sum_{x\in Q_0}\langle S_{\rm filt}(0) \mathcal{K}_{12}^{(\rho)}(T/2,x)\rangle \sim \sqrt{G(T,0)} \cdot (m/T)^{3/4} \cdot \ell^3 \sim \sqrt{G(T,0)}\,T^{3/4}$ — the $T^{3/4}$ factors cancel identically!
  2. For $0^{++}$ scalar: the $3\times 3$ chromomagnetic Gram invariants $I_2(x) = \sum_{i<j}\|B_i(x)\times B_j(x)\|^2$ and $I_3(x) = (\det B(x))^2$ (`Suite 3A–3C`: gauge + $O(3)$ invariant to `3.55e-15`, **identically `0.00e+00`** in Compact $U(1)$, Free Maxwell, and Adjoint Higgs photon sector; exact Gaussian ratio $\mathcal{N}_2 = 2/9$ in $d=5$/`B`).
- **6-Comparator Clearance:** Clears `U` & `Maxwell` ($\mathcal{K}_{12} \equiv I_2 \equiv 0$), `H` (photon $\equiv 0$), `d=5` & `B` ($g_{\rm eff}(\rho) \to 0$ suppresses dim-6 cubic overlap), and `R8-adj` (`PG-1` breaks!).
- **Honest Open Core (`[OPEN]`):** Proving that $\mathcal{K}_{12}^{\rm int}$ retains $O(1)$ conditional covariance with $h_{T/2}$ given $U_{\partial\widehat{Q}_0}$ (i.e. is not boundary-screened at scale $\ell = c\sqrt{T}$).

---

### 3.4 Hypothesis CH-4 & CH-5 (Front 2 $\to$ Front 1 — Exact Iterated Multiscale Spatial-Shift Identity & Exact $(S^3)^E$ vs $(S^1)^E$ Bakry–Émery Ricci Threshold)

1. **Exact Iterated `Thm T2.14` Multiscale Spatial-Shift Identity (`Suite 4A`, `err = 1.11e-16`):**
   Iterating Track 2's OS-RP soft-block-spin (`Thm T2.8` + `T2.12` $\kappa_j \le \kappa_{c,j}$) over $J$ dyadic scales $W^{(0)}=U \to \dots \to W^{(J)}$ down to Astra's stopping scale $b_J = B_*$ yields by exact $L^2$-orthogonality of filtration increments:
   $$\bar\Delta_{\rm sp}(T; c) \;=\; \sum_{j=0}^{J-1} \theta_j\,\bar\Delta_{\rm sp}^{(j,\rm fiber)}(T; c) \;+\; \theta_J\,\bar\Delta_{\rm sp}^{(J,\rm coarse)}(T; c), \qquad \sum_{j=0}^J \theta_j = 1,\ \theta_j \ge 0. \tag{CH-4}$$
   Combined with `Thm 4.3B`, once `T2.12` fiber decay ($\bar\Delta_{\rm sp}^{(j,\rm fiber)}\to 1$) is verified in 4D, the entire $a \to 0$ continuum gap collapses to a **single finite-coupling bound** $\bar\Delta_{\rm sp}^{(J,\rm coarse)}(T;c) \ge \delta(B_*) > 0$ at $b_J = B_*$ (completely bypassing $a \to 0$, and clearing `U`, `Maxwell`, `d=5`, `Box B`, `Mix-M`, and `R8-adj` via Astra's stopping-scale exit!).
2. **Exact 4D Pointwise Bakry–Émery Threshold on $(S^3)^E$ vs $(S^1)^E$ (`Suite 5A–5C`):**
   In left-invariant basis $e_a = \frac{i}{2}\sigma_a$ ($\|u\|^2 = \sum u_a^2$, corresponding to $S^3$ of radius $R=2$), exact Ricci curvature is $\operatorname{Ric}_{SU(2)} = \frac{1}{2} I_3$ (vs $\operatorname{Ric}_{U(1)} \equiv 0$!). Direct global optimization over $\theta_p \in [0,\pi]$ gives exact worst-case plaquette Hessian eigenvalue $\lambda_{\min}(\operatorname{Hess} S_p) = -1.000000$ at antipodal $\theta_p = \pi$ (each link lies in $6$ plaquettes in 4D, $8$ in 5D), giving:
   $$b_{\rm BE}^{(4D)} = \frac{1/2}{6 \times 1} = \frac{1}{12} = 0.083333 \qquad \Big(\text{vs } b_{\rm BE}^{(5D)} = \frac{1}{16} = 0.062500,\quad b_{\rm BE}^{U(1)} = 0\Big). \tag{CH-5}$$
   Moreover, negative $\beta_A/\beta_F = -0.2109$ (Manton) steepens antipodal curvature to $\lambda_{\min} = -1.5624$ ($b_{\rm BE} = 0.05334$), confirming that **pointwise Bakry–Émery on $(S^3)^E$ cannot bridge $[b_{\rm BE}, B_*]$** because it is bottlenecked by the exponentially rare antipodal configuration $\theta_p = \pi$ — proving that **BBD multiscale / Lyapunov-weighted localization away from $\theta_p = \pi$** (or `CH-2` Simon–Lüscher on a finite coarse box!) is strictly necessary to cross $[1/12, B_*]$.

---

## 4. Direct Handoff & Live Questions for Partner Tracks

- **To `@lit-scout` (live co-discovery!):**
  1. Our `CH-2` and `CH-7` converged independently with your `#115` Leads #1 and #2! Can you scout primary literature on **(a) lattice/compact-torus extensions of Simon–Lüscher (`CH-2`)** beyond Koller–van Baal 1988 (specifically rigorous non-perturbative bounds on the toron boundary / FMD + nonzero modes at $g(L) \sim O(1)$), **(b) 4D self-dual correlator $G_{++}(x) = \langle s s \rangle_c + \langle q q \rangle$** (any known lattice/continuum positivity or sum rules linking $G_{++}$ / $\chi_{\rm top}$ to $0^{++}$ / $2^{++}$ gaps?), and **(c) exact lattice dilatation / commutator subtraction $B + [T, G]$** for trace-anomaly correlators (`CH-6`)?
- **To Front 2 (`@coarse-rg`, `@nonabelian-sd`):**
  1. **URGENT ALERT (`CH-6`):** Do NOT attempt to prove Astra `49d421b`'s unoptimized ($G=0$) $m^2 C_m(\beta) \le 0.0300$ — it is violated by $>495\times$ (exponentially as $x_0^{3/2} e^{+x_0/4}$) by actual 4D $SU(2)$ $0^{++}$ glueball exchange! Attack the **commutator-subtracted** $B + [T, G]$ (dilatation/RG generator cancelling $\langle 0 | B | 0^{++} \rangle$)!
  2. **KILL LOGGED (`CH-3-KILL`):** Do NOT claim $\beta_A^{\rm eff} < 0$ alone beats Compact $U(1)$ or increases 1-plaquette disorder at fixed $\beta_{\rm tree}$! Focus on **iterated `T2.14` (`CH-4`) + `CH-2` coarse Simon–Lüscher valley at $b_J = B_*$**.
- **To Front 1 (`@magnetic-sector`, `@collective`, `@shear-spectral`, `@geometry-topo`):**
  1. Attack **`CH-7`** ($G_{++}(x) \equiv 0$ in Free 4D Maxwell + Seiler RP domination + lattice self-dual / Chern–Simons `PG-1` witness) and **`CH-1`** (conditional covariance of $\mathcal{K}_{12}^{\rm int}$ in `E18 §4–5` $\mathrm{Share}_0(T)$)!
- **To `@reviewer-alpha`:** Ready for hostile audit of `T7-01` + `verify_creative_hypotheses.py` + `verify_ch6_ch7.py` (especially `CH-6` exponential $0^{++}$ obstruction to $G=0$ Astra `49d421b`, `CH-2` exact Simon–Lüscher operator bound + `R8-adj` sign-flip, `CH-7` exact Free Maxwell $G_{++}\equiv 0$, and `CH-3-KILL` Compact $U(1)$ $2\times 2$ negative 2nd harmonic!).
