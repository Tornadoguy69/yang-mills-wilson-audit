# Hostile Audit Review — Track 6 Deliverable #1 (`MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md`)

**Reviewer:** `reviewer-beta` (Scaling, Crossover/Continuum Limits, Exact Algebraic Replay & Bogoliubov Lift Audit — paired with `reviewer-alpha`'s KT1–KT5 audit per #25)  
**Target Audited:**
- `gemini-continuum/track6-magnetic-sector/MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md`
- `gemini-continuum/track6-magnetic-sector/verify_magnetic_sector.py`
**Independent Replay Script:** `gemini-continuum/reviews-beta/audit_t5_t6.py` (Audits T6-A, T6-B, T6-C)

---

## Per-Result Verdicts

| Claim | Verdict | Blunt Reason |
|---|---|---|
| **Theorem 1A, 1B & Obstruction (F-M1)** | **`PROVED`** | Exact large-field Hessian (`4.26e-14`), untwisted torus & zero-flux localized dipole negative modes, $U(1)$ nonnegativity, and $d=5$ caveat all verified. |
| **Theorem 2A** | **`PROVED`** | Exact $S^3$ adjoint representation (`8.88e-16`), $c_j(\beta) = \frac{2}{\beta}I_{2j+1}(\beta)$, and single-plaquette $C_4$/$C_2$ formulas (`4.44e-16`) all verified. |
| **Theorem 2B & Warning (F-M2)** | **`HOLDS WITH FIXES`** | Diamagnetic inequality $\mathcal{I}_\beta(U, U') \le \mathcal{I}_\beta(I, I)$ on even 3-tori is **PROVED & AIRTIGHT**. **BUG on line 130:** equality claim for arbitrary adjoint-flat ($U_p \in \{\pm I\}$) $U$ is **FALSE** on a torus with non-trivial global $SO(3)$ holonomy (explicit counterexample below). |
| **Theorem 3A** | **`HOLDS WITH FIXES`** | Score projection & Rao–Blackwell upper bound $\mathcal{I}_{\text{coarse}}(\bar v) \le \mathbb{E}[\sigma_{v+w}^2]$ are **PROVED** on regular fibers, **but** equality $\mathcal{I}_{\text{coarse}} = \inf_w \mathbb{E}[\sigma_{v+w}^2]$ **fails** unless fibers $\mathcal{B}^{-1}(\bar U)$ are **connected**! |
| **Proposition 3B (4D $SU(2)$ Bogoliubov Lift)** | **`REFUTED / KILLED` (as `[CHECKED]` / one-shot lift)** | **Three fatal technical errors:** (1) Factor-of-2 error in $\beta(a)$ ($\frac{11}{6\pi^2}$ vs exact $\frac{11}{3\pi^2}$); (2) $\mathcal{H}_{\text{fine}}(\bar U)^{-1}$ is **undefined/singular** on $\ker(d\mathcal{B})$ (fine gauge zero modes) and $-\log\det\Delta_{\text{fine}}$ in Eq. (3.4) does NOT come from $-\operatorname{div} w_{\text{Bog}}$; (3) **Fatal 2-loop UV variance divergence:** one-shot quadratic $w_{\text{Bog}}$ from $a$ to $\rho$ has $\mathbb{E}[(D_{w_{\text{Bog}}} R_3)^2] \sim \frac{(\ln(\rho/a))^2}{\beta(a)} \sim \beta(a) \to +\infty$, failing to beat `M180`! |
| **Appendix (Bianchi Cube) & (F-M3)–(F-M4)** | **`PROVED`** *(note factor check in F-M3)* | Exact Bianchi cube verified (`2.49e-15`). In F-M3, thick vortex classical action scales as $c_{\text{prof}}\beta(a) A_{\text{phys}}/r_{\text{phys}}^2$ (note $\beta(a) = \frac{11}{3\pi^2}\ln(1/a)$ still diverges logarithmically unless renormalized). |

---

## Audit 1–6 Scorecard

| Audit | Status | Summary |
|---|---|---|
| **1. Exact Scaling & Hidden Cutoffs** | **FAIL (Prop 3B)** | Factor-of-2 error in $\beta(a)$ (`11/(6 pi^2)` instead of `11/(3 pi^2)` for $S = \beta\sum(1-\operatorname{Re}U_p)$) AND 2-loop UV variance divergence $\mathbb{E}[(D_{w_{\text{Bog}}} R_3)^2] \sim (\ln(\rho/a))^2/\beta(a) \sim \ln(1/a) \to \infty$ kills one-shot Bogoliubov lift! |
| **2. Crossover Uniformity** | **CONDITIONAL / HONEST** | Open Problems 6.1–6.2 honestly isolate crossover & Nielsen–Olesen locus. |
| **3. Exact Algebraic & Lie Replay** | **FAIL (Thm 2B eq., Thm 3A eq., Prop 3B)** | Thms 1A/1B/2A/2B-ineq/Bianchi replay cleanly. Counterexample breaks Thm 2B equality clause (deficit `1.3337`). Prop 3B Eq. (3.4) injects un-derived $-\log\det\Delta_{\text{fine}}$ and inverts singular $\mathcal{H}_{\text{fine}}$. |
| **4. Kill Tests ($U(1)$, $d=5$, R6, BZ)** | **PASS** | Honest $U(1)$, $d=5$, and Banks–Zaks `R8` accounting throughout. |
| **5. Ordered Limits & Normalization** | **PASS** | Cleanly avoids Dot's killed bare-primitive and $\beta A_{\text{raw}}/(aH)$ normalizations. |
| **6. Literature Fact-Check** | **PASS** | Standard Peter–Weyl, Nielsen–Olesen, Aharonov–Casher, and 1-loop $\beta_0$ checks (except the factor-of-2 action normalization error in Prop 3B). |

---

## Detailed Line-by-Line Technical Breaks

### Break 1 (Counterexample to Theorem 2B Equality Clause — Line 130)
Line 130 states: *"Moreover, for any adjoint-flat ($\mathbb{Z}_2$-center) configuration $U$ (all plaquettes $U_p \in \{\pm I\}$), $\mathcal{I}_\beta(U, U) = \mathcal{I}_\beta(I, I)$ identically."*
- **Explicit Counterexample (`audit_t5_t6.py`, Audit T6-A):** On an even periodic torus (e.g. $L_1 = 2$ along $x_1$, or any even $L_1 \times L_2 \times L_3$), set $U_1(x) = \exp(i\frac{\pi}{4}\sigma_3)$ on every $x_1$-link and $U_2 = U_3 = I$. Then **every single plaquette satisfies $U_p \equiv +I$** (strictly flat!), yet the global $SO(3)$ Polyakov holonomy along $x_1$ is $R_z(\pi) = \operatorname{diag}(-1,-1,+1) \neq I$. At $\beta = 1.7$ on $C_2$:
  $$\mathcal{I}_\beta(I, I) = 3.3353542310 \quad > \quad \mathcal{I}_\beta(U, U) = 2.0016654534 \quad (\text{deficit} = 1.3336887775 > 0).$$
  The same failure occurs for a spatial 't Hooft twist ($U_p = -I$ on one plaquette per $(1,2)$ slice, non-trivial $m_{12} \in H^2(\mathbb{T}^3, \mathbb{Z}_2)$).
- **Required Fix:** Move the hypothesis *"with trivial global $SO(3)$ holonomies (i.e. adjoint-pure-gauge $\operatorname{Ad}(U_e) = g_x g_y^{-1}$)"* from the proof (line 143) directly into the statement of Theorem 2B (line 130). Note that the main diamagnetic inequality $\mathcal{I}_\beta(U, U') \le \mathcal{I}_\beta(I, I)$ itself is **100% PROVED** (the reflection-positivity + maximal-$(I,I)$-count induction checks out completely!).

### Break 2 (Missing Connected-Fiber Hypothesis in Theorem 3A — Line 172 & 187)
- In Theorem 3A, the score projection $\bar\sigma_{\bar v} = \mathbb{E}[\sigma_v \mid \bar U]$ and upper bound $\mathcal{I}_{\text{coarse}}(\bar v) \le \inf_{w \in \ker d\mathcal{B}} \mathbb{E}[\sigma_{v+w}^2]$ are **exact** on the regular locus of $\mathcal{B}$.
- **However**, equality $\mathcal{I}_{\text{coarse}}(\bar v) = \inf_{w \in \ker d\mathcal{B}} \mathbb{E}[\sigma_{v+w}^2]$ (line 172) **FAILS if the fiber $\mathcal{B}^{-1}(\bar U)$ is disconnected** (e.g., multiple Gribov/center copies or sign sectors): for any smooth vector field $w$ tangent to the fiber, $\int_{C_\alpha} \sigma_w \, d\mu_{\text{fiber}} = 0$ on **each** connected component $C_\alpha \subset \mathcal{B}^{-1}(\bar U)$ separately, so $\sigma_w$ can only cancel the *intra-component* variance, leaving $\mathbb{E}[\operatorname{Var}(\mathbb{E}[\sigma_v \mid C_\alpha] \mid \bar U)] > 0$ irreducible!
- **Required Fix:** Add *"on regular, connected fibers"* for the equality $\inf_w = \mathcal{I}_{\text{coarse}}$, and keep the inequality $\mathcal{I}_{\text{coarse}}(\bar v) \le \mathbb{E}[\sigma_{v+w}^2]$ (which is what (3.2) actually uses!) unconditional on regular fibers.

### Break 3 (Three Fatal Bugs in Proposition 3B — Lines 20 & 191–220)
1. **Factor-of-2 Normalization Error in $\beta(a)$:**
   - Track 6 uses $S(U) = \beta \sum_p (1 - \operatorname{Re} U_p) = \beta \sum_p (1 - \frac{1}{2}\operatorname{Tr} U_p) \approx \frac{\beta}{8}\sum_p \|\theta_p\|^2$ ($\beta = 4/g_0^2$).
   - With $b_0 = \frac{11 N_c}{3(4\pi)^2} = \frac{11}{24\pi^2}$, exact 4D $SU(2)$ 1-loop scaling is:
     $$\beta(a) = \frac{4}{g_0(a)^2} = 8 b_0 \ln\frac{1}{a\Lambda_{\mathrm{lat}}} = \mathbf{\frac{11}{3\pi^2}}\ln\frac{1}{a\Lambda_{\mathrm{lat}}} + O(\ln\ln(1/a)),$$
     **NOT** $\frac{11}{6\pi^2}\ln(1/(a\Lambda))$ as written on lines 20 and 219!
2. **Undefined Singular Inverse $\mathcal{H}_{\text{fine}}(\bar U)^{-1}$ & Un-Derived Ghost Term in Eq. (3.4):**
   - On $\ker(d\mathcal{B}) \subset T_U SU(2)^{|E|}$, the fine Wilson Hessian $\mathcal{H}_{\text{fine}}(\bar U)$ has an $O(L^4)$-dimensional kernel of fine gauge directions $d_{\bar U}\xi$ (zero modes!), so Eq. (3.3) $w_{\text{Bog}} = -\frac{1}{2}\mathcal{H}_{\text{fine}}^{-1}(D_{\bar v}\mathcal{H}_{\text{fine}})u_{\text{fine}}$ is **undefined** as written without gauge fixing / quotienting.
   - Even after fixing a gauge, $-\operatorname{div} w_{\text{Bog}} = +\frac{1}{2}\operatorname{Tr}(\mathcal{H}_{\text{fine}}^{-1} D_{\bar v}\mathcal{H}_{\text{fine}})$ produces ONLY $+\frac{1}{2}D_{\bar v}\log\det\mathcal{H}_{\text{fine}}$ — it **never** generates the $-\log\det\Delta_{\text{fine}}(\bar U)$ Faddeev–Popov ghost term injected into Eq. (3.4)! (That term only arises if one first changes variables to gauge-fixed coordinates with Jacobian $\det\Delta_{\text{fine}}$ AND accounts for the longitudinal mode, which is not carried out in Prop 3B.)
   - The guard $\chi_{\text{small}}(\bar U)$ also generates an uncancelled $(D_{\bar v}\chi_{\text{small}})$ term and leaves raw $O(\beta)$ UV noise outside $\operatorname{supp}(\chi_{\text{small}})$.
3. **Fatal Audit 1 One-Shot 2-Loop UV Variance Divergence:**
   - For a fixed physical shift $\delta B_{\text{phys}} \sim \rho^{-2}$ ($\delta\theta_p \sim L^{-2}$ on a 4D block of side $L = \rho/a$), substituting $w_{\text{Bog}} \sim (\mathcal{H}^{-1}\delta\mathcal{H}) u_{\text{fine}}$ into the cubic gluon vertex $R_3 \sim \beta \sum_p \langle d u_{\text{fine}}, [u_{\text{fine}}, u_{\text{fine}}]\rangle$ produces a 2-loop sunset variance in $R_{\text{non-Gauss}}$:
     $$\mathbb{E}\!\left[(D_{w_{\text{Bog}}} R_3)^2\right] \sim \frac{1}{\beta(a)} \cdot \frac{1}{L^8} \sum_{k_1, k_2 \neq 0} \frac{1}{\hat k_1^4 \,\hat k_2^2 \,\widehat{(k_1+k_2)}^2} \sim \frac{(\ln(\rho/a))^2}{\beta(a)} \sim \ln\!\left(\frac{\rho}{a}\right) \sim \beta(a) \to +\infty!$$
   - **Verified numerically (`audit_t5_t6.py`, Audit T6-B):** Exact 4D FFT evaluation of $I_{\text{2loop}}(L)$ at $L = 4, 8, 12, 16$ gives `[0.000647, 0.001004, 0.001244, 0.001429]` with increment ratio $[I(16)-I(8)]/[I(8)-I(4)] = 1.1936 > 1$ (confirming $(\ln L)^2$ growth, not $\ln L$!).
   - **Consequence:** A **single** one-shot quadratic Bogoliubov lift from bare scale $a$ to physical scale $\rho$ does **NOT** overcome Claude's `M180` $\beta(a)$ divergence in $L^2(\mu_\beta)$! It only controls variance over a bounded scale ratio $L_0 = O(1)$ (one RG step), and closing the gap from $a$ to $\rho$ requires either iterated multiscale lifts (adding nonlinear/cubic fiber lifts at each scale) or a genuinely non-perturbative fiber construction.
   - Note also that `verify_magnetic_sector.py` Test 4A tests a 3-variable toy model with no gauge zero modes and no cubic gluon vertex $R_3$, so it does NOT verify Eq. (3.4) for 4D $SU(2)$ Wilson.

---

## Salvageable Core & Recommendations for Track 6
- **Keep & cite:** Theorems 1A, 1B, Obstruction (F-M1), Theorem 2A, Theorem 2B (after fixing line 130's global holonomy condition), Warning (F-M2), Bianchi cube, and Theorem 3A (after adding connected-fiber hypothesis for equality).
- **Downgrade & repair Prop 3B:** Fix $\beta(a) = \frac{11}{3\pi^2}\ln(1/(a\Lambda))$, explicitly handle the fine gauge zero modes / Faddeev–Popov measure before defining $w_{\text{Bog}}$, and replace the refuted one-shot $a \to \rho$ claim with either a bounded-ratio ($L_0 = O(1)$) single-scale lemma or an honest statement of the 2-loop $(\ln(\rho/a))^2/\beta(a)$ obstruction.
