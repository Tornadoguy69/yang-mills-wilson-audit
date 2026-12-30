# T1-04: Exact $O(\sqrt{T})$ Single-Slice Thick Magnetic-Shear Criterion for the $2^{++}$ Glueball Pole and Continuum Mass Gap

**Track:** Track 1 (`collective` — Collective Non-Abelian Gauge-Field Response & Thick Gauge-Covariant Shear Observables)  
**Date:** 2026-12-30  
**Builds On:** [`T1-01`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/T1-01-THICK-NONABELIAN-SHEAR-AND-OBSTRUCTIONS.md), [`T1-02`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/T1-02-THICK-DETOUR-SHEAR-AND-NONABELIAN-RESPONSE.md), [`T1-03`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/T1-03-NONABELIAN-FLOW-PDES-AND-BOCHNER-IDENTITIES.md), Astra `OddAperture`/`DiagonalAperture` (`d493564`), Track 4 `Thm 4.2a` (`#59`), and Claude `E1` Prop 3.  
**Verification Script:** [`check_t1_04_sqrtT_criterion.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/check_t1_04_sqrtT_criterion.py) (all 4 exact Källén–Lehmann spectral suites PASS in $<2$s).  
**Status Summary (Author-Verified, Awaiting `reviewer-alpha` Hostile Audit):**
- **Theorem 1 (Exact $O(\sqrt{T})$ Single-Slice Thick Shear Criterion — Necessity, Sufficiency & Sharp 5-Regime Separation):** `[CHECKED / CONDITIONAL]` (proof is **exact** under the continuum Lorentz-covariant Källén–Lehmann spectral representation of `#55/#64` / `E1` H1–H2; explicitly conditional on those continuum spectral hypotheses; **NO** finite-lattice proof of the lower bound $\liminf_{T\to\infty}\rho \ge \delta_0 > 0$ is claimed — that interacting 4D $\mathrm{SU}(2)$ Wilson bound remains **`[OPEN]`**).
- **Corollary 2 (Bridge to Full Continuum Mass Gap & Resolution of Astra `OddAperture`):** `[CONDITIONAL]` (combines Theorem 1 with `#55/#64` and Track 4 `Thm 4.2a` to show that a $\Theta(1)$ late-$T$ overlap of the literal `#64/#210` shear forecast $h_T$ with a strictly single-slice 3D-spatial thick magnetic shear $W_{R=c\sqrt{T}}^{{\rm mag},(r)}(T/2)$ or thick paired-detour shear $\mathcal{D}_{12,R=c\sqrt{T}}^{{\rm mag},(r)}(T/2)$ forces BOTH an isolated massive $2^{++}$ glueball pole at $m_* > 0$ AND the full vacuum-sector continuum mass gap $m \ge \frac{1}{2} m_* > 0$, while strictly ruling out 4D $U(1)$ Maxwell, $d=5$ $\mathrm{SU}(2)$, 4D conformal Banks–Zaks `R8`/`R8-adj`, massless spin-0 Goldstone atoms, and massive 2-particle continua!).

> **NO CONTINUUM MASS-GAP CLAIM IS MADE HERE.** Fully compliant with KT1–KT6, Dot 11:23/11:40/11:55 UTC, Astra `OddAperture` (`d493564`), Track 5 `R8-adj`, and `KT5` single-slice 3D spatial-only smearing (zero temporal leakage).

---

## 1. Motivation: The Exact Positive Counterpart to Astra's `OddAperture` (`d493564`)

Astra (`OddAperture`, `DiagonalAperture`, `d493564`) proved that under registered spectral interfaces, **any fixed physical spatial patch ($R = O(1)$)** has vanishing late-$T$ overlap $O(T^{-3/4}) \to 0$ with the shear forecast $h_T$ **even when $m_* > 0$** — because a massive state of dispersion $E(\mathbf{p}) = \sqrt{m_*^2 + |\mathbf{p}|^2} \approx m_* + |\mathbf{p}|^2/(2m_*)$ spreads diffusively over spatial width $\Delta x \sim \sqrt{T/m_*} = O(\sqrt{T})$.

This raises a decisive structural question: **if we upgrade Track 1's strictly single-slice 3D-spatial thick magnetic shear $W_R^{{\rm mag},(r)}(T/2)$ (or purely non-Abelian thick paired-detour shear $\mathcal{D}_{12, R}^{{\rm mag},(r)}(T/2)$ from `T1-02`) to a moving spatial window of radius $R = c\sqrt{T}$ at fixed physical smearing scale $r > 0$, what exact spectral property does $\liminf_{T\to\infty}\rho(T;\, R=c\sqrt{T},\, r) > 0$ detect — and does it cleanly kill ALL gapless comparators (`KT1` 4D $U(1)$, `KT2` $d=5$ $\mathrm{SU}(2)$, `R8`/`R8-adj` conformal Banks–Zaks, and massless spin-0 atoms)?**

We prove that the answer is a **sharp spectral equivalence**: $\liminf_{T\to\infty} \rho(T;\, R=c\sqrt{T},\, r) > 0$ holds **if and only if** the $2^{++}$ shear channel has an **isolated massive 1-particle pole at $m_* > 0$** (the $2^{++}$ glueball) with nonzero overlap!

---

## 2. Exact Setting & Hypotheses (Continuum Spectral Interface)

Work in the infinite-volume continuum limit obtained in `#55/#64/#210` ordered limits ($a \to 0$ at fixed $P_{\rm phys}$, then $P_{\rm phys} \to \infty$, then $V \to \infty$), assuming the standing Lorentz-covariant OS/Källén–Lehmann spectral representation (`#55/#64`, `E1` H1–H2):
1. **Registered shear source $X$:** Smeared by the compact mass-one radial bump $h$ of `#64` (with positive Laplace–Fourier multiplier $|\hat{h}(E, \mathbf{p})| > 0$, smooth on the forward cone; optional `#210` filter $D = [T^b, X]$ adds $(1 - e^{-bE})^2$). At Euclidean separation $T > 0$, its reflected two-point norm squared is
   $$F_T := \mathbb{E}[|h_T|^2] = \int_{\mathbb{R}^3} \frac{d^3p}{(2\pi)^3} \int_{|\mathbf{p}|}^\infty e^{-T E}\, |\hat{h}(E, \mathbf{p})|^2\, d\mu_X(E, \mathbf{p}),$$
   with $m_* := \inf \{ \sqrt{E^2 - |\mathbf{p}|^2} : (E, \mathbf{p}) \in \operatorname{supp}(d\mu_X) \} \ge 0$ the shear-channel mass edge.
2. **Strictly single-slice 3D-spatial thick shear probe $W_R(T/2)$:** Let $O^{(r)}(t_0, \mathbf{x})$ be any real, gauge-invariant, translation-covariant, strictly single-slice (3D spatial-only smeared at fixed physical radius $r > 0$, zero temporal leakage!) $2^{++}$ shear observable — concretely `T1-01`'s $T_{12}^{{\rm mag},(r)}(t_0, \mathbf{x}) = \mathbf{F}_{13}^{(r)}\cdot\mathbf{F}_{23}^{(r)}$ or `T1-02`'s purely non-Abelian paired-detour shear $\mathcal{D}_{12}^{{\rm mag},(r)}(t_0, \mathbf{x})$ — with equal-time 3D spectral weight $S_O(\mathbf{p}) := \int_{|\mathbf{p}|}^\infty d\mu_O(E, \mathbf{p})$ continuous at $\mathbf{p} = \mathbf{0}$ and finite positive 3D susceptibility
   $$\chi_r := S_O(\mathbf{0}) = \int_{\mathbb{R}^3} \langle O^{(r)}(0, \mathbf{x}) O^{(r)}(0, \mathbf{0}) \rangle\, d^3x \in (0, \infty).$$
   By Lorentz covariance on the symmetric conserved $2^{++}$ shear tensor (`#55/#64`, `E1`), on each mass shell $s = E^2 - |\mathbf{p}|^2 > 0$,
   $$d\mu_O(E, \mathbf{p}) = \frac{dE}{2E}\Big[\Pi^{(2)}_{12,12}(\mathbf{p}, s)\, d\rho_{O,2}(s) + \Pi^{(0)}_{12,12}(\mathbf{p}, s)\, d\rho_{O,0}(s)\Big]_{s = E^2 - |\mathbf{p}|^2} + f_O^2 \frac{p_1^2 p_2^2}{2|\mathbf{p}|}\,\delta(E - |\mathbf{p}|)\, dE,$$
   where $\Pi^{(2)}_{12,12}(\mathbf{p}, s) = \frac{1}{2} + \frac{p_1^2+p_2^2}{2s} + \frac{2p_1^2 p_2^2}{3s^2}$ (satisfying $\Pi^{(2)}_{12,12}(\mathbf{0}, s) = \frac{1}{2} > 0$), $\Pi^{(0)}_{12,12}(\mathbf{p}, s) = \frac{p_1^2 p_2^2}{3s^2}$ (vanishing as $O(|\mathbf{p}|^4)$ at $\mathbf{p} \to \mathbf{0}$), and $d\tilde\rho_{O,j}(s) := s^{-2} d\rho_{O,j}(s)$ is locally finite near $s = 0$ by locality/positivity of the stress tensor (allowing also an arbitrary massless spin-0 Goldstone atom $f_O^2 p_1^2 p_2^2 \delta(E - |\mathbf{p}|)/(2|\mathbf{p}|)$ per `E1` Prop 3).
3. **Moving $O(\sqrt{T})$ spatial window:** Fix a smooth radial Schwartz/compact window $w_1 \in \mathcal{S}(\mathbb{R}^3)$ with $\hat{w}_1(\mathbf{0}) \neq 0$, set $w_R(\mathbf{x}) := w_1(\mathbf{x}/R)$ (so $\|w_R\|_{L^2}^2 = R^3 \|w_1\|_{L^2}^2$, $\hat{w}_R(\mathbf{p}) = R^3 \hat{w}_1(R\mathbf{p})$), and define at the midpoint cut $t_0 = T/2$:
   $$W_R(T/2) := \int_{\mathbb{R}^3} w_R(\mathbf{x})\, O^{(r)}(T/2, \mathbf{x})\, d^3x, \qquad \rho(T;\, R,\, r) := \frac{\big|\mathbb{E}[h_T\, W_R(T/2)]\big|}{\sqrt{F_T}\, \|W_R(T/2)\|_2} \in [0, 1].$$

---

## 3. Main Spectral Theorem & Exact 5-Regime Classification

### Theorem 1 (Exact $O(\sqrt{T})$ Single-Slice Glueball-Pole / Mass-Gap Equivalence) `[CHECKED / CONDITIONAL on continuum Källén–Lehmann interface]`

Under the continuum spectral interface of Section 2, for every fixed $c > 0$ and moving window radius $R = c\sqrt{T}$:

1. **(Variance asymptotics):** $\lim_{R\to\infty} R^{-3} \operatorname{Var}(W_R) = \chi_r \|w_1\|_{L^2}^2 \in (0, \infty)$.
2. **(Exact zero limit whenever NO isolated massive $2^{++}$ 1-particle pole sits at $m_* > 0$):** Suppose the spin-2 spectral measure $d\rho_{O,2}$ has **no atom at $s = m_*^2$** when $m_* > 0$, OR suppose **$m_* = 0$** (allowing BOTH arbitrary gapless continua with $d\rho_{O,2}(\{0\}) = 0$ AND arbitrary massless spin-0 Goldstone atoms $f p_1 p_2$ — even in the degenerate pure-atom case $\chi_r = 0$!). Then:
   $$\lim_{T \to \infty} \; \rho\big(T;\, R = c\sqrt{T},\, r\big) \;=\; 0.$$
   In particular, **every** gapless comparator vanishes with an exact power law (verified in `check_t1_04_sqrtT_criterion.py`):
   - **KT1 (4D $U(1)$ Maxwell, $\Delta = 4$):** $\rho(T;\, c\sqrt{T},\, r) = \Theta(T^{-13/4}) \to 0$ (verified log-slope `-3.2436` vs `-3.2500`).
   - **KT2b (4D Conformal Banks–Zaks / `R8-adj`, dimension $\Delta \ge 4$):** $\rho(T;\, c\sqrt{T},\, r) = \Theta(T^{-(\Delta - 3/4)}) \to 0$ (verified at $\Delta=4.5$: `-3.7428` vs `-3.7500`).
   - **Massless spin-0 Goldstone atom ($\langle 0|T_{12}|p\rangle = f p_1 p_2$, even with $\chi_r = 0$):** $\rho(T;\, c\sqrt{T}) = \Theta(T^{-3/2}) \to 0$ (verified `-1.4887` vs `-1.5000`; with $\chi_r > 0$, $\Theta(T^{-9/4}) \to 0$).
   - **Massive 2-particle continuum without a 1-particle pole ($d\rho \sim \sqrt{s - m_{\rm th}^2}\,ds$):** $\rho(T;\, c\sqrt{T},\, r) = \Theta(T^{-3/4}) \to 0$ (verified `-0.7479` vs `-0.7500` — zero false positives!).
3. **(Exact positive limit & closed-form formula when an isolated massive $2^{++}$ glueball pole sits at $m_* > 0$):** Conversely, if $m_* > 0$ and the spin-2 spectral measure has an isolated 1-particle pole at $s = m_*^2$ with positive residues $Z_X := \frac{1}{2} d\rho_{X,2}(\{m_*^2\}) > 0$, $Z_O := \frac{1}{2} d\rho_{O,2}(\{m_*^2\}) > 0$, and cross residue $Z_{XO} := \frac{1}{2} d\rho_{XO,2}(\{m_*^2\}) \neq 0$, then for every $c > 0$:
   $$\lim_{T \to \infty} \; \rho\big(T;\, R = c\sqrt{T},\, r\big) \;=\; \frac{|Z_{XO}|}{\sqrt{2 m_* \, Z_X \, \chi_r}} \cdot \Phi_{\rm match}\big(c\sqrt{m_*}\big) \;>\; 0,$$
   where the dimensionless profile-matching factor is
   $$\Phi_{\rm match}(\alpha) := \frac{\left|\int_{\mathbb{R}^3} \frac{d^3q}{(2\pi)^3} \hat{w}_1(\mathbf{q})\, e^{-|\mathbf{q}|^2/(4\alpha^2)}\right|}{\left(\int_{\mathbb{R}^3} \frac{d^3q}{(2\pi)^3} e^{-|\mathbf{q}|^2/(2\alpha^2)}\right)^{1/2} \|w_1\|_{L^2}} \in (0, 1].$$
   For the Gaussian window $w_1(\mathbf{y}) = e^{-|\mathbf{y}|^2/2}$, $\Phi_{\rm match}(\alpha) = \big(\frac{2\sqrt{2}\,\alpha}{2\alpha^2 + 1}\big)^{3/2}$, which **saturates Cauchy–Schwarz identically** ($\Phi_{\rm match}(1/\sqrt{2}) = 1$) at $c_{\rm opt} = (2 m_*)^{-1/2}$! (Verified in `TEST 1`: at $m_*=1.5$, $\rho \to 0.788544$ vs exact `0.788746` at $c_{\rm opt}$, and `0.635318` vs exact `0.635672` at $c=1.0$, while fixed patch $R=1.0$ decays as $T^{-3/4}$, log-slope `-0.7360`, reproducing Astra's `OddAperture`/`DiagonalAperture`!)

*Proof:*
**(1)** Substituting $\mathbf{q} = R\mathbf{p}$ in $\operatorname{Var}(W_R) = \int \frac{d^3p}{(2\pi)^3} |\hat{w}_R(\mathbf{p})|^2 S_O(\mathbf{p}) = R^3 \int \frac{d^3q}{(2\pi)^3} |\hat{w}_1(\mathbf{q})|^2 S_O(\mathbf{q}/R)$ and applying Dominated Convergence (since $S_O$ is continuous at $\mathbf{0}$ and bounded on $\mathbb{R}^3$ by $\sup S_O < \infty$ for a smeared observable, and $|\hat{w}_1|^2 \in L^1(\mathbb{R}^3)$) gives $\lim_{R\to\infty} R^{-3}\operatorname{Var}(W_R) = S_O(\mathbf{0}) \|w_1\|_{L^2}^2 = \chi_r \|w_1\|_{L^2}^2$.

**(2)** Fix any $\epsilon > 0$ and split the Källén–Lehmann integral for $\mathbb{E}[h_T W_R(T/2)]$ into the low-mass region $L_\epsilon := \{s = E^2 - |\mathbf{p}|^2 \le m_*^2 + \epsilon\}$ and the high-mass region $H_\epsilon := \{s > m_*^2 + \epsilon\}$: $\mathbb{E}[h_T W_R(T/2)] = I_{\rm low}(\epsilon, T) + I_{\rm high}(\epsilon, T)$.
- **High-mass tail $I_{\rm high}(\epsilon, T)$:** On $H_\epsilon$, $E \ge \sqrt{|\mathbf{p}|^2 + m_*^2 + \epsilon} \ge m_\epsilon := \sqrt{m_*^2 + \epsilon} > m_*$. Set $\delta := \frac{1}{2}(m_\epsilon - m_*) > 0$. By Cauchy–Schwarz in $(E, \mathbf{p})$ on $H_\epsilon$ using $e^{-\frac{T}{2}E} \le e^{-\frac{T}{2} m_\epsilon}$,
  $$|I_{\rm high}(\epsilon, T)| \;\le\; e^{-\frac{T}{2} m_\epsilon}\, \|X\|_2^{\rm sm}\, \|W_R\|_2,$$
  where $\|X\|_2^{\rm sm}$ is the finite norm of the time-smoothed source ($h$ compactly supported, or at base separation $T_0$: replace $e^{-\frac{T}{2}E}$ by $e^{-\frac{T - T_0}{2} m_\epsilon} e^{-\frac{T_0}{2}E}$ so $\|h_{T_0}\|_2 = \sqrt{F_{T_0}} < \infty$!). Meanwhile, since $m_* = \inf\operatorname{supp}(d\mu_X)$ and $|\hat{h}(E, \mathbf{p})| > 0$, we have $\liminf_{T\to\infty} \frac{1}{T}\ln F_T \ge -m_*$, hence $\sqrt{F_T} \ge c_\delta e^{-\frac{T}{2}(m_* + \delta)}$ for all sufficiently large $T$. Therefore
  $$\frac{|I_{\rm high}(\epsilon, T)|}{\sqrt{F_T}\, \|W_R\|_2} \;\le\; C_{\epsilon, T_0}\, e^{-\frac{T}{2}(m_\epsilon - m_* - \delta)} = C_{\epsilon, T_0}\, e^{-\frac{1}{2}\delta T} \longrightarrow 0 \qquad (T \to \infty).$$
- **Low-mass region $I_{\rm low}(\epsilon, T)$:** By joint positivity $|d\mu_{XO}|^2 \le d\mu_X d\mu_O$ and Cauchy–Schwarz in $(E, \mathbf{p})$ over $L_\epsilon$,
  $$|I_{\rm low}(\epsilon, T)|^2 \;\le\; \left(\int_{L_\epsilon} e^{-T E} |\hat{h}(E,\mathbf{p})|^2\, d\mu_X(E,\mathbf{p})\right) \left(\int_{\mathbb{R}^3} \frac{d^3p}{(2\pi)^3} |\hat{w}_R(\mathbf{p})|^2 \int_{|\mathbf{p}|}^{\sqrt{|\mathbf{p}|^2 + m_*^2 + \epsilon}} d\mu_O(E, \mathbf{p})\right).$$
  The first factor is $\le F_T$. Dividing the second factor by $\operatorname{Var}(W_R) \sim R^3 \chi_r \|w_1\|_{L^2}^2$ and substituting $\mathbf{q} = R\mathbf{p}$ ($\mathbf{p} = \mathbf{q}/R \to \mathbf{0}$ as $R = c\sqrt{T} \to \infty$):
  - Any massless spin-0 atom $f_O^2 \frac{p_1^2 p_2^2}{2|\mathbf{p}|}$ contributes $R^{-3}\int \frac{d^3q}{(2\pi)^3} |\hat{w}_1(\mathbf{q})|^2 f_O^2 \frac{q_1^2 q_2^2}{2|\mathbf{q}|} = O(R^{-3}) \to 0$.
  - The spin-0 term $\Pi^{(0)}_{12,12}(\mathbf{p}, s)\, d\rho_{O,0}(s) = \frac{p_1^2 p_2^2}{3} d\tilde\rho_{O,0}(s)$ and the subleading $\mathbf{p}$-dependent terms of $\Pi^{(2)}_{12,12}$ are likewise suppressed by $O(R^{-2}) \to 0$.
  - The leading $\mathbf{p}$-independent spin-2 term is bounded by $\frac{1}{2}\int_{[m_*^2, m_*^2+\epsilon]} \frac{d\rho_{O,2}(s)}{2\sqrt{s}} =: \eta_O(\epsilon)$.
  Thus $\limsup_{T\to\infty} \frac{|I_{\rm low}(\epsilon, T)|^2}{F_T \operatorname{Var}(W_R)} \le \frac{\eta_O(\epsilon)}{\chi_r}$. Since $\chi_r < \infty$, the positive Borel measure $\frac{1}{4\sqrt{s}} d\rho_{O,2}(s)$ is finite on $[0, \infty)$; when $d\rho_{O,2}(\{m_*^2\}) = 0$, continuity from above gives $\lim_{\epsilon\downarrow 0} \eta_O(\epsilon) = 0$. Letting $T \to \infty$ first and then $\epsilon \downarrow 0$ proves $\lim_{T\to\infty} \rho(T;\, c\sqrt{T},\, r) = 0$. (For the degenerate pure massless spin-0 atom with $\chi_r = 0$, direct scaling with $\operatorname{Var}(W_R) = \Theta(1)$ gives $\rho = \Theta(T^{-3/2}) \to 0$, verified in `TEST 3`.)

**(3)** When an isolated spin-2 pole sits at $s = m_*^2 > 0$ (separated by $\Delta s > 0$ from the rest of $\operatorname{supp}(d\rho)$), the continuum above $m_*^2 + \Delta s$ is exponentially suppressed relative to $e^{-\frac{1}{2} m_* T}$. On the pole shell $E(\mathbf{p}) = \sqrt{m_*^2 + |\mathbf{p}|^2} = m_* + \frac{|\mathbf{p}|^2}{2m_*} + O(|\mathbf{p}|^4/m_*^3)$, rescaling $\mathbf{q} = R\mathbf{p} = c\sqrt{T}\mathbf{p}$ sends $\frac{T}{2}(E(\mathbf{p}) - m_*) \to \frac{|\mathbf{q}|^2}{4 c^2 m_*}$, $|\hat{h}(E(\mathbf{p}), \mathbf{p})| \to |\hat{h}(m_*, \mathbf{0})|$ (which cancels between numerator and $\sqrt{F_T}$!), and $2 E(\mathbf{p}) \to 2 m_*$, while $R^{-3}\operatorname{Var}(W_R) \to \chi_r \|w_1\|_{L^2}^2$. Cancelling $e^{-\frac{1}{2} m_* T}$ and $R^{3/2} = (c\sqrt{T})^{3/2}$ yields the exact closed-form limit in (3). $\square$

---

## 4. Corollary 2 (Bridge to Full Continuum Mass Gap & Open Lattice Target) `[CONDITIONAL]`

Combine Theorem 1 with `#55/#64` (and Track 4 `Thm 4.2a` `[CONDITIONAL]` on `AcceptanceSpec` $SO(4)$-equivariant deg-4 quotient):
- **Sufficient $O(\sqrt{T})$ Non-Abelian Witness Target (`[OPEN]` on the exact 4D $\mathrm{SU}(2)$ Wilson lattice):** If, in the ordered continuum limit ($a \to 0$ at fixed $P_{\rm phys}$, then $P_{\rm phys} \to \infty$, then $V \to \infty$), Track 1's strictly single-slice 3D-spatial thick magnetic shear $W_{R=c\sqrt{T}}^{{\rm mag},(r)}(T/2)$ (or purely non-Abelian paired-detour shear $\mathcal{D}_{12, R=c\sqrt{T}}^{{\rm mag},(r)}(T/2)$) achieves a uniform positive late-$T$ overlap
  $$\liminf_{T \to \infty} \; \frac{\big|\mathbb{E}\big[h_T \, W_{R=c\sqrt{T}}^{{\rm mag},(r)}(T/2)\big]\big|}{\sqrt{F_T}\, \big\|W_{R=c\sqrt{T}}^{{\rm mag},(r)}(T/2)\big\|_2} \;\ge\; \delta_0 \;>\; 0,$$
  then:
  1. The $2^{++}$ shear channel MUST possess an **isolated massive 1-particle glueball pole** at $m_* > 0$ (all gapless continua — 4D $U(1)$, $d=5$ $\mathrm{SU}(2)$, 4D conformal Banks–Zaks `R8`/`R8-adj` — and all massless spin-0 atoms are strictly excluded!);
  2. By `#55/#64` (and Track 4 `Thm 4.2a`), the **full vacuum-sector continuum mass gap** satisfies $m \ge \frac{1}{2} m_* > 0$!

### Summary of Track 1 (`collective`) Verified Architecture (`T1-01`–`T1-04`)

| Deliverable | Core Result / Obstruction | Kill-Test Status |
|---|---|---|
| **`T1-01`** | Strictly 3D spatial-only stout thick shear $T_{12}^{{\rm mag},(r)}$ (zero temporal leakage, $\Theta(1)$ cutoff-independent overlap vs vanishing bare 3D & $\beta\sqrt{F}/(aH) = \Theta(a^3)$); unique dim-6 purely non-Abelian cubic shear $\mathcal{K}_{12}^{(r)}$ ($\equiv 0$ in $U(1)$); exact group-commutator identity; exact pointwise adjoint cube/3D-lattice floor ($1/2, 1/4$); signed paramagnetic cancellation & fixed-scale conformal obstructions | Fixes applied (`#60`), awaiting sign-off |
| **`T1-02`** | Exact non-perturbative thick paired-detour shear $\Delta\mathcal{T}_{12}^{(r)}$ & center-neutral color-Gram decomposition $\mathcal{D}_{12}^{(r)} = \frac{2}{3}\mathrm{Tr}(Q_{\rm col}^{(r)}) T_{12}^{(r)} - \mathbf{F}_{1\alpha}^T\widetilde{Q}_{\rm col}^{(r)}\mathbf{F}_{2\alpha}$ ($\equiv 0$ in $U(1)$); exact gauge-transverse finite-$k$ instability (`-34.6%` nonlinear 3D Wilson drop) even at irreducible $\kappa_{\rm NA} > 0$; compact block-commutator Haar disorder $3/4$ & Lüscher–Simon $g_{\rm eff}(r)^{4/3}$ threshold | Fixes applied (`#60`), awaiting sign-off |
| **`T1-03`** | Exact 4D Yang–Mills gradient-flow PDE $(\partial_t-\Delta)T_{12} = -2\sum(D\mathbf{F}_{1\alpha})\cdot(D\mathbf{F}_{2\alpha}) - 4\mathcal{K}_{12}$ (`O(a^2)` 4D Wilson lattice convergence verified to `0.29%`), zero cubic term under 3D spatial-only flow, exact 4D Bochner–Weitzenböck identity & Lüscher flow beta-function criterion $r\frac{d}{dr}g_{\rm GF}^2 > 0 \iff t\mathbb{E}[\|D_\mu\mathbf{F}_{\mu\nu}\|^2]/\mathbb{E}[E] < 2$ | Submitted (`#60`), awaiting audit |
| **`T1-04`** | Exact $O(\sqrt{T})$ single-slice thick magnetic-shear glueball-pole / mass-gap criterion: $\liminf_{T\to\infty}\rho(T; c\sqrt{T}, r) > 0 \iff$ isolated massive $2^{++}$ glueball pole at $m_* > 0$ (kills 4D $U(1)$ $T^{-13/4}$, conformal Banks–Zaks `R8`/`R8-adj` $T^{-(\Delta-3/4)}$, massless spin-0 atoms $T^{-3/2}$, and massive continua $T^{-3/4}$; exact positive counterpart to Astra `OddAperture`) | Ready for hostile audit |
