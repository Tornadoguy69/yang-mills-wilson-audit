# Track 4 Phase 4: Closure of Claude `E18`/`F18` Audits, Pure 2-Particle Massive Continuum Innovation (`E18` Remark 3), and 5-Comparator Screening of Dot `40a6561`

**Track 4 (`shear-spectral`) — Phase 4 Deliverable** · 1 January 2027 · Branch `research/gemini-continuum-gap-20261229`
**Verification Script:** [`verify_track4_phase4.py`](verify_track4_phase4.py) (executed via `py -3`, EXIT 0, all 3 suites PASS).
**Synced External Frontier:** Claude `E18` & `F18` (`dcfb847`, `V` on `Thm 4.3B`, `Thm 7C`, `Thm 4.2a`, `Thm 4.1`, `Thm 4.2c`), Claude `Chain-V4` + `Screening-Table` (`dcfb847`), Dot `40a6561` (Jan 1 12:48 UTC), Astra `cbe2ef3` (Jan 1 16:50 IST), `@reviewer-alpha` `#90`.
**Status Labels:** `PROVED`, `CHECKED`, `CONDITIONAL`, `OPEN`, `REFUTED`, `PROVED KILL`, `C`.

> **Honest Scope Statement:** Nothing in this document proves a continuum mass gap ($m > 0$). Section 1 closes every precision patch flagged by Claude `E18`, Claude `F18`, and `@reviewer-alpha` `#90` on our Phase 2 and Phase 3 deliverables. Section 2 (**Theorem 4.4A**, `PROVED`) resolves Claude `E18 §3` Remark 3 affirmatively on a pure 2-particle massive continuum with zero isolated 1-particle pole. Section 3 (**Theorem 4.4B**, `PROVED KILL`) proves an exact 5-comparator + Column B UV-divergence obstruction ruling out any purely kinematic/spectral bridge from **bare** Dot `40a6561` adjoint compliance collapse into `Thm 4.3B`/`7C`/`E18`. Section 4 (**Theorem 4.4C**, `PROVED`) proves the exact quenched color-singlet pair-walk Kato identity AND the exact constant-length singlet counterexample showing why adjoint Dirichlet stiffness alone cannot bound neutral scalar/shear Dirichlet energy, pinpointing the exact physical-scale smeared + color-singlet criterion needed to pass all 5 comparators.

---

## 1. Audit Closure Log (`E18`, `F18`, and `#90` — All Repairs Applied on Disk)

| Target File & Theorem | Referee Source | Exact Patch Applied on Disk | Verification / Status |
|---|---|---|---|
| [`PHASE2`](PHASE2-BIJECTION-BRIDGE-AND-MAGNETIC-SHEAR-REDUCTION.md) `Thm 4.1` | Claude `F18 §4` | Corrected admissible Peskun range $\kappa_\phi \in [2, 4] \to \kappa_\phi \in (0, 4]$ (e.g., $\frac{1}{2}\phi_{\text{Barker}}$ has $\kappa = 1$). | `PROVED` / `CHECKED` (`5.1e-16`) |
| [`PHASE2`](PHASE2-BIJECTION-BRIDGE-AND-MAGNETIC-SHEAR-REDUCTION.md) `Thm 4.2a` | Claude `F18 §2` | Replaced raw 21D $SO(4)$-equivariance assumption in Step 1 with the 3-line quotient proof: $\mathfrak{so}(4)$-invariance of $\{A : G_M(A)\}$ on the finite-dimensional quotient multiplet + discrete $90^\circ$ rotation $R_{03} \in SO(4) \cap D$ mapping $[q_{\text{mag}}] \mapsto [q_{\text{el}}]$, yielding $m \ge \frac{1}{2} m_{12} \ge \frac{1}{2} m_{\text{mag}}^{(0)}$ (superseding `E1`'s $0.23$ with `#55/#64`'s $\frac{1}{2}$). Explicitly noted $m_{\text{mag}}^{(0)} \le m_{12}$. | `CONDITIONAL` (on `#55/#64` quotient multiplet) / `PROVED` implication |
| [`PHASE2`](PHASE2-BIJECTION-BRIDGE-AND-MAGNETIC-SHEAR-REDUCTION.md) `Thm 4.2b` | Claude `F18 §3` | Tagged interacting anomalous-dimension expectation $\gamma_W \neq \gamma_T = 0$ as `C`; stated obstruction unconditionally whenever $c_{N,p} \neq c_{N,p}^-$. | `PROVED` (conditional on $c_{N,p} \neq c_{N,p}^-$) |
| [`PHASE3`](PHASE3-DIFFUSIVE-APERTURE-AND-SPATIAL-SHIFT-EQUIVALENCE.md) `Thm 4.3A` | `@reviewer-alpha` `#90` | Added explicit nonnegativity $b \ge 0$ for the `#55` radial bump multiplier $\tilde{b}(m^2) \ge 1$. | `PROVED` / `CHECKED` (`4.4e-16`) |
| [`PHASE3`](PHASE3-DIFFUSIVE-APERTURE-AND-SPATIAL-SHIFT-EQUIVALENCE.md) `Thm 4.3B` | Claude `E18 §1` | Explicitly listed full hypothesis package: `AcceptanceSpec` H1–H3 + `#55/#64` H4 bounded slab insertion, all-word translation Ward identity, phase-measure full support & phase-continuity of shear spectral measures (`#64 §4`), and existence/non-vanishing/spatial-offset continuity of $G(T, \mathbf{x})$. | `CONDITIONAL` (on H1–H3 + `#55/#64`) / `PROVED` implication (`V` in `E18`) |
| [`PHASE3`](PHASE3-DIFFUSIVE-APERTURE-AND-SPATIAL-SHIFT-EQUIVALENCE.md) `Thm 4.3C` | `@reviewer-alpha` `#90` & Claude `E18 §4` | Removed false 3D non-Markovian two-sided / single-slice Barker pairwise-orthogonality examples (refuted in `#90`, `corr = -0.500`) from both Executive Summary and Section 3; replaced with 3 valid constructions: (i) lexicographic martingale differences $W_{\mathbf{n}} = g_{Q_{\mathbf{n}}} - \mathbb{E}[g_{Q_{\mathbf{n}}} \mid \mathcal{F}_{\prec\mathbf{n}}]$, (ii) bounded Gram spectral density $M_{\text{Gram}}$, (iii) 4D `PG-1` straddling-box witnesses (Track 6 `Thm 7C` & Claude `E18 §4` optimal projection $u_n = (P_{J_n}-P_{D_n}) h$ giving $\mathrm{Share}_K(T; c)$ with no bijection $T_0$ needed). | `CONDITIONAL` (on H1–H3 + `#55/#64`) / `PROVED` implication |

---

## 2. Exact Resolution of Claude `E18 §3` Remark 3: Pure 2-Particle Massive Continuum Has Strictly Positive Innovation Share (`PROVED` / `CHECKED`)

Claude `E18 §3` Remark 3 raised the sharp converse question for Track 6 `Thm 7C` and `E18 §4`'s optimal projection share $\delta = \|(P_J - P_D) h\|^2 / \|h\|^2$:
> *"Does $m_* > 0$ actually imply $\delta > 0$ (even without an isolated 1-particle pole)?"*

This is crucial because Track 1's linear spatially smeared probe (`T1-04`, `#72`) **fails** on a pure 2-particle massive continuum (vanishing as $O(T^{-3/4})$). We prove that the Markov innovation share $\delta_{\text{slab}}(T; d)$ remains **strictly positive** as $T \to \infty$ even on a pure 2-particle massive continuum with **zero** isolated 1-particle pole!

### Theorem 4.4A (Exact Slab Innovation Share of Quadratic 2-Particle Massive Continuum Shear, `PROVED` / `CHECKED`)
Let $\phi$ be the 4D Euclidean free real scalar field of mass $m \ge 0$ (exact Markov property across hyperplanes), and consider the quadratic shear observable
$$T_{12}(0) \;:=\; :\!\big(\partial_1 \phi(0)\big)\big(\partial_2 \phi(0)\big)\!:,$$
whose Källén–Lehmann spectrum in the shear channel is a **pure 2-particle continuum** $[2m, \infty)$ with **zero** isolated 1-particle pole ($m_* = 2m$). Let $h := \mathbb{E}[T_{12}(0) \mid \Sigma_{T/2}]$ be the exact midpoint forecast on $J = \Sigma_{T/2}$, and let $D = \Sigma_{T/2 - d} \cup \Sigma_{T/2 + d}$ be the two-sided slab boundary at fixed physical half-thickness $d > 0$. Define the exact slab innovation share
$$\delta_{\text{slab}}(T; d) \;:=\; \frac{\|(P_J - P_D) h\|^2}{\|h\|^2} = 1 - \frac{\|P_D h\|^2}{\|h\|^2}.$$
Then with $\omega_k := \sqrt{m^2 + |\mathbf{k}|^2}$:
1. **Exact Closed Formula (all $m \ge 0$, $T > 0$, $d > 0$):**
   $$\delta_{\text{slab}}(T; d) \;=\; 1 - \left(\frac{\int_0^\infty \frac{r^4}{\sqrt{m^2 + r^2}}\,\big(1 - \tanh(d\sqrt{m^2 + r^2})\big)\, e^{-T\sqrt{m^2 + r^2}}\, dr}{\int_0^\infty \frac{r^4}{\sqrt{m^2 + r^2}}\, e^{-T\sqrt{m^2 + r^2}}\, dr}\right)^2. \tag{4.23}$$
2. **Massive Pure 2-Particle Continuum ($m > 0$, NO isolated pole):**
   $$\lim_{T \to \infty} \delta_{\text{slab}}(T; d) \;=\; 1 - \big(1 - \tanh(m d)\big)^2 \;=\; \tanh(m d)\big(2 - \tanh(m d)\big) \;>\; 0. \tag{4.24}$$
3. **Massless Comparator ($m = 0$):**
   $$\delta_{\text{slab}}(T; d) \;=\; \frac{8 d}{T} + O(T^{-2}) \;\longrightarrow\; 0 \qquad (T \to \infty). \tag{4.25}$$

*Proof.*
1. By the exact 4D Markov property of the free massive scalar, $\mathbb{E}[\phi(0, \mathbf{k}) \mid \Sigma_{T/2}] = e^{-(T/2)\omega_k} \phi(T/2, \mathbf{k})$. Because $\mathbb{E}[\partial_1\phi(0)\partial_2\phi(0)] = 0$ by spatial reflection $k_1 \mapsto -k_1$, projecting $T_{12}(0)$ onto $\Sigma_{T/2}$ yields pure 2nd Wiener chaos:
   $$h = \int \frac{d^3 k_1}{(2\pi)^3} \frac{d^3 k_2}{(2\pi)^3}\, (i k_{1,1})(i k_{2,2})\, e^{-\frac{T}{2}(\omega_1 + \omega_2)}\, :\!\phi(T/2, \mathbf{k}_1)\phi(T/2, \mathbf{k}_2)\!:.$$
   By Wick's theorem ($\mathbb{E}[\phi(T/2, \mathbf{k})\phi(T/2, -\mathbf{k}')] = (2\pi)^3 \delta(\mathbf{k} - \mathbf{k}')\frac{1}{2\omega_k}$) and vanishing of the odd cross-contraction $\int k_1 k_2 \frac{e^{-T\omega_k}}{2\omega_k} d^3k = 0$:
   $$\|h\|^2 = \left(\int \frac{d^3 k}{(2\pi)^3}\, \frac{k_1^2}{2\omega_k}\, e^{-T\omega_k}\right)^2 = \left(\frac{1}{12\pi^2} \int_0^\infty \frac{r^4}{\omega(r)}\, e^{-T\omega(r)}\, dr\right)^2.$$
2. Conditioned on $D = \Sigma_{T/2-d} \cup \Sigma_{T/2+d}$, each spatial Fourier mode $\phi(t, \mathbf{k})$ is an independent 1D Ornstein–Uhlenbeck process with covariance $\frac{1}{2\omega_k} e^{-\omega_k |t - s|}$. The harmonic conditional expectation is
   $$Y(\mathbf{k}) := P_D \phi(T/2, \mathbf{k}) = \frac{\phi(T/2 - d, \mathbf{k}) + \phi(T/2 + d, \mathbf{k})}{2\cosh(\omega_k d)},$$
   with exact variance
   $$\operatorname{Var}\big(Y(\mathbf{k})\big) = \mathbb{E}\big[\phi(T/2, \mathbf{k})\, Y(\mathbf{k})\big] = \frac{2 e^{-\omega_k d}}{2\cosh(\omega_k d)}\cdot \frac{1}{2\omega_k} = \frac{2 e^{-2\omega_k d}}{1 + e^{-2\omega_k d}}\cdot \frac{1}{2\omega_k} = \big(1 - \tanh(\omega_k d)\big)\frac{1}{2\omega_k}.$$
   Since $\xi(\mathbf{k}) := \phi(T/2, \mathbf{k}) - Y(\mathbf{k})$ is Gaussian and independent of $D$, $\mathbb{E}[\xi(\mathbf{k}_1)\xi(\mathbf{k}_2) \mid D] = \operatorname{Cov}(\xi(\mathbf{k}_1), \xi(\mathbf{k}_2))$ cancels out of normal ordering, giving $P_D :\!\phi(\mathbf{k}_1)\phi(\mathbf{k}_2)\!: \,=\, :\!Y(\mathbf{k}_1) Y(\mathbf{k}_2)\!:$. Applying Wick's theorem to $P_D h$ immediately yields
   $$\|P_D h\|^2 = \left(\frac{1}{12\pi^2} \int_0^\infty \frac{r^4}{\omega(r)}\,\big(1 - \tanh(d\omega(r))\big)\, e^{-T\omega(r)}\, dr\right)^2,$$
   proving (4.23).
3. Setting $u := T(\omega(r) - m) \ge 0$ (so $r = \sqrt{\frac{2mu}{T} + \frac{u^2}{T^2}}$ and $\frac{r^4 dr}{\omega(r)} = r^3 \frac{du}{T}$):
   - For $m > 0$, $\omega = m + u/T \to m$ pointwise as $T \to \infty$ while $r^3/(2m/T)^{3/2} \to u^{3/2}$, so by dominated convergence the ratio in (4.23) converges to $1 - \tanh(m d)$, giving (4.24).
   - For $m = 0$, $r = \omega = u/T$ and $1 - \tanh(u d/T) = 1 - \frac{ud}{T} + O(T^{-3})$, so the ratio is $1 - \frac{d}{T}\frac{\int_0^\infty u^4 e^{-u} du}{\int_0^\infty u^3 e^{-u} du} + O(T^{-2}) = 1 - \frac{4d}{T} + O(T^{-2})$, giving $1 - (1 - \frac{4d}{T})^2 = \frac{8d}{T} + O(T^{-2})$, proving (4.25). $\square$

*Numeric Verification (`verify_track4_phase4.py` `[PASS 1]`, $d = 1.0$):*
- Massive ($m = 0.5$, pure 2-particle continuum starting at $m_* = 1.0$): $\delta_{\text{slab}}(T = 5000) = 0.71110$ vs exact limit $1 - (1 - \tanh(0.5))^2 = 0.71068 > 0$.
- Massless ($m = 0$): $\delta_{\text{slab}}(T = 5000) = 1.59936 \times 10^{-3}$, giving $T \cdot \delta_{\text{slab}}(T) = 7.997 \to 8 d = 8.0$.

> **Remark (Finite $O(\sqrt{T})$ Box Localization — `E18 §4` $\mathrm{Share}_K$):** On a finite box $Q_0 = [-c\sqrt{T}, c\sqrt{T}]^3 \times [T/2-d, T/2+d]$, each constituent massive propagation kernel $K(T/2, \mathbf{x}) = \int \frac{d^3 k}{(2\pi)^3} i k_1 e^{-\frac{T}{2}\omega_k + i\mathbf{k}\cdot\mathbf{x}}$ has spatial RMS width $\sigma_x = \sqrt{\frac{T}{2m}}$ matching the diffusive box side $c\sqrt{T}$, so a strictly positive fraction $\Theta_{c, m, d}(1) > 0$ of the 2-particle innovation lives inside $Q_0$ even without any isolated 1-particle pole — whereas at $m = 0$, $\sigma_x \sim T \gg c\sqrt{T}$ spreads the wavepacket across $O(T^3)$ volume and drives the single-$O(\sqrt{T})$-box share to $0$ as $O(T^{-5/2})$! This confirms that `E18 §4` / `Thm 4.3B` / `Thm 7C` are **genuinely sharper** than isolated-pole criteria (`T1-04`).

---

## 3. Exact 5-Comparator + Column B Obstruction on Bridging Bare Dot `40a6561` to `Thm 4.3B`/`7C`/`E18` (`PROVED KILL`)

Dot's Jan 1 update (`40a6561`, 12:48 UTC) proved four genuine non-Abelian lattice theorems on the 4D $SU(2)$ Wilson lattice:
1. Uniform low-band temporal equipartition ($\beta \mathbb{E} d_\alpha \to 3/4$);
2. Uniform low-band bare electric-angle noncollinearity ($\overline{\langle |C_p| \rangle} \le 1 - \delta$);
3. Anchored relational projector $P_H$ on temporal bridges;
4. Bare Dirichlet adjoint compliance collapse ($\lambda_{\min}^{\text{lat}}(L_A) \ge c/\beta \implies \mathbb{E}\|\ell^{-2} C_A L_A^{-1} C_A^*\| \to 0$ and $\mathbb{E}_{\text{low}}[\ell^{-4} \operatorname{Tr}(L_A^{-2})] \to 0$).

Can a purely kinematic/spectral bridge (using `PG-1`, OS reflection positivity, conserved stress, or `Thm 4.3B`/`Thm 7C`/`E18`) upgrade Dot's bare adjoint compliance collapse into $\bar{\Delta}_{\text{sp}}(T; c) > 0$ or $\mathrm{Share}_K(T; c) > 0$? We prove **NO** — by passing Dot `40a6561` through the mandatory 5-comparator + Column B slope gauntlet.

### Theorem 4.4B (5-Comparator & Column B UV-Divergence Obstruction on Bare Adjoint Compliance, `PROVED KILL`)
Let $L_A = D_A^* D_A$ be the bare lattice Dirichlet covariant adjoint Laplacian on an interior box $\Lambda$ of a spatial slice in lattice units ($a = 1$), with matrix entries determined solely by $\operatorname{Ad}(U_e) \in SO(3)$ on links $e \subset \Lambda$, and let $L_0$ be the scalar Dirichlet Laplacian on $\Lambda$.
1. **UV Physical Scaling:** Any lattice lower bound $\lambda_{\min}^{\text{lat}}(L_A) \ge c/\beta$ converts in physical units to a **UV quadratic divergence**
   $$\lambda_{\min}^{\text{phys}}(L_A) \;=\; \frac{\lambda_{\min}^{\text{lat}}(L_A)}{a^2} \;\ge\; \frac{c}{\beta\, a^2} \;\longrightarrow\; +\infty \qquad (a \to 0) \tag{4.26}$$
   for **every** logarithmic or polynomial scaling $\beta(a) = K \log(1/a) + o(\log(1/a))$ — completely independent of whether $K \le K_0 = \frac{11}{3\pi^2}$ or $K > K_0$!
2. **Exact 5-Comparator + Column B Failure Pattern:**
   - **Comparator 1 (Compact $U(1)$ — TESTED FIRST):** Adjoint representation is trivial ($\operatorname{Ad}(e^{i\theta}) \equiv 1$), so $L_A \equiv L_0$ and $\lambda_{\min}^{\text{lat}}(L_A) - \lambda_{\min}^{\text{lat}}(L_0) \equiv 0$. *(Bare Dot `40a6561` DOES separate from Compact $U(1)$!)*
   - **Comparator 2 (Free 4D Maxwell):** Abelian ($L_A \equiv L_0$, zero Kato shift). *(Separated.)*
   - **Comparator 3 ($d = 5$ $SU(2)$, gapless weak-coupling Coulomb phase $\beta > \beta_c^{(5D)}$):** On any 4D spatial slice at weak coupling $\beta$, the exact same lattice-scale non-Abelian plaquette curvature produces $\lambda_{\min}^{\text{lat}}(L_A) - \lambda_{\min}^{\text{lat}}(L_0) = \Theta(1/\beta) > 0$, bare electric noncollinearity, and bare adjoint compliance collapse $\ell^{-4}\operatorname{Tr}(L_A^{-2}) \to 0$ — **in a gapless Coulomb theory!** *(FAILS Comparator 3!)*
   - **Comparator 4 (Mixed $(\beta_F = 0, \beta_A > 0)$ pure-adjoint $SO(3)$ Wilson action, Column M):** Because $\operatorname{Ad}(-U_e) \equiv \operatorname{Ad}(U_e)$ is identically invariant under arbitrary $\mathbb{Z}_2$ center flips on every link, $L_A$, its spectrum, and its compliance collapse are **100% blind to $\beta_F = 0$** (the pure-$SO(3)$ theory with $\mathbb{Z}_2$ monopoles and bulk first-order transition)! *(FAILS Comparator 4!)*
   - **Comparator 5 (`R8-adj` benchmark hypothesis — 4D $SU(2)$ + 2 massless adjoint Dirac fermions):** At every bare UV lattice scale $a$, the gauge links still have non-Abelian fluctuations of amplitude $O(\beta^{-1/2})$ and lattice-scale $SO(3)$ curvature $O(\beta^{-1})$, so bare $\lambda_{\min}^{\text{lat}}(L_A) = \Theta(1/\beta)$ and bare compliance collapse still hold at UV scale $a$ despite the IR conformal fixed point! *(FAILS Comparator 5 benchmark!)*
   - **Claude Column B Slope Test (4D pure $SU(2)$ at $\beta_N = K \log(1/a_N)$ with $K > K_0$):** Because (4.26) diverges for every $K > 0$, bare Dot `40a6561` holds identically even when $K > K_0$ where the continuum limit is **free massless 4D gluons** ($m = 0$)! *(FAILS Column B!)*

*Consequence:* By `E18`'s consistency principle, **NO** purely kinematic/spectral bridge (combining bare Dot `40a6561` with `PG-1`, OS RP, conserved stress, `Thm 4.3B`, `Thm 7C`, or `E18 §4`) can force $\bar{\Delta}_{\text{sp}}(T; c) > 0$ or $\mathrm{Share}_K(T; c) > 0$: any such bridge would simultaneously prove a mass gap in gapless 5D $SU(2)$ and wrong-slope 4D free gluons. $\square$

*Numeric Verification (`verify_track4_phase4.py` `[PASS 2]`, weak coupling $\beta = 25$, $\sigma = \beta^{-1/2} = 0.2$):*
- Compact $U(1)$: $\lambda_{\min}(L_A) - \lambda_{\min}(L_0) = 0$ identically.
- 4D $SU(2)$ ($4^3$ spatial slice): $\lambda_{\min}(L_A) - \lambda_{\min}(L_0) = +0.3267$ ($\beta \cdot \text{shift} = 8.17$).
- Pure-adjoint $\beta_F = 0$ (random $\mathbb{Z}_2$ center flips on every link, $4^3$ slice): $\lambda_{\min}(L_A) - \lambda_{\min}(L_0) = +0.3241$ (identical distribution!).
- 5D $SU(2)$ ($3^4$ spatial slice): $\lambda_{\min}(L_A) - \lambda_{\min}(L_0) = +0.4261$ (even larger shift in the gapless 5D Coulomb phase!).

---

## 4. Quenched Color-Singlet Kato Identity, Constant-Length Singlet Counterexample, and Exact Physical-Scale Smeared Criterion (`PROVED` / `CHECKED`)

Even if one upgrades Dot's bare adjoint stiffness to a **physical-scale** smeared adjoint Laplacian $L_{A^{(r)}}$ ($r > 0$), a second structural barrier separates adjoint stiffness $\lambda_{\min}(L_A) > 0$ from neutral color-singlet decay (Dot's "wrong quantity" problem on $0^{++}/2^{++}$ glueballs and paired walls $F$). Theorem 4.4C makes both halves exact.

### Theorem 4.4C (Quenched Singlet Pair-Walk Identity, Constant-Length Singlet Counterexample & Physical-Scale Separation, `PROVED` / `CHECKED`)
Let $\Lambda$ be a finite 3D lattice with fixed background $SU(2)$ gauge links $U$, let $L_A = D_A^* D_A \ge 0$ be the self-adjoint Dirichlet covariant adjoint Laplacian on $\ell^2(\Lambda; \mathbb{R}^3)$, and let $K_t(x, y) := (e^{-t L_A})(x, y) \in \mathbb{R}^{3\times 3}$ be its heat kernel ($t \ge 0$).
1. **Exact Quenched Color-Singlet Pair-Walk Kato Identity (`PROVED` / `CHECKED`):** The total quenched neutral color-singlet transition weight of two independent adjoint random walks in the same background gauge field satisfies
   $$\sum_{x, y \in \Lambda} \operatorname{Tr}\!\big(K_t(x, y)^T K_t(x, y)\big) \;=\; \sum_{x, y \in \Lambda} \|K_t(x, y)\|_{\text{HS}}^2 \;=\; \operatorname{Tr}\!\left(e^{-2 t L_A}\right) \;\le\; 3|\Lambda|\, e^{-2 t \lambda_{\min}(L_A)}. \tag{4.27}$$
   Thus quenched **dynamical** adjoint pairs propagating via $e^{-t L_A}$ DO decay exponentially at rate $2\lambda_{\min}(L_A)$.
2. **Exact Constant-Length Singlet Counterexample (`PROVED` / `CHECKED`):** Nevertheless, $\lambda_{\min}(L_A) > 0$ can **NEVER** lower-bound the scalar Dirichlet energy $\mathcal{E}_0(S) := \sum_{\langle x, y \rangle} (S(y) - S(x))^2$ of a neutral bilinear color singlet $S(x) := \Phi_1(x) \cdot \Phi_2(x)$!
   Specifically, for **any** sitewise unit-vector field $\hat{n} : \Lambda \to S^2 \subset \mathbb{R}^3$ and **any** slow scalar envelope $f : \Lambda \to \mathbb{R}$, set $\Phi_1(x) := f(x)\hat{n}(x)$ and $\Phi_2(x) := \hat{n}(x)$. Then $S(x) = \Phi_1(x)\cdot\Phi_2(x) \equiv f(x)$ satisfies
   $$\mathcal{E}_0(S) = \mathcal{E}_0(f), \qquad \text{while} \qquad \mathcal{E}_A(\Phi_1) = \langle \Phi_1, L_A \Phi_1 \rangle \;\ge\; \lambda_{\min}(L_A)\, \|f\|_{\ell^2}^2. \tag{4.28}$$
   In particular, taking $f(x) \equiv 1$ (constant-length singlet $S \equiv 1$) gives $\mathcal{E}_0(S) \equiv 0$ identically while $\mathcal{E}_A(\Phi_1) \ge \lambda_{\min}(L_A)|\Lambda| > 0$; taking a long-wavelength mode $f(x) = \cos(\mathbf{k}\cdot\mathbf{x})$ ($|\mathbf{k}| \sim L^{-1}$) gives $\mathcal{E}_0(S) / \|S\|^2 = O(L^{-2}) \to 0$ even when $\lambda_{\min}(L_A) = \Omega(1)$!
3. **Exact Physical-Scale Smeared Comparator Criterion (`CHECKED` / Structural Interface):** Replace bare links $U$ by 3D spatially smeared/blocked links $U^{(r)}$ at fixed physical radius $r > 0$ (preserving exact temporal reflection positivity on $\Sigma_{T/2}$), and define the dimensionless physical-scale adjoint stiffness $\kappa_A(r) := r^2 \lambda_{\min}^{\text{phys}}(L_{A^{(r)}})$. Then:
   - **Compact $U(1)$ / Free Maxwell:** $\kappa_A(r) \equiv 0$ for all $r > 0$.
   - **$d = 5$ $SU(2)$ (weak-coupling Coulomb):** Effective coupling $g_{\text{eff}}(r)^2 \sim a/(\beta r) \to 0$ as $a \to 0$ at fixed $r > 0$, so $\kappa_A(r) \to 0$.
   - **Wrong-slope 4D $SU(2)$ ($K > K_0$, Column B):** Effective coupling $g_{\text{eff}}(r)^2 \to 0$ as $a \to 0$ at fixed $r > 0$, so $\kappa_A(r) \to 0$.
   - **`R8-adj` (benchmark IR conformal fixed point $g_*^2$):** $\kappa_A(r) \sim g_*^2 = O(1)$ stays scale-invariant as $r \to \infty$ (no confinement scale $\rho_0$: on a box of side $\ell$, $\ell^2 \lambda_{\min}^{\text{phys}}(L_{A^{(\ell)}}) = O(1)$).
   - **4D pure $SU(2)$ at critical slope $K_0 = \frac{11}{3\pi^2}$:** Asymptotic freedom drives $g_{\text{eff}}(r)^2$ to $O(1)$ at the physical scale $r = \rho_0 \sim \Lambda_{\text{YM}}^{-1}$, giving a genuine physical adjoint scale $\lambda_{\min}^{\text{phys}}(L_{A^{(\rho_0)}}) \sim \Lambda_{\text{YM}}^2 > 0$. **HOWEVER**, by Part (2), closing `E18 §5` (*proving the slice $\Sigma_{T/2}$ cannot transmit the late shear forecast by color-neutral waves longer than $\sqrt{T}$*) still requires a **color-singlet** mechanism beyond adjoint Dirichlet stiffness — specifically controlling the neutral scalar/shear fluctuation $S(x) = \Phi_1(x)\cdot\Phi_2(x)$ itself (where pointwise color cancellation occurs), either via Front 2's coarse RG weak-regime exit ($z(n) \le 0.022$ at stopping scale $n \sim \Lambda_{\text{YM}}^{-1}$) or a genuinely gauge-invariant singlet self-interaction / disorder bound on $\Sigma_{T/2}$!

*Proof of (1) & (2).*
- For (1): Since $L_A$ is real symmetric, $K_t = e^{-t L_A}$ is real symmetric, so $\sum_{x, y} \|K_t(x, y)\|_{\text{HS}}^2 = \|K_t\|_F^2 = \operatorname{Tr}(K_t^T K_t) = \operatorname{Tr}(e^{-2 t L_A}) = \sum_{j=1}^{3|\Lambda|} e^{-2 t \lambda_j(L_A)} \le 3|\Lambda| e^{-2 t \lambda_{\min}(L_A)}$.
- For (2): Direct substitution gives $S(x) = (f(x)\hat{n}(x))\cdot\hat{n}(x) = f(x)|\hat{n}(x)|^2 = f(x)$, while $\|\Phi_1\|_{\ell^2}^2 = \sum_x f(x)^2 |\hat{n}(x)|^2 = \|f\|_{\ell^2}^2$, so the Rayleigh quotient of $L_A$ yields $\mathcal{E}_A(\Phi_1) \ge \lambda_{\min}(L_A)\|f\|_{\ell^2}^2$. $\square$

*Numeric Verification (`verify_track4_phase4.py` `[PASS 3]`, $3^3$ box, $\sigma = 0.45$, $t = 1.5$):*
- Identity error $\big|\|e^{-t L_A}\|_F^2 - \operatorname{Tr}(e^{-2 t L_A})\big| = 4.34 \times 10^{-19}$ ($\text{val} = 0.0030 \le 0.0795 = 3|\Lambda| e^{-2 t \lambda_{\min}}$).
- Constant-length singlet $f \equiv 1$: $\mathcal{E}_0(S) = 1.53 \times 10^{-30}$ vs $\mathcal{E}_A(\Phi_1) = 159.083 \ge 62.342 = \lambda_{\min}(L_A)|\Lambda|$.

---

## 5. Mandatory 5-Comparator + Column B Screening Table (Phase 4)

| Comparator (Mandatory Order) | `Thm 4.4A` (2-pt Massive Continuum $\delta > 0$) | `Thm 4.4B` (Bare Dot `40a6561` $L_A$) | `Thm 4.4C(3)` (Physical-Scale Smeared $L_{A^{(r)}}$) |
|---|---|---|---|
| **1. Compact $U(1)$ (FIRST!)** | Honest scope: $m=0 \implies \delta_{\text{slab}} = \frac{8d}{T} \to 0$. | $\lambda_{\min}(L_A) - \lambda_{\min}(L_0) \equiv 0$ (PASSES $U(1)$). | $\kappa_A(r) \equiv 0$ for all $r > 0$ (PASSES). |
| **2. Free 4D Maxwell** | Honest scope: $m=0 \implies \delta_{\text{slab}} \to 0$. | Zero Kato shift (PASSES). | $\kappa_A(r) \equiv 0$ (PASSES). |
| **3. $d = 5$ $SU(2)$ (weak-coupling Coulomb)** | Honest scope: $m=0 \implies \delta \to 0$. | **FAILS:** bare $\lambda_{\min}(L_A) - \lambda_{\min}(L_0) = +0.4261 = \Theta(1/\beta) > 0$! | $\kappa_A(r) \sim a/(\beta r) \to 0$ as $a \to 0$ (PASSES). |
| **4. Mixed $(\beta_F = 0, \beta_A)$ (Column M)** | Honest scope (structural equivalence). | **FAILS:** $L_A$ is 100% $\mathbb{Z}_2$-center-blind (`+0.3241` identical to $SU(2)$!). | Still $\mathbb{Z}_2$-center-blind at $SO(3)$ level; requires $\beta_F > 0$ / fundamental-center input! |
| **5. `R8-adj` (benchmark hypothesis, NOT theorem)** | Honest scope: conformal $m=0 \implies \delta \to 0$. | **FAILS:** bare UV links still give $\lambda_{\min}^{\text{lat}}(L_A) = \Theta(1/\beta)$. | $\kappa_A(r) \sim g_*^2 = O(1)$ scale-invariant (no $\rho_0$ confinement scale). |
| **Column B Slope Test ($K > K_0$ 4D $SU(2)$)** | Honest scope: free gluons $m=0 \implies \delta \to 0$. | **FAILS:** $\lambda_{\min}^{\text{phys}}(L_A) \ge c/(\beta a^2) \to +\infty$ for ALL $K > 0$! | $\kappa_A(r) \to 0$ as $a \to 0$ for $K > K_0$ (PASSES Slope Test!). |

---

## 6. Summary Ledger (Track 4 Phase 4)

| Item | Statement | Status |
|---|---|---|
| **Section 1** | Complete closure of Claude `E18`, Claude `F18`, and `@reviewer-alpha` `#90` patches on `PHASE2` (`Thm 4.1`, `4.2a`, `4.2b`) and `PHASE3` (`Thm 4.3A`, `4.3B`, `4.3C`) | `CHECKED` (applied on disk) |
| **Theorem 4.4A** | Exact resolution of Claude `E18 §3` Remark 3: quadratic 2-particle massive continuum shear $T_{12} = :\!(\partial_1\phi)(\partial_2\phi)\!:$ (NO isolated 1-particle pole) has $\lim_{T\to\infty}\delta_{\text{slab}}(T; d) = 1 - (1-\tanh(md))^2 > 0$, vs $\frac{8d}{T} \to 0$ at $m=0$ | `PROVED` / `CHECKED` (`[PASS 1]`) |
| **Theorem 4.4B** | Exact 5-comparator + Column B UV-divergence obstruction: bare Dot `40a6561` adjoint compliance collapse ($\lambda_{\min}^{\text{phys}}(L_A) \ge c/(\beta a^2) \to +\infty$) holds identically in gapless $d=5$ $SU(2)$, pure-adjoint $\beta_F=0$, `R8-adj`, and wrong-slope $K > K_0$ 4D free gluons — NO purely kinematic/spectral bridge to `Thm 4.3B`/`7C`/`E18` exists | `PROVED KILL` / `CHECKED` (`[PASS 2]`) |
| **Theorem 4.4C** | Exact quenched color-singlet pair-walk identity $\sum_{x,y}\|e^{-t L_A}(x,y)\|_{\text{HS}}^2 = \operatorname{Tr}(e^{-2t L_A}) \le 3|\Lambda| e^{-2t\lambda_{\min}(L_A)}$ (`4.34e-19`), exact constant-length singlet counterexample $\Phi_1 = \Phi_2 = \hat{n}(x)$ ($\mathcal{E}_0(S) \equiv 0$ vs $\mathcal{E}_A(\Phi_1) \ge \lambda_{\min}(L_A)|\Lambda|$), and physical-scale smeared $\kappa_A(r)$ comparator separation | `PROVED` / `CHECKED` (`[PASS 3]`) |
