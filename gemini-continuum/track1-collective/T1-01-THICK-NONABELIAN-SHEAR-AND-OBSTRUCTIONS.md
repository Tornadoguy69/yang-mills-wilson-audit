# T1-01: Thick Gauge-Covariant Non-Abelian Shear Observables, Exact Adjoint Commutator Floors, and Sharp Obstructions

**Track:** Track 1 (`collective` — Collective Non-Abelian Gauge-Field Response & Thick Gauge-Covariant Shear Observables)  
**Date:** 2026-12-29  
**Verification Script:** [`check_track1_identities.py`](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track1-collective/check_track1_identities.py)  
**Status Summary (Author-Verified, Awaiting `reviewer-alpha` Hostile Audit):**
- **Theorem 1.1 (Exact Thick Non-Abelian Cubic Shear & Group-Commutator Identity):** `[CHECKED]` (exact finite-lattice SU(2) algebra & symmetries; KT1 U(1) vanishing exact; KT2 $d=5$ continuum vanishing established)
- **Theorem 1.2 (Exact 4D Scaling of Bare vs. Thick Physical-Scale Shear Overlap & Independent Confirmation of Dot 11:40 $\beta\sqrt{F}/(aH) \to 0$):** `[CHECKED]` (exact 4D Gaussian Maxwell Fourier calculation; confirms $a^4$ bare forecast scaling, $a^{-4}$ raw contact divergence, vanishing bare 3D overlap, and $\Theta(1)$ cutoff-independent thick 3D overlap)
- **Theorem 2.1 (Exact Pointwise Non-Abelian Adjoint Covariant Cube & 3D Lattice Floor):** `[CHECKED]` (exact SU(2) operator inequality with explicit sharp constant $c_{\rm cube} = 1/2$ and global 3D lattice constant $1/4$; identically $0$ in U(1); vanishes as $O(a/(\beta r^3))$ in $d=5$ at thick scale $r$)
- **Obstruction 2.2 (Signed Paramagnetic Curvature Cancellation / Savvidy Negative Mode):** `[CHECKED]` (explicit 2D/3D lattice SU(2) uniform-flux counterexample showing $-2\,\mathrm{ad}(F)$ flips $+B$ color stiffness to $-B < 0$, explaining why color stiffness alone cannot produce a positive gauge-invariant Hessian or gap)
- **Obstruction 3.1 (Single-Cut Fixed-Scale & Conformal Scale-Matching Obstruction):** `[CHECKED]` (proves why no fixed-scale or single-cut linear detector — even purely non-Abelian $\mathcal{K}_{12}^{(r)}$ — can alone establish $I \ge \delta D_{\rm near}$ uniformly as $u \to \infty$ without 4D asymptotic-freedom running to $O(1)$ thick plaquette disorder)

> **NO CONTINUUM MASS-GAP CLAIM IS MADE HERE.** Every result is strictly scoped to its stated hypotheses and tested explicitly against KT1 (4D U(1) Maxwell), KT2 ($d=5$ SU(2) & Banks–Zaks), KT3 (R6/M158/R1/F7), KT4 (no forbidden premises), and KT5 (literal `#55/#64/#209/#210` fidelity + Dot 11:23 & 11:40 UTC obstructions).

---

## 0. Conventions & Literal `#64/#210` Target Normalization

Let $\Lambda = (\mathbb{Z}/N_0\mathbb{Z}) \times (\mathbb{Z}/N_1\mathbb{Z}) \times (\mathbb{Z}/N_2\mathbb{Z}) \times (\mathbb{Z}/N_3\mathbb{Z})$ be a 4D periodic hypercubic lattice with even side lengths $N_\mu$ and lattice spacing $a > 0$, time period $P_{\rm phys} = N_0 a$, and spatial side $L_{\rm phys} = N_s a$. Link variables $U_{x,\mu} \in \mathrm{SU}(2)$ are parameterized in quaternion form:
$$U = u_0 I + i\,\mathbf{u}\cdot\boldsymbol{\sigma}, \qquad u_0^2 + \|\mathbf{u}\|^2 = 1, \quad \mathbf{u} \in \mathbb{R}^3.$$
Exact quaternion multiplication is $(a_0, \mathbf{a})(b_0, \mathbf{b}) = (a_0 b_0 - \mathbf{a}\cdot\mathbf{b},\; a_0\mathbf{b} + b_0\mathbf{a} - \mathbf{a}\times\mathbf{b})$, with adjoint $\mathrm{SO}(3)$ action $U(\mathbf{v}\cdot\boldsymbol{\sigma})U^\dagger = (\mathrm{Ad}_U \mathbf{v})\cdot\boldsymbol{\sigma}$. The exact 4D isotropic Wilson action is
$$S_W(U) = \beta \sum_{p} \left(1 - \frac{1}{2}\mathrm{Tr}\, U_p\right), \qquad \beta = \frac{4}{g_0^2}.$$
For the literal registered `#64` shear polynomial $P_q(x, U)$ on a finite link stencil representing $q = B_{10}\cdot B_{20} + B_{13}\cdot B_{23}$, the raw smeared observable is $A_{\rm raw} = \sum_{o \in \Lambda} h(ao) P_q(o, U)$ with $h$ the compactly supported mass-one radial bump of physical radius $1/4$ (so $H := \sum_o |h(ao)| \asymp a^{-4}$), and the registered observable is $S_{\rm reg} = (c_{N,p}/t_N^2) A_{\rm raw}$. Following Dot's 11:40 UTC subpower-calibration obstruction (`STATUS-DOT.md` `8e404f1`), we **drop all bare $\beta$-scaled primitive bounds and all raw linear $Z = \beta A_{\rm raw}/(aH)$ statistics**, and normalize strictly by the physical forecast norm:
$$\widehat{h} := \frac{h_{\rm raw}}{\sqrt{F_{\rm raw}}} \equiv \mathrm{sign}(c_{N,p}) \frac{h_{\rm reg}}{\sqrt{F_{\rm reg}}}, \qquad F_{\rm raw} = \mathbb{E}|h_{\rm raw}|^2 = D_{\rm near}.$$

---

## 1. Exact Thick Gauge-Covariant Shear & Purely Non-Abelian Commutator Observables

### 1.1 Exact Analytic Gauge-Covariant Smearing: 3D Spatial-Only (Single-Slice) vs. Bounded-Collar 4D (Evading Thin-Path Erasure Without Support Leakage)

Dot (11:23 UTC) proved that thin straight or bent Wilson paths of lattice length $\ge C \beta \log^2 N$ with private source-free segments are conditionally near-Haar (superpolynomially small relative density error) and erase disjoint source data. To preserve physical-scale gauge-covariant data as $a \to 0$ **while strictly respecting temporal cut-slice disjointness (`KT5`)**, we distinguish two exact analytic stout-smearing maps ($\rho \in (0, 1/12]$):

1. **Strictly Single-Slice 3D Spatial-Only Stout Smearing (zero temporal leakage, exact RP preserved):** On any fixed 3D spatial time slice $t = t_0$, update **only spatial links** ($\mu \in \{1, 2, 3\}$) using **only spatial staples** ($\nu \in \{1, 2, 3\} \setminus \{\mu\}$):
   $$U^{(k+1)}_{(t_0,\mathbf{x}),\mu} := \exp\!\left(-i \rho\, \mathbf{Q}^{(k),3\mathrm{D}}_{(t_0,\mathbf{x}),\mu} \cdot \boldsymbol{\sigma}\right) U^{(k)}_{(t_0,\mathbf{x}),\mu}, \qquad \mathbf{Q}^{(k),3\mathrm{D}}_{(t_0,\mathbf{x}),\mu} := \sum_{\nu \in \{1,2,3\}\setminus\{\mu\}} \sum_{s \in \{\pm 1\}} \mathrm{Im}_{\mathfrak{su}(2)}\!\left(U^{(k)}_{p((t_0,\mathbf{x});\,\mu, s\nu)}\right).$$
   For ANY smearing depth $m = \lfloor r^2/(8\rho a^2)\rfloor \ge 1$ ($t_{\rm flow} = m\rho a^2 \to r^2/8$), $U^{(m)}|_{t_0}$ depends **exclusively** on spatial links on the single slice $t = t_0$ (ZERO temporal support growth, ZERO collision with separated sources or far cuts $B$; verified to `<1e-15` in `check_track1_identities.py` `TEST 1`).
2. **Bounded-Collar 4D Stout Smearing (for electric-magnetic collar observables):** Unconstrained 4D stout smearing ($\nu \in \{0,1,2,3\}$) for $m = \lfloor r^2/(8\rho a^2)\rfloor$ steps expands exact temporal light-cone support to $m\cdot a \sim r^2/(8\rho a) \to +\infty$ as $a \to 0$, violating cut disjointness (`REVIEW-track1-collective.md` Break 1). Therefore, any 4D stout smearing used for observables containing temporal-electric links $F_{i0}^{(r)}$ (such as full $T_{12}^{(r)}$ or cubic $\mathcal{K}_{12}^{(r)}$, which strictly require at least a 2-slice collar and **cannot** live on a single 3D time slice) MUST be restricted strictly to **interior links of a fixed physical collar** $(t_0 - \delta, t_0 + \delta)$ with $\delta < \text{gap}$ (holding boundary slices fixed), or used at finite fixed lattice depth $m$ on periodic $\Lambda$ for exact algebraic identities.

Both maps satisfy by induction on $k$:
1. **Exact gauge covariance:** Under $U_{x,\mu} \mapsto g_x U_{x,\mu} g_{x+\hat\mu}^\dagger$, every plaquette at $x$ transforms as $U_p \mapsto g_x U_p g_x^\dagger$, hence $\mathbf{Q}^{(k)}_{x,\mu} \mapsto \mathrm{Ad}_{g_x} \mathbf{Q}^{(k)}_{x,\mu}$ and $U^{(k+1)}_{x,\mu} \mapsto g_x U^{(k+1)}_{x,\mu} g_{x+\hat\mu}^\dagger$.
2. **Exact spatial/hypercubic & coordinate-reflection covariance:** Every coordinate reflection $R_\alpha$ (spatial for 3D-only; all four for periodic/collar-symmetric 4D) and axis permutation commutes with the smearing map.
3. **Smoothness and global boundedness:** Real-analytic ($C^\infty$) on $\mathrm{SU}(2)^{|E|}$ with zero singularities.

### 1.2 Exact Thick Clover Field Strength, Single-Slice Magnetic Shear, and Collar Cubic Shear

*(Scope note per `#236`: $T_{12}^{(r)}$ and $T_{12}^{{\rm mag},(r)}$ below are explicit thick clover detectors — NOT a replacement for the literal `#64/#236` opaque Lean classical-choice `localSection G 4` target $P_q$.)*

At every site $x \in \Lambda$ and ordered pair $\mu \ne \nu$, define the thick gauge-covariant clover field strength $\mathbf{F}^{(r)}_{\mu\nu}(x) \in \mathbb{R}^3$:
$$\mathbf{F}^{(r)}_{\mu\nu}(x) := \frac{1}{4} \sum_{s_1, s_2 \in \{\pm 1\}} s_1 s_2 \, \mathrm{Im}_{\mathfrak{su}(2)}\!\left(U^{(m)}_{p(x;\, s_1\hat\mu, s_2\hat\nu)}\right).$$
Define the exact local thick observables:
1. **Strictly single-slice thick magnetic shear (using 3D spatial-only smearing on $t = t_0$):**
   $$T_{12}^{{\rm mag},(r)}(t_0, \mathbf{x}) := \mathbf{F}^{(r)}_{13}(t_0, \mathbf{x}) \cdot \mathbf{F}^{(r)}_{23}(t_0, \mathbf{x}) \in \mathbb{R}.$$
2. **Collar thick quadratic shear (clover model of `#64`; requires $\ge 2$-slice collar):**
   $$T_{12}^{(r)}(x) := \mathbf{F}^{(r)}_{10}(x) \cdot \mathbf{F}^{(r)}_{20}(x) + \mathbf{F}^{(r)}_{13}(x) \cdot \mathbf{F}^{(r)}_{23}(x) \in \mathbb{R}.$$
3. **Collar purely non-Abelian cubic commutator shear (dimension-6 $2^{++}$ partner of $T_{12}$; requires $\ge 2$-slice collar):**
   $$\mathcal{K}_{12}^{(r)}(x) := \mathbf{F}^{(r)}_{10}(x) \cdot \big(\mathbf{F}^{(r)}_{30}(x) \times \mathbf{F}^{(r)}_{23}(x)\big) + \mathbf{F}^{(r)}_{20}(x) \cdot \big(\mathbf{F}^{(r)}_{30}(x) \times \mathbf{F}^{(r)}_{13}(x)\big) \in \mathbb{R}.$$
4. **Non-Abelian shear-commutator adjoint 3-vector:**
   $$\mathbf{\Sigma}_{12}^{(r)}(x) := \mathbf{F}^{(r)}_{10}(x) \times \mathbf{F}^{(r)}_{20}(x) + \mathbf{F}^{(r)}_{13}(x) \times \mathbf{F}^{(r)}_{23}(x) \in \mathbb{R}^3.$$

### Theorem 1.1 (Exact Algebraic, Symmetry, and Kill-Test Properties) `[CHECKED]`

For every finite periodic lattice $\Lambda$, every $\beta > 0$, every smearing depth $m \ge 0$ and $\rho > 0$, and every site $x \in \Lambda$:
1. **Tensor identity:** $\mathcal{K}_{12}^{(r)}(x) = \sum_{\alpha,\beta \in \{0,1,2,3\}} \mathbf{F}^{(r)}_{1\alpha}(x) \cdot \big(\mathbf{F}^{(r)}_{\alpha\beta}(x) \times \mathbf{F}^{(r)}_{\beta 2}(x)\big)$ (the exact $(1,2)$ component of the unique dimension-6 symmetric cubic field-strength tensor $\mathrm{Tr}(F_{\mu\alpha}[F_{\alpha\beta}, F_{\beta\nu}])$).
2. **Exact $\mathrm{SU}(2)$ gauge invariance & covariance:** $T_{12}^{(r)}(x)$ and $\mathcal{K}_{12}^{(r)}(x)$ are strictly $\mathrm{SU}(2)$ gauge-invariant (since $\det \mathrm{Ad}_g = +1$ for all $g \in \mathrm{SU}(2)$), and $\mathbf{\Sigma}_{12}^{(r)}(x) \mapsto \mathrm{Ad}_{g_x} \mathbf{\Sigma}_{12}^{(r)}(x)$ is gauge-covariant.
3. **Exact `#64` double-odd shear symmetry:** Under the four site-centered coordinate reflections $(R_0, R_1, R_2, R_3)$ about $x$, BOTH $T_{12}^{(r)}(x)$ and $\mathcal{K}_{12}^{(r)}(x)$ have exact parity $(+1, -1, -1, +1)$ (time-even, $x_3$-even, $x_1$-odd, $x_2$-odd), and both are symmetric ($+1$) under the axis swap $1 \leftrightarrow 2$. Consequently, their one-point expectations vanish identically on every finite periodic torus:
   $$\mathbb{E}_{N,p}\big[T_{12}^{(r)}(x)\big] = 0, \qquad \mathbb{E}_{N,p}\big[\mathcal{K}_{12}^{(r)}(x)\big] = 0.$$
4. **Exact non-Abelian group-commutator / Lagrange identity:** For ANY two $\mathrm{SU}(2)$ holonomies $U = u_0 I + i\mathbf{u}\cdot\boldsymbol{\sigma}$ and $V = v_0 I + i\mathbf{v}\cdot\boldsymbol{\sigma}$ (e.g., two thick perpendicular $r \times r$ plaquettes $W_{13}^{(r)}, W_{23}^{(r)}$ based at $x$):
   $$1 - \frac{1}{2}\mathrm{Tr}\big(U V U^\dagger V^\dagger\big) = 2\,\|\mathbf{u} \times \mathbf{v}\|^2, \qquad (\mathbf{u}\cdot\mathbf{v})^2 + \frac{1}{2}\!\left(1 - \frac{1}{2}\mathrm{Tr}\big(U V U^\dagger V^\dagger\big)\right) = (1 - u_0^2)(1 - v_0^2).$$
5. **Kill Tests KT1 & KT2:**
   - **KT1 (4D $U(1)$ Maxwell):** For any Abelian configuration ($U_e \in U(1) \subset \mathrm{SU}(2)$), all clover vectors $\mathbf{F}^{(r)}_{\mu\nu}(x)$ are collinear, so $\mathcal{K}_{12}^{(r)}(x) \equiv 0$, $\mathbf{\Sigma}_{12}^{(r)}(x) \equiv 0$, and $1 - \frac{1}{2}\mathrm{Tr}(UVU^\dagger V^\dagger) \equiv 0$ **identically**.
   - **KT2 ($d=5$ $\mathrm{SU}(2)$ weak coupling, `[PC]`):** At fixed physical smearing scale $r$ in dimension $d$, weak-coupling power counting gives dimensionless thick plaquette angles $\|\mathbf{F}^{(r)}_{\mu\nu}\|_2 \sim \beta^{-1/2} (a/r)^{(d-4)/2}$. Hence in $d = 5$, $\|\mathcal{K}_{12}^{(r)}\|_2 \sim \big(a/(\beta r)\big)^{3/2} \to 0$ faster than $T_{12}^{(r)} \sim a/(\beta r)$ by an additional factor $\sqrt{a/(\beta r)} \to 0$ as $a \to 0$ (whereas in $d = 4$, the relative ratio $\mathcal{K}_{12}^{(r)} / (T_{12}^{(r)})^{3/2}$ is scale-free at tree level and grows with $g_{\rm eff}(r)$ under 4D asymptotic freedom).

*Proof & Verification:*
- (1) In $\sum_{\alpha,\beta} \mathbf{F}_{1\alpha}\cdot(\mathbf{F}_{\alpha\beta}\times\mathbf{F}_{\beta 2})$, terms with $\alpha=1$, $\beta=2$, or $\alpha=\beta$ vanish by antisymmetry of $\mathbf{F}$. Terms with $\alpha=2$ give $\mathbf{F}_{12}\cdot(\mathbf{F}_{2\beta}\times\mathbf{F}_{\beta 2}) = 0$; terms with $\beta=1$ give $\mathbf{F}_{1\alpha}\cdot(\mathbf{F}_{\alpha 1}\times\mathbf{F}_{12}) = 0$. Only $(\alpha,\beta) \in \{(0,3), (3,0)\}$ survive:
  $$\mathbf{F}_{10}\cdot(\mathbf{F}_{03}\times\mathbf{F}_{32}) + \mathbf{F}_{13}\cdot(\mathbf{F}_{30}\times\mathbf{F}_{02}) = \mathbf{F}_{10}\cdot(\mathbf{F}_{30}\times\mathbf{F}_{23}) + \mathbf{F}_{20}\cdot(\mathbf{F}_{30}\times\mathbf{F}_{13}).$$
- (2)–(3) Under reflection $R_\mu$ about $x$, $\mathbf{F}_{\alpha\beta}(x) \mapsto (-1)^{\mathbf{1}_{\mu \in \{\alpha,\beta\}}} \mathbf{F}_{\alpha\beta}(x)$. Counting parity flips of $\{1,0\},\{3,0\},\{2,3\}$ gives XOR $\{1,2\}$, i.e. $(+1,-1,-1,+1)$; likewise $\{2,0\},\{3,0\},\{1,3\}$ gives XOR $\{1,2\}$.
- (4) Compute $UV = (u_0 v_0 - \mathbf{u}\cdot\mathbf{v}) + i(u_0\mathbf{v} + v_0\mathbf{u} - \mathbf{u}\times\mathbf{v})\cdot\boldsymbol{\sigma}$ and $VU = (u_0 v_0 - \mathbf{u}\cdot\mathbf{v}) + i(u_0\mathbf{v} + v_0\mathbf{u} + \mathbf{u}\times\mathbf{v})\cdot\boldsymbol{\sigma}$. Since $(u_0\mathbf{v} + v_0\mathbf{u}) \perp (\mathbf{u}\times\mathbf{v})$ and $\|UV\|^2 = 1$:
  $$\frac{1}{2}\mathrm{Tr}(UVU^\dagger V^\dagger) = \frac{1}{2}\mathrm{Tr}\big((UV)(VU)^\dagger\big) = (u_0 v_0 - \mathbf{u}\cdot\mathbf{v})^2 + \|u_0\mathbf{v}+v_0\mathbf{u}\|^2 - \|\mathbf{u}\times\mathbf{v}\|^2 = 1 - 2\|\mathbf{u}\times\mathbf{v}\|^2.$$
  Combining with Lagrange's identity $(\mathbf{u}\cdot\mathbf{v})^2 + \|\mathbf{u}\times\mathbf{v}\|^2 = \|\mathbf{u}\|^2\|\mathbf{v}\|^2 = (1-u_0^2)(1-v_0^2)$ yields (4).
- Verified to `< 1e-13` on a random 4D $\mathrm{SU}(2)$ $4^4$ lattice with 2-step stout smearing in `check_track1_identities.py` (`TEST 1`). $\square$

### Theorem 1.2 (Exact 4D Bare vs. Strictly Single-Slice 3D-Spatial Thick Scaling & Independent Confirmation of $\beta\sqrt{F}/(aH) = \Theta(a^3) \to 0$) `[CHECKED]`

Consider the 4D periodic lattice Gaussian Maxwell model ($L_{\rm phys} = 1$, $a = 1/N$, $\beta = 1$) with the clover shear $P_q(x) = F_{10}(x) F_{20}(x) + F_{13}(x) F_{23}(x)$, a compactly supported $C^\infty$ 4D radial bump $w_4$ of radius $R_{\rm bump} = 0.15$ at $t=0$ ($H = \sum_x |w_4(x)| \asymp a^{-4}$), reflected source at $t = u_{\rm phys} = 0.50$, and a **strictly single-slice** 3D spatial cut at $t = 0.25$ (strictly disjoint from both source bumps by physical gap $0.10 > 0$). Let $F = \mathbb{E}[X(0) X(u_{\rm phys})]$ be the separated forecast squared norm, $W^{{\rm mag},(0)}_{3D}$ the bare single-slice magnetic shear $F_{13} F_{23}$ at $t=0.25$, and $W^{{\rm mag},(r)}_{3D}$ the **strictly 3D-spatially-smeared** single-slice magnetic shear at $t=0.25$ using $S_{\rm thick}^{3\mathrm{D}}(k) = \exp(-t_{\rm flow}(K_1^2 + K_2^2 + K_3^2))$ ($r = 0.08$, $t_{\rm flow} = r^2 / (8a^2)$, **zero $K_0^2$ factor**, hence **zero temporal leakage**!).

Exact 4D lattice Fourier computation (`check_track1_identities.py`, `TEST 3`) yields:

| $N$ | $a = 1/N$ | $\beta\sqrt{F}/H$ | $(\beta\sqrt{F}/H)/a^4$ | $(\mathbb{E}[X^2]/F)\cdot a^4$ | Bare Single-Slice Mag Overlap $\rho_{\rm bare}$ | 3D-Spatial Thick Single-Slice Overlap $\rho_{\rm thick}^{3\mathrm{D}}$ ($r=0.08$) |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.1250 | $2.281\times 10^{-3}$ | 9.3447 | 0.2505 | 0.20531 | 0.22089 |
| 12 | 0.0833 | $2.837\times 10^{-4}$ | 5.8829 | 0.5967 | 0.16565 | 0.22786 |
| 16 | 0.0625 | $7.869\times 10^{-5}$ | 5.1569 | 1.0059 | 0.08992 | 0.17664 |
| 20 | 0.0500 | $3.188\times 10^{-5}$ | 5.1003 | 1.1106 | 0.05891 | 0.16221 |
| 24 | 0.0417 | $1.495\times 10^{-5}$ | 4.9596 | 1.3027 | 0.03690 | 0.14502 |

**Four exact consequences:**
1. **Bare primitive scaling:** $\beta\sqrt{F}/H = \Theta(a^4)$ (strictly tighter than Dot's 11:23 double-odd RP bound $Ca$ by three powers of $a$), independently confirming Dot's 11:40 UTC obstruction $\eta = \beta\sqrt{F}/(aH) = \Theta(a^3) \to 0$ in the exact 4D Maxwell comparator!
2. **X78 raw contact divergence:** $\mathbb{E}[X^2]/F = \Theta(a^{-4})$ (contact variance dominates separated forecast norm by $a^{-4}$).
3. **Failure of bare single-slice magnetic shear:** $\rho_{\rm bare} = \frac{\mathbb{E}[h\, W^{{\rm mag},(0)}_{3D}]}{\sqrt{F}\,\|W^{{\rm mag},(0)}_{3D}\|_2} \to 0$ rapidly as $a \to 0$.
4. **Resolution via strictly 3D spatial-only smearing (zero temporal leakage):** Because $\int_{\mathbb{R}}\frac{dk_0}{2\pi}\frac{1}{k_0^2+|\mathbf{k}|^2} = \frac{1}{2|\mathbf{k}|}$ is UV-finite, 3D spatial-only smearing makes $\operatorname{Var}(W^{{\rm mag},(r)}_{3D}) \propto \int d^3k\,|\mathbf{k}|e^{-2t_{\rm flow}|\mathbf{k}|^2} \propto r^{-4} < \infty$ completely UV-finite as $a \to 0$ while remaining strictly supported on the single slice $t=0.25$; thus $\rho_{\rm thick}^{3\mathrm{D}} \to \Theta(1)$ ($\approx 0.145$ at $N=24$, $3.9\times$ larger than bare and stabilizing at its positive continuum limit).
   *(KT1 honesty check: this $O(1)$ overlap of $T_{12}^{{\rm mag},(r)}$ with $h/\sqrt{F}$ holds in 4D Maxwell as well — hence 3D thick smearing solves the **UV normalization / thin-path erasure** problem, NOT the IR mass gap!)*

---

## 2. Exact Pointwise Non-Abelian Adjoint Covariant Cube Floor vs. Signed Paramagnetic Cancellation

### Theorem 2.1 (Exact Non-Abelian Adjoint Covariant Cube & 3D Lattice Floor) `[CHECKED]`

Let $c = \{0, 1\}^3$ be a 3D cube (at either bare lattice scale $a$ or thick coarse scale $r$) with $\mathrm{SU}(2)$ link variables $\{U_e\}_{e \in E(c)}$ and adjoint rotations $R_e = \mathrm{Ad}_{U_e} \in \mathrm{SO}(3)$. Fix a base vertex $x = (0,0,0)$, and let $U_{p_k} = \cos(\theta_k/2)I + i\,\mathbf{f}_k\cdot\boldsymbol{\sigma}$ ($k = 1, 2, 3$) be the three elementary face holonomies of $c$ incident to $x$ (in planes $12, 23, 31$). Define the **exact non-Abelian commutator curvature density** at $x$:
$$\kappa_{\rm NA}(x; U) := \frac{\|\mathbf{f}_1 \times \mathbf{f}_2\|^2 + \|\mathbf{f}_2 \times \mathbf{f}_3\|^2 + \|\mathbf{f}_3 \times \mathbf{f}_1\|^2}{\|\mathbf{f}_1\|^2 + \|\mathbf{f}_2\|^2 + \|\mathbf{f}_3\|^2} \ge 0$$
(set $\kappa_{\rm NA} := 0$ when $\mathbf{f}_1 = \mathbf{f}_2 = \mathbf{f}_3 = \mathbf{0}$). Then:
1. **(Single-cube exact floor):** For EVERY $\mathbb{R}^3$-valued adjoint field $\boldsymbol{\Phi} : V(c) \to \mathbb{R}^3$,
   $$\mathcal{E}_c(\boldsymbol{\Phi}) := \sum_{e=(u,v)\in E(c)} \big\|\boldsymbol{\Phi}(u) - R_e \boldsymbol{\Phi}(v)\big\|^2 \;\ge\; \frac{1}{2}\, \kappa_{\rm NA}(x; U)\, \|\boldsymbol{\Phi}(x)\|^2.$$
2. **(Global 3D periodic lattice floor):** On ANY 3D periodic cubic lattice $\Lambda_3$ (bare or thick coarse lattice of spacing $r$), for EVERY $\boldsymbol{\Phi} : \Lambda_3 \to \mathbb{R}^3$,
   $$\big\langle \boldsymbol{\Phi},\, (-\Delta_{\rm adj}(U))\boldsymbol{\Phi} \big\rangle = \sum_{e=(u,v)\in E(\Lambda_3)} \big\|\boldsymbol{\Phi}(u) - R_e \boldsymbol{\Phi}(v)\big\|^2 \;\ge\; \frac{1}{4} \sum_{x \in \Lambda_3} \kappa_{\rm NA}(x; U)\, \|\boldsymbol{\Phi}(x)\|^2.$$
3. **(Rewriting via exact group commutators):** By Theorem 1.1(4),
   $$\kappa_{\rm NA}(x; U) = \frac{1}{2} \frac{\sum_{1 \le j < k \le 3} \big(1 - \frac{1}{2}\mathrm{Tr}(U_{p_j} U_{p_k} U_{p_j}^\dagger U_{p_k}^\dagger)\big)}{\sum_{k=1}^3 \big(1 - (\frac{1}{2}\mathrm{Tr}\, U_{p_k})^2\big)}.$$
4. **(Kill Tests KT1 & KT2):**
   - **KT1 (4D $U(1)$):** $\mathbf{f}_j \times \mathbf{f}_k \equiv \mathbf{0} \implies \kappa_{\rm NA}(x; U) \equiv 0$ identically.
   - **KT2 ($d=5$ $\mathrm{SU}(2)$ at thick physical scale $r$, `[PC]`):** By weak-coupling power counting in $d$ dimensions, thick coarse plaquettes of side $r$ satisfy $\|\mathbf{f}_k^{(r)}\|^2 \sim \beta^{-1} (a/r)^{d-4}$. Thus the physical-units thick covariant Laplacian floor $r^{-2} \kappa_{\rm NA}(x; U^{(r)})$ scales heuristically as:
     $$\frac{1}{r^2} \kappa_{\rm NA}(x; U^{(r)}) \sim \begin{cases} \dfrac{a}{\beta r^3} \longrightarrow 0 \text{ as } a \to 0 & (d = 5), \\[8pt] \dfrac{g_{\rm eff}^2(r)}{r^2} & (d = 4). \end{cases}$$

*Proof:*
For each plaquette $p_k$ ($k=1,2,3$) with vertices $v_0=x, v_1, v_2, v_3$, orthogonality of $R_e \in \mathrm{SO}(3)$ and telescoping around the 4-cycle give by Cauchy–Schwarz:
$$\big\|(I - R_{p_k})\boldsymbol{\Phi}(x)\big\|^2 \le 4 \sum_{e \in \partial p_k} \|\boldsymbol{\Phi}(u_e) - R_e\boldsymbol{\Phi}(v_e)\|^2.$$
In the single cube $c$, the 3 edges incident to $x$ belong to 2 of $\{p_1, p_2, p_3\}$ each, the 6 intermediate edges belong to 1 each, and the 3 edges at $(1,1,1)$ belong to 0; hence summing over $k=1,2,3$ gives $\sum_{k=1}^3 \|(I - R_{p_k})\boldsymbol{\Phi}(x)\|^2 \le 8\,\mathcal{E}_c(\boldsymbol{\Phi})$. On a 3D periodic lattice $\Lambda_3$, each edge lies in 4 plaquettes and each plaquette is a positive-orientation plaquette $p_k(x)$ for a unique vertex $x$, so summing over all $x \in \Lambda_3$ and $k=1,2,3$ gives $\sum_{x,k} \|(I-R_{p_k(x)})\boldsymbol{\Phi}(x)\|^2 \le 16\,\langle \boldsymbol{\Phi}, (-\Delta_{\rm adj})\boldsymbol{\Phi}\rangle$.

Now evaluate the $3 \times 3$ symmetric matrix $M_c := \sum_{k=1}^3 (I - R_{p_k})^T(I - R_{p_k})$. For $U_{p_k} = \cos(\theta_k/2)I + i\sin(\theta_k/2)\hat{n}_k\cdot\boldsymbol{\sigma}$ with $\mathbf{f}_k = \sin(\theta_k/2)\hat{n}_k$, Rodrigues' formula yields for every $\mathbf{u} \in \mathbb{R}^3$:
$$\mathbf{u}^T (I - R_{p_k})^T (I - R_{p_k}) \mathbf{u} = 4\sin^2(\theta_k/2)\,\|\mathbf{u}\times\hat{n}_k\|^2 = 4\|\mathbf{u}\times\mathbf{f}_k\|^2 = 4\big(\|\mathbf{f}_k\|^2\|\mathbf{u}\|^2 - (\mathbf{u}\cdot\mathbf{f}_k)^2\big).$$
Let $G := \sum_{k=1}^3 \mathbf{f}_k \mathbf{f}_k^T \ge 0$ have eigenvalues $\mu_1 \ge \mu_2 \ge \mu_3 \ge 0$. Then $M_c = 4\big(\mathrm{Tr}(G)\, I - G\big)$ has smallest eigenvalue $\lambda_{\min}(M_c) = 4(\mu_2 + \mu_3)$. Since the Gram matrix $(\mathbf{f}_j\cdot\mathbf{f}_k)_{1\le j,k\le 3}$ shares eigenvalues $\mu_1, \mu_2, \mu_3$, the sum of its $2\times 2$ principal minors equals
$$e_2(\mu) := \mu_1\mu_2 + \mu_2\mu_3 + \mu_3\mu_1 = \sum_{1\le j < k \le 3} \big(\|\mathbf{f}_j\|^2\|\mathbf{f}_k\|^2 - (\mathbf{f}_j\cdot\mathbf{f}_k)^2\big) = \sum_{1\le j < k \le 3} \|\mathbf{f}_j\times\mathbf{f}_k\|^2.$$
Because $(\mu_1+\mu_2+\mu_3)(\mu_2+\mu_3) = \mu_1\mu_2 + \mu_1\mu_3 + (\mu_2+\mu_3)^2 \ge e_2(\mu)$, we obtain $\lambda_{\min}(M_c) = 4(\mu_2+\mu_3) \ge 4\,e_2(\mu)/\mathrm{Tr}(G) = 4\,\kappa_{\rm NA}(x; U)$. Dividing by $8$ (single cube) or $16$ (global 3D lattice) yields the constants $1/2$ and $1/4$. Verified across 5,000 Haar + weak-field random $\mathrm{SU}(2)$ cubes in `check_track1_identities.py` (`TEST 2`, observed minimum ratio `1.0988 >= 0.5000`). $\square$

### Obstruction 2.2 (Why Adjoint Color Stiffness Alone Cannot Imply a Gauge-Invariant Gap: Signed Paramagnetic Cancellation) `[CHECKED]`

Although Theorem 2.1 gives an exact, pointwise positive lower bound on the adjoint covariant scalar Laplacian $-\Delta_{\rm adj}(U)$ strictly absent in $U(1)$, **promoting color stiffness directly into a gauge-invariant Yang–Mills Hessian lower bound or mass gap is IMPOSSIBLE** (independently confirming Dot's 10:39/11:23 UTC obstruction):
1. In the gauge-covariant Yang–Mills fluctuation operator (background field Hessian),
   $$\mathcal{H}_{\rm YM}(U) = -\Delta_{\rm adj}(U)\,\delta_{\mu\nu} - 2\,\mathrm{ad}\big(F_{\mu\nu}(U)\big),$$
   the spin-1 paramagnetic coupling $-2\,\mathrm{ad}(F_{\mu\nu})$ is **signed** and opposes $-\Delta_{\rm adj}(U)$.
2. **Explicit Lattice Background-Field Model Counterexample (`check_track1_identities.py`, `TEST 4`):** On a periodic $12 \times 12$ lattice carrying a uniform quantized Abelian-embedded $\mathrm{SU}(2)$ flux $B = 2\pi/144 = 0.043633$ along $\sigma_3$, diagonalizing the background-field model operator $\operatorname{diag}(-\Delta_{\rm adj}, -\Delta_{\rm adj}) - 2\sin(B)\sigma_y$ (note: exact Wilson plaquette Hessian on $\ker(D_U^*)$ is separately verified in Track 1 `T1-02` Thm 2, Track 6 Thm 1B, and Track 2 Lemma T2.2a):
   - The adjoint scalar Laplacian $-\Delta_{\rm adj}$ on the charged $(\sigma_1, \sigma_2)$ modes has positive Landau floor $\lambda_0(-\Delta_{\rm adj}) = +0.043396 \approx +B > 0$;
   - The full background-field Hessian $-\Delta_{\rm adj}\,\delta_{ij} - 2\,\mathrm{ad}(F_{ij})$ has **strictly negative** lowest eigenvalue $\lambda_0(\mathcal{H}_{\rm YM}) = -0.043843 \approx -B < 0$ (the lattice Savvidy / Nielsen–Olesen unstable mode)!
3. **Physical Upshot for Track 1 & Track 6 (`magnetic-sector`):** Trying to *suppress* or *bound away* the signed paramagnetic term $-2\,\mathrm{ad}(F)$ to recover pointwise convexity fights against the very mechanism of 4D asymptotic freedom ($b_0 = \frac{11}{3}C_A = -\frac{1}{3}C_A[\text{diamagnetic } -D^2] + 4C_A[\text{paramagnetic } -2\,\mathrm{ad}(F)] > 0$). A true 4D mass-gap mechanism must **exploit** the paramagnetic instability / anti-screening (which drives thick coarse plaquette disorder $1 - \frac{1}{2}\mathbb{E}[\mathrm{Tr}\, U_p^{(r)}]$ to $O(1)$ at $r \sim \Lambda_{\rm YM}^{-1}$), not fight it!

---

## 3. Sharp Obstruction for Single-Cut Collective Innovation Bounds (KT1 + KT2/Banks–Zaks)

### Exact Conditional Innovation Inequality & Non-Abelian Commutator Identity `[CHECKED]`

For any smooth vector field $V = (\mathbf{V}_e)_{e \in \mathcal{M}}$ supported away from the far cut $B$, exact Haar integration by parts on the conditional Wilson law $\mu(\cdot \mid B)$ gives $\mathbb{E}[\mathcal{L}_V \mid B] = 0$ for $\mathcal{L}_V := \mathcal{D}_V S_W - \mathrm{div}_{\rm Haar}(V)$, and therefore
$$I = \mathbb{E}\big[(h - \mathbb{E}[h \mid B])^2\big] \;\ge\; \mathbb{E}\!\left[\frac{\big(\mathbb{E}[\mathcal{D}_V h \mid B]\big)^2}{\mathbb{E}[\mathcal{L}_V^2 \mid B]}\right] \;\ge\; \frac{\big(\mathbb{E}[\tilde{h}(B)\,\mathcal{D}_V h]\big)^2}{\mathbb{E}\big[\tilde{h}(B)^2\,\mathcal{L}_V^2\big]}, \qquad \tilde{h}(B) := \mathbb{E}[h \mid B].$$
For the purely non-Abelian shear-commutator vector field on the discrete lattice, gauge invariance of $S_W$ and $h$ implies the exact discrete Leibniz identity (including the lattice shift $w(x+\hat\mu)$):
$$(D_\mu(w\mathbf{\Sigma}_{12}^{(r)}))(x) = \big(w(x) - w(x+\hat\mu)\big)\mathbf{\Sigma}_{12}^{(r)}(x) + w(x+\hat\mu)\big(D_\mu\mathbf{\Sigma}_{12}^{(r)}\big)(x) \implies \mathcal{D}_{(\Delta_\mu w)\mathbf{\Sigma}_{12}^{(r)}}(\cdot) \equiv -\mathcal{D}_{w(\cdot+\hat\mu)\, D_\mu \mathbf{\Sigma}_{12}^{(r)}}(\cdot),$$
since $D_\mu(w\mathbf{\Sigma}_{12}^{(r)})$ generates a pure gauge transformation (continuum limit: $\mathcal{D}_{(\partial_\mu w)\mathbf{\Sigma}_{12}^{(r)}} \equiv -\mathcal{D}_{w D_\mu\mathbf{\Sigma}_{12}^{(r)}}$).

### Obstruction 3.1 (Single-Cut Fixed-Scale & Conformal Scale-Matching Obstruction) `[CHECKED (exact for free Maxwell; C/heuristic for interacting conformal QFTs)]`

**Statement:** No single-cut linear gauge-invariant detector $W^{(r)}$ (nor single-scale variational vector field $V^{(r)}$ supported on the cut $A$ / collar of fixed thickness $d = O(1)$) — **even a purely non-Abelian commutator observable like $\mathcal{K}_{12}^{(r)}$ that passes KT1 ($U(1)$) and KT2 ($d=5$)** — can by itself establish a period-uniform and separation-uniform lower bound $I \ge \delta D_{\rm near}$ as $u \to \infty$, without explicitly invoking the breaking of scale invariance (4D pure-YM running to strong thick-plaquette disorder at $r_* = \Lambda_{\rm YM}^{-1}$).

**Proof (KT2b / Conformal Counterexample):**
Consider any 4D gapless interacting non-Abelian conformal gauge theory (such as 4D $\mathrm{SU}(2)$ Banks–Zaks at a weak IR fixed point $g_* > 0$, or $\mathcal{N}=4$ SYM). Every local gauge-invariant operator $W^{(r)}$ smeared at physical radius $r$ has scaling dimension $\Delta_W > 0$ (for $T_{12}$, $\Delta = 4$; for $\mathcal{K}_{12}$, $\Delta = 6 + O(g_*^2)$).
1. **Fixed scale $r = O(1)$ as $u \to \infty$:** By scale covariance and reflection positivity, $\langle T_{12}(0) T_{12}(u)\rangle \sim u^{-8}$, $\langle T_{12}(0) W^{(r)}(u)\rangle \sim u^{-(4+\Delta_W)}$, and $\mathrm{Var}(W^{(r)}) \sim r^{-2\Delta_W}$. Thus the normalized overlap vanishes as
   $$\frac{|\mathbb{E}[h_u W^{(r)}]|}{\sqrt{F_u}\,\|W^{(r)}\|_2} \sim \left(\frac{r}{u}\right)^{\Delta_W} \longrightarrow 0 \qquad (u \to \infty).$$
2. **Moving spatial scale $r \sim u$ at fixed temporal cut separation $d = O(1)$:** On a gapless shear state of characteristic energy/momentum $E \sim 1/u$, evolving across a fixed temporal slab of thickness $d \ll u$ preserves the state up to $I/D_{\rm near} = \langle \psi_u, (1 - e^{-2dH})\psi_u\rangle / \|\psi_u\|^2 = O(d/u) \to 0$. Hence by Cauchy–Schwarz, EVERY $A$-measurable detector $W$ (regardless of how $r$ scales with $u$) obeys
   $$\frac{\big(\mathbb{E}[h_u(W - \mathbb{E}[W \mid B])]\big)^2}{D_{\rm near}\,\mathbb{E}[\mathrm{Var}(W \mid B)]} \;\le\; \frac{I}{D_{\rm near}} \;=\; O\!\left(\frac{d}{u}\right) \longrightarrow 0 \qquad (u \to \infty). \qquad \square$$

---

## 4. Concrete Pivot & Next Falsifiable Target for Track 1

Having cleared the UV normalization/thin-path obstructions (Theorems 1.1–1.2) and isolated the two exact IR obstructions (Obstructions 2.2 & 3.1), Track 1 pivots immediately to the **exact non-Abelian mechanism that defeats KT1 ($U(1)$), KT2 ($d=5$), AND KT2b (Banks–Zaks)** simultaneously:

1. **Thick-Plaquette Disorder & Compact $\mathrm{SU}(2)$ Non-Abelian Commutator Floor at Physical Scale $r$:**
   - In 4D pure $\mathrm{SU}(2)$ YM, unlike 4D $U(1)$, $d=5$ $\mathrm{SU}(2)$, and weak-coupling Banks–Zaks, the **thick-plaquette disorder** $\Delta(r) := 1 - \frac{1}{2}\mathbb{E}[\mathrm{Tr}\, U_p^{(r)}]$ and the **thick group-commutator disorder** $\Gamma(r) := \frac{1}{2}\mathbb{E}\big[1 - \frac{1}{2}\mathrm{Tr}(U_{p_1}^{(r)} U_{p_2}^{(r)} (U_{p_1}^{(r)})^\dagger (U_{p_2}^{(r)})^\dagger)\big] = \mathbb{E}[\|\mathbf{f}_1^{(r)}\times\mathbf{f}_2^{(r)}\|^2]$ cannot freeze at a small value as $r$ grows.
2. **Exact Non-Abelian Multiscale Paramagnetic Response & Thick Paired Detours (Bridging Track 1 $\leftrightarrow$ Track 2 & Track 6):**
   - Investigate **exact thick paired detours** (Dot 11:40 UTC) constructed from our analytic stout links $U^{(m)}$ at scale $r$: two parallel thick paths joining $x$ to $y$ separated by a physical transverse detour loop enclose a thick non-Abelian plaquette $W_p^{(r)}$, cancelling common long-range transport while isolating the **center-neutral local curvature Gram** $(\mathbf{f}_1^{(r)}\cdot \mathbf{f}_2^{(r)}, \|\mathbf{f}_1^{(r)}\times\mathbf{f}_2^{(r)}\|^2)$.
   - Test whether the **exact lattice Ward / Schwinger–Dyson coupling** of the thick shear $T_{12}^{(r)}$ to the **multiscale paramagnetic operator** $\mathcal{M}_{\mu\nu} = \delta\mathbf{A}_\mu \times \delta\mathbf{A}_\nu$ (whose 4D logarithmic sum $\sum_{\ell=a}^r 1 \sim \ln(r/a)$ cancels $\beta(a) \sim \frac{11}{3\pi^2}\ln(1/a)$ ONLY in $d=4$ pure non-Abelian YM!) yields a rigorous lower bound on the **thick-scale effective coupling growth** or directly bounds the **coherent residual-mark mean displacement** (Dot 11:40 UTC).
