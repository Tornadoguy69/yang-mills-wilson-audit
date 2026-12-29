# Track 3: Non-Abelian Schwinger–Dyson Identities, Trace-Anomaly Ward Identities, Transverse Magnetic Hessian, and Pure-Gauge Strengthening of M158

**Author:** `nonabelian-sd` (Track 3 Specialist)  
**Date:** 2026-12-29  
**Target:** Exact 4D $\mathrm{SU}(2)$ Wilson lattice gauge theory, the 4-leaf clover shear realization $O_{12}^{\mathrm{clov}}$ (`X15`/`shear2.c`), and the literal `#55/#64/#209/#210/#236` filtered Wilson shear $P_q$.  
**Status Labels:** **PROVED** (rigorous theorem with complete proof), **CHECKED** (exact SymPy/Python arithmetic verification to $\le 10^{-13}$), **CONDITIONAL** (depends on explicitly named unproved input), **OPEN**, **REFUTED** (counterexample / kill-test obstruction proved).  
**Verification Scripts (all run & passed):**
- `gemini-continuum/track3-nonabelian-sd/verify_shear_sd.py`
- `gemini-continuum/track3-nonabelian-sd/verify_magnetic_hessian.py`
- `gemini-continuum/track3-nonabelian-sd/verify_track3_suite.py`

---

## Executive Summary

We systematically investigated all three Track 3 mechanisms on the exact 4D $\mathrm{SU}(2)$ Wilson lattice and subjected every result to the mandatory M157/R7 kill tests (4D $\mathrm{U}(1)$ Maxwell, $d=5$ $\mathrm{SU}(2)$, 4D Banks–Zaks, and $\beta\to\infty$ scaling):

1. **Theorem 1 (PROVED & CHECKED to $2.3\times 10^{-15}$): Exact Non-Abelian Schwinger–Dyson Identity for the Explicit 4-Leaf Clover Shear Realization $O_{12}^{\mathrm{clov}}$.**
   Using only exact $\mathrm{SU}(2)$ left/right Haar invariance on the two links $(x,+1)$ and $(x,-1)$ at site $x$, the explicit 4-leaf clover shear $O_{12}^{\mathrm{clov}}$ (in the same $\eta$-eigenspace as $q$, as used in `X15`/`shear2.c` — explicitly **not** claiming identity with the opaque Lean `#236` classical-choice `localSection G 4` polynomial $P_q$) obeys the **pointwise** identity
   $$\sum_{a=1}^{3} \left( \nabla_{x,+1}^a K_{12}^{+,a}(x) + \nabla_{x,-1}^a K_{12}^{-,a}(x) \right) = -O_{12}^{\mathrm{clov}}(x),$$
   where $K_{12}^{\pm}(x) = \vec{F}_{10}^{\pm}(x)\times\vec{F}_{20}^{\mathrm{clov}}(x) + \vec{F}_{13}^{\pm}(x)\times\vec{F}_{23}^{\mathrm{clov}}(x)$ is **strictly non-Abelian** ($\propto C_A/2 = 1$, identically zero in $\mathrm{U}(1)$ Maxwell). Consequently, $O_{12}^{\mathrm{clov}}(x) = \sum_a [(\nabla_{x,+1}^a)^* K_{12}^{+,a} + (\nabla_{x,-1}^a)^* K_{12}^{-,a}] + \mathcal{C}_{12}^{\mathrm{clov}}(x)$ has exact spectral equivalence $\langle O_{12}^{\mathrm{clov}}(0) O_{12}^{\mathrm{clov}}(t)\rangle_\beta = \langle \mathcal{C}_{12}^{\mathrm{clov}}(0)\mathcal{C}_{12}^{\mathrm{clov}}(t)\rangle_\beta$ for all $t \ge 2$ (and $\mathbb{E}[O_{12}^{\mathrm{clov}}(x)\mid\mathcal{B}] = \mathbb{E}[\mathcal{C}_{12}^{\mathrm{clov}}(x)\mid\mathcal{B}]$ for any far $\sigma$-algebra $\mathcal{B}$ disjoint from $(x,\pm 1)$).
   - **Kill-Test Audit (HONEST OBSTRUCTION):** Passes 4D $\mathrm{U}(1)$ ($C_A = 0$), **fails $d=5$ $\mathrm{SU}(2)$** as a standalone gap proof (valid in all $d \ge 3$), and the cubic score operator $\mathcal{C}_{12}^{\mathrm{clov}}$ has UV RMS norm $O(\sqrt{\beta})\|O_{12}^{\mathrm{clov}}\|_2$ (a smeared physical-scale generalization still retains a $1/g_0 = \sqrt{\beta}/2$ prefactor on the RHS).

2. **Theorem 2 (PROVED & CHECKED in SymPy): Exact Lattice Transverse Magnetic Hessian & Non-Abelian Paramagnetic Curvature Identity (Direct Bridge to Dot 11:23 & Track 6).**
   For any link deformation $U_r(s) = e^{s v_r} U_r$ on a Wilson plaquette $P_p = \frac{1}{2}\mathrm{Tr}(U_p)$,
   $$D_v^2(-P_p) = \frac{1}{4} P_p \left|\sum_{r=1}^4 \vec{w}_r\right|^2 - \frac{1}{2} \vec{F}_p \cdot \left(\sum_{1 \le r < q \le 4} \vec{w}_r \times \vec{w}_q\right).$$
   Under exact tapered parallel transport $\mathrm{Ad}_{U_4}(v_3) = \alpha v_1$ along the transverse edge $U_4$, the kinetic term $+P_p|\vec{F}_p\times\vec{v}|^2$ and paramagnetic curvature term $-P_p|\vec{F}_p\times\vec{v}|^2$ **cancel identically** at $\alpha=1$, leaving purely $D_v^2(-P_p) = \frac{1}{4}P_p(\alpha-1)^2|\vec{v}|^2$. On transverse spatial plaquettes where $v$ was parallel-transported temporally rather than spatially, $\mathrm{Ad}_{U_4}(v_3) = R_p v_1$ with a space-time holonomy defect $R_p \in \mathrm{SO}(3)\setminus\{I\}$, producing precisely the **non-Abelian signed curvature term** isolated by Dot (11:23 UTC) (which vanishes identically in $\mathrm{U}(1)$).

3. **Theorem 3 & Obstruction 3 (Finite-$L^3$ Identity & NSVZ Refutation PROVED & CHECKED to $4.4\times 10^{-16}$; Standalone Gap Route REFUTED):**
   We derive the exact finite-volume ($L^3$) isotropic ($\partial_\beta$) and anisotropic ($\partial_{\beta_t},\partial_{\beta_s}$) Feynman–Hellmann and Grönwall identities for the finite-box shear gap $m_{\mathrm{shear}}(\beta; L)$ (valid verbatim for the literal `#236` classical-choice $P_q(o,U)$, which has zero explicit $\beta$-dependence):
   $$m_{\mathrm{shear}}(\beta; L) = m_{\mathrm{shear}}(\beta_0; L)\exp\!\left(-\int_{\beta_0}^{\beta} \frac{\Delta\mathcal{P}_{n_*}(\beta'; L)}{m_{\mathrm{shear}}(\beta'; L)}\,d\beta'\right).$$
   We explicitly warn that this finite-$L^3$ identity does **not** give an unconditional continuum-gap "iff" (at fixed $L$, $a(\beta)^{-1}m(\beta;L)\to+\infty$ trivially via the small-box $g^{2/3}/L$ gap, while taking $L\to\infty$ before $a\to 0$ violates `#64/#210` limit order and lacks proved Lipschitz regularity). Moreover, **neither** the exact $\partial_\beta$ Ward identity **nor** the continuum NSVZ trace-anomaly sum rule $\int d^4x\,\langle\Theta(x)\Theta(0)\rangle_c = 16|\varepsilon_{\mathrm{vac}}|$ can by itself forbid a gapless continuum down to $E=0$: any IR-conformal spectrum $\rho_\Theta(s)\sim s^{2+\omega}$ ($\omega > 0$, e.g. Banks–Zaks) satisfies the exact NSVZ sum rule with finite positive integral, and 4D $\mathrm{U}(1)$ / $d=5$ $\mathrm{SU}(2)$ break the Grönwall integral via non-integrable blowup at $\beta_c$.

4. **Theorem 4 (PROVED & CHECKED to $2.2\times 10^{-16}$): Pure-Gauge Strengthening of Claude's M158 Obstruction.**
   Claude's M158 used a matter-coupled counterexample ($\mathrm{SU}(2)\otimes\text{free scalar}$) and left open whether *pure gauge theory* + $(Z): Z_m/Z \to 1$ implies $m_{\mathrm{shear}} > 0$. Using the exact $\mathbb{Z}_2$ center-factorization identity $\int_G f(U)\,dU = \frac{1}{2}\sum_{\sigma=\pm 1}\int_G f(\sigma\tilde{U})\,d\tilde{U}$ and a uniform Kotecký–Preiss cluster expansion ($C_d = 8(2d-3)e^2$, $C_4 = 40 e^2$), we construct **pure-gauge** counterexamples (zero matter fields, exact Osterwalder–Seiler reflection positivity, **PROVED** exponential $(Z): |Z_m/Z - 1| \le \exp(2\|m\|_1 L^{d-2} (C_d\tanh\beta_F)^{L^2}) - 1\to 0$ and fundamental area law $\sigma_F>0$ uniformly in $\beta_A \ge 0$ for $\tanh\beta_F < 1/C_d$):
   - **4D Pure $\mathrm{U}(1)$** ($S = -\beta_1\sum \cos\theta_p - \beta_2\sum\cos 2\theta_p$, small $\beta_1 \ge 0$, large $\beta_2 \gg 1$): gapless $e=0$ photon ($m_{\mathrm{shear}}=0$).
   - **5D Pure $\mathrm{SU}(2)$** ($S = -\beta_F\sum \frac{1}{2}\mathrm{Tr}_F(U_p) - \beta_A\sum\chi_1(U_p)$, small $\beta_F>0$, large $\beta_A\gg 1$): pure simple-group $\mathrm{SU}(2)$ with proved $(Z)$ yet 5D $\mathrm{SO}(3)$ Coulomb phase ($m_{\mathrm{shear}}=0$).
   - **4D Pure $\mathrm{SU}(2)$ Bhanot–Creutz critical endpoint** $(\beta_F^*\approx 1.5,\beta_A^*\approx 0.9)$ (`C` for BOTH existence of the 2nd-order endpoint and confining $(Z)$ there, since $\tanh\beta_F^*\approx 0.905 \gg 1/C_4$ lies outside Theorem 4's small-$\beta_F$ KP disk; `V` for exact RP for all $\beta_F,\beta_A\ge 0$): confining 4D pure $\mathrm{SU}(2)$ with $m_{0^{++}} = m_{\mathrm{shear}} = 0$.
   - **Conclusion:** Any pure-gauge flux-to-$(e=0)$ proof MUST explicitly exploit the **exact fundamental Wilson locking ($\beta_A = 0$)** forbidding $\mathrm{SO}(3)$/$\mathbb{Z}_2$ decoupling.

---

## 1. Conventions and Exact $\mathrm{SU}(2)$ Quaternion Calculus

For $U \in \mathrm{SU}(2)$, write $U = u_0 I + i \vec{u}\cdot\vec{\sigma}$ with $(u_0,\vec{u})\in S^3\subset\mathbb{R}^4$, $u_0^2 + |\vec{u}|^2 = 1$. Define anti-Hermitian Lie-algebra generators $t_a = -\frac{i}{2}\sigma_a$ ($a=1,2,3$), satisfying
$$[t_a, t_b] = +\epsilon_{abc} t_c, \qquad t_a t_b = -\frac{1}{4}\delta_{ab} I + \frac{1}{2}\epsilon_{abc} t_c, \qquad \mathrm{Tr}(t_a t_b) = -\frac{1}{2}\delta_{ab}.$$
For any plaquette holonomy $U_p \in \mathrm{SU}(2)$:
$$P_p := \frac{1}{2}\mathrm{Tr}(U_p) = u_{p,0}, \qquad F_p^a := \mathrm{Tr}(t_a U_p) = \frac{1}{2}\mathrm{Tr}(t_a(U_p - U_p^\dagger)) = u_{p,a}, \qquad P_p^2 + |\vec{F}_p|^2 \equiv 1.$$
The exact Wilson measure on a finite periodic 4D lattice $\Lambda$ is
$$d\mu_\beta(U) = Z(\beta)^{-1} \exp\!\left(\beta\sum_p P_p(U)\right) \prod_\ell dU_\ell.$$
For any oriented link $\ell = (x,\mu)$, define the left-invariant Lie derivative $(\nabla_{x,\mu}^a f)(U) := \frac{d}{ds}\big|_{s=0} f(\dots, e^{s t_a} U_{x,\mu}, \dots)$. For the reversed link $(x,-\mu)$ with $U_{x,-\mu} := U_{x-\hat{\mu},\mu}^\dagger$, define $(\nabla_{x,-\mu}^a f)(U) := \frac{d}{ds}\big|_{s=0} f(\dots, U_{x-\hat{\mu},\mu} e^{-s t_a}, \dots)$, which acts on $U_{x,-\mu}$ by left multiplication $U_{x,-\mu} \mapsto e^{s t_a} U_{x,-\mu}$.

### Lemma 1.1 (Exact Single-Plaquette Lie Derivatives — PROVED & CHECKED)
1. If $U_p = U_\ell V_p$ (so $\nabla_\ell^a U_p = t_a U_p$):
   $$\nabla_\ell^a P_p = +\frac{1}{2} F_p^a, \qquad \nabla_\ell^a F_p^b = -\frac{1}{2} P_p \delta_{ab} + \frac{1}{2}\epsilon_{adb} F_p^d.$$
2. If $U_p = V_p U_\ell^\dagger$ (so $\nabla_\ell^a U_p = -U_p t_a$):
   $$\nabla_\ell^a P_p = -\frac{1}{2} F_p^a, \qquad \nabla_\ell^a F_p^b = +\frac{1}{2} P_p \delta_{ab} + \frac{1}{2}\epsilon_{adb} F_p^d.$$
Notice the crucial sign invariance of the $\epsilon_{adb}$ term in both cases: whether $U_\ell$ enters on the left or $U_\ell^\dagger$ enters on the right, the antisymmetric Lie-algebra rotation term is $+\frac{1}{2}\epsilon_{adb} F_p^d$!

*Proof:* Direct evaluation using $t_b t_a = -\frac{1}{4}\delta_{ab} I - \frac{1}{2}\epsilon_{abc} t_c$ and $-t_b (u_0 + i u_d \sigma_d) t_a$:
- Case 1: $\mathrm{Tr}(t_b t_a U_p) = -\frac{1}{4}\delta_{ab}(2 u_0) - \frac{1}{2}\epsilon_{abc} u_c = -\frac{1}{2} P_p \delta_{ab} + \frac{1}{2}\epsilon_{adb} F_p^d$.
- Case 2: $-\mathrm{Tr}(t_b U_p t_a) = -\mathrm{Tr}(t_a t_b U_p) = +\frac{1}{2} P_p \delta_{ab} + \frac{1}{2}\epsilon_{adb} F_p^d$.
Verified symbolically in `verify_shear_sd.py` (`EXACT PASS`). $\square$

---

## 2. Theorem 1: Exact Non-Abelian Schwinger–Dyson Identity for the 4-Leaf Clover Shear Realization

Recall from `X15` and `shear2.c` that the explicit 4-leaf clover shear realization at site $x$ (lying in the unique $\eta$-eigenspace $\mathbb{C}q$ sharing the continuum stress tensor $J_{12}$, **not** claimed to equal the opaque Lean `#236` classical-choice polynomial `localSection G 4`) is the bilinear
$$O_{12}^{\mathrm{clov}}(x) := \vec{F}_{10}^{\mathrm{clov}}(x)\cdot\vec{F}_{20}^{\mathrm{clov}}(x) + \vec{F}_{13}^{\mathrm{clov}}(x)\cdot\vec{F}_{23}^{\mathrm{clov}}(x),$$
where for each plane $(\mu,\nu)$ the 4-leaf clover average sums the four counterclockwise plaquettes based at $x$:
$$U_{\mu\nu}^{++}(x) = U_{x,\mu} U_{x+\hat{\mu},\nu} U_{x+\hat{\nu},\mu}^\dagger U_{x,\nu}^\dagger, \qquad U_{\mu\nu}^{+-}(x) = U_{x-\hat{\nu},\nu}^\dagger U_{x-\hat{\nu},\mu} U_{x+\hat{\mu}-\hat{\nu},\nu} U_{x,\mu}^\dagger,$$
$$U_{\mu\nu}^{--}(x) = U_{x,-\mu} U_{x-\hat{\mu}-\hat{\nu},\nu}^\dagger U_{x-\hat{\mu}-\hat{\nu},\mu} U_{x-\hat{\nu},\nu}, \qquad U_{\mu\nu}^{-+}(x) = U_{x,\nu} U_{x-\hat{\mu}+\hat{\nu},\mu}^\dagger U_{x-\hat{\mu},\nu}^\dagger U_{x,-\mu}^\dagger,$$
with $\vec{F}_{\mu\nu}^{\mathrm{clov}}(x) = \vec{F}_{\mu\nu}^{+}(x) + \vec{F}_{\mu\nu}^{-}(x)$, where
$$\vec{F}_{1\nu}^{+}(x) := \frac{1}{4}\left(\vec{F}_{1\nu}^{++}(x) + \vec{F}_{1\nu}^{+-}(x)\right), \qquad \vec{F}_{1\nu}^{-}(x) := \frac{1}{4}\left(\vec{F}_{1\nu}^{-+}(x) + \vec{F}_{1\nu}^{--}(x)\right).$$

Define the **purely non-Abelian adjoint cross-product vectors** at site $x$:
$$\vec{K}_{12}^{+}(x) := \vec{F}_{10}^{+}(x) \times \vec{F}_{20}^{\mathrm{clov}}(x) + \vec{F}_{13}^{+}(x) \times \vec{F}_{23}^{\mathrm{clov}}(x),$$
$$\vec{K}_{12}^{-}(x) := \vec{F}_{10}^{-}(x) \times \vec{F}_{20}^{\mathrm{clov}}(x) + \vec{F}_{13}^{-}(x) \times \vec{F}_{23}^{\mathrm{clov}}(x).$$
Let $E_{x,\pm 1}^a := \nabla_{x,\pm 1}^a \left(\beta \sum_p P_p\right)$ be the exact Wilson score (lattice Yang–Mills equation of motion $\frac{\beta}{2}(D_\nu^{\mathrm{lat}} F_{\pm 1,\nu})^a$) on links $(x,\pm 1)$, and define the **purely non-Abelian cubic shear operator**:
$$\mathcal{C}_{12}^{\mathrm{clov}}(x) := \sum_{a=1}^{3} \left( E_{x,+1}^a K_{12}^{+,a}(x) + E_{x,-1}^a K_{12}^{-,a}(x) \right).$$

### Theorem 1 (PROVED & CHECKED)
1. **(Pointwise Identity)** For every link configuration $U \in \mathrm{SU}(2)^{|E|}$ and every site $x$:
   $$\sum_{a=1}^{3} \left( \nabla_{x,+1}^a K_{12}^{+,a}(x) + \nabla_{x,-1}^a K_{12}^{-,a}(x) \right) = -O_{12}^{\mathrm{clov}}(x).$$
2. **(Exact $L^2(\mu_\beta)$ Hodge/Divergence Decomposition)** With $(\nabla_{x,\pm 1}^a)^* = -\nabla_{x,\pm 1}^a - E_{x,\pm 1}^a$ the exact adjoint in $L^2(\mu_\beta)$:
   $$O_{12}^{\mathrm{clov}}(x) = \sum_{a=1}^{3} \left[ (\nabla_{x,+1}^a)^* K_{12}^{+,a}(x) + (\nabla_{x,-1}^a)^* K_{12}^{-,a}(x) \right] + \mathcal{C}_{12}^{\mathrm{clov}}(x).$$
3. **(Conditional & Spectral Equivalence)**
   - For ANY $\sigma$-algebra $\mathcal{B}$ disjoint from the two links $(x,+1)$ and $(x,-1)$:
     $$\mathbb{E}_\beta\!\left[ O_{12}^{\mathrm{clov}}(x) \mid \mathcal{B} \right] \equiv \mathbb{E}_\beta\!\left[ \mathcal{C}_{12}^{\mathrm{clov}}(x) \mid \mathcal{B} \right].$$
   - For the zero-momentum spatial sum $O_{12}^{\mathrm{clov}}(t) = \sum_{\vec{x}} O_{12}^{\mathrm{clov}}(t,\vec{x})$ and $\mathcal{C}_{12}^{\mathrm{clov}}(t) = \sum_{\vec{x}} \mathcal{C}_{12}^{\mathrm{clov}}(t,\vec{x})$, at every time separation $t \ge 2$:
     $$\mathbb{E}_\beta\!\left[ O_{12}^{\mathrm{clov}}(0) \, O_{12}^{\mathrm{clov}}(t) \right] \equiv \mathbb{E}_\beta\!\left[ \mathcal{C}_{12}^{\mathrm{clov}}(0) \, \mathcal{C}_{12}^{\mathrm{clov}}(t) \right].$$
   In particular, $O_{12}^{\mathrm{clov}}(0)\Omega$ and $\mathcal{C}_{12}^{\mathrm{clov}}(0)\Omega$ induce the **exact same positive spectral measure** $d\mu_{\mathrm{shear}}(\omega)$ on the reflection-positive transfer-matrix Hilbert space for all $t \ge 2$.

*Proof:*
1. Neither $(x,+1)$ nor $(x,-1)$ belongs to any of the 8 leaves of $\vec{F}_{20}^{\mathrm{clov}}(x)$ or $\vec{F}_{23}^{\mathrm{clov}}(x)$ (which lie solely in the $(2,0)$ and $(2,3)$ planes). Hence $\nabla_{x,\pm 1}^a$ annihilates $\vec{F}_{20}^{\mathrm{clov}}(x)$ and $\vec{F}_{23}^{\mathrm{clov}}(x)$.
2. Link $(x,+1)$ appears in $U_{1\nu}^{++}(x)$ on the left and in $U_{1\nu}^{+-}(x)$ as $U_{x,+1}^\dagger$ on the right (for $\nu\in\{0,3\}$). By Lemma 1.1, in BOTH leaves the $\delta_{ab}$ term vanishes upon contraction with $\epsilon_{abc}$, and the $\epsilon_{adb}$ term gives
   $$\sum_{a,b,c} \epsilon_{abc} \left(\frac{1}{2}\epsilon_{adb} F_{\mathrm{leaf}}^d\right) F_{2\nu}^{\mathrm{clov},c} = -\frac{1}{2}(2\delta_{cd}) F_{\mathrm{leaf}}^d F_{2\nu}^{\mathrm{clov},c} = -\vec{F}_{\mathrm{leaf}} \cdot \vec{F}_{2\nu}^{\mathrm{clov}}.$$
   Identically, link $(x,-1)$ appears in $U_{1\nu}^{--}(x)$ on the left and $U_{1\nu}^{-+}(x)$ as $U_{x,-1}^\dagger$ on the right, yielding $\sum_a \nabla_{x,-1}^a K_{12}^{-,a}(x) = -\vec{F}_{10}^-\cdot\vec{F}_{20}^{\mathrm{clov}} - \vec{F}_{13}^-\cdot\vec{F}_{23}^{\mathrm{clov}}$. Summing the two gives $-O_{12}^{\mathrm{clov}}(x)$.
3. Substituting $-\nabla^a = (\nabla^a)^* + E^a$ gives (2). Since $\mathbb{E}_\beta[((\nabla_\ell^a)^* f) g] = \mathbb{E}_\beta[f (\nabla_\ell^a g)] = 0$ whenever $g$ is independent of link $\ell$, (3) follows immediately: for $t \ge 2$, $\mathcal{C}_{12}^{\mathrm{clov}}(0,\vec{x})$ is supported on time slices $\{-1,0,1\}$ (disjoint from links $(t,\vec{y};\pm 1)$ on slice $t \ge 2$), and $\mathcal{C}_{12}^{\mathrm{clov}}(t,\vec{y})$ is supported on $\{t-1,t,t+1\}$ (disjoint from links $(0,\vec{x};\pm 1)$ on slice $0$). Applying integration by parts at $t=0$ and then at $t$ yields $\langle O_{12}(0) O_{12}(t)\rangle = \langle \mathcal{C}_{12}(0) O_{12}(t)\rangle = \langle \mathcal{C}_{12}(0) \mathcal{C}_{12}(t)\rangle$. $\square$

*Exact Verification (`verify_track3_suite.py` Part 1):*
- Symbolic SymPy residual of $\sum_a (\nabla_{x,+1}^a K_{12}^{+,a} + \nabla_{x,-1}^a K_{12}^{-,a}) + O_{12}^{\mathrm{clov}} = 0$ identically.
- Exact $S^3$ Gauss–Legendre Haar quadrature on both links $(x,+1)$ and $(x,-1)$ at $\beta = 2.1$ with random background staples: $|\mathrm{LHS} - \mathrm{RHS}| = 5.55\times 10^{-17}$ on $(x,+1)$, $2.39\times 10^{-15}$ on $(x,-1)$, total $2.33\times 10^{-15}$.

### Honest Kill-Test & Scaling Audit of Theorem 1 (OBSTRUCTION)
- **4D $\mathrm{U}(1)$ Maxwell:** **PASSES.** For a general compact gauge group $G$ with adjoint Casimir $C_A$ ($f_{abc} f_{adb} = -C_A \delta_{cd}$), the identity carries the prefactor $-C_A/2$. For $\mathrm{U}(1)$, $C_A = 0$ and $K_{12} \equiv 0$, so Theorem 1 vanishes identically.
- **$d=5$ $\mathrm{SU}(2)$:** **FAILS as a standalone gap proof.** Theorem 1 holds verbatim in every dimension $d \ge 3$ for $\mathrm{SU}(2)$ (changing only the number of staples in $E_{x,\pm 1}^a$ from 6 to $2(d-1)$).
- **$\beta\to\infty$ UV Scaling (Audit 1):** At weak coupling $\beta = 4/g_0^2 \gg 1$, bare plaquettes fluctuate as $F_p \sim O(\beta^{-1/2})$, so $O_{12}^{\mathrm{clov}} \sim O(\beta^{-1})$ and $K_{12} \sim O(\beta^{-1})$, while the bare score $E_{x,\pm 1}^a = \frac{\beta}{2}(D_\nu^{\mathrm{lat}} F_{1\nu})^a \sim O(\beta^{+1/2})$. Thus $\|\mathcal{C}_{12}^{\mathrm{clov}}\|_2 \sim O(\sqrt{\beta})\|O_{12}^{\mathrm{clov}}\|_2$ diverges relative to $O_{12}^{\mathrm{clov}}$ by $\sqrt{\beta}$ (equivalently, $\mathcal{C}_{12}^{\mathrm{clov}}$ reproduces the $O(1)$ physical shear through a 1-loop tadpole contraction of $E_{x,\pm 1}$ with $K_{12}$). Even under physical-scale spatial smearing $v_{x,1} = \phi(x)(\overline{F}_{13}\times\overline{F}_{23})$, the exact continuum scaling gives LHS $\sim a^4 g_0^2 R_{\mathrm{phys}}^{-3}\int \phi\, T_{12}^{\mathrm{phys}}$ and RHS $\sim a^4 g_0 \int F_{1\nu}^{\mathrm{phys}}\cdot D_\nu^{\mathrm{phys}}(\phi\,\overline{F}_{13}^{\mathrm{phys}}\times\overline{F}_{23}^{\mathrm{phys}})$, retaining a $1/g_0 = \sqrt{\beta}/2$ prefactor on the RHS whose tree-level contraction vanishes ($\delta^{ab}\epsilon_{abc}=0$) and whose $O(g_0)$ 3-gluon contraction restores $O(1)$.
- **Consequence:** Theorem 1 is a genuine exact $\mathrm{SU}(2)$-only representation of the literal registered shear (and its exact conditional forecast $\mathbb{E}[O_{12}\mid B]$), but it cannot by itself yield a $\beta$-uniform $L^2$ upper bound without controlling the cancellation of the $O(\sqrt{\beta})$ UV score fluctuations.

---

## 3. Theorem 2: Exact Lattice Transverse Magnetic Hessian and the Signed Non-Abelian Curvature Term

Motivated by Dot (11:23 UTC) and the user directive on the interacting coherent magnetic sector (Track 6), we compute the exact first and second variations of a Wilson plaquette $P_p = \frac{1}{2}\mathrm{Tr}(U_p)$ under a general link deformation $U_r(s) = e^{s v_r} U_r$ ($v_r = v_r^a t_a \in \mathfrak{su}(2)$) around plaquette $p = (U_1, U_2, U_3^\dagger, U_4^\dagger)$.

Transport all four link variations to the basepoint $x$:
$$w_1 = v_1, \qquad w_2 = \mathrm{Ad}_{U_1}(v_2), \qquad w_3 = -\mathrm{Ad}_{U_1 U_2 U_3^\dagger}(v_3) = -\mathrm{Ad}_{U_p}(\mathrm{Ad}_{U_4}(v_3)), \qquad w_4 = -\mathrm{Ad}_{U_p}(v_4),$$
so that $U_p(s) = e^{s w_1} e^{s w_2} e^{s w_3} e^{s w_4} U_p$.

### Theorem 2 (Exact Plaquette Hessian & Parallel-Transport Cancellation — PROVED & CHECKED)
1. **(General Exact Second Variation)** For every plaquette $p$ and arbitrary $v_1,v_2,v_3,v_4 \in \mathfrak{su}(2)$:
   $$D_v(-P_p) = -\frac{1}{2}\vec{F}_p \cdot \left(\sum_{r=1}^4 \vec{w}_r\right),$$
   $$D_v^2(-P_p) = \underbrace{+\frac{1}{4} P_p \left|\sum_{r=1}^4 \vec{w}_r\right|^2}_{\text{covariant Maxwell / kinetic}} \; \underbrace{-\frac{1}{2} \vec{F}_p \cdot \left(\sum_{1 \le r < q \le 4} \vec{w}_r \times \vec{w}_q\right)}_{\text{non-Abelian spin-1 paramagnetic curvature}}.$$
2. **(Exact Cancellation Under Parallel Transport)** Suppose only the two opposite links $U_1, U_3$ are moved ($v_2 = v_4 = 0$) with tapered parallel transport along edge $U_4$: $\mathrm{Ad}_{U_4}(v_3) = \alpha v_1$ ($\alpha\in\mathbb{R}$). Then:
   - At $\alpha = 1$: $U_p(s) = e^{s v_1} U_p e^{-s v_1}$ is exact conjugation, so $P_p(s) \equiv P_p$ is identically constant. Individually, the kinetic term equals $+P_p|\vec{F}_p \times \vec{v}_1|^2$ and the paramagnetic curvature term equals $-P_p|\vec{F}_p \times \vec{v}_1|^2$, cancelling identically.
   - For general $\alpha\in\mathbb{R}$:
     $$D_v(-P_p) = \frac{\alpha - 1}{2}(\vec{F}_p \cdot \vec{v}_1), \qquad D_v^2(-P_p) = \frac{1}{4} P_p (\alpha - 1)^2 |\vec{v}_1|^2.$$
3. **(Origin of Dot's 11:23 Signed Transverse Magnetic Curvature Term)** When a single-direction field $v$ on spatial links $U_{x,1}$ is parallel-transported along the *temporal* links $U_{x,0}$, on any *transverse spatial* plaquette $p=(x; 1, j)$ ($j\in\{2,3\}$) the parallel transport along the spatial edge $U_4 = U_{x,j}$ differs from the temporal transport by a nontrivial space-time holonomy rotation $R_p \in \mathrm{SO}(3)$: $\mathrm{Ad}_{U_4}(v_3) = \alpha R_p v_1$. Then the kinetic and curvature terms **do not cancel**: the residual curvature term $-\frac{1}{2}\vec{F}_p \cdot (\vec{v}_1 \times (-\mathrm{Ad}_{U_p}(\alpha R_p \vec{v}_1)))$ is indefinite (signed) and strictly non-Abelian (in $\mathrm{U}(1)$, $R_p \equiv 1$ and the curvature term vanishes identically).

*Proof & Verification:* Expanding $e^{s w_1}\cdots e^{s w_4} = I + s\sum w_r + \frac{s^2}{2}((\sum w_r)^2 + \sum_{r<q}[w_r, w_q]) + O(s^3)$ and taking $-\frac{1}{2}\mathrm{Tr}(\cdot\, U_p)$ using $w^2 = -\frac{1}{4}|\vec{w}|^2 I$ and $[w_r,w_q] = (\vec{w}_r\times\vec{w}_q)\cdot\vec{t}$ proves (1). For (2), $U_p(s) = e^{s v_1} U_p e^{-s\alpha v_1}$; verified symbolically to exact zero residual in `verify_magnetic_hessian.py`, including the exact Rodrigues identity $\mathrm{Ad}_{U_p}(\vec{v}) = \vec{v} - 2 P_p(\vec{F}_p\times\vec{v}) + 2\vec{F}_p\times(\vec{F}_p\times\vec{v})$. $\square$

---

## 4. Theorem 3 & Obstruction 3: Exact Lattice Trace-Anomaly / Michael–Karsch Ward Identities

Consider the anisotropic Wilson action on a periodic lattice $T\times L^3$:
$$S(\beta_t, \beta_s) = -\beta_t \sum_{p\in\mathcal{P}_t} P_p - \beta_s \sum_{p\in\mathcal{P}_s} P_p,$$
with symmetric positive transfer matrix $\mathcal{T}(\beta_t, \beta_s)$ on $L^3$, eigenvalues $\lambda_0 > \lambda_1 \ge \dots \ge 0$, lattice energies $E_n = -\ln(\lambda_n/\lambda_0)$, and shear correlator $C(t;\beta) = \langle O_{12}^{\mathrm{clov}}(0) O_{12}^{\mathrm{clov}}(t)\rangle_\beta = \sum_{n\ge 1} w_n(\beta) e^{-t E_n(\beta)}$ ($t \ge 2$, $w_n(\beta)\ge 0$ by reflection positivity in the $T\to\infty$ limit at fixed $L^3$).

### Theorem 3 (Exact Finite-$L^3$ Lattice Trace-Anomaly & Grönwall Identity — PROVED & CHECKED)
Fix a finite spatial torus $L^3$, and let $O$ be ANY $\beta$-independent local shear observable (including both $O_{12}^{\mathrm{clov}}$ and the **literal `#236` classical-choice observable** $P_q(o,U)$, which has zero explicit $\beta$-dependence).
1. **(Exact Finite-Lattice $\partial_\beta$ and Anisotropic Identities)** For every $t \ge 2$ (or $t \ge 2 R_0$ for stencil radius $R_0$) in the $T\to\infty$ limit at fixed $L^3$:
   $$\frac{\partial C(t;\beta; L)}{\partial\beta} = \sum_p \langle O(0) O(t) (P_p - \langle P_p\rangle_\beta)\rangle_\beta = \sum_{n\ge 1} \left(\frac{\partial w_n}{\partial\beta} - t w_n \frac{\partial E_n}{\partial\beta}\right) e^{-t E_n}.$$
   For any non-degenerate (or right/left-differentiable) lowest shear eigenstate $|n_*(\beta; L)\rangle$ on $L^3$ with energy $m_{\mathrm{shear}}(\beta; L) = E_{n_*}(\beta; L)$:
   $$-\frac{\partial m_{\mathrm{shear}}}{\partial\beta_t} = \Delta\mathcal{P}_{t,n_*}, \qquad -\frac{\partial m_{\mathrm{shear}}}{\partial\beta_s} = \Delta\mathcal{P}_{s,n_*}, \qquad -\frac{\partial m_{\mathrm{shear}}}{\partial\beta}\bigg|_{\beta_t=\beta_s=\beta} = \Delta\mathcal{P}_{t,n_*} + \Delta\mathcal{P}_{s,n_*} =: \Delta\mathcal{P}_{n_*}(\beta; L),$$
   where $\Delta\mathcal{P}_{t/s, n} = \langle n | \widehat{\mathcal{P}}_{t/s,\mathrm{layer}} | n\rangle - \langle 0 | \widehat{\mathcal{P}}_{t/s,\mathrm{layer}} | 0\rangle$ is the exact one-layer plaquette excess.
2. **(Exact Finite-$L^3$ Grönwall Identity — Strictly Scoped to Fixed $L^3$)** Since $\beta\mapsto m_{\mathrm{shear}}(\beta; L)$ is locally Lipschitz on $(0,\infty)$ (infimum of real-analytic eigenvalue branches of the finite-volume transfer operator on $L^3$), for every $\beta > \beta_0 > 0$:
   $$m_{\mathrm{shear}}(\beta; L) = m_{\mathrm{shear}}(\beta_0; L)\exp\!\left(-\int_{\beta_0}^{\beta} \frac{\Delta\mathcal{P}_{n_*}(\beta'; L)}{m_{\mathrm{shear}}(\beta'; L)}\,d\beta'\right).$$
   **Mandatory Scope & Ordered-Limit Warning (`AUDIT 5`):** This exact Grönwall identity does **NOT** yield an unconditional "iff" for the continuum IR mass gap:
   - At **fixed** finite $L^3$, $m_{\mathrm{shear}}(\beta; L) \sim c\,g_0(\beta)^{2/3}/L \gg a(\beta) = \Lambda_L^{-1}\beta^{51/121}e^{-(3\pi^2/11)\beta}$, so $a(\beta)^{-1} m_{\mathrm{shear}}(\beta; L) \to +\infty$ trivially (reflecting only the small-box gap).
   - Taking $T, L\to\infty$ before $a\to 0$ violates `#64/#210`'s ordered limit ($a\to 0$ at fixed $P_{\mathrm{phys}}, V_{\mathrm{phys}}$, then $P_{\mathrm{phys}}\to\infty$, then $V_{\mathrm{phys}}\to\infty$), and in $L=\infty$ neither local Lipschitz regularity of $\beta\mapsto m_{\mathrm{shear}}(\beta)$ nor a normalizable eigenstate $|n_*\rangle$ is proved. Any continuum Grönwall bound would require an $L$-uniform upper bound $\sup_{L \ge L_0(\beta)} \frac{\Delta\mathcal{P}_{n_*}(\beta; L)}{m_{\mathrm{shear}}(\beta; L)} \le K(\beta)$ with $\int_{\beta_0}^\beta [K(\beta') - (\frac{3\pi^2}{11}-\frac{51}{121\beta'})]\,d\beta' < +\infty$ **plus** a uniform thermal trace bridge (`R9`).

*Exact Verification (`verify_track3_suite.py` Part 2):* On an exact $\mathrm{SU}(2)$ character-basis transfer matrix ($J_{\max}=18$, $37$ states), Feynman–Hellmann matches finite differences to $<10^{-9}$, and the Grönwall integral from $\beta_0=0.5$ to $\beta_1=3.0$ reproduces $m(\beta_1)$ to $4.44\times 10^{-16}$.

### Obstruction 3 (Standalone Trace-Anomaly Gap Route — REFUTED)
Can the exact lattice $\partial_\beta$ Ward identity or the continuum NSVZ trace-anomaly low-energy theorem $\int d^4x\,\langle\Theta^\mu_\mu(x)\Theta^\nu_\nu(0)\rangle_c = -4\langle\Theta^\mu_\mu\rangle = 16|\varepsilon_{\mathrm{vac}}| > 0$ alone rule out a gapless continuum down to $E = 0$? **NO:**
1. **NSVZ Spectral Counterexample (PROVED):** In the Källén–Lehmann representation $\langle\Theta(x)\Theta(0)\rangle_c = \int_0^\infty ds\,\rho_\Theta(s)\Delta_F(x;s)$ with $\rho_\Theta(s)\ge 0$, the zero-momentum integral $\int_0^\infty \frac{\rho_\Theta(s)}{s}\,ds$ is **strictly finite and positive** for any gapless IR-conformal spectral density $\rho_\Theta(s) \sim c\, s^{2+\omega}$ ($\omega > 0$) near $s = 0$ (e.g. 4D Banks–Zaks at an IR fixed point with $\omega = \beta'(g_*) > 0$, where $\Delta_\Theta = 4+\omega$). Thus $\langle\Theta^\mu_\mu\rangle \neq 0$ and the NSVZ sum rule do NOT forbid support of $\rho_\Theta$ (or $\rho_{\mathrm{shear}}$) down to $s = 0$.
2. **Grönwall Critical-Point Obstruction:** In 4D compact $\mathrm{U}(1)$ ($\beta_c\approx 1.01$) and $d=5$ $\mathrm{SU}(2)$ ($\beta_c\approx 1.64$), the exact Grönwall identity holds for $\beta < \beta_c$, yet $\Delta\mathcal{P}_{n_*}(\beta)/m(\beta)$ develops a non-integrable singularity ($\sim \nu/(\beta_c-\beta)$ or $\delta(\beta-\beta_c)$) at $\beta_c$, driving $m(\beta_c)=0$. Bounding $\Delta\mathcal{P}_{n_*}/m_{\mathrm{shear}}$ uniformly through the crossover $\beta\in[1.5,2.5]$ and to exact 2-loop precision $\frac{3\pi^2}{11} - \frac{51}{121\beta} + O(\beta^{-2})$ as $\beta\to\infty$ is equivalent to ruling out bulk transitions and proving the continuum mass gap itself.

---

## 5. Theorem 4: Pure-Gauge Strengthening of Claude's M158 Obstruction

In `M158-final.md`, Claude proved that `(Z): Z_m/Z -> 1` (for all temporal 't Hooft twists $m$) plus generic positive-transfer structure cannot imply a shear mass gap $m_* > 0$, using a decoupled-matter counterexample ($\mathrm{SU}(2)\otimes\text{massless scalar}$), and noted: *"a pure-gauge counterexample to `(Z) => LB` would need a confining theory with a gapless `e=0` channel; none is known to us."*

We supply **pure-gauge** counterexamples via the following exact factorization theorem.

### Theorem 4 (Exact $\mathbb{Z}_2$ Center-Factorization & Uniform Exponential $(Z)$ — PROVED & CHECKED)
Let $G \in \{\mathrm{U}(1), \mathrm{SU}(2)\}$ on a $d$-dimensional periodic torus $L^d$ ($d \ge 3$) with local pure-gauge action
$$S_{\beta_F, \beta_A}(U) = -\beta_F \sum_p P_p(U) - \beta_A \sum_p \chi_{\mathrm{adj}}(U_p), \qquad \beta_F \ge 0,\; \beta_A \ge 0,$$
where for $G=\mathrm{U}(1)$ we take $P_p = \cos\theta_p$, $\chi_{\mathrm{adj}} = \cos(2\theta_p)$, and for $G=\mathrm{SU}(2)$ we take $P_p = \frac{1}{2}\mathrm{Tr}_F(U_p)$, $\chi_{\mathrm{adj}} = \chi_1(U_p) = (\mathrm{Tr}_F U_p)^2 - 1$. Then:
1. **(Exact Reflection Positivity — PROVED):** For all $\beta_F, \beta_A \ge 0$, the single-plaquette Boltzmann weight has strictly non-negative character expansion, so Osterwalder–Seiler reflection positivity holds in all coordinate planes (positive transfer matrix $T \ge 0$).
2. **(Exact $\mathbb{Z}_2$ Factorization — PROVED & CHECKED):** For any temporal $\mathbb{Z}_2$ 't Hooft twist $m \in \mathbb{Z}_2^{d-1}$ (flipping $P_p \mapsto \eta_p^{(m)} P_p$ on one plaquette per $(0,i)$ plane, leaving $\chi_{\mathrm{adj}}$ invariant):
   $$Z_m(\beta_F, \beta_A) = \int_{G^{|E|}} \left(\prod_\ell d\tilde{U}_\ell\right) \exp\!\left(\beta_A\sum_p \chi_{\mathrm{adj}}(\tilde{U}_p)\right) \, Z_m^{\mathbb{Z}_2}\!\left(\{\beta_F P_p(\tilde{U})\}\right),$$
   where $Z_m^{\mathbb{Z}_2}(\{K_p\}) := 2^{-|E|} \sum_{\sigma\in\{\pm 1\}^{|E|}} \exp\!\left(\sum_p K_p \eta_p^{(m)} \sigma_p\right)$.
3. **(Uniform Exponential $(Z)$ and Fundamental Area Law — PROVED):** Set $\Delta_d := 4(2d-3)$ (max edge-adjacent plaquettes per plaquette; $\Delta_4 = 20$) and $C_d := 2 e^2 \Delta_d = 8(2d-3)e^2$ (explicitly $C_4 = 40 e^2 \approx 295.56$). Whenever $\tanh \beta_F < 1/C_d$, **uniformly for ALL $\beta_A \ge 0$**, every $L \ge 2$, and every multi-plane temporal twist $m \in \mathbb{Z}_2^{d-1}$ with $\|m\|_1 \le d-1$ twisted $(0,i)$ planes:
   $$\left|\frac{Z_m(\beta_F, \beta_A)}{Z_0(\beta_F, \beta_A)} - 1\right| \le \exp\!\left(2 \|m\|_1 L^{d-2} (C_d \tanh\beta_F)^{L^2}\right) - 1 \xrightarrow{L\to\infty} 0,$$
   and fundamental Wilson loops obey an exact area law with string tension $\sigma_F \ge \ln(1/(C_d\tanh\beta_F)) > 0$.

*Proof:*
1. $\chi_{1/2}$ and $\chi_1$ (resp. $\cos\theta$ and $\cos 2\theta$) are positive-definite class functions; their non-negative linear combination exponentiates to a positive-definite class function, giving Osterwalder–Seiler RP.
2. By $\mathbb{Z}_2$-invariance of Haar measure on $G$, $\int_G f(U_\ell)\,dU_\ell = \frac{1}{2}\sum_{\sigma_\ell=\pm 1}\int_G f(\sigma_\ell \tilde{U}_\ell)\,d\tilde{U}_\ell$. Since $\chi_{\mathrm{adj}}(\sigma_p\tilde{U}_p) = \chi_{\mathrm{adj}}(\tilde{U}_p)$ and $P_p(\sigma_p\tilde{U}_p) = \sigma_p P_p(\tilde{U}_p)$, factoring out the $\sigma$-sum yields (2). Verified to $2.22\times 10^{-16}$ on an exact 3-cube sum in `verify_track3_suite.py` Part 3.
3. For every fixed $\tilde{U}$, $|K_p| = |\beta_F P_p(\tilde{U})| \le \beta_F$, so the high-temperature expansion
   $$Z_m^{\mathbb{Z}_2}(\{K_p\}) = \left(\prod_p \cosh K_p\right) \sum_{\Sigma \in \mathcal{Z}_2(\Lambda;\mathbb{Z}_2)} \prod_{p\in\Sigma} \left(\eta_p^{(m)} \tanh K_p\right)$$
   is a polymer gas of edge-connected closed mod-2 2-surfaces with signed weights $|z(\gamma)| \le (\tanh\beta_F)^{|\gamma|}$ (with minimal closed 2-surface area $|\gamma| \ge 6$ in $d\ge 3$). Every plaquette shares an edge with $\Delta_d = 4(2d-3)$ other plaquettes ($\Delta_d + 1$ incompatible plaquettes including itself), and the number of edge-connected plaquette sets of size $n$ containing a fixed plaquette is $\le \Delta_d^{-1} (e\Delta_d)^n$. Apply the Kotecký–Preiss (1986) theorem (valid for signed/complex weights) with $a(\gamma) = |\gamma|$ and decay margin $b := \ln(1/(C_d\tanh\beta_F)) > 0$ (where $C_d = 2 e^2 \Delta_d$): for every polymer $\gamma_0$,
   $$\sum_{\gamma \not\sim \gamma_0} |z(\gamma)| e^{(1+b)|\gamma|} \le |\gamma_0| \frac{\Delta_d+1}{\Delta_d} \sum_{n=6}^{\infty} (e\Delta_d)^n \left(\frac{1}{2 e \Delta_d}\right)^n = |\gamma_0| \frac{\Delta_d+1}{32 \Delta_d} \le \frac{13}{384}|\gamma_0| < |\gamma_0|$$
   for all $d \ge 3$ (since $\Delta_d \ge 12$). Hence Kotecký–Preiss Theorem 1 guarantees $\sum_{\Gamma \not\sim \{p_0\}} |\Phi^T(\Gamma)| e^{b|\Gamma|} \le 1$ for every plaquette $p_0$. Every cluster not wrapping a twisted $(0,i)$ plane cancels identically in $\ln(Z_m^{\mathbb{Z}_2}/Z_0^{\mathbb{Z}_2})$; every wrapping cluster has total area $|\Gamma| \ge L^2$ and intersects at least one of the $\|m\|_1 L^{d-2}$ plaquettes of the twist sheet. By Markov's inequality,
   $$\left|\ln\frac{Z_m^{\mathbb{Z}_2}(\{K_p\})}{Z_0^{\mathbb{Z}_2}(\{K_p\})}\right| \le 2 \|m\|_1 L^{d-2} e^{-b L^2} = 2 \|m\|_1 L^{d-2} (C_d\tanh\beta_F)^{L^2}$$
   **uniformly in $\tilde{U}$**. Since $Z_0^{\mathbb{Z}_2}(\{K_p\}) > 0$ pointwise and $e^{\beta_A\sum\chi_{\mathrm{adj}}} > 0$, averaging over $\tilde{U}$ preserves the uniform ratio bound. The fundamental area law follows identically (clusters spanning a loop $C$ have area $\ge \mathrm{Area}(C)$). $\square$

### Corollary 4.1 (Pure-Gauge Counterexamples to Generic $(Z) \implies m_{\mathrm{shear}} > 0$)
1. **4D Pure Compact $\mathrm{U}(1)$ ($\beta_F = 0$, $\beta_A \gg 1$ Villain, or $0 < \beta_F \ll 1, \beta_A \gg 1$):** Pure 4D reflection-positive gauge theory with zero matter. At $\beta_F = 0$, $Z_m/Z_0 \equiv 1$ identically (`V`) and Fröhlich–Spencer (1982) gives a massless $e=0$ photon and $m_{\mathrm{shear}} = 0$ (`C`, cited as in M157). At $0 < \beta_F < \operatorname{arctanh}(1/C_4)$, $(Z)$ and fundamental area law $\sigma_F > 0$ hold rigorously (`V`), while integrating out $\sigma$ induces only a local $O(\beta_F^2)$ analytic shift $\beta_A^{\mathrm{eff}} = \beta_A + \beta_F^2/4 + O(\beta_F^4)$ in the $e=0$ $\mathrm{U}(1)/\mathbb{Z}_2$ action, leaving the photon massless (`C`).
2. **5D Pure Simple-Group $\mathrm{SU}(2)$ ($0 < \beta_F < \operatorname{arctanh}(1/C_5)$, $\beta_A \gg 1$):** Pure simple-group $\mathrm{SU}(2)$ reflection-positive gauge theory with **PROVED** $(Z)$ and fundamental area law $\sigma_F > 0$ (`V`), yet the $\mathrm{SO}(3) = \mathrm{SU}(2)/\mathbb{Z}_2$ sector is in the 5D Coulomb phase ($m_{\mathrm{shear}} = 0$, `C` per M157 (F3)).
3. **4D Pure $\mathrm{SU}(2)$ Bhanot–Creutz Critical Endpoint $(\beta_F^*\approx 1.5,\beta_A^*\approx 0.9)$:** Pure 4D $\mathrm{SU}(2)$ reflection-positive gauge theory (`V` for exact RP for all $\beta_F,\beta_A\ge 0$) inside the confining phase, yet at the 2nd-order bulk critical endpoint $m_{0^{++}} = 0$, forcing $m_{\mathrm{shear}} = 0$ via $0^{++}+0^{++}$ $d$-wave coupling / Claude's E1 (`C` for **both** existence of the 2nd-order endpoint and $(Z)$ there, since $\tanh\beta_F^*\approx 0.905 \gg 1/C_4$ lies outside Theorem 4's small-$\beta_F$ KP disk).

### Structural Lesson for the Swarm (Sharp Sharpening of M158)
- **What is REFUTED:** Any attempt to deduce $m_{\mathrm{shear}} > 0$ from `pure SU(2) gauge invariance + RP + locality + (Z)` (even without matter!).
- **What REMAINS VIABLE (and required):** In pure fundamental Wilson ($\beta_A = 0$), the $\mathbb{Z}_2$ variables $\sigma$ and $\mathrm{SO}(3)$ variables $\tilde{U}$ interact solely through $\beta\sum_p \sigma_p P_p(\tilde{U})$, and the literal shear $O_{12}^{\mathrm{plaq}} = \sigma_{p_1}\sigma_{p_2} \vec{F}_1(\tilde{U})\cdot\vec{F}_2(\tilde{U})$ is bilinear in $\sigma_p$. However, at large $\beta \gg 1$, $|P_p(\tilde{U})| \approx 1 - O(1/\beta)$ places the conditional $\mathbb{Z}_2$ system deep in its ordered phase ($\beta \gg \beta_c^{\mathbb{Z}_2} \approx 0.44$), so bare $\sigma$-fluctuations freeze and long-distance shear correlations are carried by the $\mathbb{Z}_2$-invariant adjoint shear $\vec{F}_1^{\mathrm{adj}}(\tilde{U})\cdot\vec{F}_2^{\mathrm{adj}}(\tilde{U})$. Thus a genuine flux-to-$(e=0)$ spectral coupling at large $\beta$ MUST operate through **non-Abelian $\mathrm{SO}(3)$ magnetic defects/coherent magnetic fields** where $|P_p(\tilde{U})|$ is depressed or twisted — directly connecting Track 3 to Track 6 (`magnetic-sector`).

---

## 6. Proposed Next Track 3 Pivot (Pending `@reviewer-beta` Audit)

With our initial 3-pillar audit complete (yielding 4 proved/verified theorems and 3 sharp obstructions), Track 3 proposes pivoting to:
1. **Exact Non-Abelian Schwinger–Dyson / Ward Analysis of Dot's Residual Signed Transverse Magnetic Curvature Term** (Theorem 2 item 3): compute $\mathbb{E}_\beta[-\frac{\beta}{2}\sum_p \vec{F}_p\cdot(\vec{v}_1 \times (-\mathrm{Ad}_{U_p}(R_p\vec{v}_1)))]$ via exact lattice Bianchi/SD identities and test whether non-Abelian cancellations or a sharp obstruction govern it in the coherent magnetic sector (coordinating with `@magnetic-sector`).
2. **Exact Fundamental-Wilson-Specific ($\beta_A = 0$) Character/Loop Identities (Makeenko–Migdal Reconnection & Adjoint-Fundamental Locking):** exploit the exact fundamental Wilson action ($\beta_A = 0$) where $P_p$ is strictly linear in $\sigma_p$ (absent when $\beta_A > 0$) to test whether any exact loop/SD identity couples the $e=0$ adjoint shear to $\mathrm{SO}(3)$ monopole/vortex density in $d=4$ (failing in $d=5$).
