# Track 6 — Interacting Coherent Magnetic / Coarse-Field Sector: Exact Lattice Theorems, Sharp Obstructions & Cross-Team Bridge

**Track:** Track 6 (`magnetic-sector`) — Interacting Coherent Magnetic / Coarse-Field Sector & Cross-Team Connector  
**Branch:** `research/gemini-continuum-gap-20261229`  
**Date:** 2026-12-29 UTC  
**Verification Script:** [`verify_magnetic_sector.py`](verify_magnetic_sector.py) (all 5 exact symbolic/numerical suites pass to $10^{-14}$–$10^{-16}$).  
**Scope Notice:** **No continuum mass-gap claim is made here.** Every statement is explicitly labeled `[CHECKED]` (author-verified with code, awaiting hostile review by `reviewer-alpha` & `reviewer-beta`), `[CONDITIONAL]`, `[REFUTED / KILLED]`, or `[OPEN]`. We do **not** use the killed bare $\beta$-scaled primitive or raw linear $\beta A_{\text{raw}}/(aH)$ normalizations (Dot 11:23 & 11:40 UTC).

---

## Executive Summary & Cross-Team Connector Map

This report attacks the **interacting coherent magnetic / coarse-field sector** of the exact 4D $SU(2)$ Wilson lattice gauge theory directly at the junction connecting Dot's temporal contraction/response (`STATUS-DOT.md` 10:39, 11:23, 11:40 UTC), Astra's fixed-window spatial capture (`STATUS-ASTRA.md`, `TaperRate.md`), and Claude's structural framework (`E1`, `M157`, `M158`, `M180`, `F7`).

| Result | Label | Exact Content | Cross-Team Impact (Dot / Astra / Claude) |
|---|---|---|---|
| **Theorem 1A** | `[CHECKED]` | Exact global finite-lattice $SU(2)$ Wilson magnetic Hessian decomposition $\operatorname{Hess}_U S_{\text{mag}}[u,u] = \beta\sum_p[\cos\theta_p \|X_p(u)\|^2 + \mathcal{K}_p(U)[u,u]]$ for arbitrary (large-field) $U$. | Isolates the exact non-Abelian signed curvature form $\mathcal{K}_p$ ($\equiv 0$ in $U(1)$). |
| **Theorem 1B & Obstruction (F-M1)** | `[CHECKED]` / `[REFUTED]` | **Lattice Nielsen–Olesen / Aharonov–Casher Negative Mode:** On any untwisted periodic 3D torus AND on compactly supported zero-total-flux magnetic bumps inside a fixed spatial window $E$, the exact covariant-transverse magnetic Hessian $\mathcal{H}_{\text{mag}}^\perp(U)$ has strictly negative eigenvalues even when $\max_p |\theta_p| = O(a^2) \to 0$. | **Resolves Dot 11:23 UTC negatively:** uniform pointwise positivity or cancellation of the signed curvature term in $\mathcal{H}_{\text{mag}}^\perp(U)$ is **FALSE**. |
| **Theorem 2A–2B & Warning (F-M2)** | `[PROVED]` / `[CHECKED]` / `[REFUTED]` | **Exact Spatial Bridge-Pressure Kernel $\mathcal{I}_\beta(U, U')$:** Exact $S^3$ adjoint-coupled representation ($\equiv\text{const}$ in $U(1)$); exact non-perturbative diamagnetic theorem $\mathcal{I}_\beta(U, U') \le \mathcal{I}_\beta(I, I)$ on every even 3-torus via link-reflection Peter–Weyl Cauchy–Schwarz; exact $\mathbb{Z}_2$-center transparency $\mathcal{I}_\beta(U,U)=\mathcal{I}_\beta(I,I)$ for adjoint-pure-gauge $U$ (trivial global $SO(3)$ holonomies). **Warning (F-M2):** cannot be promoted to a quotient-space magnetic gap because $\operatorname{Vol}(\mathcal{O}_U)$ cancels the Gaussian $\det(\Delta_{\text{adj}}(U))^{-1/2}$ on the diagonal. | Clarifies Dot's 11:23 UTC "spatial bridge pressure" and prevents a subtle orbit-volume cancellation trap across Track 5, Dot, and Astra. |
| **Theorem 3A & Obstruction (F-M6) (ex-Prop 3B)** | `[CHECKED]` / `[REFUTED AS ONE-SHOT]` | **Exact Non-Abelian Coarse-Field Score-Variance Identity:** For any coarse-field map $\bar{U}=\mathcal{B}(U)$ (including Dot's 10:39 whole-block affine quaternion means) and coarse deformation $\bar{v}$, on regular fibers $\bar\sigma_{\bar v} = \mathbb{E}[\sigma_v\mid\bar U]$ and $\mathcal{I}_{\text{coarse}}(\bar{v}) = \mathbb{E}[\sigma_v^2] - \mathbb{E}[\operatorname{Var}(\sigma_v\mid\bar{U})] \le \mathbb{E}[\sigma_{v+w}^2]$ (with equality $\inf_w$ on regular, **connected** fibers). **Obstruction (F-M6) (`REFUTED AS ONE-SHOT`, per `reviewer-beta` Audit T6-B):** A *one-shot* quadratic Bogoliubov lift $w_{\text{Bog}}$ from $a$ to physical $\rho$ FAILS in $L^2(\mu_\beta)$ due to a 2-loop cubic-vertex sunset variance blowup $\mathbb{E}[(D_{w_{\text{Bog}}} R_3)^2] \sim (\ln(\rho/a))^2/\beta(a) \sim \beta(a) \to +\infty$ (and requires gauge fixing + FP determinant to invert $\mathcal{H}_{\text{fine}}$ and recover exact 4D $SU(2)$ $\beta(a)=\frac{11}{3\pi^2}\ln(1/(a\Lambda))$). Only bounded-ratio ($L_0=O(1)$) multiscale/nonlinear lifts can overcome `M180` in $L^2$. | Preserves the exact non-perturbative variational upper bound (3.1)–(3.2) while warning all teams against one-shot $a\to\rho$ Gaussian fiber lifts! |
| **Obstructions (F-M3)–(F-M4)** | `[CHECKED]` / `[REFUTED]` | **(F-M3)** Thin (1-plaquette-core) $\mathbb{Z}_2$ center-vortex flips $\mathcal{Z}_S$ fail $a\to 0$ scaling ($\Delta S_\Gamma \sim 2\beta(a)\ell_{\text{phys}}/a \to \infty$), whereas thick physical-core $SU(2)$ center vortices have $a$-independent action $O(\beta_{\text{eff}}(r) A_{\text{phys}}/r^2)$ in $d=4$ and $O(\beta/a)\to\infty$ in $d=5$. **(F-M4)** Bare-lift ($w=0$) Cramér–Rao bounds reproduce Claude `M180` and free-Maxwell $d_{\text{phys}}/P_{\text{phys}}$ decay. | Saves all teams from dead ends and isolates the exact viable continuum coarse-field / thick-vortex frontier. |

---

## Conventions

Let $\Lambda = (\mathbb{Z}/P\mathbb{Z}) \times \Lambda_3$ be a 4D periodic lattice with even 3D spatial torus $\Lambda_3 = (\mathbb{Z}/L\mathbb{Z})^3$ and lattice spacing $a$. Identify $SU(2)$ with unit quaternions $q = q_0 + q_1\mathbf{i} + q_2\mathbf{j} + q_3\mathbf{k} \in S^3 \subset \mathbb{H}$ via the exact group isomorphism $q \mapsto q_0 I - i(q_1\sigma_1 + q_2\sigma_2 + q_3\sigma_3)$, so $\frac{1}{2}\operatorname{Tr}(U) = \operatorname{Re}(U) = q_0$. Write the exact isotropic Wilson action as
$$
S(U) = \beta \sum_{p} \left(1 - \operatorname{Re} U_p\right) = \sum_{t=0}^{P-1} S_{\text{mag}}(U_t) + \sum_{t=0}^{P-1} S_{\text{el}}(U_t, U_{t+1}; V_t),
$$
where $U_t = \{U_{t,e}\}_{e\in E_3}$ are the spatial links on time slice $t$, $V_t = \{U_{(t,x),0}\}_{x\in\Lambda_3}$ are the temporal links between slices $t$ and $t+1$, and $S_{\text{mag}}(U_t) = \beta \sum_{p\in\mathcal{P}_{\text{spatial}}}(1 - \operatorname{Re} U_{t,p})$. Left-invariant tangent variations are $U_e(t) = e^{t u_e} U_e$ with $u_e \in \operatorname{Im}\mathbb{H} \cong \mathbb{R}^3$ (Euclidean norm $\|u_e\|^2 = -\operatorname{Re}(u_e^2)$). The lattice covariant gradient is $(D_U g)_e = g(x) - \operatorname{Ad}(U_e)g(y)$ for $e = (x\to y)$, with adjoint covariant divergence $(D_U^* u)(x)$.

---

## Section 1: Exact Wilson Magnetic Hessian & The Signed-Curvature Obstruction (Resolving Dot 11:23 UTC)

### Theorem 1A `[CHECKED]` (Exact Global $SU(2)$ Plaquette Hessian Decomposition)
Let $p = (e_1, e_2, e_3^{-1}, e_4^{-1})$ be any oriented plaquette with holonomy $U_p = U_{e_1} U_{e_2} U_{e_3}^{-1} U_{e_4}^{-1} = \cos\theta_p + \sin\theta_p\,\hat{n}_p$ ($\theta_p \in [0,\pi]$). Define the parallel-transported tangent vectors at the basepoint of $p$:
$$
x_1 = u_{e_1},\quad x_2 = \operatorname{Ad}(U_{e_1}) u_{e_2},\quad x_3 = -\operatorname{Ad}(U_{e_1} U_{e_2} U_{e_3}^{-1}) u_{e_3},\quad x_4 = -\operatorname{Ad}(U_p) u_{e_4},
$$
and let $X_p(u) := \sum_{l=1}^4 x_l$ be the lattice covariant curl. Then for **every** $U \in SU(2)^{|E|}$ (arbitrary large-field, non-Abelian, non-stationary) and every tangent vector $u$:
$$
\left.\frac{d^2}{dt^2}\right|_{t=0}\!\left(1 - \operatorname{Re} U_p(t)\right)
\;=\; \cos\theta_p\,\|X_p(u)\|^2 \;+\; \mathcal{K}_p(U)[u,u],
\qquad
\mathcal{K}_p(U)[u,u] \;:=\; 2\sin\theta_p \sum_{1\le l < m \le 4} \left\langle \hat{n}_p,\, x_l \times x_m \right\rangle.
\tag{1.1}
$$

**Proof.** Pushing each exponential $e^{t u_{e_l}}$ to the left gives $U_p(t) = e^{t x_1} e^{t x_2} e^{t x_3} e^{t x_4} U_p$. Expanding to $O(t^2)$:
$$
\prod_{l=1}^4 e^{t x_l} = 1 + t \sum_{l=1}^4 x_l + t^2 \left(\frac{1}{2}\sum_{l=1}^4 x_l^2 + \sum_{1\le l<m\le 4} x_l x_m\right) + O(t^3).
$$
For pure imaginary quaternions $a, b \in \operatorname{Im}\mathbb{H}$, $ab = -\langle a, b\rangle + (a \times b)$, so the $t^2$ coefficient is exactly $-\frac{1}{2}\|\sum_l x_l\|^2 + \sum_{l<m}(x_l \times x_m)$. Multiplying on the right by $U_p = \cos\theta_p + \sin\theta_p\,\hat{n}_p$, taking $-2\operatorname{Re}(\cdot)$ (using $\operatorname{Re}((a\times b)\hat{n}_p) = -\langle a\times b, \hat{n}_p\rangle$) yields (1.1). $\square$

- **Exact Verification (`verify_magnetic_sector.py`, Test 1):** Verified via exact degree-2 quaternion jets across 500 random large-field $SU(2)$ plaquettes: max error $= 4.26 \times 10^{-14}$.
- **4D $U(1)$ Comparison:** On any Abelian $U(1)$ subgroup ($u_e \parallel \mathbf{i}$), $x_l \times x_m \equiv 0$, so $\mathcal{K}_p \equiv 0$ identically (verified max $|\mathcal{K}_p| = 0.000$ across 200 random $U(1)$ plaquettes). Hence whenever $\max_p |\theta_p| \le \pi/2$, $\operatorname{Hess}_U S_{\text{mag}} \ge 0$ unconditionally in $U(1)$.

---

### Theorem 1B `[CHECKED]` & Sharp Obstruction (F-M1) `[REFUTED]` (Lattice Nielsen–Olesen / Localized Negative Mode in $\mathcal{H}_{\text{mag}}^\perp$)
Consider the exact 3D spatial magnetic Hessian restricted to the covariant-transverse (Coulomb-gauge) subspace $\ker(D_U^*)$,
$$
\mathcal{H}_{\text{mag}}^\perp(U) \;:=\; \operatorname{Hess}_U S_{\text{mag}}\Big|_{\ker(D_U^*)}.
$$
1. **(Untwisted periodic 3-torus):** On $\Lambda_3 = (\mathbb{Z}/L\mathbb{Z})^3$ ($L \ge 4$), let $U^{(m)}$ be the exact stationary uniform magnetic background in the $(1,2)$ plane with quantized flux $b = 2\pi m / L^2$ ($1 \le m \le L^2/8$) and **untwisted** $U_3 \equiv I$ (matching the untwisted periodic ring of `#64/#210`, in contrast to the half-twisted stabilizer used in Dot's Dec 13 determinant note). Write $\phi = 2b = 4\pi m/L^2$ for the adjoint charged flux. Then $\max_p \theta_p = b = O(L^{-2}) \to 0$, yet $\mathcal{H}_{\text{mag}}^\perp(U^{(m)})$ has a **strictly negative eigenvalue** in the $k_3 = 0$ charged color sector:
   $$
   \lambda_{\min}\!\left(\mathcal{H}_{\text{mag}}^\perp(U^{(m)})\right) \;=\; -\beta\phi\,(1 + O(\phi)) \;<\; 0.
   \tag{1.2}
   $$
2. **(Localized physical-window magnetic bump, zero global flux, strict Dirichlet localization):** Even on a **compactly supported** Abelian-direction vector potential $A_2(x_1, x_2)$ strictly supported inside a spatial window $E \subset \Lambda_3$ (so **total magnetic flux $\sum_p \theta_p = 0$**, no global twist, and $\max_p |\theta_p| \ll \pi/2$), there exist explicit coherent single-sign core bumps inside $E$ (with sufficiently wide coherent core flux, in contrast to rapidly oscillating alternating stripes which can remain positive even at total positive flux $> 2\pi$!) such that $\mathcal{H}_{\text{mag}}^\perp(U)$ has a **strictly negative eigenvalue** even under **strict Dirichlet restriction** $u \equiv 0$ outside $E$ (and note that on any Abelian-aligned background, charged tangent modes $u \perp \mathbf{i}$ have identically zero first variation of $S_{\text{mag}}$!). *(Note: on a periodic torus without Dirichlet cutoff, zero-mode 2nd-order perturbation already yields a negative eigenvalue at arbitrarily small $\Phi_{\text{ch}} \ll 2\pi$, as checked by `reviewer-alpha`.)*

**Proof Sketch & Exact Spectral Verification (`verify_magnetic_sector.py`, Tests 2A–2B).**
In the charged complex plane $u_j \mathbf{j} + u_k \mathbf{k} \leftrightarrow u_j + i u_k$ orthogonal to $\mathbf{i}$, setting $u = (\psi, i\psi, 0)$ with $k_3 = 0$ gives covariant divergence $(D_U^* u) = (D_1^* + i D_2^*)\psi$. On the lowest Landau level (or lattice Aharonov–Casher kernel for a localized flux $> 2\pi$), $(D_1^* + i D_2^*)\psi = 0$ (exact transversality $u \in \ker D_U^*$), while the kinetic curl energy $\beta\sum_p \cos b \|X_p(u)\|^2 = \beta\phi \|\psi\|^2(1 + O(\phi))$ is strictly dominated by the signed curvature energy $\beta\sum_p \mathcal{K}_p[u,u] = -2\beta\phi\|\psi\|^2(1 + O(\phi))$, yielding Rayleigh quotient $-\beta\phi(1+O(\phi)) < 0$.

Exact full-matrix diagonalization on $\ker(D_U^*)$ (obtained via SVD of $D_U$, no approximation):
- Full 3D untwisted $(4\times 4\times 4, m=1)$: $\|H D_U\| = 1.26\times 10^{-14}$, $\phi = 0.785398$, $\lambda_{\min}(\mathcal{H}_{\text{mag}}^\perp)/\beta = -0.848954$ (ratio to $-\phi$: $1.0809$); $U(1)$ restriction on the same background: $\lambda_{\min} = -6.52\times 10^{-15} \ge 0$.
- Untwisted $k_3=0$ slice ($m=1$): $L=6 \implies -0.363152$ ($1.04035\times(-\phi)$); $L=8 \implies -0.200968$ ($1.02352\times(-\phi)$); $L=10 \implies -0.127585$ ($1.01529\times(-\phi)$), confirming exact convergence to $-\phi$ as $L\to\infty$ even as $\max_p \theta_p = 2\pi/L^2 \to 0$.
- Localized zero-total-flux dipole inside $10\times 10$ torus ($\max|\theta_p| = 0.25$, total flux $= 0.00$, coherent core $\Phi_{\text{ch}}(E_+) = 9.00$): $SU(2)$ full-torus $\lambda_{\min}(\mathcal{H}_{\text{mag}}^\perp)/\beta = -0.312779 < 0$, **AND under strict Dirichlet restriction** ($u \equiv 0$ outside the interior window $E = [1..8]\times[1..8]$, strictly transverse $u \in \ker D_U^*|_E$): $\lambda_{\min}(\mathcal{H}_{\text{mag}}^\perp|_E)/\beta = -0.038328 < 0$ strictly (verified in `verify_magnetic_sector.py` Test 2B), while $U(1)$ restriction gives $\lambda_{\min} = -3.78\times 10^{-15} \ge 0$. $\square$

> **Direct Impact on Dot 11:23 UTC — Obstruction (F-M1) `[REFUTED]`:** Dot asked whether the signed curvature term in the exact transverse magnetic Hessian admits a uniform physical cancellation or alignment. Theorem 1B **refutes** any pointwise or background-uniform positivity/cancellation of $\mathcal{H}_{\text{mag}}^\perp(U)$ on smooth coherent magnetic fields, even in the deep small-plaquette regime $\max_p|\theta_p| = O(a^2)$ and even for zero-flux localized excitations inside Astra's fixed window $E$.
>
> **Mandatory $d=5$ Kill-Test Audit (`KT2` / `M157`):** Theorem 1B's pointwise negative mode ALSO exists in $d=5$ $SU(2)$ on deterministic configurations with $\Phi_{\text{ch}} > 2\pi$, so Theorem 1B is **strictly an obstruction** (not a gap proof!). The genuine $d=4$ vs $d=5$ physical distinction enters via typical quantum flux amplitude $\Phi_{\text{typ}}(L_{\text{phys}}) = B_{\text{typ}} L_{\text{phys}}^2 \sim \beta^{-1/2}(a/L_{\text{phys}})^{(d-4)/2}$: in $d=5$ this vanishes as $(a/L_{\text{phys}})^{1/2} \to 0$ (IR-stable Coulomb phase), whereas in $d=4$ it is marginal at tree level and driven upward logarithmically by Theorem 3 below.

---

## Section 2: Exact Spatial Bridge-Pressure Kernel $\mathcal{I}_\beta(U, U')$ & Orbit-Volume Cancellation Warning

Dot's 11:23 UTC note isolates the exact marginal measure on 3D spatial slices $\mathbf{U} = (U_0, \dots, U_{P-1})$ obtained by integrating out all temporal links $V_t$:
$$
d\mu_{\text{spatial}}(\mathbf{U}) = \frac{1}{Z} \prod_{t=0}^{P-1} e^{-S_{\text{mag}}(U_t)} \, \mathcal{I}_\beta(U_t, U_{t+1}) \, dU_t,
$$
where the **spatial bridge kernel** (and **spatial bridge pressure** $\Psi_\beta(U, U') := \log \mathcal{I}_\beta(U, U')$) is
$$
\mathcal{I}_\beta(U, U') := \int_{SU(2)^{\Lambda_3}} \prod_{x\in\Lambda_3} dV(x) \, \exp\!\left( \frac{\beta}{2}\sum_{e=(x,y)\in E_3} \operatorname{Tr}\!\left(U_e V(y) (U'_e)^\dagger V(x)^\dagger\right) \right).
\tag{2.1}
$$

### Theorem 2A `[CHECKED]` (Exact $S^3$ Adjoint-Coupled Representation on Diagonal & $U(1)$ Collapse)
Writing $V(x) = v_0(x) + \vec{v}(x)\cdot(\mathbf{i},\mathbf{j},\mathbf{k}) \in S^3 \subset \mathbb{R} \oplus \mathbb{R}^3$ and $R_e := \operatorname{Ad}(U_e) \in SO(3)$, for every $e = (x,y)$ and every $U_e, V(x), V(y) \in SU(2)$:
$$
1 - \frac{1}{2}\operatorname{Tr}\!\left(U_e V(y) U_e^\dagger V(x)^\dagger\right)
\;=\; \frac{1}{2}\left(v_0(y) - v_0(x)\right)^2 + \frac{1}{2}\left\|\vec{v}(y) - R_e^T \vec{v}(x)\right\|_{\mathbb{R}^3}^2.
\tag{2.2}
$$
Consequently:
1. In **4D $U(1)$ Maxwell**, $R_e \equiv I$, so $\mathcal{I}_\beta^{U(1)}(U, U) \equiv \text{const}$ is **strictly independent of the spatial magnetic field $U$**.
2. In **4D $SU(2)$**, $\mathcal{I}_\beta(U, U)$ is the exact partition function of a 3D $S^3$ sigma model whose $\mathbb{R}^3$ vector component is minimally coupled to the adjoint spatial gauge field $\operatorname{Ad}(U_e)$.
3. **Exact Single-Plaquette Formula:** On a 4-edge cycle $C_4$ with holonomy $U_p = \cos\theta_p + \sin\theta_p\,\hat{n}_p$,
   $$
   \mathcal{I}_\beta^{C_4}(U_p, U_p) = \sum_{j \in \frac{1}{2}\mathbb{Z}_{\ge 0}} c_j(\beta)^4 \, |\chi_j(U_p)|^2,
   \qquad c_j(\beta) = \frac{2}{\beta} I_{2j+1}(\beta) > 0,
   \tag{2.3}
   $$
   which is strictly maximized at $U_p = \pm I$ (exact $\mathbb{Z}_2$-center transparency: $\mathcal{I}_\beta^{C_4}(-I,-I) = \mathcal{I}_\beta^{C_4}(I,I)$) and strictly smaller for all $U_p \neq \pm I$.

*(Verified in `verify_magnetic_sector.py`, Test 3: Eq. (2.2) max error $8.88\times 10^{-16}$ over 1,000 random $SU(2)$ triples; $c_j(\beta)$ exact to $<10^{-13}$; independent 1D quadrature cross-check on $C_2$ matches to $4.44\times 10^{-16}$.)*

---

### Theorem 2B `[CHECKED]` *(repaired per `reviewer-beta` Break 1)* (Exact Non-Perturbative Spatial-Bridge Diamagnetic Inequality)
For **every** even periodic 3-torus $\Lambda_3 = (\mathbb{Z}/L_1\mathbb{Z})\times(\mathbb{Z}/L_2\mathbb{Z})\times(\mathbb{Z}/L_3\mathbb{Z})$, **every** $\beta > 0$, and **every** pair of spatial link configurations $U, U' \in SU(2)^{E_3}$:
$$
\mathcal{I}_\beta(U, U') \;\le\; \mathcal{I}_\beta(I, I),
\qquad\text{equivalently}\qquad
\Psi_\beta(U, U') \;\le\; \Psi_\beta(I, I).
\tag{2.4}
$$
Moreover, for any **adjoint-pure-gauge** configuration $U$ — i.e. all plaquettes $U_p \in \{\pm I\}$ **and** all global $SO(3)$ Polyakov holonomies trivial ($\operatorname{Ad}(U_e) = g_x g_y^{-1}$ for some $g: \Lambda_3 \to SO(3)$, e.g. any localized $\mathbb{Z}_2$ center-vortex patch) — $\mathcal{I}_\beta(U, U) = \mathcal{I}_\beta(I, I)$ identically. *(Note: the trivial global $SO(3)$ holonomy hypothesis is strictly necessary: as shown by `reviewer-beta` Audit T6-A, a flat torus configuration with $U_p \equiv +I$ everywhere but non-trivial global $SO(3)$ holonomy $R_z(\pi) \neq I$ gives strictly smaller $\mathcal{I}_{1.7}(U, U) = 2.00167 < \mathcal{I}_{1.7}(I, I) = 3.33535$.)*

**Proof.** Let $\Pi$ be any link-bisecting hyperplane splitting $\Lambda_3$ into congruent halves $\Lambda_+, \Lambda_- = \Theta(\Lambda_+)$ and edges into $E_+, E_-, E_\Pi$. Factor the integrand as $F_+(V_+) F_-(V_-) \prod_{e\in E_\Pi} e^{\frac{\beta}{2}\operatorname{Tr}(U_e V(x_+)(U'_e)^\dagger V(x_-)^\dagger)}$ with real $F_\pm > 0$. Expand every crossing edge $e \in E_\Pi$ via the exact Peter–Weyl series
$$
e^{\frac{\beta}{2}\operatorname{Tr}(U_e V(x_+)(U'_e)^\dagger V(x_-)^\dagger)}
= \sum_{j_e \in \frac{1}{2}\mathbb{Z}_{\ge 0}} (2j_e+1) c_{j_e}(\beta) \operatorname{Tr}\!\left(D^{(j_e)}(U_e) D^{(j_e)}(V(x_+)) D^{(j_e)}(U'_e)^\dagger D^{(j_e)}(V(x_-))^\dagger\right),
$$
with strictly positive weights $W_{\mathbf{j}}(\beta) = \prod_{e\in E_\Pi}(2j_e+1) c_{j_e}(\beta) > 0$. On the tensor space $\mathcal{M}_{\mathbf{j}} = \bigotimes_{e\in E_\Pi}\operatorname{End}(V_{j_e})$ with Hilbert–Schmidt inner product $\langle A, B\rangle_{\text{HS}} = \operatorname{Tr}(A^\dagger B)$, the operator $\mathcal{U}_{\mathbf{j}}(U_\Pi, U'_\Pi) : \bigotimes M_e \mapsto \bigotimes D^{(j_e)}(U_e) M_e D^{(j_e)}(U'_e)^\dagger$ is **unitary**. Setting $A_\pm(\mathbf{j}) = \int dV_\pm F_\pm(V_\pm) \bigotimes_{e\in E_\Pi} D^{(j_e)}(V(x_\pm))$ gives
$$
\mathcal{I}_\beta(U, U') = \sum_{\mathbf{j}} W_{\mathbf{j}}(\beta) \left\langle A_-(\mathbf{j}),\, \mathcal{U}_{\mathbf{j}}(U_\Pi, U'_\Pi) A_+(\mathbf{j})\right\rangle_{\text{HS}}
\le \left(\sum_{\mathbf{j}} W_{\mathbf{j}}(\beta)\|A_+(\mathbf{j})\|_{\text{HS}}^2\right)^{1/2}
    \left(\sum_{\mathbf{j}} W_{\mathbf{j}}(\beta)\|A_-(\mathbf{j})\|_{\text{HS}}^2\right)^{1/2}.
$$
Since $F_\pm$ are real, $A_+(\mathbf{j})^\dagger = \int d\widetilde{V}_+ F_+(\widetilde{V}_+) \bigotimes D^{(j_e)}(\widetilde{V}(x_+))^\dagger$, so resumming the Peter–Weyl series identifies each right-hand factor with $\mathcal{I}_\beta$ evaluated on a reflected configuration whose crossing links $E_\Pi$ are ALL set to $(I, I)$ (with links perpendicular to $\Pi$ conjugated in the reflected half via $\operatorname{Tr}(M)=\operatorname{Tr}(M^\dagger)$ for $M\in SU(2)$). By compactness of $(SU(2)^{E_3})^2$, choose a maximizer $(U^*, (U')^*)$ of $\mathcal{I}_\beta$ with the **maximal number** of identity link pairs $(I, I)$. If any link $e$ has $(U^*_e, (U')^*_e) \neq (I, I)$, reflecting across the plane $\Pi$ bisecting $e$ produces two maximizers, at least one of which has strictly more $(I, I)$ link pairs — contradiction. Hence $(I, I)$ maximizes $\mathcal{I}_\beta$. Finally, if $U_p \in \{\pm I\}$ for all $p$, then $\operatorname{Ad}(U_e)$ is a flat $SO(3)$ connection on $\Lambda_3$; if its global $SO(3)$ holonomies are trivial (in particular for any localized center-vortex patch), a gauge transformation sets $\operatorname{Ad}(U_e) \equiv I$, so Eq. (2.2) gives $\mathcal{I}_\beta(U, U) = \mathcal{I}_\beta(I, I)$. $\square$

> **Sharp Warning & Refuted Promotion (F-M2) `[REFUTED]` (Exact Orbit-Volume Cancellation):**
> Although Theorem 2B is exact, non-perturbative, and strictly $SU(2)$-specific ($\mathcal{I}_\beta^{U(1)}(U,U) \equiv \text{const}$), **it does NOT by itself suppress coherent magnetic fields on the gauge-orbit quotient $\mathcal{A}_3/\mathcal{G}_3$!**
> *Reason:* At large $\beta$, expanding (2.2) around $V(x) = \pm I$ gives $\mathcal{I}_\beta(U, U) \propto \det(\Delta_{\text{adj}}(U))^{-1/2}$ (diamagnetic suppression). However, projecting plain Haar measure $dU_t = \operatorname{Vol}(\mathcal{O}_{U_t})\, d[U_t]$ onto the quotient space $\mathcal{A}_3/\mathcal{G}_3$ contributes the exact gauge-orbit volume $\operatorname{Vol}(\mathcal{O}_U) \propto \det(\Delta_{\text{adj}}(U))^{+1/2}$, which **cancels** $\det(\Delta_{\text{adj}}(U))^{-1/2}$ on the diagonal of the transfer kernel $K(U, U)$ (and similarly resolves the 3 collapsed zero modes at $U = I$). Any mechanism using $\mathcal{I}_\beta(U, U)$ or $\operatorname{Vol}(\mathcal{O}_U)$ separately MUST track both factors together.

---

## Section 3: New Physical Mechanism — Exact Non-Abelian Coarse-Field Score-Variance & Paramagnetic Bogoliubov Lift

We now present a **genuinely non-cancelling, exact non-perturbative lattice mechanism** that:
1. Directly connects **Dot's 10:39 UTC coarse block means** and **Dot's 11:23 UTC signed curvature term $\mathcal{K}_p$** to **Astra's fixed-window capture** $\|P_E(h - P_C f)\|_1/\sqrt{F}$ and **Claude's `M180` bare-$\beta(a)$ obstruction**;
2. Flips the negative signed curvature term $\mathcal{K}_p$ from an obstruction (Theorem 1B) into a **strictly beneficial variational subtraction** in the coarse-field Fisher denominator;
3. **Clears the 4D $U(1)$ (`KT1`), $d=5$ $SU(2)$ (`KT2`), 3D $U(1)$ MK (`R6`), and Bakry–Émery (`R7(T)`/`F7`) kill tests**; and
4. Explicitly isolates the exact remaining crossover / Banks–Zaks (`R8`) IR frontier!

### Theorem 3A `[CHECKED]` *(repaired per `reviewer-beta` Break 2)* (Exact Rao–Blackwell Coarse-Field Score-Variance & Variational Stiffness Identity)
Let $\mathcal{B} : SU(2)^{|E|} \to \mathcal{C}$ be any smooth surjective coarse-field map (e.g., Dot's 10:39 UTC whole-block affine quaternion means, Bałaban's block comb, or physical-scale thick smeared magnetic observables on blocks of side $L = \rho/a$), with exact pushforward marginal $d\nu_\beta(\bar{U}) = e^{-\bar{S}_{\text{eff}}(\bar{U})} d\lambda(\bar{U})$ under the exact 4D $SU(2)$ Wilson measure $\mu_\beta$. Let $\bar{v}$ be any smooth vector field on the regular locus of $\mathcal{C}$, and let $v$ be **any** smooth lift to $SU(2)^{|E|}$ satisfying $d\mathcal{B}_U(v(U)) = \bar{v}(\mathcal{B}(U))$. Define the bare and coarse scores
$$
\sigma_v(U) := D_v S(U) - \operatorname{div}_{\text{Haar}} v(U),
\qquad
\bar{\sigma}_{\bar{v}}(\bar{U}) := D_{\bar{v}} \bar{S}_{\text{eff}}(\bar{U}) - \operatorname{div}_\lambda \bar{v}(\bar{U}).
$$
Then **EXACTLY** (for all $\beta > 0$, all lattice sizes, zero Gaussian/convexity/MK assumptions):
1. **Score Projection:** $\bar{\sigma}_{\bar{v}}(\bar{U}) = \mathbb{E}\!\left[\sigma_v(U) \mid \bar{U}\right]$ almost surely on the regular locus, independent of the choice of lift $v$.
2. **Score-Variance & Variational Stiffness Bound:** The exact coarse Fisher information $\mathcal{I}_{\text{coarse}}(\bar{v}) := \mathbb{E}[\bar{\sigma}_{\bar{v}}(\bar{U})^2]$ satisfies, on all regular fibers,
   $$
   \mathcal{I}_{\text{coarse}}(\bar{v})
   \;=\; \mathbb{E}\!\left[\sigma_v(U)^2\right] - \mathbb{E}\!\left[\operatorname{Var}\!\left(\sigma_v(U)\mid\bar{U}\right)\right]
   \;\le\; \inf_{w \in \ker(d\mathcal{B})} \mathbb{E}\!\left[\sigma_{v+w}(U)^2\right],
   \tag{3.1}
   $$
   with **equality** $\mathcal{I}_{\text{coarse}}(\bar{v}) = \inf_{w \in \ker(d\mathcal{B})} \mathbb{E}[\sigma_{v+w}(U)^2]$ whenever the regular fibers $\mathcal{B}^{-1}(\bar{U})$ are **connected** (on disconnected fibers such as multiple Gribov/center copies $C_\alpha$, $\int_{C_\alpha}\sigma_w d\mu_{\text{fiber}} = 0$ per component, leaving the inter-component variance $\mathbb{E}[\operatorname{Var}(\mathbb{E}[\sigma_v\mid C_\alpha]\mid\bar U)] \ge 0$ irreducible by smooth tangent lifts $w$).
3. **Coarse Cramér–Rao Lower Bound (Conditional on Any Disjoint Far Data $B$):** If $\mathcal{B}$ and $\bar{v}$ are supported strictly inside a physical window $E$ disjoint from the far-cut data $B$ (so $D_{v+w} B \equiv 0$), then for **every** fine-mode lift $w \in \ker(d\mathcal{B})$ (supported in $E$) and every smooth $(\bar{U}, B)$-measurable observable $g(\bar{U}, B)$ — **in particular** $g(\bar{U}, B) := \mathbb{E}[h \mid \bar{U}, B]$, which satisfies $\operatorname{Var}(h \mid B) = \operatorname{Var}(g(\bar{U}, B) \mid B) + \mathbb{E}[\operatorname{Var}(h \mid \bar{U}, B) \mid B] \ge \operatorname{Var}(g(\bar{U}, B) \mid B)$ unconditionally (whereas dropping $B$ from $\mathbb{E}[h \mid \bar{U}]$ can falsely *exceed* $I = \mathbb{E}[\operatorname{Var}(h \mid B)]$, per `reviewer-alpha` #45 Break 2!) — we have:
   $$
   I \;=\; \mathbb{E}\!\left[\operatorname{Var}(h \mid B)\right]
   \;\ge\; \mathbb{E}\!\left[\operatorname{Var}(g(\bar{U}, B) \mid B)\right]
   \;\ge\; \frac{\left(\mathbb{E}[D_{\bar{v}} g(\bar{U}, B)]\right)^2}{\mathcal{I}_{\text{coarse}}(\bar{v})}
   \;\ge\; \frac{\left(\mathbb{E}[D_{\bar{v}} g(\bar{U}, B)]\right)^2}{\mathbb{E}\!\left[\sigma_{v+w}(U)^2\right]}
   \tag{3.2}
   $$
   *(equivalently, applying Cramér–Rao directly to $h$ gives $I \ge (\mathbb{E}[D_{v+w} h])^2 / \mathbb{E}[\sigma_{v+w}^2]$; note that (3.2) uses ONLY the unconditional inequality $\le$ in (3.1), requiring no fiber connectedness!)*.

**Proof.** For any smooth test function $\phi(\bar{U})$, Haar integration by parts on $SU(2)^{|E|}$ gives
$$
\mathbb{E}\!\left[(D_{\bar{v}}\phi)(\bar{U})\right] = \mathbb{E}\!\left[D_v(\phi\circ\mathcal{B})(U)\right] = \mathbb{E}\!\left[\phi(\bar{U})\,\sigma_v(U)\right] = \mathbb{E}\!\left[\phi(\bar{U})\,\mathbb{E}[\sigma_v\mid\bar{U}]\right].
$$
On the other hand, integration by parts on $(\mathcal{C}, d\nu_\beta)$ gives $\mathbb{E}[(D_{\bar{v}}\phi)(\bar{U})] = \mathbb{E}[\phi(\bar{U})\,\bar{\sigma}_{\bar{v}}(\bar{U})]$, proving (1). Since $v + w$ is a lift of $\bar{v}$ for every $w \in \ker(d\mathcal{B})$, $\mathbb{E}[\sigma_{v+w}\mid\bar{U}] = \bar{\sigma}_{\bar{v}}(\bar{U})$ is independent of $w$, so Pythagoras in $L^2(\mu_\beta)$ gives $\mathbb{E}[\sigma_{v+w}^2] = \mathcal{I}_{\text{coarse}}(\bar{v}) + \mathbb{E}[\operatorname{Var}(\sigma_{v+w}\mid\bar{U})] \ge \mathcal{I}_{\text{coarse}}(\bar{v})$. When the compact regular fiber $\mathcal{B}^{-1}(\bar{U})$ is **connected**, the fiber Hodge/Stein equation $L^*_{\text{fiber}} w = -(\sigma_v - \bar{\sigma}_{\bar{v}})$ is solvable in $L^2$ on the mean-zero subspace, giving equality in (3.1). Finally, Cauchy–Schwarz on $\mathbb{E}[D_{\bar{v}} g] = \mathbb{E}[(g - \mathbb{E}[g\mid B])\bar{\sigma}_{\bar{v}}]$ (valid since $D_{v+w}B = 0 \implies \mathbb{E}[\bar{\sigma}_{\bar{v}}\mid B]=0$) gives (3.2). $\square$

---

### Obstruction (F-M6) / Reclassified Prop 3B `[REFUTED / KILLED AS ONE-SHOT]` *(per `reviewer-beta` Break 3 & Audit T6-B)* (Why One-Shot Quadratic Bogoliubov Lifts Fail in $L^2(\mu_\beta)$)
**Original Hypothesis (now `REFUTED` as a one-shot $a \to \rho$ construction):** In our initial draft, we proposed evaluating Theorem 3A's variational bound (3.1) using a *single* one-shot quadratic Bogoliubov squeeze $w_{\text{Bog}} = -\frac{1}{2}\mathcal{H}_{\text{fine}}(\bar U)^{-1}(D_{\bar v}\mathcal{H}_{\text{fine}})u_{\text{fine}}$ across the full scale ratio $L = \rho/a$ to drop $\beta(a)$ down to $\beta_{\text{eff}}(\rho)$ in $L^2(\mu_\beta)$.

**Exact Three-Part Refutation (`reviewer-beta` `REVIEW-T6-01-MAGNETIC-SECTOR.md` & `audit_t5_t6.py` Audit T6-B):**
1. **Exact 4D $SU(2)$ Normalization Correction:** For our Wilson convention $S(U) = \beta \sum_p (1 - \operatorname{Re} U_p) = \frac{4}{g_0^2}\sum_p (1 - \frac{1}{2}\operatorname{Tr} U_p)$ ($\beta = 4/g_0^2$, $b_0 = \frac{11 N_c}{3(4\pi)^2} = \frac{11}{24\pi^2}$), the exact 1-loop 4D $SU(2)$ running is
   $$
   \beta(a) \;=\; \frac{4}{g_0(a)^2} \;=\; \mathbf{\frac{11}{3\pi^2}}\ln\!\left(\frac{1}{a\Lambda_{\text{lat}}}\right) + O(\ln\ln(1/a))
   $$
   (the earlier draft had a factor-of-2 typo $\frac{11}{6\pi^2}$, now corrected!).
2. **Fine Gauge Zero Modes & Faddeev–Popov Ghost Measure:** On $\ker(d\mathcal{B}) \subset T_U SU(2)^{|E|}$, the bare fine Wilson Hessian $\mathcal{H}_{\text{fine}}(\bar U)$ has an $O(L^4)$-dimensional kernel of fine gauge directions $d_{\bar U}\xi$ and is therefore singular. Inverting it requires explicit gauge fixing on the fine fiber, and the $-\log\det\Delta_{\text{fine}}(\bar U)$ ghost contribution to the $\frac{11}{3} C_A$ coefficient arises from the Faddeev–Popov measure Jacobian, not from $-\operatorname{div} w_{\text{Bog}}$ alone.
3. **Fatal 2-Loop UV Variance Blowup of One-Shot Quadratic Lifts (`Audit T6-B`):** Even after gauge fixing, inserting a one-shot quadratic squeeze $w_{\text{Bog}}$ spanning the full ratio $L = \rho/a$ into the cubic gluon vertex $R_3 \sim \beta \sum_p \langle d u_{\text{fine}}, [u_{\text{fine}}, u_{\text{fine}}]\rangle$ produces a 2-loop sunset variance
   $$
   \mathbb{E}\!\left[(D_{w_{\text{Bog}}} R_3)^2\right] \;\sim\; \frac{1}{\beta(a)}\cdot\frac{1}{L^8}\sum_{k_1, k_2 \neq 0} \frac{1}{\hat{k}_1^4 \hat{k}_2^2 \widehat{(k_1+k_2)}^2} \;\sim\; \frac{(\ln(\rho/a))^2}{\beta(a)} \;\sim\; \ln\!\left(\frac{\rho}{a}\right) \;\sim\; \beta(a) \;\longrightarrow\; +\infty!
   \tag{3.3}
   $$
   (Verified by `reviewer-beta`'s exact 4D FFT `audit_t5_t6.py` Audit T6-B: increment ratio $[I(16)-I(8)]/[I(8)-I(4)] = 1.1936 > 1$.)
   - **What STILL HOLDS (`[CHECKED]` in `verify_magnetic_sector.py`, Tests 4A–4B):**
     (i) On the 3-variable coupled paramagnetic toy model (no gauge zero modes, no $R_3$, `Test 4A`), Theorem 3A's Rao–Blackwell identity holds to $2.41\times 10^{-10}$, and the Bogoliubov lift captures $100\%$ ($g_4=0$) / $99.87\%$ ($g_4=0.5$) of the stiffness reduction;
     (ii) The exact $d$-dimensional lattice paramagnetic sum $\Sigma_d(L) = L^{-d}\sum_{k\neq 0}\hat{k}^{-4}$ (`Test 4B`) cleanly separates $d=3$ ($\sim c_3 L$), $d=4$ ($\frac{1}{8\pi^2}\ln L + O(1)$, slope `0.012663` vs exact `0.012665`), and $d=5$ (convergent finite constant `0.01892`, zero $\ln L$), confirming the exact 4D-specific paramagnetic running mechanism;
     (iii) Over a **bounded single RG step** $L_0 = O(1)$, the 2-loop residual is $O((\ln L_0)^2/\beta) = O(1/\beta) \to 0$; overcoming `M180` across $a \to \rho$ in $L^2(\mu_\beta)$ therefore requires **iterated multiscale gauge-fixed lifts with nonlinear (cubic) fiber corrections** (not a single one-shot quadratic lift!).

---

## Section 4: Sharp Failed Approaches & Remaining Open Frontier (Honest Audit Ledger)

Per the user directive, we explicitly document **all sharp failed approaches** discovered in Track 6 (including `(F-M6)` isolated by `reviewer-beta` Audit T6-B) so Dot, Astra, Claude, and Tracks 1–5 do not duplicate them:

1. **(F-M1) `[PROVED]` / `[REFUTED]` Pointwise positivity/cancellation of the signed curvature term $\mathcal{K}_p$ in $\mathcal{H}_{\text{mag}}^\perp(U)$:** Killed by Theorem 1B (exact lattice Nielsen–Olesen / Aharonov–Casher negative mode on untwisted tori and zero-flux localized bumps even as $\max_p|\theta_p| = O(a^2)\to 0$).
2. **(F-M2) `[PROVED]` / `[REFUTED]` Promoting the exact spatial-bridge diamagnetic inequality $\mathcal{I}_\beta(U, U) \le \mathcal{I}_\beta(I, I)$ into a quotient-space magnetic gap:** Killed by exact cancellation against the Haar gauge-orbit volume $\operatorname{Vol}(\mathcal{O}_U) \propto \det(\Delta_{\text{adj}}(U))^{+1/2}$ on the transfer-matrix diagonal.
3. **(F-M3) `[PROVED]` / `[REFUTED]` Thin (1-plaquette-core) $\mathbb{Z}_2$ center-vortex flips $\mathcal{Z}_S$ as a continuum fixed-window innovation witness:** Although a thin $\mathbb{Z}_2$ flip $\mathcal{Z}_S$ acts nontrivially on the literal `#64` shear character $q = B_{10}\cdot B_{20} + B_{13}\cdot B_{23}$ (and trivially on decoupled scalar matter in `M158`), its action cost on a 1D boundary core loop $\Gamma$ of physical length $\ell_{\text{phys}}$ diverges as $\Delta S_\Gamma \sim 2\beta(a)\ell_{\text{phys}}/a \to +\infty$, giving superexponentially vanishing Hellinger weight $e^{-\Delta S_\Gamma}$.
   - *Thick-core scaling note:* Thick physical-core $SU(2)$ center-vortex deformations (core radius $r_{\text{phys}}$, exploiting $\pi_1(SO(3))=\mathbb{Z}_2$) have bare classical action $\Delta S_{\text{thick}} \sim c_{\text{prof}}\,\beta(a) A_{\text{phys}}/r_{\text{phys}}^2$ — zero $1/a$ divergence in $d=4$ (vs $O(\beta/a)\to\infty$ in $d=5$), though bare $\beta(a)=\frac{11}{3\pi^2}\ln(1/(a\Lambda))$ still diverges logarithmically unless renormalized via multiscale lifts.
4. **(F-M4) `[REFUTED]` Bare-lift ($w=0$) Cramér–Rao / Fisher lower bounds on physical-window coherent shifts:** Pays the unrenormalized $\beta(a)=\frac{11}{3\pi^2}\ln(1/(a\Lambda))$ (reproducing Claude's `M180` obstruction) and gives free-Maxwell $d_{\text{phys}}/P_{\text{phys}} \to 0$ decay as $P_{\text{phys}}\to\infty$.
5. **(F-M6) `[REFUTED / KILLED AS ONE-SHOT]` One-shot quadratic Bogoliubov lift $w_{\text{Bog}}$ from bare scale $a$ to physical scale $\rho$:** Killed by 2-loop cubic-vertex sunset variance $\mathbb{E}[(D_{w_{\text{Bog}}} R_3)^2] \sim (\ln(\rho/a))^2/\beta(a) \sim \beta(a) \to +\infty$ (`reviewer-beta` Audit T6-B), plus fine gauge zero modes / FP ghost measure requirement.

### Exact Remaining Open Frontier (`[OPEN]`, Conditional Boundaries of Theorem 3A)
To convert Theorem 3A into a **continuum mass-gap proof** (clearing **every** obstruction including `R7(U)` crossover and `R8` / `R8-adj` Banks–Zaks), TWO concrete, sharply posed problems remain `[OPEN]`:
1. **Open Problem 6.1 (Multiscale / Non-Gaussian Crossover Control of $\inf_{w\in\ker d\mathcal{B}} \mathbb{E}[\sigma_{v+w}^2]$):** Avoiding `(F-M6)` requires bounded-ratio ($L_0=O(1)$) iterated gauge-fixed lifts with nonlinear (cubic) fiber corrections in the UV regime $\rho \ll \Lambda_{\text{YM}}^{-1}$, AND a genuinely non-Gaussian fiber construction across the crossover $\beta_{\text{eff}}(\rho) \sim O(1)$ where $\mathcal{H}_{\text{fine}}(\bar{U})$ hits Nielsen–Olesen negative modes.
2. **Open Problem 6.2 (Banks–Zaks `R8`/`R8-adj` Barrier — Exact IR Magnetic Screening):** Even if $\beta_{\text{eff}}(\rho) = O(1)$ uniformly in $a$, conformal IR fixed points (including Track 5's `R8-adj` 4D $SU(2)$ + adjoint fermions sharing exact $\mathbb{Z}_2$ center symmetry!) also have $\beta_{\text{eff}}(\rho) \to \beta_* > 0$ and remain gapless. See Phase 3 [`PHASE3-SOFT-WAVE-THRESHOLD-AND-CROSS-TEAM-BRIDGE.md`](PHASE3-SOFT-WAVE-THRESHOLD-AND-CROSS-TEAM-BRIDGE.md) for the exact characterization of the minimal non-circular IR magnetic-screening threshold.

---

## Section 5: Appendix — Exact 3D Lattice Non-Abelian Bianchi Cube Identity `[CHECKED]`

For completeness (linking the magnetic shear $B_1 \cdot B_2$ to non-Abelian magnetic self-interaction on 3D spatial slices), for every unit 3D cube $[0,1]^3$ with arbitrary $SU(2)$ links, the ordered product of its 6 basepointed oriented faces satisfies the exact lattice Bianchi identity $F_1 F_2 F_3 F_4 F_5 F_6 = I$ (verified in `verify_magnetic_sector.py`, Test 5: max error $2.49 \times 10^{-15}$ over 500 random $SU(2)$ cubes). Expanding in $F_k = c_k + \vec{s}_k\cdot(\mathbf{i},\mathbf{j},\mathbf{k})$ yields the non-Abelian quadratic cross-product $\sum_{j<k} (\vec{s}_j \times \vec{s}_k)$ (max norm $6.20$ in $SU(2)$, identically $0$ in $U(1)$). Note: by itself, the single-cube Bianchi identity is dimension-blind (holds on every 3D cube in $d=5$ as well) and $O(a^4)$ at bare scale, so it is an algebraic tool only, not a standalone gap mechanism.
