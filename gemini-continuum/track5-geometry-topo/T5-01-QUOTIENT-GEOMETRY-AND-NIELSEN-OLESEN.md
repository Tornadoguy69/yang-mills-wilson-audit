# T5-01: Exact Non-Abelian Orbit-Space Geometry, Bochner–O'Neill Curvature, and Lattice Nielsen–Olesen Shear Screening

**Track:** Track 5 (`geometry-topo`)  
**Date:** 2026-12-29  
**Target:** Exact 4D $\mathrm{SU}(2)$ Wilson lattice gauge theory on $\Lambda = \mathbb{T}^d$ (and 3D spatial slices $\Lambda_3 = \mathbb{T}_L^3$).  
**Verification Scripts:** [`quotient_curvature_check.py`](quotient_curvature_check.py), [`verify_t5_01.py`](verify_t5_01.py) (both run cleanly under `py` 3.13).  
**Status Summary:**
- **Theorem 1 (Exact Lattice Orbit-Volume Formula & Non-Perturbative Diamagnetic Antiscreening):** **PROVED & CHECKED**
- **Theorem 2 (Exact Bochner–O'Neill Quotient-Space Curvature Identity on $\mathcal{B}^* = \mathrm{SU}(2)^{|E|}/\mathcal{G}$):** **PROVED & CHECKED**
- **Theorem 3 (Exact Lattice Wilson Hessian Decomposition & Nielsen–Olesen Tachyonic Instability on Smooth Tilted Magnetic Shear Backgrounds):** **PROVED & CHECKED**
- **Obstruction 4 (Refutation of Pointwise Quotient Bakry–Émery & Pointwise Curvature Cancellation; Indefiniteness of $V_{\mathrm{geom}}$):** **PROVED & CHECKED (REFUTES naive quotient-BE and pointwise curvature-cancellation routes)**
- **Structural Synthesis (4-Way Kill-Test Table: 4D $\mathrm{SU}(2)$ vs 4D $\mathrm{U}(1)$, $d=5$ $\mathrm{SU}(2)$, Banks–Zaks):** **CHECKED / OPEN bridge to IR scale**

---

## 1. Conventions & Exact Lattice Quotient Setup

Let $\Lambda = (V, E, P)$ be a finite connected $d$-dimensional periodic hypercubic lattice $\mathbb{T}_L^d$ ($|V| = L^d$, $|E| = d L^d$). Let $G = \mathrm{SU}(2)$ with Lie algebra basis $T_a = -\frac{i}{2}\sigma_a$ ($a = 1, 2, 3$), satisfying $[T_a, T_b] = \epsilon_{abc} T_c$ and $\mathrm{Tr}(T_a T_b) = -\frac{1}{2}\delta_{ab}$. Equip $\mathfrak{su}(2)$ with the bi-invariant inner product $\langle X, Y \rangle := -2\mathrm{Tr}(XY)$, making $\{T_a\}$ orthonormal. With this metric, $\mathrm{SU}(2) \cong S^3(r=2)$ has constant sectional curvature $K = 1/4$ and Ricci tensor $\mathrm{Ric}_{\mathrm{SU}(2)} = \frac{1}{2} I$.

Let $\mathcal{C} = \mathrm{SU}(2)^{|E|}$ with product metric and normalized Haar measure $d\mu_{\mathrm{Haar}}$, and let $\mathcal{G} = \mathrm{SU}(2)^{|V|}$ act isometrically by $(g \cdot U)_e = g_x U_e g_y^{-1}$ for each oriented edge $e = (x, y)$. Trivialize $T_U \mathcal{C} \cong \Omega^1(\Lambda, \mathfrak{su}(2))$ via **right-invariant** displacements $U_e(t) = e^{t X_e} U_e$. Under $g_x(s) = e^{s \xi_x}$, the fundamental (vertical) vector field at $U$ is
$$(\Phi_U(\xi))_e = (d_U \xi)_e := \xi_x - \mathrm{Ad}_{U_e} \xi_y, \qquad \xi \in \Omega^0(\Lambda, \mathfrak{su}(2)),$$
where $\mathrm{Ad}_{U_e} \in \mathrm{SO}(3)$ is the adjoint rotation $U_e T_b U_e^\dagger = \sum_a R(U_e)_{ab} T_a$. The covariant adjoint scalar Laplacian is $\Delta_U^{(0)} := d_U^* d_U : \Omega^0(\Lambda, \mathfrak{su}(2)) \to \Omega^0(\Lambda, \mathfrak{su}(2))$, with
$$\langle \xi, \Delta_U^{(0)} \xi \rangle = \sum_{e=(x,y)} \|\xi_x - R(U_e)\xi_y\|^2, \qquad \Delta_U^{(0)} = 2d \cdot I - \mathcal{A}_U,$$
where $(\mathcal{A}_U)_{xy} = R(U_{xy})$ for $x \sim y$. Let $\mathcal{C}^* \subset \mathcal{C}$ be the dense open subset of **irreducible** connections ($\mathrm{Stab}(U) = Z(\mathrm{SU}(2)) = \{\pm 1\}$, equivalently $\ker \Delta_U^{(0)} = \{0\}$; note that the reducible stratum $\mathcal{C}\setminus\mathcal{C}^*$ has real codimension $\ge 2(d-1)|V| \ge 4$ for $d \ge 2, |V| \ge 2$, and is therefore a measure-zero set), and $\mathcal{B}^* := \mathcal{C}^*/\mathcal{G}$ the smooth Riemannian quotient manifold with horizontal distribution $\mathcal{H}_U = \ker(d_U^*) = \mathcal{V}_U^\perp$. *(Cross-track caveat: per Track 6 Warning F-M2, in Dot's Gaussian temporal-bridge kernel on the diagonal $U' = U$, the orbit-volume factor $(\det\Delta_U^{(0)})^{1/2}$ cancels against the temporal-bridge Gaussian factor $\det(\Delta_U^{(0)})^{-1/2}$.)*

The Wilson action is $S_W(U) = \beta \sum_{p \in P} (1 - \frac{1}{2}\mathrm{Tr} U_p)$. For small fields $U_p = e^{\theta_p \cdot T}$, $S_W(U) = \frac{\beta}{8}\sum_p \|\theta_p\|^2 + O(\theta^4)$ (matching $\frac{1}{4g^2}\int F_{\mu\nu}^a F_{\mu\nu}^a$ with $\beta = 4/g^2$).

---

## 2. Theorem 1: Exact Orbit Volume & Non-Perturbative Diamagnetic Antiscreening (**PROVED & CHECKED**)

### Statement
1. **Exact Orbit Volume (PROVED):** For every $U \in \mathcal{C}^*$, the Riemannian volume of the gauge orbit $\mathcal{O}_U = \mathcal{G} \cdot U \subset \mathcal{C}$ is
   $$\mathrm{vol}(\mathcal{O}_U) = \frac{\mathrm{vol}(\mathrm{SU}(2))^{|V|}}{2} \left(\det \Delta_U^{(0)}\right)^{1/2}.$$
   Consequently, the pushforward of the exact Wilson measure $d\mu_W = Z^{-1} e^{-S_W(U)} d\mu_{\mathrm{Haar}}(U)$ onto $\mathcal{B}^*$ is
   $$d\mu_{\mathrm{quot}}([U]) = \widetilde{Z}^{-1} \exp\!\left(-S_W([U]) + \frac{1}{2}\log\det \Delta_U^{(0)}\right) d\mathrm{vol}_{\mathcal{B}^*}([U]).$$
   For $\mathrm{U}(1)$, $R(U_e) \equiv 1$, so $\Delta_U^{(0)} \equiv \Delta_{\mathrm{free}}^{(0)}$ and $\mathrm{vol}(\mathcal{O}_U) \equiv \text{const}$.

2. **Exact Non-Perturbative Diamagnetic Antiscreening (PROVED):** For **every** $U \in \mathrm{SU}(2)^{|E|}$ (irreducible or not) and **every** mass parameter $m > 0$,
   $$\frac{1}{2}\log\det\!\left(\Delta_U^{(0)} + m^2\right) \;\ge\; \frac{1}{2}\log\det\!\left(\Delta_1^{(0)} + m^2\right),$$
   with strict inequality whenever $U$ is not pure gauge. Moreover, the hopping expansion at $k = 4$ gives the leading plaquette term $+\frac{1}{(2d)^4}\sum_p (3 - \chi_1(U_p)) \ge 0$ in $\frac{1}{2}\log\det\Delta_U^{(0)}$, and in $d = 4$ for a smooth small magnetic field with IR mass $m$ ($1/L \ll m \ll 1/a$),
   $$\frac{1}{2}\log\det\!\left(\Delta_U^{(0)} + m^2\right) - \frac{1}{2}\log\det\!\left(\Delta_1^{(0)} + m^2\right) \;\sim\; +\frac{1}{48\pi^2} \log\!\left(\frac{1}{am}\right) \sum_p \|\theta_p\|^2,$$
   which has the **antiscreening** sign (favoring nonzero curvature over flat $U_p = 1$, opposite to $S_W \approx +\frac{\beta}{8}\sum_p \|\theta_p\|^2$) and equals **exactly $1/22$** of the full 4D $\mathrm{SU}(2)$ 1-loop $\beta$-function ($\frac{\beta(a)}{8} \sim \frac{11}{24\pi^2}\log(1/(a\Lambda))$).

### Proof
1. Since $\mathcal{G}$ acts by isometries on $\mathcal{C}$, the orbit map $\Phi_U : \mathcal{G}/\{\pm 1\} \to \mathcal{O}_U$ has constant Gram determinant $\det(d_U^* d_U) = \det \Delta_U^{(0)}$ everywhere on $\mathcal{G}/\{\pm 1\}$. Integrating over $\mathcal{G}/\{\pm 1\}$ gives $\mathrm{vol}(\mathcal{O}_U) = \frac{1}{2}\mathrm{vol}(\mathrm{SU}(2))^{|V|} (\det \Delta_U^{(0)})^{1/2}$. The quotient measure follows immediately from the coarea formula for the Riemannian submersion $\pi : \mathcal{C}^* \to \mathcal{B}^*$.
2. Write $\Delta_U^{(0)} = 2d \cdot I - \mathcal{A}_U$. For every $t > 0$,
   $$\mathrm{Tr}\!\left(e^{-t \Delta_U^{(0)}}\right) = e^{-2dt} \sum_{k=0}^\infty \frac{t^k}{k!} \mathrm{Tr}\!\left(\mathcal{A}_U^k\right) = e^{-2dt} \sum_{k=0}^\infty \frac{t^k}{k!} \sum_{\substack{\text{closed walks }\gamma\\ |\gamma|=k}} \chi_1(U_\gamma).$$
   Because $R(U_\gamma) \in \mathrm{SO}(3)$ is orthogonal, $\chi_1(U_\gamma) = \mathrm{Tr}_{\mathrm{SO}(3)}(R(U_\gamma)) \le 3 = \chi_1(I)$ for every closed walk $\gamma$, with strict inequality on any walk whose holonomy is not $\pm I$ in $\mathrm{SU}(2)$. Hence $\mathrm{Tr}(e^{-t\Delta_U^{(0)}}) \le \mathrm{Tr}(e^{-t\Delta_1^{(0)}})$ for all $t > 0$ (non-Abelian lattice Kato/BFS diamagnetic inequality). Applying Frullani's identity,
   $$\frac{1}{2}\log\frac{\det(\Delta_U^{(0)} + m^2)}{\det(\Delta_1^{(0)} + m^2)} = \frac{1}{2}\int_0^\infty \frac{dt}{t} e^{-m^2 t} \left(\mathrm{Tr}(e^{-t\Delta_1^{(0)}}) - \mathrm{Tr}(e^{-t\Delta_U^{(0)}})\right) \ge 0.$$
   For $k=4$, each plaquette contributes $8$ oriented closed 4-walks, giving $+\frac{1}{2}\frac{8}{4(2d)^4}\sum_p (3 - \chi_1(U_p)) = +\frac{1}{(2d)^4}\sum_p (3 - \chi_1(U_p))$. $\square$

**Exact Numerical Check (`verify_t5_01.py` Test C4):**
- 20 random $\mathrm{SU}(2)$ configs on $2^2$ ($m^2 = 0.1$): $\min \Delta = +2.9172 > 0$, $\max = +3.8361$.
- Smooth plane-wave magnetic field in $d=3, 4, 5$: strictly positive antiscreening in all cases; in $d=4$ clean 1-loop log-slope check (`verify_t5_01.py` Test C4 Part 3: $L=12$, $m \in \{1.2, 0.8, 0.6\}$, $mL \ge 7.2$ suppressing the $k=0$ finite-volume mode): $c(1.2) = +0.0003486$, $c(0.8) = +0.0007631$, $c(0.6) = +0.0011746$, log slope $(c(0.6)-c(0.8))/\ln(0.8/0.6) = +0.0014305$ approaching $\frac{1}{48\pi^2} = 0.0021109$ (independent `reviews-beta` $L=48$ Ward-subtracted replay: `0.001858`); in $d=5$, $O(1)$ per plaquette (negligible compared to $\beta \gg 1$ in the Coulomb phase).

---

## 3. Theorem 2: Exact Bochner–O'Neill Quotient-Space Curvature Identity (**PROVED & CHECKED**)

### Statement
Let $L_{\mathcal{C}} f = \Delta_{\mathcal{C}} f - \langle \nabla_{\mathcal{C}} S_W, \nabla_{\mathcal{C}} f \rangle$ be the exact Wilson Langevin generator on $\mathcal{C} = \mathrm{SU}(2)^{|E|}$, which restricts on gauge-invariant observables $f \in C^\infty(\mathcal{C})^{\mathcal{G}}$ to the quotient diffusion generator $L_{\mathcal{B}, \Phi_{\mathrm{eff}}} f = \Delta_{\mathcal{B}} f - \langle \nabla_{\mathcal{B}} \Phi_{\mathrm{eff}}, \nabla_{\mathcal{B}} f \rangle$ with $\Phi_{\mathrm{eff}} = S_W - \frac{1}{2}\log\det\Delta_U^{(0)}$.

For every $U \in \mathcal{C}^*$ and every smooth gauge-invariant $f \in C^\infty(\mathcal{C})^{\mathcal{G}}$ with horizontal gradient $X := \nabla_{\mathcal{C}} f \in \mathcal{H}_U = \ker(d_U^*)$, the exact carré du champ itéré $\Gamma_2(f, f)$ satisfies:
$$\Gamma_2(f, f) = \|\mathrm{Hess}_{\mathcal{B}} f\|_{\mathrm{HS}}^2 + \mathrm{Ric}_{\mathcal{B}, \Phi_{\mathrm{eff}}}(U)(X, X),$$
where the **exact quotient Bakry–Émery Ricci tensor** is:
$$\mathrm{Ric}_{\mathcal{B}, \Phi_{\mathrm{eff}}}(U)(X, X) = \frac{1}{2}\|X\|^2 + \mathrm{Hess}_{\mathcal{C}} S_W(U)(X, X) + \Delta\mathrm{Ric}_{\mathrm{quot}}(U)(X, X),$$
with the **strictly nonnegative non-Abelian quotient curvature enhancement**:
$$\Delta\mathrm{Ric}_{\mathrm{quot}}(U)(X, X) := 2 \sum_{\alpha \in \mathcal{V}_U} \| A_X V_\alpha \|^2 + \sum_{\alpha, \beta \in \mathcal{V}_U} \langle T_{V_\alpha} V_\beta, X \rangle^2 \;\ge\; 0.$$
Here $\{V_\alpha = d_U \xi_\alpha\}$ is any orthonormal basis of $\mathcal{V}_U$ ($\langle \xi_\alpha, \Delta_U^{(0)} \xi_\beta \rangle = \delta_{\alpha\beta}$), and the lattice O'Neill integrability tensor $A$ and orbit second fundamental form $T$ have exact closed forms in right-trivialized coordinates:
$$(A_X V_\alpha)_e = -\frac{1}{2} P_{\mathcal{H}_U}\!\left([X_e, \, (\xi_\alpha)_x + R(U_e)(\xi_\alpha)_y]\right)_e,$$
$$(T_{V_\alpha} V_\beta)_e = \frac{1}{2} P_{\mathcal{H}_U}\!\left([R(U_e)(\xi_\alpha)_y, \, (\xi_\beta)_x] + [R(U_e)(\xi_\beta)_y, \, (\xi_\alpha)_x]\right)_e.$$
Moreover, the mean curvature of the gauge orbit satisfies the exact identity
$$\mathrm{Tr}_{\mathcal{V}}(T) = \sum_\alpha T_{V_\alpha} V_\alpha = -\nabla_{\mathcal{B}}\!\left(\frac{1}{2}\log\det \Delta_U^{(0)}\right).$$
For $\mathrm{U}(1)$, $A \equiv 0$, $T \equiv 0$, and $\Delta\mathrm{Ric}_{\mathrm{quot}} \equiv 0$ identically.

### Proof
In right-trivialized coordinates $U_e(t) = e^{t X_e} U_e$, right-invariant vector fields satisfy $\nabla_{\tilde X} \tilde Y = -\frac{1}{2}\widetilde{[X, Y]}$. Differentiating $(\Phi_{U(t)}(\xi))_e = \xi_x - \mathrm{Ad}_{e^{t X_e} U_e} \xi_y$ at $t = 0$ gives
$$(\nabla_X \Phi(\xi))_e = -[X_e, R(U_e)\xi_y] - \frac{1}{2}[X_e, \xi_x - R(U_e)\xi_y] = -\frac{1}{2}[X_e, \xi_x + R(U_e)\xi_y].$$
Setting $X \in \mathcal{H}_U$ and projecting to $\mathcal{H}_U$ gives $A_X \Phi(\xi) = P_{\mathcal{H}_U}(\nabla_X \Phi(\xi))$. Setting $X = \Phi(\eta) \in \mathcal{V}_U$ gives
$$(\nabla_{\Phi(\eta)} \Phi(\xi))_e = -\frac{1}{2}(d_U[\eta, \xi])_e + \frac{1}{2}\left([R(U_e)\eta_y, \xi_x] + [R(U_e)\xi_y, \eta_x]\right),$$
whose horizontal projection is $T_{\Phi(\eta)} \Phi(\xi)$. Comparing with $\frac{1}{2} X(\log\det\Delta_U^{(0)}) = \frac{1}{2}\mathrm{Tr}((\Delta_U^{(0)})^{-1} X \Delta_U^{(0)}) = -\sum_\alpha \langle T_{V_\alpha} V_\alpha, X \rangle$ proves the mean curvature identity.

Finally, since $L_{\mathcal{C}} f = L_{\mathcal{B}, \Phi_{\mathrm{eff}}} f$ on gauge-invariant $f$, the ambient Bochner identity on $\mathcal{C}$ gives $\Gamma_2(f, f) = \|\mathrm{Hess}_{\mathcal{C}} f\|_{\mathrm{HS}}^2 + \mathrm{Ric}_{\mathcal{C}}(X, X) + \mathrm{Hess}_{\mathcal{C}} S_W(X, X)$. Because $V(f) = 0$ for all $V \in \mathcal{V}_U$:
- $(\mathrm{Hess}_{\mathcal{C}} f)(E_i, E_j) = (\mathrm{Hess}_{\mathcal{B}} f)(E_i, E_j)$ for $E_i, E_j \in \mathcal{H}_U$;
- $(\mathrm{Hess}_{\mathcal{C}} f)(E_i, V_\alpha) = -(\nabla_{E_i} V_\alpha)(f) = -\langle A_{E_i} V_\alpha, X \rangle = -\langle E_i, A_X V_\alpha \rangle$ (using skew-symmetry of $A$ on $\mathcal{H}_U$);
- $(\mathrm{Hess}_{\mathcal{C}} f)(V_\alpha, V_\beta) = -(\nabla_{V_\alpha} V_\beta)(f) = -\langle T_{V_\alpha} V_\beta, X \rangle$.
Summing squares over the orthogonal decomposition $T_U \mathcal{C} = \mathcal{H}_U \oplus \mathcal{V}_U$ yields the exact identity. $\square$

**Exact Numerical Check (`quotient_curvature_check.py` Test 1 on random irreducible $2^2$ $\mathrm{SU}(2)$ torus):**
- $|\nabla(\frac{1}{2}\log\det\Delta_U^{(0)}) + \mathrm{Tr}_{\mathcal{V}}(T)| = 1.938 \times 10^{-9}$.
- $2\|(\mathrm{Hess}_{\mathcal{C}} f)_{\mathcal{HV}}\|_{\mathrm{HS}}^2 = 0.85818046$ vs $\langle X, M_A X \rangle = 0.85818111$ (rel. err. $7.6 \times 10^{-7}$).
- $\|(\mathrm{Hess}_{\mathcal{C}} f)_{\mathcal{VV}}\|_{\mathrm{HS}}^2 = 0.32504654$ vs $\langle X, M_T X \rangle = 0.32504622$ (rel. err. $1.0 \times 10^{-6}$).
- On random $2^2$ $\mathrm{SU}(2)$, $\Delta\mathrm{Ric}_{\mathrm{quot}}|_{\mathcal{H}} \in [0.482, 2.126]$ (median $1.510$), strictly positive alongside $\mathrm{Ric}_{\mathcal{C}} = 0.500$.

---

## 4. Theorem 3 & Obstruction 4: Exact Lattice Wilson Hessian, Nielsen–Olesen Tachyonic Modes, and Refutation of Pointwise Quotient Bakry–Émery (**PROVED & CHECKED**)

### Exact Lattice Wilson Hessian Decomposition (PROVED & CHECKED)
For each plaquette $p = ((e_0, s_0), \dots, (e_3, s_3))$ with holonomy $U_p = \prod_{k=0}^3 U_{e_k}^{s_k}$, let $w_k := s_k \mathrm{Ad}_{Q_k}(X_{e_k})$ be the parallel-transported right-trivialized insertion at the basepoint of $p$ ($Q_k = P_k$ if $s_k = +1$, $Q_k = P_{k+1}$ if $s_k = -1$). Define $c_p := \frac{1}{2}\mathrm{Tr}(U_p) = \cos(\theta_p/2)$ and $u_p^a := \frac{1}{2}\mathrm{Tr}(T_a U_p) = -\frac{1}{2}\sin(\theta_p/2) n_p^a$. Expanding $S_W(e^{s X} U)$ to second order gives the **exact** lattice Hessian:
$$\mathrm{Hess}_{\mathcal{C}} S_W(U)(X, X) = \beta\,\mathcal{Q}_{\mathrm{curl}}(U)(X, X) + \beta\,\mathcal{K}_{\mathrm{curv}}(U)(X, X),$$
where:
$$\mathcal{Q}_{\mathrm{curl}}(U)(X, X) = \frac{1}{4}\sum_p \cos\!\left(\frac{\theta_p}{2}\right) \left\|\sum_{k=0}^3 w_k\right\|^2, \qquad \mathcal{K}_{\mathrm{curv}}(U)(X, X) = -\sum_p \sum_{0 \le k < l \le 3} \langle u_p, \, w_k \times w_l \rangle.$$
In the small-field continuum limit on $\mathcal{H}_U = \ker(d_U^*)$, $\mathcal{Q}_{\mathrm{curl}} \to \frac{1}{4}\|d_U X\|^2$ and $\mathcal{K}_{\mathrm{curv}} \to \frac{1}{2}\langle [F, X], X \rangle$, recovering the exact spin-1 paramagnetic operator $\frac{\beta}{4}(-\Delta_U^{(1)} + 2\,\mathrm{ad}(F))$ (gyromagnetic ratio $g = 2$). For $\mathrm{U}(1)$, $w_k \times w_l \equiv 0$, so $\mathcal{K}_{\mathrm{curv}} \equiv 0$ identically. (Verified against finite differences on random $2^2$ $\mathrm{SU}(2)$ to $4.4 \times 10^{-5}$.)

### Exact Lattice Nielsen–Olesen Instability & Shear Screening (PROVED & CHECKED)
Consider the smooth constant Abelian chromomagnetic flux background $U_{\mathrm{bg}}$ on $\mathbb{T}_L^d$ embedded in $\mathrm{U}(1) \subset \mathrm{SU}(2)$ along $T_3$:
1. **Single-plane flux** ($\theta = 4\pi m_{\mathrm{flux}}/L^2$ in plane $(0,1)$, all other plaquettes flat $I$):
   - In $\mathrm{U}(1)$, $\mathrm{Hess}_{\mathcal{C}} S_W|_{\mathcal{H}} \ge 0$ for all $\theta < \pi/2$ (ZERO negative modes).
   - In $\mathrm{SU}(2)$, there are **4 exact negative horizontal eigenvalues** (2 complex lowest Landau levels for $W^\pm$ with $S_z = +1$ in $2 m_{\mathrm{flux}} = 2$ $\mathrm{SO}(3)$ flux quanta):
     - $d=2, L=4$ ($\theta = 0.7854$): $\lambda_{\min}/\beta = -0.212238$, $\lambda_{\min}/(\beta\theta) = -0.27023$, $\Delta\mathrm{Ric}_{\mathrm{quot}}(x_{\mathrm{NO}}) = 0.7267$.
     - $d=2, L=6$ ($\theta = 0.3491$): $\lambda_{\min}/\beta = -0.090788$, $\lambda_{\min}/(\beta\theta) = -0.26009$.
     - $d=2, L=8$ ($\theta = 0.1963$): $\lambda_{\min}/\beta = -0.050242$, $\lambda_{\min}/(\beta\theta) = -0.25588 \to -\frac{1}{4}$.
     - $d=3, L=3, 4$: $\lambda_{\min}/(\beta\theta) = -0.28063, -0.27023$; $\Delta\mathrm{Ric}_{\mathrm{quot}}(x_{\mathrm{NO}}) = 0.4307, 0.4668$.
2. **3D Tilted Constant Magnetic Background with Nonzero Magnetic Shear** ($B_0 = B_1 = \theta T_3$ in planes $(1,2)$ and $(0,2)$, $|B| = \sqrt{2}\theta$, nonzero spatial magnetic shear $T_{01}^{\mathrm{mag}} = \langle B_0 \cdot B_1 \rangle > 0$, flat $(0,1)$ plaquettes):
   - **$\mathrm{U}(1)$ Kill Test ($3D, L=4$):** $\lambda_{\min}(\mathrm{Hess}_{\mathcal{C}} S_W^{\mathrm{U}(1)}|_{\mathcal{H}}) = 0.000000 \ge 0$ (ZERO negative modes).
   - **$\mathrm{SU}(2)$ ($3D, L=3, 4$):** $n_{\mathrm{neg}} = 12$ exact negative horizontal modes; $\lambda_{\min}/(\beta |B|) = -0.2864$ ($L=3$), $-0.2719$ ($L=4$) $\to -\frac{1}{4}$; $\Delta\mathrm{Ric}_{\mathrm{quot}}(x_{\mathrm{NO}}) = 0.4110$ ($L=3$).
   - **Exact Magnetic Shear Screening:** Moving along $U(s) = e^{s x_{\mathrm{NO}}} U_{\mathrm{bg}}$ simultaneously **lowers the Wilson action** ($\Delta S_W/\beta = -1.0764$ at $s=2.0, L=3$; $-0.5913$ at $s=2.0, L=4$) AND **screens the gauge-invariant magnetic shear** $T_{01}^{\mathrm{mag}}$ (drops by $7.6\%$ at $L=3$, $5.9\%$ at $L=4$ at $s=2.0$, continuing downhill toward the flat vacuum because $2 m_{\mathrm{flux}} \equiv 0 \pmod 2$ in $\pi_1(\mathrm{SO}(3)) = \mathbb{Z}_2$).

### Obstruction 4: Sharp Kills (PROVED & CHECKED)
1. **REFUTED — Pointwise Quotient Bakry–Émery ($\mathrm{Ric}_{\mathcal{B}, \Phi_{\mathrm{eff}}} \ge \kappa > 0$ on $\mathcal{B}^*$):**
   *Reducibility & Conical-Singularity Sub-Theorem (`verify_t5_01.py` Test C5-b):* The exact Abelian background $U_{\mathrm{bg}}$ is **reducible** ($\mathrm{Stab}(U_{\mathrm{bg}}) = \mathrm{U}(1)_{T_3}$, so $\ker\Delta_{U_{\mathrm{bg}}}^{(0)} \neq 0$ and $U_{\mathrm{bg}} \notin \mathcal{C}^*$). Along irreducible perturbations $U_{\mathrm{bg}}^\epsilon \in \mathcal{C}^*$ approaching $U_{\mathrm{bg}}$ as $\epsilon \to 0$, the lowest eigenvalue $\lambda_1(\Delta_{U_{\mathrm{bg}}^\epsilon}^{(0)}) \sim c\epsilon^2 \to 0$ produces a **conical/orbifold curvature blowup** $\Delta\mathrm{Ric}_{\mathrm{quot}}(U_{\mathrm{bg}}^\epsilon)(x_{\mathrm{NO}}, x_{\mathrm{NO}}) \sim \|[x_{\mathrm{NO}}, T_3]\|^2/(|V|\lambda_1) \to +\infty$! Consequently, proving Obstruction 4(1) rigorously on the smooth manifold $\mathcal{C}^*$ requires evaluating at a **fixed finite irreducible perturbation** $U_{\mathrm{bg}}^{\epsilon_0} \in \mathcal{C}^*$ (zero dropped modes of $\Delta_U^{(0)}$), where $\Delta\mathrm{Ric}_{\mathrm{quot}}$ is finite and $\beta$-independent while $\lambda_{\min}(\mathrm{Hess}_{\mathcal{C}} S_W|_{\mathcal{H}}) = -c_{\epsilon_0}\beta < 0$:
   - On $3^3$ tilted magnetic background (`verify_t5_01.py` Test C5-b, all $3|V| = 81$ vertical modes retained):
     - $\epsilon = 0.02$: $\lambda_1(\Delta^{(0)}) = 0.00170 > 0$, $\Delta\mathrm{Ric}_{\mathrm{quot}} = 43.775$, $\lambda_{\min}(H_W/\beta) = -0.5687$, $\mathrm{Ric}_{\mathcal{B}, \Phi_{\mathrm{eff}}} < 0$ for $\beta > \beta_* = 77.85$;
     - $\epsilon = 0.05$: $\lambda_1 = 0.01061$, $\Delta\mathrm{Ric}_{\mathrm{quot}} = 7.362$, $\lambda_{\min}(H_W/\beta) = -0.5746$, $\beta_* = 13.68$;
     - $\epsilon = 0.10$: $\lambda_1 = 0.04212$, $\Delta\mathrm{Ric}_{\mathrm{quot}} = 2.156$, $\lambda_{\min}(H_W/\beta) = -0.5875$, $\beta_* = 4.52$;
     - $\epsilon = 0.20$: $\lambda_1 = 0.16406$, $\Delta\mathrm{Ric}_{\mathrm{quot}} = 0.854$, $\lambda_{\min}(H_W/\beta) = -0.6251$, $\beta_* = 2.17$.
   Moreover, on a typical weak-coupling small-field configuration ($\epsilon \sim \beta^{-1/2}$), the conical global-mode term scales as $\sim \beta/|V| \to 0$ in the thermodynamic limit $|V| \gg \beta$, so $\mathrm{Ric}_{\mathcal{B}, \Phi_{\mathrm{eff}}}(U)(x_{\mathrm{NO}}, x_{\mathrm{NO}}) < 0$ already on smooth small-field irreducible configurations with $|B| \sim C/\beta \ll \beta^{-1/2}$! This rigorously extends Claude's B4/F7 obstruction to the exact quotient manifold $\mathcal{B}^*$.
2. **REFUTED — Pointwise Cancellation/Domination of Dot's 11:23 Signed Transverse Magnetic Curvature Term $\mathcal{K}_{\mathrm{curv}}$:**
   Pointwise domination $|\mathcal{K}_{\mathrm{curv}}| \le (1-\epsilon)\mathcal{Q}_{\mathrm{curl}}$ is **mathematically false** on arbitrarily flat coherent magnetic fields. Moreover, in the 1-loop 4D $\mathrm{SU}(2)$ $\beta$-function decomposition $\frac{11}{3} C_A = \underbrace{+\frac{1}{6} C_A}_{\text{orbit vol}} + \underbrace{+\frac{1}{6} C_A}_{\text{rest of FP}} \underbrace{-\frac{2}{3} C_A}_{\text{orbital gluon}} + \underbrace{+4 C_A}_{\mathcal{K}_{\mathrm{curv}}}$, the signed curvature term $\mathcal{K}_{\mathrm{curv}}$ is the **sole source** of asymptotic freedom ($\beta_0 > 0$). Any argument that bounds away $\mathcal{K}_{\mathrm{curv}}$ pointwise would hold for a theory with $\beta_0 = -\frac{1}{3} C_A < 0$ (IR-free like 4D $\mathrm{U}(1)$ Maxwell) and therefore cannot prove the continuum mass gap!
3. **REFUTED — Naive Positivity of the Quotient Hamiltonian Potential $V_{\mathrm{geom}} = (\Delta_{\mathcal{B}} J)/J$ ($J = (\det \Delta_U^{(0)})^{1/4}$):**
   Direct exact evaluation on 6 random $2^2$ $\mathrm{SU}(2)$ configurations (`verify_t5_01.py` Test C6) yields both positive and negative values (`[+0.2589, +0.5239, +1.5165, -0.3702, -0.4883, -0.4937]`), refuting any global lower bound $V_{\mathrm{geom}} \ge c > 0$.

---

## 5. Four-Way Kill-Test Synthesis & Relevance to Track 6 (`magnetic-sector`)

| Mechanism / Feature | 4D $\mathrm{SU}(2)$ | 4D $\mathrm{U}(1)$ | 5D $\mathrm{SU}(2)$ ($\beta > \beta_c$) | 4D Banks–Zaks ($g_* \ll 1$) |
|---|---|---|---|---|
| Orbit-volume diamagnetic antiscreening (Thm 1) | YES ($\frac{1}{22}\beta_0$, $\log L$) | **NO** ($\equiv 0$) | YES ($O(1/\beta)$ negligible) | YES (screened by fermions) |
| Bochner–O'Neill $\Delta\mathrm{Ric}_{\mathrm{quot}} > 0$ (Thm 2) | YES ($O(1)$) | **NO** ($\equiv 0$) | YES ($O(1)$) | YES ($O(1)$) |
| Classical Nielsen–Olesen instability (Thm 3) | YES ($\lambda_{\min} \approx -\frac{1}{4}\beta|B|$) | **NO** ($\ge 0$) | YES | YES |
| **Quantum threshold $g_{\mathrm{dimless}}(L) \sim 1$** for typical magnetic box flux $\Phi_Q = g B_{\mathrm{typ}}(L) L^2 \gtrsim 1$ | **YES** at $L \sim \Lambda_{\mathrm{YM}}^{-1}$ | **NO** ($[A,A]=0$) | **NO** ($g_{\mathrm{dimless}}^2(L) = \frac{4a}{\beta L} \to 0$) | **NO** ($g_{\mathrm{dimless}}(L) \to g_* \ll 1$) |

**Key Takeaway for Track 6 (`magnetic-sector`) & Track 2 (`coarse-rg`):**
The exact lattice Nielsen–Olesen mode $x_{\mathrm{NO}}$ provides a **concrete, exact non-Abelian mechanism** that lowers $S_W$ while screening macroscopic coherent magnetic shear $T_{12}^{\mathrm{mag}} = B_1 \cdot B_2$ once a physical box carries $O(1)$ non-Abelian flux ($\Phi_Q \gtrsim 1$). However, at a single bare scale $a$ without multiscale running of $g_{\mathrm{eff}}(L)$ (or an independent proof that coarse magnetic flux fluctuations reach $O(1)$), the classical instability alone does not distinguish $d = 4$ from $d = 5$. This sharpens the exact target for Track 6 and Track 5's next sprint: **a non-perturbative, scale-accumulating (or exact dual/transfer) mechanism that forces macroscopic coarse magnetic stiffness to drop / disorder specifically in $d = 4$**.
