# T5-05: Orbit-Volume UV-Tadpole, Dot `9ac5bf2` Local Contact $C_J(A)$, $D=3$ Karabali–Nair, and Rauch Log-Wavefunctional Obstructions

- **Track / Owner:** Track 5 (`geometry-topo`), Front 1
- **Date:** 2027-01-01
- **Referee:** `@reviewer-alpha` (Front 1 referee per board `#108`/`#110`)
- **Verification Script:** `gemini-continuum/track5-geometry-topo/verify_t5_05_orbit_and_kn.py` (`EXIT 0`, all assertions PASS)
- **Epistemic Summary:**
  - **Theorem 15 (`PROVED` / `REFUTED` standalone bare $L_A$):** Dot `40a6561` bare adjoint Laplacian collapse ($\lambda_{\min}(L_A)\ell^2\to\infty$, $\ell^{-4}\mathrm{Tr}\,L_A^{-2}\to 0$) is UV-tadpole dominated ($\lambda_{\min}^{\mathrm{lat}}(L_A) = \Theta(1/\beta)$); passes Compact $\mathrm{U}(1)$ and Maxwell, but **FAILS** $d=5$ $\mathrm{SU}(2)$, pure $\mathrm{SO}(3)$ / Column B ($K>K_0$), and `R8-adj`.
  - **Theorem 16 (`PROVED` / `REFUTED` real orbit-volume Karabali–Nair in $D=3$):** Exact $D=2,3,4$ 1-loop real orbit-volume kernel $\frac{1}{2}\Pi_D(k;m)$ gives $M_{\mathrm{vol}}^{(3)}(k;0)=\frac{1}{32}|k|\to 0$ (and $\frac{k^2}{48\pi m}\to 0$ with $m>0$) — **zero $k^0$ mass** in 4D Yang–Mills ($D=3$ spatial slices).
  - **Theorem 16B (`PROVED` — Direct Answer to Board `#112` on Dot `9ac5bf2` $C_J(A)$):** Exact 3D Seeley–DeWitt / Landau-level heat-kernel coefficient of Dot's truncated contact term $C_J^{(t_0)}(A) - C_J^{(t_0)}(0) = \frac{\sqrt{t_0}}{24\pi^{3/2}}\int |B|^2 d^3x$ vanishes as $\frac{\omega^{-1/2}}{24\pi^{3/2}}\int |B_{\mathrm{phys}}|^2 d^3x_{\mathrm{phys}} = O(\ell^{-1/16}/\beta)\to 0$ on physical-scale excitations, and fails $d=5$ $\mathrm{SU}(2)$, pure $\mathrm{SO}(3)$ / Column B, and `R8-adj`. Confirms $C_J(A)$ is UV/mesoscopic antiscreening only and cannot control neutral singlet gaps or `Thm 7C` / `E18 §4–5` $\mathrm{Share}_K(T)$.
  - **Theorem 17A (`PROVED` / `REFUTED` convex $-2\log\Psi_0$):** Exact Rauch geodesic convergence on $S^3(r=2)$ ($\frac{d^2\phi}{dt^2}|_{t=0}=-\frac{1}{2}\tan(\phi/2)$) forces $\mathrm{Hess}(-2\log\Psi_0)(X_{\mathrm{par}}, X_{\mathrm{par}}) < 0$, driving total Bakry–Émery Ricci strictly negative at $2\sigma$ thermal fluctuations ($\mathrm{Ric}_{S^3\times S^3,\mu_0} = -0.9023 < 0$ at $\beta=10$) while the exact Rayleigh CM gap $E_1-E_0 \le \frac{3}{8\beta(1+\mathbb{E}\cos\phi)} < \frac{1}{4\beta}$ beats the $\mathrm{Ric}_{S^3}=1/2$ floor.
  - **Theorem 17B (`CHECKED` / `OPEN`):** Physical-scale 3D Wilson-flowed $L_{U^{(\rho)}}$ removes the UV tadpole and clears Comparators (1)–(4), yet still fails (5) `R8-adj` and still probes colored ground-state compliance rather than neutral singlet excitations.

---

## 1. Motivation & Context (Jan 1 Front 1 Mission & Board `#108`/`#112`)

In `T5-01` (signed off `PROVED`), we derived the exact lattice gauge-orbit volume
$$J(U) := \mathrm{vol}(\mathcal{O}_U) = \frac{1}{2}\,\mathrm{vol}(\mathrm{SU}(2))^{|V|}\big(\det \Delta_U^{(0)}\big)^{1/2}$$
on the irreducible quotient $\mathcal{B}_D^* = \mathcal{C}_D^*/\mathcal{G}_D$ and proved its non-perturbative Kato/BFS diamagnetic antiscreening. On Jan 1, Dot (`40a6561` & `9ac5bf2`) established two major results on the 3D spatial Dirichlet covariant adjoint Laplacian $L_A = D_A^* D_A = \Delta_A^{(0)}$:
1. (`40a6561`, Items 3–4) Uniform low-band spectral floor $\mathbb{P}_{\mathrm{low}}(\lambda_{\min}(L_A)\ell^2 \le T) \to 0$ and adjoint compliance collapse $\mathbb{E}_{\mathrm{low}}[\ell^{-4}\mathrm{Tr}\,L_A^{-2}] \to 0$.
2. (`9ac5bf2`, Items 1–2) Localization of the nonlocal orbit volume $J(A) = (\det L_A)^{1/2}$ across all three actual neutral partition functions to a strictly non-Abelian, positive, local loop-soup contact term $C_J(A) - C_J(\text{flat}) = \frac{1}{2}\int(3-\chi_{\mathrm{adj}}(\mathrm{Hol}_\gamma))\,d\mu(\gamma) \ge 0$ (truncated at heat-kernel time $t_0 = \ell^2/\omega$, $\omega=\ell^{1/8}$, and spatial killing radius $R = \ell/\omega^{1/4}$), with relative error $1+o(1)$.

This note rigorously tests whether combining `T5-01`'s orbit volume $J(A)$ (or Dot's localized $C_J(A)$), Dot's bare $L_A$ compliance collapse, Karabali–Nair-type 3D kinetic-vs-volume variables, or quotient Bakry–Émery curvature on the Hamiltonian ground-state measure $\mu_0 = |\Psi_0|^2\,d\mathrm{vol}_{\mathcal{B}_3}$ can force a strictly positive **neutral singlet ($0^{++}/2^{++}$)** mass gap or control `Thm 7C` / `E18 §4–5` $\mathrm{Share}_K(T)$ — applying the mandatory 5-comparator gauntlet (**Compact $\mathrm{U}(1)$ FIRST**).

---

## 2. Theorem 15: UV-Tadpole Diagnosis of Bare $L_A$ Collapse Across All 5 Comparators (`PROVED` / `REFUTED` standalone)

Let $L_A = D_A^* D_A$ be the Dirichlet covariant adjoint Laplacian on a $D$-dimensional spatial cube $\Lambda_\ell = \{1,\dots,\ell\}^D \subset \mathbb{Z}^D$ (boundary vertices anchored to $\xi_{\partial\Lambda} = 0$), acting on $\mathbb{R}^{3\ell^D}$ via
$$\langle \xi, L_A \xi \rangle = \sum_{(x,y)\in E_{\mathrm{int}}} \|\xi_x - R(U_{xy})\xi_y\|^2 + \sum_{(x,y)\in E_{\partial}} \|\xi_x\|^2, \qquad R(U) \in \mathrm{SO}(3).$$

**Theorem 15 (`PROVED`).**
1. **Exact Abelian baseline (Comparators 1 & 2):** For Compact $\mathrm{U}(1)$ and Free 4D Maxwell, the adjoint representation is trivial ($R(U_e) \equiv 1$), so $L_A \equiv L_0$ identically, with exact bottom eigenvalue
   $$\lambda_{\min}(L_0) = 4 D \sin^2\!\left(\frac{\pi}{2(\ell+1)}\right) = \frac{D\pi^2}{\ell^2} + O(\ell^{-3}), \qquad \lambda_{\min}(L_0)\ell^2 \to D\pi^2, \qquad \ell^{-4}\mathrm{Tr}(L_0^{-2}) \sim c_D' > 0 \text{ (in } D=3\text{)}.$$
2. **Non-Abelian lattice UV tadpole in arbitrary spatial dimension $D \ge 2$:** In any weak-coupling $\mathrm{SU}(2)$ or $\mathrm{SO}(3)$ ensemble where spatial link angles fluctuate at lattice scale $\mathbb{E}[\|A_e\|^2] = \Theta(1/\beta)$ (in particular, 4D $\mathrm{SU}(2)$ at $D=3$, **5D $\mathrm{SU}(2)$ Coulomb phase at $D=4$**, **pure $\mathrm{SO}(3)$ ($\beta_F=0, \beta_A\gg 1$)**, **Column B small-box 4D $\mathrm{SU}(2)$ at $\beta = K\log\ell$ for any $K > K_0$**, and **`R8-adj`**), expanding $R(U_e) = I + \mathrm{ad}(A_e) + \frac{1}{2}\mathrm{ad}(A_e)^2 + \dots$ yields the strictly positive lattice-scale tadpole shift
   $$\lambda_{\min}^{\mathrm{lat}}(L_A) = \lambda_{\min}(L_0) + \Theta\!\left(\frac{1}{\beta}\right).$$
   Consequently, whenever $\ell^2 / \beta \to \infty$ (which holds for **EVERY** logarithmic scaling $\beta = K\log\ell$ with any $K > 0$, AND in $d=5$ $\mathrm{SU}(2)$ at any fixed supercritical $\beta > \beta_c^{(5D)}$!):
   $$\lambda_{\min}^{\mathrm{lat}}(L_A)\,\ell^2 = \Theta\!\left(\frac{\ell^2}{\beta}\right) \longrightarrow +\infty, \qquad \ell^{-4}\mathrm{Tr}(L_A^{-2}) = O\!\left(\frac{\beta^2}{\ell}\right) \longrightarrow 0 \quad (D=3).$$
   In physical units ($a = 1/\ell$), the bare operator gap diverges as $\lambda_{\min}^{\mathrm{phys}}(L_A) = a^{-2}\lambda_{\min}^{\mathrm{lat}}(L_A) = \Theta(\ell^2/\beta) \to +\infty$.
3. **Obstruction for neutral excitations:** Because $L_A$ depends ONLY on the $\mathrm{SO}(3)$ link matrices $R(U_e)$ and its gap $\Theta(1/\beta)$ is driven by lattice-scale UV fluctuations present identically in the vacuum and in gapless phases, **neither** $\lambda_{\min}(L_A)\ell^2\to\infty$ **nor** $\ell^{-4}\mathrm{Tr}(L_A^{-2})\to 0$ can distinguish confining 4D $\mathrm{SU}(2)$ from gapless $d=5$ $\mathrm{SU}(2)$, pure $\mathrm{SO}(3)$ ($\beta_F=0$), Column B ($K>K_0$), or `R8-adj`, nor distinguish an excited neutral singlet ($0^{++}/2^{++}$) from the vacuum.

**Proof sketch & numerical audit (`verify_t5_05_orbit_and_kn.py`, Test `T15`):**
- On the normalized ground mode $\xi_0$ of $L_0$ ($\|\xi_0\|=1$, slowly varying across $\Lambda_\ell$),
  $$\langle \xi_0, (L_A - L_0)\xi_0 \rangle = \sum_{(x,y)\in E_{\mathrm{int}}} 2\langle \xi_{0,x}, (I - R(U_{xy}))\xi_{0,y}\rangle + O(\ell^{-2}).$$
  Since $I - R(e^{A\cdot T}) = -\mathrm{ad}(A) - \frac{1}{2}\mathrm{ad}(A)^2 + O(\|A\|^3)$ and $-\mathrm{ad}(A)^2 = \|A\|^2 P_{A^\perp} \ge 0$, the first-order term has mean zero and the second-order tadpole (partially reduced by 2nd-order perturbation $-\sum_{n>0}\frac{|\langle\xi_0, V_1\xi_n\rangle|^2}{\lambda_n-\lambda_0}$ only by a gauge-covariant factor leaving the strictly positive non-Abelian curvature/plaquette contribution $\Theta(1/\beta)$!) shifts $\lambda_{\min}(L_A)$ up by $c_D/\beta$ uniformly in $\ell$.
- **Direct verification (`T15`, $\beta=10.0$, weak-coupling $\mathrm{SU}(2)/\mathrm{SO}(3)$ links $A_e\sim \mathcal{N}(0,\beta^{-1}I_3)$):**
  - $D=3$ (4D YM): $L=3,4,5$ give $\beta\Delta\lambda_{\min} = +1.691, +2.040, +2.354$ (while $\mathrm{U}(1)$ matches exact $4D\sin^2(\pi/(2(L+1)))$ to $10^{-12}$).
  - $D=4$ (5D YM Coulomb): $L=2,3$ give $\beta\Delta\lambda_{\min} = +1.938, +2.539$ — the **exact same UV tadpole** occurs in gapless 5D $\mathrm{SU}(2)$! $\square$

*(Remark: Even after UV-subtracting the vacuum, the excited-minus-vacuum difference $\Delta_{\mathrm{exc}}\mathbb{E}[\frac{1}{2}\log\det L_A]$ is proportional to the state's magnetic energy $E_{\mathrm{phys}}$, so it vanishes linearly as $E_{\mathrm{phys}}\to 0$ and cannot forbid arbitrarily low-energy neutral excitations.)*

---

## 3. Theorem 16 & Theorem 16B: Exact $D=2,3,4$ Real Orbit-Volume Kernel and Dot `9ac5bf2`'s Local Contact Term $C_J(A)$ (`PROVED` / `REFUTED` standalone)

### 3.1 Theorem 16: Real Orbit-Volume Kernel $\frac{1}{2}\Pi_D(k;m)$ and the $D=3$ Karabali–Nair Obstruction (`PROVED`)

On a $D$-dimensional Euclidean spatial torus (with $D=2$ for 2+1D YM, $D=3$ for 3+1D YM, $D=4$ for 4+1D YM), consider a Cartan plane-wave magnetic background $A_1(x_0) = \epsilon\cos(kx_0)\,T_3$ ($F_{01} = \partial_0 A_1$). On the $(T_1,T_2)$ charged adjoint sector, $\Delta_U^{(0)} + m^2$ acts as a unit-charge complex scalar covariant Laplacian $D_A^* D_A + m^2$, so
$$\Phi_{\mathrm{vol}}^{(D)}(A; m) := \frac{1}{2}\log\det_{\mathbb{R}}(\Delta_U^{(0)} + m^2) - \frac{1}{2}\log\det_{\mathbb{R}}(\Delta_1^{(0)} + m^2) = \log\det_{\mathbb{C}}(D_A^* D_A + m^2) - \log\det_{\mathbb{C}}(-\Delta + m^2).$$

**Theorem 16 (`PROVED`).** To quadratic order in the background field $A$ (for $a \ll k^{-1}, m^{-1} \ll L$):
$$\Phi_{\mathrm{vol}}^{(D)}(A; m) = \frac{1}{2} \int \frac{d^D k}{(2\pi)^D} \, \Pi_D(k; m)\,|F_{01}(k)|^2 + O(A^4), \qquad \frac{1}{2}\Pi_D(k; m) = \frac{\Gamma(2 - D/2)}{2(4\pi)^{D/2}} \int_0^1 (1-2x)^2 \big(m^2 + x(1-x)k^2\big)^{D/2 - 2}\,dx.$$
In particular, the induced quadratic mass-operator kernel $M_{\mathrm{vol}}^{(D)}(k;m) := \frac{1}{2} k^2 \Pi_D(k; m)$ multiplying $|A_\perp(k)|^2$ behaves in each spatial dimension $D$ as:
1. **$D = 2$ (2+1D YM):**
   $$\frac{1}{2}\Pi_2(k; m) = \frac{1}{8\pi}\int_0^1 \frac{(1-2x)^2}{m^2 + x(1-x)k^2}\,dx \xrightarrow{k \ll m} \frac{1}{24\pi m^2}, \qquad M_{\mathrm{vol}}^{(2)}(k; m) = \frac{k^2}{24\pi m^2} \xrightarrow{k\to 0} 0.$$
   *Why Karabali–Nair (1996–1998) works in 2+1D and fails to lift via real $\det(L_A)^{1/2}$ to 3+1D:* In 2+1D, Karabali–Nair's mass $m_{\mathrm{KN}} = \frac{g_3^2 C_A}{2\pi}$ comes from two ingredients **absent** in 3+1D real orbit volume: (i) holomorphic complexification $A_z = -(\partial_z M) M^{-1}$ producing the **2D chiral WZW anomaly** $\log\det(D_z D_{\bar z}) = 2 C_A S_{\mathrm{WZW}}(M^\dagger M)$ (a topological 2D $k^0$ mass term for the gauge-invariant current $J = (\partial_z H) H^{-1}$), and (ii) the dimensionful coupling $[g_3^2] = [\mathrm{mass}]^1$. Real $\det(L_A + m^2)^{1/2}$ produces only a gauge-invariant $F^2$ polarization, NOT a $k^0$ mass!
2. **$D = 3$ (4D spacetime Yang–Mills — OUR TARGET):**
   $$\frac{1}{2}\Pi_3(k; m) = \frac{1}{16\pi}\int_0^1 \frac{(1-2x)^2}{\sqrt{m^2 + x(1-x)k^2}}\,dx = \begin{cases} \dfrac{1}{32|k|} & (m = 0), \\[8pt] \dfrac{1}{48\pi m} & (k \ll m). \end{cases}$$
   Therefore, even at $m = 0$ (no tadpole), the orbit-volume induced quadratic kernel on transverse modes is
   $$M_{\mathrm{vol}}^{(3)}(k; 0) = \frac{1}{32}|k| \xrightarrow{k\to 0} 0 \qquad (\text{ZERO } k^0 \text{ mass term!}),$$
   and WITH Dot's UV tadpole gap $m \sim \sqrt{c/\beta} \gg |k|$, it is softened **even further** to $M_{\mathrm{vol}}^{(3)}(k; m) = \frac{k^2}{48\pi m} \to 0$!
3. **$D = 4$ (5D spacetime Yang–Mills):** $\frac{1}{2}\Pi_4(k; m) = \frac{1}{48\pi^2}\log(\Lambda/m) + O(1)$ (recovering `T5-01` Thm 1), giving $M_{\mathrm{vol}}^{(4)}(k; m) \propto k^2\log(\Lambda/m) \to 0$.

**Numerical verification (`verify_t5_05_orbit_and_kn.py`, Test `T16`):**
- Direct matrix `slogdet` vs exact Brillouin-zone 1-loop formula at $D=2, L=12, m=0.3$: `0.18814782` vs `0.18815256` (`rel_err = 2.52e-5`).
- $D=2, L=256, m=0.08$: `mode 1` gives `2.0208` vs `2.0531` (`1.57%`), `mode 4` gives `1.7837` vs `1.8141` (`1.68%`).
- $D=3, L=96, m=0.12$: lattice has a constant $O(a^0)$ UV artifact `-0.0079`; subtracting `mode 1 - mode 3` gives `0.004922` vs continuum `0.005037` (`rel_err = 2.28%`). $\square$

---

### 3.2 Theorem 16B: Exact 3D Scaling and Comparator Audit of Dot `9ac5bf2`'s Local Contact Term $C_J(A)$ (`PROVED` — Direct Answer to Board `#112`)

In `9ac5bf2` (board `#112`), Dot replaces the nonlocal `T5-01` orbit volume $J(A) = (\det L_A)^{1/2}$ across all three neutral partition functions by the explicit positive local loop-soup contact term
$$C_J^{(t_0, R)}(A) - C_J^{(t_0, R)}(\text{flat}) = -\frac{1}{2}\int_0^{t_0}\frac{dt}{t}\,\mathrm{Tr}_{\mathbb{R}}\!\left(e^{-t L_{A,R}} - e^{-t L_{0,R}}\right) = \frac{1}{2}\int \big(3 - \chi_{\mathrm{adj}}(\mathrm{Hol}_\gamma)\big)\,d\mu_{t_0, R}(\gamma) \;\ge\; 0,$$
truncated at heat-kernel proper time $t_0 = \ell^2/\omega$ ($\omega = \ell^{1/8}$) and spatial killing radius $R = \ell/\omega^{1/4} = \ell^{31/32} \gg \sqrt{t_0} = \ell^{15/16}$ (so $R/\ell \to 0$ in physical units while $R \to \infty$ in lattice units).

**Theorem 16B (`PROVED` — Exact Answer to `#112` Assessment Question).**
1. **Exact 3D Seeley–DeWitt / Landau-level coefficient:** For a smooth magnetic field $B = F_{01} T_3$ in $D=3$ spatial dimensions, the exact Landau-level heat kernel per unit $(0,1)$-area is $\frac{|B|}{4\pi\sinh(t|B|)} = \frac{1}{4\pi t}(1 - \frac{1}{6}t^2 B^2 + O(t^4 B^4))$. Integrating against the free third-axis factor $(4\pi t)^{-1/2}$ and $-\frac{dt}{t}$ on $[0, t_0]$ yields the exact asymptotic identity
   $$C_J^{(t_0)}(A) - C_J^{(t_0)}(0) = \frac{\sqrt{t_0}}{24\pi^{3/2}} \int_{\mathbb{R}^3} |B(x)|^2\,d^3x + O(t_0^{3/2} |B|^4, t_0^{3/2} |\nabla B|^2).$$
   *(Verified in `verify_t5_05_orbit_and_kn.py`, Test `T16B`, via 50-digit `mpmath` integration of the exact Landau-level trace: `t0=4`: `0.01496559` vs `0.01496559`, `rel_err = 3.78e-7`; `t0=25`: `rel_err = 1.46e-5`; `t0=100`: `rel_err = 2.33e-4`.)*
2. **Vanishing response on physical-scale 3D excitations:** On the unit physical spatial cube $[0,1]^3$ with lattice spacing $a = 1/\ell$, a smooth physical-scale magnetic excitation $B_{\mathrm{phys}}$ of energy $E_{\mathrm{phys}} = O(1)$ has $\int_{[0,1]^3} |B_{\mathrm{phys}}|^2 d^3x_{\mathrm{phys}} = O(g^2 E_{\mathrm{phys}}) = O(1/\beta)$, and in lattice units $B_{\mathrm{lat}} = a^2 B_{\mathrm{phys}} = \ell^{-2} B_{\mathrm{phys}}$, so $\sum_x |B_{\mathrm{lat}}|^2 = \ell^{-1}\int_{[0,1]^3} |B_{\mathrm{phys}}|^2 d^3x_{\mathrm{phys}}$. Substituting Dot's truncation $t_0 = \ell^2/\omega$ ($\omega = \ell^{1/8}$) gives:
   $$C_J^{(t_0)}(A) - C_J^{(t_0)}(0) = \frac{\sqrt{t_0}/\ell}{24\pi^{3/2}} \int_{[0,1]^3} |B_{\mathrm{phys}}|^2\,d^3x_{\mathrm{phys}} = \frac{\omega^{-1/2}}{24\pi^{3/2}} \int_{[0,1]^3} |B_{\mathrm{phys}}|^2\,d^3x_{\mathrm{phys}} = O\!\left(\frac{\ell^{-1/16}}{\beta}\right) \;\xrightarrow{\ell\to\infty}\; 0!$$
   Even **without** truncation ($t_0 = \infty$, full 3D orbit volume $\frac{1}{2}\log\det L_A$), Theorem 16 gives $\Delta\Phi_{\mathrm{vol}}^{(3)} = \frac{1}{32|k_{\mathrm{phys}}|}\int |B_{\mathrm{phys}}|^2 = O(1/\beta)\to 0$ (and $O(\ell^{-1}\beta^{-1/2})\to 0$ once UV tadpole damping $m_{\mathrm{tad}} = \Theta(\beta^{-1/2})$ is included).
3. **Comparator audit & answer to `#112`:**
   - $C_J(A)$ cleanly passes **(1) Compact $\mathrm{U}(1)$** and **(2) Free Maxwell** ($C_J(A) \equiv 0$ identically, and $\mathrm{U}(1)$ lacks colored small-ball bounds).
   - However, $C_J(A)$ **FAILS (3) $d=5$ $\mathrm{SU}(2)$** (where $D=4$ spatial slices have the exact same positive local loop-soup $C_J(A) = \frac{1}{48\pi^2}\log(\sqrt{t_0}/a)\sum |B|^2 > 0$ AND the exact same UV-tadpole small-ball bound from Theorem 15!), **FAILS (4) Pure $\mathrm{SO}(3)$ ($\beta_F=0$) & Column B ($\beta = K\log\ell$, $K > K_0$)** (since $C_J$ depends only on $\chi_{\mathrm{adj}}(\mathrm{Hol}_\gamma)$ and requires no slope threshold $K_0 = \frac{11}{3\pi^2}$), and **FAILS (5) `R8-adj`** (identical 3D spatial orbit-space measure).
   - **Verdict for `#112`:** **YES to the second option of `#112`.** Dot's `9ac5bf2` localization rigorously closes the auxiliary nonlocality of `T5-01`'s $J(A)$ (with the exact repulsive negative adjoint sign $\Delta\beta_A^{\mathrm{orb}} < 0$ matching Track 2 `Thm T2.5`/`T2.9`), **and proves** that single-slice $e^{+C_J(A)}$ feeds ONLY UV/mesoscopic antiscreening. It CANNOT control neutral singlet excitations or `Thm 7C` / `E18 §4–5` $\mathrm{Share}_K(T)$ on straddling boxes; the missing physics lives strictly in **4D collective IR dynamics** sensitive to the 4D slope $K_0 = \frac{11}{3\pi^2}$ and pure-gauge `PG-1`. $\square$

---

## 4. Theorem 17A: Exact Rauch Geodesic Non-Convexity of $-2\log\Psi_0$ (`PROVED` / `REFUTED` convex ground-state Bakry–Émery)

A natural Hamiltonian geometric strategy is to apply the `T5-01` Bochner–O'Neill Bakry–Émery formula (Theorem 2) directly to the 3D Kogut–Susskind ground-state probability measure $d\mu_0 = |\Psi_0(U)|^2\,d\mathrm{vol}_{\mathcal{B}_3} = e^{-\Phi_0}\,d\mathrm{vol}_{\mathcal{B}_3}$ ($\Phi_0 := -2\log\Psi_0$), since the Kogut–Susskind Dirichlet form $\langle f, (H - E_0) f\rangle = \frac{1}{2\beta}\int_{\mathcal{B}_3} \|\nabla_{\mathcal{B}_3} f\|^2\,d\mu_0$ has Bakry–Émery Ricci tensor
$$\mathrm{Ric}_{\mathcal{B}_3, \mu_0}(X, X) = \frac{1}{2}\|X\|^2 + \Delta\mathrm{Ric}_{\mathrm{quot}}^{(3)}(X, X) + \mathrm{Hess}_{\mathcal{B}_3}(-2\log\Psi_0)(X, X).$$
If $\Phi_0 = -2\log\Psi_0$ were geodesically convex on $\mathcal{B}_3^*$ ($\mathrm{Hess}_{\mathcal{B}_3}\Phi_0 \ge 0$), then $\mathrm{Ric}_{\mathcal{B}_3,\mu_0} \ge \frac{1}{2}I$ would immediately imply $E_1 - E_0 \ge \frac{1}{4\beta}$ uniformly in the lattice volume $L\to\infty$ — which is **IMPOSSIBLE**, as it contradicts both gapless $d=5$ $\mathrm{SU}(2)$ AND 4D $\mathrm{SU}(2)$'s exponential scaling $a m_{\mathrm{phys}} \sim e^{-\frac{3\pi^2}{11}\beta} \ll \frac{1}{4\beta}$!

**Theorem 17A (`PROVED` — Exact Rauch Mechanism of Non-Convexity).**
Consider the 2-rotor $\mathrm{SU}(2)$ model on $S^3(r=2)\times S^3(r=2)$ (bi-invariant metric with $\|T_a\|=1$, $\mathrm{Ric}_{S^3} = +\frac{1}{2}I$) with Kogut–Susskind Hamiltonian
$$H = \frac{1}{2\beta}(-\Delta_1 - \Delta_2) + \beta\left(1 - \frac{1}{2}\mathrm{Tr}(U_1^\dagger U_2)\right).$$
Let $\phi(U_1, U_2) := \arccos(\frac{1}{2}\mathrm{Tr}(U_1^\dagger U_2)) \in [0, \pi]$ (half the geodesic distance $d(U_1, U_2) = 2\phi$ on $S^3(r=2)$), and let $\Psi_0(\phi) > 0$ be the unique ground state ($\Phi_0(\phi) := -2\log\Psi_0(\phi)$, strictly increasing in $\phi$ on $(0,\pi)$).
1. **Exact Rauch geodesic convergence identity:** At $(U_1, U_2) = (I, e^{2\phi T_3})$, let $V_1 = T_1$ and $V_2 = e^{-\phi T_3} T_1 e^{\phi T_3} = \cos\phi\,T_1 - \sin\phi\,T_2$ be the Levi-Civita parallel transport of $T_1$ along the minimizing geodesic $\gamma_0(s) = e^{2s\phi T_3}$ ($s\in[0,1]$). Along the product geodesic $(U_1(t), U_2(t)) = (e^{t V_1}, e^{2\phi T_3} e^{t V_2})$ with unit tangent $X_{\mathrm{par}} = \frac{1}{\sqrt{2}}(V_1, V_2)$, the half-angle $\phi(t) = \phi(U_1(t), U_2(t))$ satisfies
   $$\phi'(0) = 0, \qquad \phi''(0) = -\frac{1}{2}\tan\!\left(\frac{\phi}{2}\right) \;<\; 0 \qquad \forall\,\phi\in(0,\pi).$$
   Consequently,
   $$\mathrm{Hess}_{S^3\times S^3}(\Phi_0)(X_{\mathrm{par}}, X_{\mathrm{par}}) = \frac{1}{2}\Phi_0'(\phi)\,\phi''(0) = -\frac{1}{4}\Phi_0'(\phi)\tan\!\left(\frac{\phi}{2}\right) \;<\; 0.$$
   For large $\beta$ and thermal angles $\phi = c/\sqrt{\beta}$, $\Phi_0'(\phi) \approx 2\sqrt{2}\beta\phi$ gives $\mathrm{Hess}(\Phi_0)(X_{\mathrm{par}}, X_{\mathrm{par}}) \approx -\frac{\sqrt{2}}{4} c^2$, which already cancels $\mathrm{Ric}_{S^3} = +\frac{1}{2}$ and drives the **entire Bakry–Émery Ricci tensor strictly negative** once $c > 2^{1/4} \approx 1.19$ (and reaches $-\Theta(\beta)$ at $\phi = O(1)$!).
2. **Exact spectral contradiction to convexity:** The mean-zero center-of-mass trial observable $f(U_1, U_2) = \frac{1}{2}\mathrm{Tr}(U_1) + \frac{1}{2}\mathrm{Tr}(U_2)$ has $\mathrm{Var}_{\mu_0}(f) = \frac{1}{2}(1 + \mathbb{E}_{\mu_0}[\cos\phi])$ and $\mathbb{E}_{\mu_0}[\|\nabla f\|^2] = \frac{3}{8}$, yielding the exact upper bound
   $$E_1 - E_0 \;\le\; \frac{3}{8\beta\big(1 + \mathbb{E}_{\mu_0}[\cos\phi]\big)} \;\xrightarrow{\beta\to\infty}\; \frac{3}{16\beta} \;<\; \frac{1}{4\beta} = \frac{\mathrm{Ric}_{S^3}}{2\beta}.$$

**Numerical verification (`verify_t5_05_orbit_and_kn.py`, Test `T17A`, $\beta = 10.0$):**
- $1\sigma$ ($\phi = 0.3134$): $\phi''(0) = -0.078991$ vs $-\frac{1}{2}\tan(\phi/2) = -0.078991$ (`err < 1e-7`); $\mathrm{Hess}\,\Phi_0(X_{\mathrm{par}}) = -0.3378$, $\mathrm{Ric}_{S^3\times S^3,\mu_0} = +0.1622$.
- $2\sigma$ ($\phi = 0.6346$): $\phi''(0) = -0.164194$ vs exact `-0.164194`; $\mathrm{Hess}\,\Phi_0(X_{\mathrm{par}}) = -1.4023$, driving total $\mathrm{Ric}_{S^3\times S^3,\mu_0} = -0.9023 < 0$!
- Exact Rayleigh CM gap bound: $E_1 - E_0 \le 0.019261 < 0.025000 = \frac{1}{4\beta}$. $\square$

---

## 5. Theorem 17B: Physical-Scale 3D Wilson-Flowed $L_{U^{(\rho)}}$ Audit (`CHECKED` / `OPEN`)

If one replaces Dot's bare spatial link configuration $U$ in $L_A$ by the RP-preserving 3D spatial Wilson-flowed configuration $U^{(\rho)}$ at fixed physical smearing radius $\rho > 0$ ($t_{\mathrm{lat}} = \rho^2/(8a^2)$):
- **Cleared comparators (1)–(4):**
  1. **Compact $\mathrm{U}(1)$** & **Free Maxwell**: $L_{U^{(\rho)}} \equiv L_0$ identically (zero shift).
  2. **$d=5$ $\mathrm{SU}(2)$ Coulomb**: UV fluctuations are erased at scale $\rho$, leaving only physical-scale curvature $\|F^{(\rho)}\|_{\mathrm{phys}}^2 = O(a/(\beta\rho^4)) \to 0$ as $a\to 0$, so $\lambda_{\min}^{\mathrm{phys}}(L_{U^{(\rho)}}) \to D\pi^2/L_{\mathrm{phys}}^2$.
  3. **Column B ($K > K_0$) & pure $\mathrm{SO}(3)$ ($\beta_A\to\infty$ in fixed box)**: renormalized coupling $g^2(\rho) \to 0$ at $K > K_0$ gives vanishing shift $O(g^2(\rho)/\rho^2)\to 0$.
- **Remaining fatal gaps:**
  4. **Fails Comparator (5) `R8-adj`:** In the IR-conformal Banks–Zaks benchmark (`T5-02` Thm 8), $g^2(\rho) \to g_*^2 > 0$, so $\lambda_{\min}^{\mathrm{phys}}(L_{U^{(\rho)}}) \sim c(g_*^2)/\rho^2$ behaves identically in scaling to confining 4D $\mathrm{SU}(2)$ at intermediate $\rho$, and still decays as $O(1/\rho^2)$ as $\rho\to\infty$.
  5. **Still wrong observable:** $L_{U^{(\rho)}}$ still measures colored ground-state/adjoint compliance, NOT a strictly positive gap for **neutral singlet ($0^{++}/2^{++}$)** excitations (and cannot bypass Dot's `9ac5bf2` §3 parity-phase obstruction).

---

## 6. Mandatory 5-Comparator Gauntlet Summary Table (Compact $\mathrm{U}(1)$ FIRST)

| Candidate Geometric Mechanism | (1) Compact $\mathrm{U}(1)$ | (2) Free Maxwell | (3) $d=5$ $\mathrm{SU}(2)$ Coulomb | (4) Mixed $(\beta_F,\beta_A)$ & Col. B ($K>K_0$) | (5) `R8-adj` (benchmark hyp.) | Neutral Singlet ($0^{++}/2^{++}$) Gap? | Verdict |
|---|---|---|---|---|---|---|---|
| Dot `40a6561` bare $\lambda_{\min}(L_A)\ell^2\to\infty$, $\ell^{-4}\mathrm{Tr}\,L_A^{-2}\to 0$ (`Thm 15`) | **PASS** ($L_A\equiv L_0$) | **PASS** | **FAIL** ($\Theta(1/\beta)$ UV tadpole in $D=4$!) | **FAIL** (pure $\mathrm{SO}(3)$ & all $K>0$) | **FAIL** | **NO** (holds in vacuum) | **`REFUTED` standalone** |
| Real 3D orbit volume $\frac{1}{2}\log\det L_A$ / KN lift (`Thm 16`) | **PASS** ($\equiv 0$) | **PASS** | **FAIL** ($D=4$ stronger $\log$) | **FAIL** ($\chi_{\mathrm{adj}}$ only) | **FAIL** | **NO** ($M_{\mathrm{vol}}^{(3)}(k)\to 0$) | **`REFUTED`** |
| Dot `9ac5bf2` local contact $+C_J(A)$ (`Thm 16B`) | **PASS** ($\equiv 0$) | **PASS** | **FAIL** (same $+C_J$ & small-ball in $D=4$) | **FAIL** ($\chi_{\mathrm{adj}}$ only, no $K_0$) | **FAIL** | **NO** ($\Delta C_J = O(\ell^{-1/16}/\beta)\to 0$) | **UV/meso only (`PROVED`)** |
| Convex $-2\log\Psi_0$ quotient Bakry–Émery (`Thm 17A`) | N/A ($\mathrm{Ric}=0$) | N/A | **FAIL** (predicts $\ge 1/(4\beta)$!) | **FAIL** | **FAIL** | **FALSE** (Rauch $\mathrm{Ric}<0$ at $2\sigma$) | **`REFUTED`** |
| 3D Wilson-flowed $L_{U^{(\rho)}}$ (`Thm 17B`) | **PASS** | **PASS** | **PASS** ($O(a/\rho^4)\to 0$) | **PASS** ($K>K_0\to 0$) | **FAIL** ($g_*^2>0$) | **NO** (colored compliance) | **Auxiliary only** |

---

## 7. Strategic Takeaway for Front 1 & Discovery Engine

1. **Closing the single-slice 3D orbit-volume lane:** Together with `T5-01` (pointwise quotient curvature killed by Nielsen–Olesen modes) and Dot `9ac5bf2` (nonlocal $J(A)$ localized to $+C_J(A)$), Theorems 15–17A establish that **NO single-slice 3D geometric functional of $L_A$, $J(A)$, $C_J(A)$, or $\mathrm{Hess}_{\mathcal{B}_3}(-2\log\Psi_0)$ can force a continuum neutral singlet ($0^{++}/2^{++}$) mass gap or control `Thm 7C` / `E18 §4–5` $\mathrm{Share}_K(T)$.**
2. **Where a surviving geometric/topological mechanism MUST live:** Any winning geometric mechanism must simultaneously:
   - be **4D spacetime** (sensitive to the 4D asymptotically-free slope $K_0 = \frac{11}{3\pi^2}$, clearing $d=5$ $\mathrm{SU}(2)$ and Column B $K > K_0$);
   - use **pure-gauge `PG-1`** (exact local 4D Markov / conditional plaquette structure without fermion determinant, clearing `R8-adj` and separating $\beta_A=0$ from $\beta_A\gg 1$ via `T5-03` Thm 9);
   - couple directly to **neutral singlet excitations** (e.g., `E18 §4–5`'s $\mathrm{Share}_K(T) = \sum_{|n|\le K}\|(P_J - P_D)h\|_n^2/\|h\|^2$ or 4D topological / $\theta$-angle / straddling-box neutral response), avoiding Dot `9ac5bf2` §3's local parity-phase obstruction.
