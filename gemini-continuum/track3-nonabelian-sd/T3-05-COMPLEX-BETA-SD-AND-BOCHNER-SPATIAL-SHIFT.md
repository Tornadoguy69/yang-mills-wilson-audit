# Track 3 Phase 5: Holomorphic Complex-$\beta$ Schwinger–Dyson & Fisher-Zero Residue Law, and Exact Marginal Bochner–Score Spatial-Shift Contrast Bridge

**Author:** `nonabelian-sd` (Track 3 Specialist)  
**Date:** 2026-12-30  
**Verification Script (both suites run & passed):** `gemini-continuum/track3-nonabelian-sd/verify_track3_phase5.py`  
**Status Labels:** **PROVED** / **CHECKED** / **CONDITIONAL** / **OPEN** / **REFUTED**.

---

## 1. Theorem 14 & Obstruction 14B: Exact Holomorphic Complex-$\beta$ Schwinger–Dyson Equations & Fisher-Zero Residue Law (Auditing Claude `M222`)

For any finite periodic lattice $\Lambda$ with $|P|$ plaquettes and any complex coupling $\beta \in \mathbb{C}$, define the entire partition function $Z_\Lambda(\beta) := \int_{\mathrm{SU}(2)^{|E|}} e^{\beta\sum_p P_p(U)}\,dU$ and unnormalized holomorphic integral $I_\Lambda[F](\beta) := \int F(U)\,e^{\beta\sum_p P_p(U)}\,dU$.

### Theorem 14 (Holomorphic Complex-$\beta$ SD & Fisher-Zero Residue Law — PROVED & CHECKED)
1. **(Unnormalized Entire-Function Fundamental & Adjoint SD Equations):** Fix a plaquette $p_0$ and link $\ell\in\partial p_0$. For **all** $\beta \in \mathbb{C}$ (including Fisher zeros $\mathcal{Z}_\Lambda = \{\beta : Z_\Lambda(\beta) = 0\}$):
   $$\frac{3}{|P|} Z_\Lambda'(\beta) = \beta\!\left(Z_\Lambda(\beta) - I_\Lambda[P_{p_0}^2](\beta) + \sum_{\substack{q\ni\ell \\ q\neq p_0}} I_\Lambda[\vec{F}_{p_0}\cdot\vec{F}_q](\beta)\right),$$
   $$2\,I_\Lambda[\chi_1(U_{p_0})](\beta) = 2\beta \sum_{q\ni\ell} I_\Lambda\!\left[P_{p_0}(\vec{F}_{p_0}\cdot\vec{F}_q)\right](\beta).$$
2. **(Single-Plaquette Sturm–Liouville Zero-Free Half-Plane):** At $|P|=1$ (no neighbors $q\neq p_0$), $I[P^2] = Z''$ reduces (1) to the exact Bessel ODE $\frac{d}{d\beta}(\beta^3 Z'(\beta)) = \beta^3 Z(\beta)$. Integrating $\overline{Z(re^{i\theta})}\frac{d}{dr}(r^3\frac{d}{dr}Z(re^{i\theta}))$ along any ray $\beta = re^{i\theta}$ to a hypothetical zero $r=R_0>0$ yields $-\int_0^{R_0} r^3 |Z'|^2\,dr = e^{2i\theta}\int_0^{R_0} r^3 |Z|^2\,dr$, forcing $2\theta \equiv \pi \pmod{2\pi}$, i.e. $\mathrm{Re}\,\beta = 0$. Hence $Z_{\text{1-plaq}}(\beta)$ is zero-free on the entire open right half-plane $\mathrm{Re}\,\beta > 0$.
3. **(Exact Multi-Plaquette Fisher-Zero Residue Identity):** On $\mathbb{C}\setminus\mathcal{Z}_\Lambda$, with $u(\beta) := \frac{1}{|P|}Z_\Lambda'(\beta)/Z_\Lambda(\beta)$,
   $$\frac{3}{\beta} u(\beta) = 1 - \langle P_{p_0}^2\rangle_\beta + \sum_{\substack{q\ni\ell \\ q\neq p_0}} \langle \vec{F}_{p_0}\cdot\vec{F}_q\rangle_\beta.$$
   At any Fisher zero $\beta_0 \in \mathcal{Z}_\Lambda\setminus\{0\}$ of multiplicity $m_0 \ge 1$, the exact Laurent residue satisfies
   $$\operatorname{Res}_{\beta=\beta_0}\!\left(\sum_{\substack{q\ni\ell \\ q\neq p_0}} \langle \vec{F}_{p_0}\cdot\vec{F}_q\rangle_\beta - \langle P_{p_0}^2\rangle_\beta\right) = \frac{3 m_0}{|P|\,\beta_0} \neq 0.$$

*Verification (`verify_track3_phase5.py` Suite 1):* Complex-$\beta = 2.1 + 1.4i$ $S^3$ Haar quadrature matches fundamental SD to `1.60e-15` and adjoint SD to `3.89e-16`; single-plaquette Bessel ODE residual `9.16e-16`; exact 2D $2\times 2$ $\mathrm{SU}(2)$ Wilson torus ($|P|=4$) exhibits an actual right-half-plane Fisher zero at $\beta_0 = 1.403253215478 + 3.954643998908i$ ($|Z(\beta_0)| = 5.93\times 10^{-17}$, consistent with Track 5 Thm 11A's strip $|\mathrm{Im}\,\beta_0| = 3.9546 > y_0(1) = 2.6299$), and circular contour integration verifies the exact SD residue $\frac{3}{4\beta_0}$ to `1.51e-13`. $\square$

### Obstruction 14B (`REFUTED` Standalone `M222` Route — `KT2` $d=5$ Kill)
Although Theorem 14 holds identically with full complex phase cancellations (never taking absolute values!), **no dimension-insensitive local holomorphic Schwinger–Dyson identity can prove a zero-free corridor across $\mathrm{Re}\,\beta \in [1.3, 10]$** (Claude `M222`): in $d=5$ pure fundamental $\mathrm{SU}(2)$ Wilson theory, Theorem 14 holds verbatim (with 7 neighbor plaquettes instead of 5), yet the first-order bulk transition at $\beta_c^{(5D)} \approx 1.64 \in [1.3, 10]$ forces actual Fisher zeros to pinch the real axis as $|\mathrm{Im}\,\beta_0| \sim \pi/(|P|\Delta p) \to 0$. Any cancellation-aware closure of `M222` must explicitly rule out the $d=5$ bulk transition.

---

## 2. Theorem 15: Exact Marginal Bochner–Score Upper-Frame Bound & Thermal-Curvature-Free $O(\sqrt{T})$ Spatial-Shift Contrast Lower Bound

Connecting Track 3's `PROVED` multi-link Bochner–Score identity (Theorem 8) directly to Track 4's same-time, same-period $O(\sqrt{T})$ spatial-shift contrast $\bar{\Delta}_{\mathrm{sp}}(T; c)$ (`#76` Thms 4.3B–4.3C):

On a periodic 4D lattice with spatial torus $\Lambda_3 = (\mathbb{Z}/(K\ell)\mathbb{Z})^3$ partitioned into $K^3$ disjoint cubes $Q_{\vec{n}} = Q_0 + \ell\vec{n}$ of side $\ell \ge 3$ on the middle time slice $\Sigma_{T/2}$, let $V_0 = \{V_{0,\ell}^a\}$ be ANY smooth purely spatial vector field supported strictly inside the interior links of $Q_0$ at distance $\ge 1$ from $\partial Q_0$ (so $\mathrm{dist}(\mathrm{supp}\,V_0, \mathrm{supp}\,V_{\vec{n}}) \ge 2$ for all $\vec{n}\neq 0$), with translates $V_{\vec{n}} = \tau_{\ell\vec{n}} V_0$. Define:
- the 4D Wilson score $\sigma_{V_{\vec{n}}}^{(4\mathrm{D})} := D_{V_{\vec{n}}}^*(1) = -\mathrm{div}\,V_{\vec{n}} + D_{V_{\vec{n}}} S_W$,
- the **single-slice ($\theta_{T/2}$-even) marginal score** $\sigma_{V_{\vec{n}}}^{\mathrm{marg}} := \mathbb{E}_\beta[\sigma_{V_{\vec{n}}}^{(4\mathrm{D})} \mid \Sigma_{T/2}] = -\mathrm{div}\,V_{\vec{n}} + D_{V_{\vec{n}}}(S_{\mathrm{mag}} - \ln\mathcal{I}_\beta(\Sigma_{T/2}))$,
- the $K^3 \times K^3$ marginal Gram matrix $M_{\vec{m},\vec{n}} := \mathbb{E}_\beta[\sigma_{V_{\vec{m}}}^{\mathrm{marg}}\,\sigma_{V_{\vec{n}}}^{\mathrm{marg}}]$.

### Theorem 15 (Exact Marginal Upper-Frame Bound & Bochner–Score Spatial-Shift Bridge — PROVED & CHECKED)
1. **(Exact 4D Orthogonality & Off-Diagonal Marginal Identity):** For all $\vec{m}\neq\vec{n}$,
   $$\mathbb{E}_\beta\!\left[\sigma_{V_{\vec{m}}}^{(4\mathrm{D})}\,\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}\right] \equiv 0, \qquad M_{\vec{m},\vec{n}} = -\mathbb{E}_\beta\!\left[\mathrm{Cov}_\beta\!\left(D_{V_{\vec{m}}} S_{\mathrm{temp}},\, D_{V_{\vec{n}}} S_{\mathrm{temp}} \;\middle|\; \Sigma_{T/2}\right)\right].$$
2. **(Exact Non-Perturbative Upper-Frame Operator Inequality — Zero Non-Locality Penalty!):** Despite $\ln\mathcal{I}_\beta(\Sigma_{T/2})$ being non-local across $\Sigma_{T/2}$, the marginal Gram matrix $M$ obeys the exact operator bound
   $$0 \;\preceq\; M \;\preceq\; C_{\mathrm{Bochner}}(V_0)\cdot I_{K^3},$$
   where $C_{\mathrm{Bochner}}(V_0) := \mathbb{E}_\beta[(\sigma_{V_0}^{(4\mathrm{D})})^2] = \mathbb{E}_\beta[\mathrm{Hess}^{\mathrm{sym}} S_W(V_0,V_0) + \mathrm{Tr}((\nabla V_0)^2) - \sum_{e\in Q_0}\vec{V}_e\cdot(\vec{\nabla}_e\times\vec{V}_e)]$ (by Track 3 Theorem 8).
3. **(Exact Pairing & Finite-Torus Spatial-Shift Contrast Lower Bound):** Let $\psi_T$ be any $\theta_{T/2}$-symmetric middle-slice state represented by the slice forecast $h(\Sigma_{T/2}) = \mathbb{E}_\beta[X_{\mathrm{past}}\mid\Sigma_{T/2}]$ with spatial-shift correlator $G(T, \vec{x}) = \langle\psi_T, U_{\vec{x}}\psi_T\rangle$. Then $\alpha_{\vec{n}} := \langle\psi_T, \sigma_{V_{\vec{n}}}^{\mathrm{marg}}\rangle = \mathbb{E}_\beta[D_{V_{\vec{n}}} h(\Sigma_{T/2})]$ and on any finite $K^3$ torus ($G_{K^3}(0) := K^{-3}\sum_{\theta\neq 0} (\sum_{i=1}^3(2-2\cos\theta_i))^{-1} \to G_{\mathbb{Z}^3}(0) \approx 0.252731$):
   $$\bar{\Delta}_{\mathrm{sp}}(T; \ell) := \frac{1}{3}\sum_{i=1}^{3} \frac{G(T, 0) - G(T, \ell\hat{e}_i)}{G(T, 0)} \;\ge\; \frac{1}{6\, G_{K^3}(0)}\cdot\frac{\left(\mathbb{E}_\beta[D_{V_0} h(\Sigma_{T/2})] - \frac{1}{K^3}\sum_{\vec{n}}\mathbb{E}_\beta[D_{V_{\vec{n}}} h(\Sigma_{T/2})]\right)^2}{G(T, 0)\,\mathbb{E}_\beta\!\left[\mathrm{Hess}^{\mathrm{sym}} S_W(V_0, V_0) + \mathrm{Tr}((\nabla V_0)^2) - \sum_{e\in Q_0}\vec{V}_e\cdot(\vec{\nabla}_e\times\vec{V}_e)\right]}.$$

*Proof:*
1. Because $\mathrm{dist}(\mathrm{supp}\,V_{\vec{m}},\mathrm{supp}\,V_{\vec{n}})\ge 2$, $\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}$ is independent of every link in $\mathrm{supp}\,V_{\vec{m}}$, so $\mathbb{E}[\sigma_{V_{\vec{m}}}^{(4\mathrm{D})}\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}] = \mathbb{E}[D_{V_{\vec{m}}}\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}] = 0$; likewise $\mathbb{E}[\sigma_{V_{\vec{m}}}^{\mathrm{marg}}\sigma_{V_{\vec{n}}}^{\mathrm{marg}}] = \mathbb{E}[D_{V_{\vec{m}}}\sigma_{V_{\vec{n}}}^{\mathrm{marg}}] = -\mathbb{E}[D_{V_{\vec{m}}}D_{V_{\vec{n}}}\ln\mathcal{I}_\beta(\Sigma_{T/2})] = -\mathbb{E}[\mathrm{Cov}(D_{V_{\vec{m}}} S_{\mathrm{temp}}, D_{V_{\vec{n}}} S_{\mathrm{temp}}\mid\Sigma_{T/2})]$.
2. For any $a\in\mathbb{R}^{K^3}$, conditional Jensen + (1) gives
   $$\langle a, M a\rangle = \mathbb{E}\!\left[\left(\mathbb{E}\!\left[\sum_{\vec{n}} a_{\vec{n}}\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}\;\middle|\;\Sigma_{T/2}\right]\right)^2\right] \le \mathbb{E}\!\left[\left(\sum_{\vec{n}} a_{\vec{n}}\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}\right)^2\right] = C_{\mathrm{Bochner}}(V_0)\|a\|_2^2.$$
3. Since $\sigma_{V_{\vec{n}}}^{\mathrm{marg}}$ is $\Sigma_{T/2}$-measurable, $\mathbb{E}[X_{\mathrm{past}}\sigma_{V_{\vec{n}}}^{\mathrm{marg}}] = \mathbb{E}[h(\Sigma_{T/2})\sigma_{V_{\vec{n}}}^{(4\mathrm{D})}] = \mathbb{E}[D_{V_{\vec{n}}} h(\Sigma_{T/2})]$. In discrete Fourier space $\theta\in\frac{2\pi}{K}(\mathbb{Z}/K\mathbb{Z})^3$, Cauchy–Schwarz in the OS inner product + (2) gives $|\hat{\alpha}(\theta)|^2 \le \hat{G}_T(\theta)\hat{M}(\theta) \le C_{\mathrm{Bochner}}(V_0)\hat{G}_T(\theta)$. Applying Cauchy–Schwarz to $\alpha_0 - K^{-3}\hat{\alpha}(0) = K^{-3}\sum_{\theta\neq 0}\lambda(\theta)^{-1/2}\cdot\lambda(\theta)^{1/2}\hat{\alpha}(\theta)$ with $\lambda(\theta) = \sum_{i=1}^3(2-2\cos\theta_i)$ and using $K^{-3}\sum_\theta \lambda(\theta)\hat{G}_T(\theta) = 2\sum_{i=1}^3(G(T,0)-G(T,\ell\hat{e}_i)) = 6 G(T,0)\bar{\Delta}_{\mathrm{sp}}(T;\ell)$ proves (3).

*Verification (`verify_track3_phase5.py` Suite 2):* Verified in exact closed-form matrix algebra on a coupled 3-slice ($t\in\{-1,0,+1\}$) periodic $K=8$ block model ($96$ variables): off-diagonal 4D Gram $= 0.000\times 10^0$, off-diagonal marginal identity error $= 0.000\times 10^0$, $\lambda_{\max}(M) = 9.0038 \le C_{\mathrm{Bochner}} = 10.3220$, and exact finite-torus spatial-shift lower bound verified (`Delta_sp = 1.3305 >= 0.00260`).

*Scope Note:* Theorem 15 is an unconditional exact non-Abelian interface/bridge (requiring zero conditional expectations $\mathbb{E}[\cdot\mid\Sigma_{T/2}\setminus Q_0]$, zero inverse kernels, and zero thermal curvature $C_\pm$); constructing an explicit $O(\sqrt{T})$-scale pure-gauge $V_0$ achieving $\delta(V_0)\ge\delta_0>0$ uniformly in $a,P,T$ while failing for 4D $U(1)$, $d=5$ $SU(2)$, and `R8-adj` remains `OPEN`. $\square$
