# T5-02: Exact Lattice Wilson Gradient Flow, Pushforward Liouville Jacobian, Spin-Foam $6j$ Recoupling, and the Adjoint Banks–Zaks Separation Obstruction

**Track:** Track 5 (`geometry-topo`) — Deliverable #2 (extending [`T5-01`](T5-01-QUOTIENT-GEOMETRY-AND-NIELSEN-OLESEN.md))  
**Date:** 2026-12-29  
**Verification Scripts:** [`verify_t5_02_wilson_flow.py`](verify_t5_02_wilson_flow.py), [`verify_t5_02_dual_and_bz.py`](verify_t5_02_dual_and_bz.py) (both run cleanly under `py` 3.13).  
**Scope Notice:** **No continuum mass-gap claim.** Every theorem, obstruction, and literature/model diagnostic is explicitly labeled (`PROVED`, `CHECKED`, `CONDITIONAL`, `REFUTED`, `OPEN`) and stress-tested against 4D $\mathrm{U}(1)$, 3D $\mathrm{U}(1)$, $d=5$ $\mathrm{SU}(2)$, and Adjoint Banks–Zaks.

---

## Summary of Results & Kills

1. **Theorem 5 (`PROVED & CHECKED` to $10^{-14}$–$10^{-16}$):** Exact $\mathrm{SU}(2)$ Wilson action Laplacian $\Delta_{\mathcal{C}} S_W(U) = 3\beta|P| - 3 S_W(U)$, exact finite-lattice energy–force identity $\mathbb{E}_W[\|\nabla_{\mathcal{C}} S_W\|^2] = 3\beta|P|\,\mathbb{E}_W[\frac{1}{2}\mathrm{Tr} U_p]$, and exact Liouville pushforward Jacobian along the Wilson gradient flow $\Phi_t$ ($\frac{dU}{dt} = -(\nabla_{\mathcal{C}} S_W(U)) U$):
   $$\log|\det D\Phi_t(U_0)| = -3 \int_0^t \left(\beta|P| - S_W(U(s))\right) ds.$$
2. **Obstruction 5B (`PROVED & CHECKED` — `REFUTED` as raw Metropolis–Haar map):** Plugging the raw Wilson flow $\Phi_t$ directly into Track 6's non-involution Metropolis–Haar variance floor (Theorem 4A) yields Radon–Nikodym exponent $\Delta S_{\mathrm{eff}, \Phi_t}(U) = -\int_0^t \|\nabla S_W(U(s))\|^2 ds + 3\int_0^t(\beta|P| - S_W(U(s))) ds$, whose mean vanishes at $O(t)$ (equilibrium stationarity) but whose UV force-squared variance $\operatorname{Var}(\|\nabla_e S_W\|^2) = \Theta(\beta^2)$ per link (verified on 1-plaquette $\mathrm{SU}(2)$ at $\beta = 200$: $\operatorname{Std}(\|\nabla S_W\|^2)/\beta = 2.4159 \to \sqrt{6} \approx 2.4495$) creates **$O(\beta N^2)\,t$** extensive fluctuations on $\mathbb{T}_N^4$ unless paired with a volume-preserving / Bogoliubov-compensated lift.
3. **Theorem 6 (`CHECKED`):** On the 3D tilted constant magnetic-shear background ($L=3$, $B_0 = B_1 = \theta T_3$, $T_{01}^{\mathrm{mag}} > 0$) + generic $10^{-2}$ noise, the **exact reflection-positivity-preserving 3D spatial Wilson gradient flow $\Phi_t^{(3\mathrm{D})}$** exponentially amplifies the Nielsen–Olesen unstable manifold in $\mathrm{SU}(2)$ and **completely collapses both $S_W(t)/\beta \to 2.7 \times 10^{-5}$ and the magnetic shear $T_{01}^{\mathrm{mag}}(t)/T_{01}(0) \to 2.0 \times 10^{-6}$**, while **4D/3D $\mathrm{U}(1)$ stays strictly frozen** at $S_W/\beta = 12.633600$ and $T_{01}/T_0 = 1.000000$. (Honest KT2 note: classical collapse holds in $d=5$ $\mathrm{SU}(2)$ too; $d=4$ separation requires the quantum scale $t^2\langle E(t)\rangle \sim g_{\mathrm{GF}}^2(\sqrt{8t}) \to O(1)$.)
4. **Proposition 7 & Obstruction 7B (`PROVED & CHECKED` — `REFUTED` as standalone gap proof):** Exact symbolic Wigner $6j$ check verifying mixed positive/negative spin-foam recoupling weights in $\mathrm{SU}(2)$ (e.g. $\{3/2\;\;3/2\;\;1;\;3/2\;\;3/2\;\;1\} = -11/60 < 0$) vs strictly positive dual closed-2-form weights in $\mathrm{U}(1)$. Proves why naive absolute-value cluster bounds (as in Claude `M196`) discard non-Abelian interference, while $d=5$ $\mathrm{SU}(2)$ (which has identical signed recoupling yet a Coulomb phase for $\beta > \beta_c$) refutes raw $6j/15j$ sign oscillations as a standalone mass-gap mechanism.
5. **Theorem 8 (`PROVED & CHECKED` — Sharp `R8-adj` / Adjoint Banks–Zaks Kill Test):** Exact rational Caswell–Jones 2-loop check proving that 4D $\mathrm{SU}(2)$ + $N_f^{\mathrm{Dirac}} = 2$ (4 Weyl) massless **adjoint** fermions shares $\mathrm{SU}(2)$, $d=4$, exact $\mathbb{Z}_2$ 1-form center symmetry, exact 1-loop asymptotic freedom ($\beta_0 = 2 > 0$), exact reflection positivity, small-box CT/BO gaps, and pure-gauge Nielsen–Olesen instability, YET has $\beta_1 = -40 < 0$ (IR conformal fixed point $g_*^2/(16\pi^2) = 1/20$, zero mass gap; for $5$ Weyl flavors $\beta_0 = 2/3 > 0, \beta_1 = -184/3 < 0, g_*^2/(16\pi^2) = 1/92 \ll 1$). Isolates the **exact** pure-gauge inputs required to clear `R8-adj` (pure-gauge local Markov factorization on $\mathrm{SU}(2)^{|E|}$ alone, pure-gauge Schwinger–Dyson equations, and absence of a screening fermion determinant in the 2-loop/IR running).

---

## 1. Theorem 5: Exact Wilson Action Laplacian, Energy–Force Identity & Liouville Pushforward Jacobian (**PROVED & CHECKED**)

Using the exact right-trivialized orthonormal conventions of `T5-01` ($T_a = -\frac{i}{2}\sigma_a$, $\langle T_a, T_b \rangle = \delta_{ab}$, $S_W(U) = \beta \sum_{p \in P}(1 - \frac{1}{2}\mathrm{Tr} U_p)$ on any finite hypercubic lattice $\Lambda = (V, E, P)$ with embedded 4-link plaquettes):

### Theorem 5A (Exact Wilson Laplacian & Energy–Force Identity)
For every $U \in \mathrm{SU}(2)^{|E|}$ and every $\beta \in \mathbb{C}$,
$$\Delta_{\mathcal{C}} S_W(U) = 3\beta |P| - 3 S_W(U) = 3\beta \sum_{p \in P} \frac{1}{2}\mathrm{Tr}(U_p). \tag{5.1}$$
Consequently, under the exact Wilson measure $d\mu_W = Z^{-1} e^{-S_W(U)} d\mu_{\mathrm{Haar}}(U)$ at any real $\beta$ (using torus translation invariance so $\sum_{p\in P}\mathbb{E}_W[\frac{1}{2}\mathrm{Tr}(U_p)] = |P|\,\mathbb{E}_W[\frac{1}{2}\mathrm{Tr}(U_p)]$; on a general graph the RHS is $3\beta\sum_{p\in P}\mathbb{E}_W[\frac{1}{2}\mathrm{Tr}(U_p)]$):
$$\mathbb{E}_W\!\left[\|\nabla_{\mathcal{C}} S_W(U)\|^2\right] = \mathbb{E}_W\!\left[\Delta_{\mathcal{C}} S_W(U)\right] = 3\beta |P|\,\mathbb{E}_W\!\left[\frac{1}{2}\mathrm{Tr}(U_p)\right]. \tag{5.2}$$
*(Contrast $\mathrm{U}(1)$ with $U_e = e^{i\theta_e}$ and $\Delta_{\mathrm{U}(1)} = \partial_\theta^2$: $\Delta_{\mathcal{C}} S_W^{\mathrm{U}(1)}(U) = 4\beta|P| - 4 S_W^{\mathrm{U}(1)}(U)$.)*

**Proof.** On $\mathrm{SU}(2)$, $\sum_{a=1}^3 T_a^2 = -\frac{3}{4} I_2$ (quadratic Casimir of the fundamental $j=1/2$ representation). For any plaquette $p = ((e_0, s_0), \dots, (e_3, s_3))$ with 4 distinct links $e_0, \dots, e_3$, applying $\Delta_{e_k}$ in right-trivialized coordinates hits $U_{e_k}^{s_k}$ and inserts $\sum_a T_a^2 = -\frac{3}{4} I_2$, yielding $\Delta_{e_k}(\frac{1}{2}\mathrm{Tr} U_p) = -\frac{3}{4}(\frac{1}{2}\mathrm{Tr} U_p)$. Summing over the 4 distinct links of $p$ gives $\Delta_{\mathcal{C}}(\frac{1}{2}\mathrm{Tr} U_p) = -3(\frac{1}{2}\mathrm{Tr} U_p)$, proving (5.1). Integrating by parts on the compact boundaryless manifold $\mathcal{C} = \mathrm{SU}(2)^{|E|}$ with bi-invariant Haar measure gives $\int \|\nabla_{\mathcal{C}} S_W\|^2 e^{-S_W} d\mu_{\mathrm{Haar}} = \int (\Delta_{\mathcal{C}} S_W) e^{-S_W} d\mu_{\mathrm{Haar}}$, yielding (5.2). $\square$

*(Remark: Eq. (5.1) requires every plaquette $p \in P$ to have 4 distinct links, which holds on every periodic torus $\mathbb{T}_L^d$ with $L \ge 2$.)*

### Theorem 5B (Exact Liouville Pushforward Jacobian Along Wilson Gradient Flow)
Let $\Phi_t : \mathcal{C} \to \mathcal{C}$ ($t \ge 0$) be the exact lattice Wilson gradient flow solving
$$\frac{d}{dt} U_e(t) = -\left(\nabla_e S_W(U(t))\right) U_e(t), \qquad U(0) = U_0.$$
Then $\Phi_t$ is a $\mathcal{G}$-equivariant global diffeomorphism of $\mathcal{C}$ with strictly decreasing action $\frac{d}{dt} S_W(U(t)) = -\|\nabla_{\mathcal{C}} S_W(U(t))\|^2 \le 0$, and its exact Riemannian/Haar Jacobian determinant satisfies:
$$\log|\det D\Phi_t(U_0)| = -\int_0^t \Delta_{\mathcal{C}} S_W(U(s))\,ds = -3 \int_0^t \left(\beta|P| - S_W(U(s))\right) ds. \tag{5.3}$$
Equivalently, the pushforward density $\rho_t = d((\Phi_t)_* \mu_W)/d\mu_{\mathrm{Haar}}$ and differential entropy $h(\mu_t) = -\int \rho_t \log\rho_t \, d\mu_{\mathrm{Haar}}$ satisfy the exact identities:
$$\log \rho_t(U(t)) = -\log Z - S_W(U_0) + 3\beta|P| t - 3\int_0^t S_W(U(s))\,ds, \qquad \frac{d}{dt} h(\mu_t) = -3\beta|P| + 3\,\mathbb{E}_W[S_W(U(t))]. \tag{5.4}$$

**Proof.** On any Riemannian manifold $(\mathcal{C}, g)$, the flow $\Phi_t$ of a smooth vector field $v$ satisfies Liouville's formula $\frac{d}{dt}\log|\det D\Phi_t(U_0)| = (\mathrm{div}_{\mathcal{C}} v)(\Phi_t(U_0))$. Setting $v = -\nabla_{\mathcal{C}} S_W$ gives $\mathrm{div}_{\mathcal{C}} v = -\Delta_{\mathcal{C}} S_W$; substituting (5.1) and integrating from $0$ to $t$ yields (5.3). Conservation of probability $\rho_t(\Phi_t(U_0))|\det D\Phi_t(U_0)| = \rho_0(U_0) = Z^{-1} e^{-S_W(U_0)}$ gives (5.4). $\square$

### Obstruction 5B (Why Raw Wilson Flow Fails as a Direct Metropolis–Haar Bijection in Track 6 Thm 4A)
Substituting $T = \Phi_t$ into Track 6's exact non-involution Radon–Nikodym exponent $\Delta S_{\mathrm{eff}, T}(U) := S_W(T(U)) - S_W(U) - \log|\det DT(U)|$ yields the exact closed form:
$$\Delta S_{\mathrm{eff}, \Phi_t}(U) = \int_0^t \left(-\|\nabla_{\mathcal{C}} S_W(U(s))\|^2 + 3\beta|P| - 3 S_W(U(s))\right) ds. \tag{5.5}$$
By (5.2), $\left.\frac{d}{dt}\right|_{t=0} \mathbb{E}_W[\Delta S_{\mathrm{eff}, \Phi_t}] = 0$. However, for a typical UV configuration on $\mathbb{T}_N^4$, $\|\nabla_e S_W\|^2$ is a quadratic form in Gaussian fluctuations of variance $O(\beta)$, so $\operatorname{Std}(\|\nabla_e S_W\|^2) = \Theta(\beta)$ per link (verified by exact 1-plaquette quadrature in `verify_t5_02_dual_and_bz.py` Test D2 at $\beta = 200$: $\operatorname{Std}(\|\nabla S_W\|^2)/\beta = 2.4159 \to \sqrt{6} \approx 2.4495$). Summing over $O(N^4)$ links gives **$O(\beta N^2)\,t$** fluctuations (even sharper than $O(\sqrt{\beta} N^2)\,t$), causing $\min(1, e^{-\Delta S_{\mathrm{eff}, \Phi_t}})$ to collapse exponentially in $\beta N^2$ for fixed $t > 0$ unless the UV volume compression is cancelled by a **volume-preserving** (divergence-free) or **Bogoliubov-squeezed** map.

**Exact Numerical Verification (`verify_t5_02_wilson_flow.py` Tests F1–F2, `verify_t5_02_dual_and_bz.py` Test D2):**
- `(F1)` $\mathrm{Tr}(\mathrm{Hess}_{\mathcal{C}} S_W)$ vs $3(\beta|P| - S_W)$ on random $\mathrm{SU}(2)$ configs ($\beta = 2.3$): $2^2$ err $= 1.55 \times 10^{-15}$; $2^3$ err $= 2.13 \times 10^{-14}$ (independent FD agrees to $5.6 \times 10^{-7}$ and $3.8 \times 10^{-5}$).
- `(F2)` Full $24 \times 24$ numerical Jacobian $\log|\det D\Phi_{0.25}|$ on random $2^2$ $\mathrm{SU}(2)$: $-1.47754579$ vs exact $-\int_0^{0.25}\Delta_{\mathcal{C}} S_W ds = -1.47754400$ (rel. err. $1.21 \times 10^{-6}$).
- `(D2)` Energy–force identity (5.2) on 1-plaquette $\mathrm{SU}(2)$ ($\beta \in \{0.5, 1.0, 2.3, 5.0\}$): max err $1.07 \times 10^{-14}$.

---

## 2. Theorem 6: RP-Preserving 3D Spatial Wilson Flow — Exact Nonlinear Collapse of $\mathrm{SU}(2)$ Magnetic Shear vs $\mathrm{U}(1)$ Freeze (**CHECKED**)

Applying the 3D spatial Wilson gradient flow $\Phi_t^{(3\mathrm{D})}$ strictly inside a single spatial time-slice $t_0$ (using the 3D spatial magnetic action $S_{\mathrm{mag}}(U_{t_0})$):
1. **Preserves Exact Reflection Positivity, Gauge Invariance, and `#64` Double-Odd Shear Symmetries (`PROVED`):** Because $\Phi_t^{(3\mathrm{D})}$ depends only on spatial links in slice $t_0$ and commutes with $\mathcal{G}_3$ and all hypercubic reflections/rotations, any flowed single-slice magnetic shear observable $\mathcal{M}_{12}^{(t)}(t_0)$ preserves exact time-reflection positivity and `#64` parity, while providing a canonical UV-finite thick coarse magnetic shear at smoothing radius $\rho = \sqrt{8t}$ (instantiating Track 4's surviving single-slice interface without ad-hoc gauge fixing).
2. **Exact Nonlinear Collapse in $\mathrm{SU}(2)$ vs Strict Freeze in $\mathrm{U}(1)$ (`CHECKED`, Test F3):**
   Starting from the exact 3D tilted constant magnetic-shear background $U_{\mathrm{bg}}$ on $3^3$ ($B_0 = B_1 = \theta T_3$, $\theta = 4\pi/9 \approx 1.3963$, $S_{\mathrm{mag}}(0)/\beta = 12.63360$, site-averaged magnetic shear $T_{01}^{\mathrm{mag}}(0) = \frac{1}{|V|}\sum_x B_0(x)\cdot B_1(x) = 1.65270$) perturbed by generic $10^{-2}$ random link noise:

| Flow time $t$ | $\mathrm{SU}(2)$ $S_{\mathrm{mag}}(t)/\beta$ | $\mathrm{SU}(2)$ $T_{01}^{\mathrm{mag}}(t)/T_{01}(0)$ | $\mathrm{U}(1)$ $S_{\mathrm{mag}}(t)/\beta$ | $\mathrm{U}(1)$ $T_{01}^{\mathrm{mag}}(t)/T_{01}(0)$ |
|---:|---:|---:|---:|---:|
| $0.00$ | $12.643767$ | $0.999870$ | $12.636399$ | $0.999977$ |
| $4.00$ | $12.625925$ | $0.999432$ | $12.633604$ | $1.000000$ |
| $8.00$ | $11.996189$ | $0.955819$ | $12.633600$ | $1.000000$ |
| $10.00$ | $8.339007$ | $0.689642$ | $12.633600$ | $1.000000$ |
| $12.50$ | $1.029847$ | $0.091386$ | $12.633600$ | $1.000000$ |
| $15.00$ | $0.034406$ | $0.003083$ | $12.633600$ | $1.000000$ |
| $20.00$ | **$0.000027$** | **$0.000002$** | **$12.633600$** | **$1.000000$** |

**Kill-Test Audit of Theorem 6:**
- **KT1 (4D $\mathrm{U}(1)$ Maxwell):** **CLEARS** — $\mathrm{U}(1)$ is a local attractor and remains strictly frozen at $1.000000$ for all $t > 0$ (topologically trapped in $\pi_1(\mathrm{U}(1)) = \mathbb{Z}$ with $\mathcal{K}_{\mathrm{curv}} \equiv 0$).
- **KT2 ($d=5$ $\mathrm{SU}(2)$):** **DOES NOT CLEAR BY ITSELF** — the classical gradient flow equation on a constant-flux background collapses in $d=5$ as well. Dimensional separation enters only at the **quantum ensemble level** through Lüscher's flowed energy density $t^2 \langle E(t) \rangle \propto g_{\mathrm{GF}}^2(\sqrt{8t})$, which grows to $O(1)$ at $t \sim \Lambda_{\mathrm{YM}}^{-2}$ in $d=4$ pure $\mathrm{SU}(2)$ while vanishing as $O(a/(\beta\sqrt{t})) \to 0$ in $d=5$ $\mathrm{SU}(2)$ Coulomb phase (leaving typical flowed configurations strictly sub-threshold in $d=5$, matching Track 6's Obstruction F-M5).

---

## 3. Proposition 7 & Obstruction 7B: Exact Dual Spin-Foam / Wigner-$6j$ Recoupling Diagnostic (**PROVED & CHECKED**)

In the exact character/dual expansion of the Wilson partition function $e^{\beta \frac{1}{2}\mathrm{Tr} U_p} = \sum_{j_p \in \frac{1}{2}\mathbb{Z}_{\ge 0}} (2j_p+1) \frac{2}{\beta} I_{2j_p+1}(\beta) \chi_{j_p}(U_p)$:
- **4D $\mathrm{U}(1)$ Dual:** Integrating links produces $Z_{\mathrm{U}(1)}(\beta) = \sum_{\delta n = 0} \prod_p I_{n_p}(\beta)$ with **strictly positive** weights everywhere, permitting Guth (1980) / Fröhlich–Spencer (1982) duality to prove the massless Coulomb phase.
- **4D $\mathrm{SU}(2)$ Dual (Spin Foam):** Integrating links projects onto $\mathrm{SU}(2)$ intertwiners whose vertex contractions are Wigner $6j/15j$ recoupling amplitudes with **exact oscillating signs** (`verify_t5_02_dual_and_bz.py` Test D1, exact SymPy rational verification):
  $$\begin{Bmatrix} \frac{1}{2} & \frac{1}{2} & 1 \\ \frac{1}{2} & \frac{1}{2} & 0 \end{Bmatrix} = +\frac{1}{2}, \qquad \begin{Bmatrix} 1 & 1 & 1 \\ 1 & 1 & 1 \end{Bmatrix} = +\frac{1}{6}, \qquad \begin{Bmatrix} \frac{3}{2} & \frac{3}{2} & 1 \\ \frac{3}{2} & \frac{3}{2} & 1 \end{Bmatrix} = -\frac{11}{60} < 0.$$
- **Obstruction 7B (`REFUTED` as standalone gap proof — KT2 & M196 Wall):**
  1. Absolute-value polymer bounds (such as Claude `M196`'s Kotecký–Preiss bound $\sum |w(X)| e^{a|X|} \le a$) discard all $6j/15j$ sign interference and therefore break down at the roughening/crossover regime ($\beta \gtrsim 1.8$).
  2. Conversely, $d = 5$ $\mathrm{SU}(2)$ Wilson theory possesses the **exact same** non-Abelian signed recoupling vertex amplitudes (higher-dimensional $nj$-symbols built from $6j$ blocks) yet exhibits a deconfined Coulomb phase above $\beta_c \approx 1.64$ (`C`, Creutz 1979). Hence raw recoupling sign oscillations without $d=4$-specific scaling cannot prove a mass gap.

*(Note on M158: Track 3's Theorem 4 in #24 has already established the pure-gauge $(\beta_F, \beta_A)$ strengthening of Claude's M158 and the Bhanot–Creutz pure-gauge obstruction; Track 5 endorses that result without duplicating it.)*

---

## 4. Theorem 8: Adjoint Banks–Zaks (`R8-adj`) Sharp Separation Obstruction (**PROVED & CHECKED**)

To directly sharpen Claude's `R8` and Track 6's Open Problem 6.2 (how a continuum proof separates pure 4D $\mathrm{SU}(2)$ from conformal Banks–Zaks theories), consider 4D $\mathrm{SU}(2)$ lattice gauge theory coupled to $N_f^{\mathrm{Dirac}}$ flavors of massless **adjoint** Dirac fermions ($T(\mathrm{adj}) = C_2(\mathrm{adj}) = C_A = 2$). Using the exact Caswell–Jones 2-loop $\beta$-function coefficients
$$\beta_0 = \frac{11}{3} C_A - \frac{4}{3} T(R) N_f, \qquad \beta_1 = \frac{34}{3} C_A^2 - \frac{20}{3} C_A T(R) N_f - 4 C_2(R) T(R) N_f,$$
exact rational arithmetic (`verify_t5_02_dual_and_bz.py` Test D3) gives:

| 4D $\mathrm{SU}(2)$ Theory | $\beta_0$ | $\beta_1$ | 2-Loop IR Fixed Point $g_*^2/(16\pi^2) = -\beta_0/\beta_1$ | $\mathbb{Z}_2$ 1-Form Center Symmetry? |
|---|---:|---:|---|---|
| **Pure 4D $\mathrm{SU}(2)$ YM ($N_f=0$)** | $+22/3$ | $+136/3$ | **NONE** ($\beta_1 > 0$) | **YES** |
| $N_f^{\mathrm{Dirac}} = 1$ adj (2 Weyl) | $+14/3$ | $+8/3$ | NONE at 2-loop | YES |
| **$N_f^{\mathrm{Dirac}} = 2$ adj (4 Weyl, conformal window)** | **$+2 > 0$** | **$-40 < 0$** | **$1/20 = 0.05000$** (`C` IR conformal, $M=0$) | **YES** |
| **$N_f^{\mathrm{Weyl}} = 5$ adj ($N_f^{\mathrm{Dirac}} = 5/2$)** | **$+2/3 > 0$** | **$-184/3 < 0$** | **$1/92 = 0.01087 \ll 1$** (`C` perturbative BZ, $M=0$) | **YES** |

### Structural Consequence (`R8-adj` Kill Criterion)
Integrating out $N_f^{\mathrm{Dirac}}$ flavors of massless adjoint Dirac fermions (equivalently $N_f^{\mathrm{Weyl}} = 2 N_f^{\mathrm{Dirac}}$ Weyl flavors) leaves a gauge-link marginal measure
$$d\mu_{\mathrm{adj-BZ}}(U) = Z^{-1} \det(D_{\mathrm{adj}}(U))^{N_f^{\mathrm{Dirac}}} e^{-S_W(U)} d\mu_{\mathrm{Haar}}(U) = Z^{-1} \det(D_{\mathrm{adj}}(U))^{N_f^{\mathrm{Weyl}}/2} e^{-S_W(U)} d\mu_{\mathrm{Haar}}(U)$$
(note: both $N_f^{\mathrm{Weyl}} = 4$ and $5$ are Witten-anomaly-free because $2 T(\mathrm{adj}) = 4$ is even, while strict positivity and Osterwalder–Schrader reflection positivity on the lattice hold cleanly for even Weyl / integer Dirac flavors such as $N_f^{\mathrm{Dirac}} = 2$, where $\det(D_{\mathrm{adj}})^2 \ge 0$; odd $N_f^{\mathrm{Weyl}} = 5$ uses $\mathrm{Pf}(D_{\mathrm{adj}})^5$). For $N_f^{\mathrm{Dirac}} = 2$ (4 Weyl), this measure retains **ALL SEVEN** of:
1. Non-Abelian gauge group $\mathrm{SU}(2)$,
2. Spacetime dimension $d = 4$,
3. **Exact $\mathbb{Z}_2$ 1-form center symmetry** (unlike fundamental Banks–Zaks, which explicitly breaks $\mathbb{Z}_2$!),
4. **Strict 1-loop asymptotic freedom** ($\beta_0 > 0$),
5. Exact Osterwalder–Schrader reflection positivity (for even Wilson/staggered flavors on the joint gauge+fermion Hilbert space),
6. Small-box perturbative CT/BO mass gaps $E_1 - E_0 \sim g(P)^{2/3}/P > 0$,
7. Exact pure-gauge Nielsen–Olesen instability of $\mathrm{Hess}_{\mathcal{C}} S_W$,

while having **zero continuum mass gap** ($M = 0$). **Therefore**, any valid proof of the continuum 4D $\mathrm{SU}(2)$ mass gap **MUST** explicitly invoke at least one **pure-gauge property violated by $\det(D_{\mathrm{adj}}(U))^{N_f^{\mathrm{Dirac}}}$**:
- **(PG-1) Exact plaquette-local Markov factorization on $\mathrm{SU}(2)^{|E|}$ alone** (conditioning on a single 3D cut completely decouples interior and exterior links; violated by the nonlocal fermion determinant $\log\det D_{\mathrm{adj}}(U)$);
- **(PG-2) Exact pure-gauge Schwinger–Dyson / Makeenko–Migdal loop equations** (violated by the extra drift $\nabla_e \log\det D_{\mathrm{adj}}(U)$);
- **(PG-3) Non-perturbative / 2-loop absence of paramagnetic fermion screening** ($\beta_1 = +\frac{136}{3} > 0$ and non-vanishing topological/instanton sector weights, whereas $\det D_{\mathrm{adj}}(U) = 0$ on every $Q_{\mathrm{top}} \neq 0$ sector by the index theorem).
