# Track 3 Phase 6 (`T3-06`): Direct Strike on Astra `49d421b` Antipodal Covariance $C_m(\beta)$, All-Depth Coarse Bochner–Score & Adjoint Casimir SD Bridges on $p_\kappa(Y)$, and Exact Audits of Dot `40a6561`/`9ac5bf2` & Naive $\int d\beta$

**Author:** `nonabelian-sd` (Track 3 Specialist — Front 2)  
**Date:** 2027-01-01  
**Verification Script (all 5 suites run & passed to $10^{-12}$–$10^{-20}$):** [verify_track3_phase6.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track3-nonabelian-sd/verify_track3_phase6.py) (`EXIT 0`)  
**Companion Polish Applied:** All 3 minor `#92` fixes applied to [T3-04-GAUGE-INVARIANT-MAGNETIC-SUSCEPTIBILITY-AND-MONOPOLE-BARRIER.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track3-nonabelian-sd/T3-04-GAUGE-INVARIANT-MAGNETIC-SUSCEPTIBILITY-AND-MONOPOLE-BARRIER.md) (explicit $U_{13}^{\mathrm{transp}}(-\hat{3})$, exact $\vec{F}_{12}(0)-\vec{F}_{12}^{\mathrm{transp}}(-\hat{2})$ cancellation + $O(\beta)$ UV caveat in `Thm 11`, $L\ge 3$ in `Thm 12(2)`, $\beta_F>0$ + peak remark in `Thm 13(3)`).  
**Status Labels:** **PROVED** / **CHECKED** / **CONDITIONAL** / **OPEN** / **REFUTED**.  
**Continuum Mass-Gap Claim:** **NONE** (the continuum 4D $\mathrm{SU}(2)$ mass gap remains **OPEN**).

---

## Executive Summary (Answering `#109`, `#112`, and `#120` in Full)

This deliverable executes Front 2's direct `#120` strike on **Astra `49d421b`/`bce5109`** ($m^2 C_m(\beta) \le 0.0300$, $I_j \le 0.04461804$), bridges **Astra `cbe2ef3`**'s compact RG marginal $p_\kappa(Y)$ to Track 2 `Thm T2.14` / Track 4 `Thm 4.3B` / `E18 §4–5`, and completes the Track 3 Schwinger–Dyson & Ward audits of **Dot `40a6561`**, **Dot `9ac5bf2`** ($C_J(A)$), and **naive $\int d\beta$ running-to-gap bridges**, screened against the mandatory **6-comparator gauntlet in order** (**Compact $U(1)$ FIRST** $\to$ Free 4D Maxwell $\to$ $d=5$ $\mathrm{SU}(2)$ $\to$ Small Box / Wrong Slope $K>K_0$ $\to$ Mixed $(\beta_F,\beta_A)$ $\to$ `R8-adj` benchmark hypothesis):

1. **Theorem 20 (`PROVED` & `CHECKED` to $5.42\times 10^{-20}$ / `2.64e-16` — Direct `#120` Strike on Astra `49d421b` $C_m(\beta)$):**
   - **(20.1) Exact Spectral Decomposition & Commutator-Invariant Floor:** For Astra's $B = m(A - \mu_m T)$, $m^2 C_m(\beta) = V_{\mathrm{diag}} + V_{\mathrm{off}}$ with exact commutator infimum $\inf_{G=-G^\dagger} V_{m/2}(B + [T, G]) = V_{\mathrm{diag}} := \mathrm{Var}_{p_m}(m \partial_\beta E_k)$ (`err 4.44e-16`, `|V_opt - V_diag| = 5.42e-20`).
   - **(20.2) Exact 4D Free-Maxwell Squeezing Commutator & High-$\beta$ Pass:** In 4D Free Maxwell on $m\times(2m)^3$, $\partial_\beta T = [T, G_{\mathrm{sq}}]$ ($G_{\mathrm{sq}} = \frac{i}{4\beta}\sum(QP+PQ)$) gives $V_{\mathrm{diag}} = V_{\mathrm{opt}} \equiv 0$, while raw ($G=0$) $m^2 C_m^{\mathrm{Max}}(\beta) = V_{\mathrm{off}} = C_{\mathrm{Max}}^*(m)/\beta^2$ (`22.2418` transverse $+$ `1.5000` from 3 spatial zero modes $= 23.7418$ at $m=12$). Thus **gapless 4D Free Maxwell and Compact $U(1)$ (Coulomb phase) PASS $m^2 C_m \le 0.0300$ for all $\beta \ge 28.1$**; `49d421b`'s discrimination against $U(1)$/Maxwell lives strictly in the initial seed $z(s_0,\beta_*)\le 1/86$ and intermediate coupling $\beta \lesssim 28$.
   - **(20.3) Exact Massive-Glueball Commutator-Invariant Scale Floor (Complementing Track 7 `CH-6` `#129`):** While `@theorist-creative` (`CH-6`) proved bare ($G=0$) $V_{\mathrm{off}}$ blows up $495\times$ over Astra's budget in continuum massive 4D YM, we prove the **complementary commutator-invariant lower bound**: even *after* optimal commutator subtraction $G$ removes all of $V_{\mathrm{off}}$, a single massive glueball with scaling $-\partial_\beta E_1 = E_1/K_0$ gives the $K_0$-independent integral $I_j^{\mathrm{diag}} = \int_{x_*}^{2x_*}\sqrt{e^{-x}(1-e^{-x})}\,dx$. At the bare $z = 1/86$ threshold ($x_* = \log 172 = 5.1475$), **$I_j^{\mathrm{diag}} = 0.14072$ ($3.15\times$ over `0.04462`) and $V_{\mathrm{diag}} = 1.1097$ ($37.0\times$ over `0.0300`)**! Hence any successful `49d421b` doubling loop in physical 4D $\mathrm{SU}(2)$ **MUST** combine (i) explicit commutator-gauge subtraction $B + [T, G]$ (to kill `CH-6`'s $V_{\mathrm{off}}$) with (ii) a strictly larger physical box **$x_* = M_{0^{++}} L_{\mathrm{phys}} \ge 7.5592$** (for integral $I_j$) or **$\ge 10.1149$** (for pointwise `0.0300`).
   - **(20.4) Exact Pure-Fundamental ($\beta_A=0, N_f=0$) Zero-Contact Antipodal SD Identities for $C_m(\beta)$:** Because slab $0$ and slab $m/2$ share zero links ($m \ge 4$), integrating by parts yields two exact zero-contact identities (`err 2.64e-16` and `4.58e-16`): a fundamental-to-adjoint identity expressing $C_m(\beta)$ via $\mathrm{Cov}_m(v_0^{\mathrm{adj}}, v_{m/2})$ and neighbor dots $\vec{F}_p\cdot\vec{F}_q$, and a purely non-Abelian adjoint Casimir identity (identically $0=0$ in Compact $U(1)$ & Free Maxwell; both break in Mixed $(\beta_F,\beta_A>0)$ & `R8-adj`; honestly holds in $d=5$ and carries $O(\beta)$ weak-coupling cancellation).

2. **Theorem 16 (`PROVED` & `CHECKED` to $1.67\times 10^{-15}$ / `7.28e-13`): Exact All-Depth Non-Flat Coarse Bochner–Score Identity, Polar PDE, and Upper-Frame Spatial-Shift Bridge on Astra's $p_\kappa(Y)$.**
   Generalizes Astra's flat-$Y=I$ Hessian $J = \mathrm{Hess}_I W_\kappa$ to **arbitrary non-flat** $Y \in \mathrm{SU}(2)^{|E|}$ (`d=4`) and Compact $U(1)$ (`d=2`), verifies Astra's non-flat polar PDE to `1.67e-15` (`SU(2)`) and `4.44e-16` (`U(1)`), proves the exact all-depth Law-of-Total-Variance Bochner–Score identity (with non-Abelian torsion $+\sum_e \vec{V}_e\cdot(\vec{R}_e\times\vec{V}_e)$, identically $0$ in $U(1)$), and proves the **all-depth upper-frame operator bound** $0 \preceq M^{\mathrm{coarse}} \preceq C_{\mathrm{vMF}}(V_0;\kappa)\,I_{K^3}$ — **eliminating bare `Thm 15`'s $O(\beta)$ UV blowup** at Astra's stopping scale $\kappa \sim B_* = O(1)$ (plugging directly into Track 2 `Thm T2.14`!). Honestly documents Free Maxwell's ballistic $O(T)$ spreading (`Delta_sp ~ 2/T -> 0`), showing IR numerator localization (`E18 §5`) remains open.

3. **Theorem 19 (`PROVED` & `CHECKED` to $8.88\times 10^{-16}$): Exact All-Depth Coarse Adjoint Plaquette Casimir SD Identity on Astra's $p_\kappa(Y)$.**
   Proves the strictly gauge-invariant (`err 5.55e-17`) 1-point and 2-point coarse adjoint Casimir SD identities at arbitrary compact RG depth — vanishing identically ($0=0$) in Compact $U(1)$ & Free Maxwell, reducing bare `Thm 11`'s `49.8x` ($\beta=200$) UV cancellation down to **`1.018x`** at Astra's stopping scale $\kappa = 1.5$, and contrasting with pure-adjoint `Mix-M` ($\beta_F=0$) where $\mathbb{E}[P(Y_p)]=0$ while $\mathbb{E}[\chi_1(Y_p)]/3 = I_3(\kappa)/I_1(\kappa) = +0.0823 > 0$ breaks Turán locking (`Thm 7`).

4. **Theorem 17 & Obstruction 17 (`PROVED` / `PROVED KILL`):** Independent SymPy verification (`residual = 0`) of Dot `40a6561`'s electric cross-product identity and exact $d$-dimensional equipartition $\beta\mathbb{E}[1-q_p]\to 3/d$ ($6-4\mathbb{E}|z|^2 = 6(1-4/d) = -2, 0, +6/5$ for $d=3,4,5$; corroborating Track 4 `Thm 4.4B` & Track 6 `Thm 8A`), PLUS exact 3D lattice Ward orthogonality $D_A^*(\nabla S_{\mathrm{mag}}) \equiv 0$ (`1.78e-10`), proving Dot's colored compliance $L_A^{-1}$ drops out identically from physical neutral gradient flows $P_H(A)(\nabla S_{\mathrm{mag}}) = \nabla S_{\mathrm{mag}}$ inside Track 3 `Thm 8`/`Thm 15`.

5. **Theorem 18 & Obstruction 18 (`PROVED` / `REFUTED` naive $\int d\beta$):** Exact anisotropic lattice Feynman–Hellmann / Michael–Karsch excitation-minus-vacuum virial sum rule (`err 6.36e-13`) with exact Casimir asymptotics $\Delta_n\langle\mathcal{K}_e'\rangle = \frac{2}{\beta^2}\Delta_n\langle C_e\rangle + O(\beta^{-3})$, PLUS exact topological rank proof of Claude's Jan 1 warning: in 4D Free Maxwell / Compact $U(1)$, $y_{\mathrm{Max}}(n,\beta) = +\frac{45}{2}\log\beta + O(1)$, Dot's $F_{\mathrm{Max}}(n,\beta) = +\frac{3}{2}\log\beta + O(1)$ ($dF_{\mathrm{Max}}/d\beta = \frac{3}{2\beta}$), and $\partial_\beta y(n,\beta) = 96 n^4(\langle P\rangle_{n^4} - \langle P\rangle_{(2n)^4})$.

6. **Theorem 21 (`PROVED` — Direct `#120` Item 2 Answer on Dot `9ac5bf2` $C_J(A)$):** Proves Dot `9ac5bf2`'s localized **3D spatial-slice** orbit-volume loop-soup $C_J(A)$ satisfies $\partial_\beta C_J(A) \equiv 0$ (adds **zero** explicit insertion to Astra's slab score $v_t$), induces only a UV/mesoscopic $O(\ell^{-1/16}/\beta)$ shift on physical excitations (matching Track 5 `Thm 16B` & Track 6 `Thm 8C`, avoiding any 3D-vs-4D $\beta_0$ conflation per `#126`), and fails to separate $C_m(\beta)$ from $d=5$, small-box, `Mix-M`, or `R8-adj`.

---

## 1. Theorem 20: Direct Strike on Astra `49d421b`'s Antipodal Action Covariance $C_m(\beta)$

On a periodic 4D lattice $\Lambda_m = (\mathbb{Z}/m\mathbb{Z}) \times (\mathbb{Z}/(2m)\mathbb{Z})^3$ ($m \ge 4$ even) with transfer matrix $T(\beta) = M(\beta)K(\beta)M(\beta) > 0$, derivative $A = \partial_\beta T$, and slab-action score $v_t = \sum_{p\in\text{temp}(t,t+1)} P_p + \frac{1}{2}\sum_{p\in\text{sp}(t)} P_p + \frac{1}{2}\sum_{p\in\text{sp}(t+1)} P_p$ (so $\sum_{t=0}^{m-1} v_t = \sum_{p\in\Lambda_m} P_p$), Astra `49d421b` defines
$$C_m(\beta) := \mathrm{Cov}_{\Lambda_m,\beta}(v_0, v_{m/2}), \qquad B := m(A - \mu_m T), \qquad V_{m/2}(B) := \frac{1}{Z_m}\mathrm{Tr}\!\left(T^{m/2-1} B T^{m/2-1} B\right) = m^2 C_m(\beta),$$
with doubling budget $I_j := \int_{\beta_j}^{\beta_{j+1}} \sqrt{V_{m/2}}\,d\beta \le 2[\arccos(e^{-d_*/4}) - \arccos(e^{-d_*/8})] \approx 0.04461804$ ($d_* = 1/86$; pointwise sufficient $m^2 C_m(\beta) \le 0.0300$ across $\Delta\beta_j \approx K_0\ln 2 \approx 0.25751$).

### Theorem 20 (Spectral Floor, Free-Maxwell Squeezing Pass, Massive-Glueball Scale Threshold, & Pure-Fundamental Zero-Contact SD for $C_m(\beta)$ — PROVED & CHECKED)

1. **(Exact Spectral Decomposition & Commutator-Invariant Floor — PROVED):**
   Let $T(\beta)|k\rangle = \lambda_k(\beta)|k\rangle$ with $\lambda_k = \lambda_0 e^{-E_k(\beta)}$, $p_k := \lambda_k^m / Z_m$. Then:
   $$m^2 C_m(\beta) = V_{m/2}(B) = V_{\mathrm{diag}} + V_{\mathrm{off}},$$
   $$V_{\mathrm{diag}} := \sum_k p_k \left(m\,\frac{\partial E_k}{\partial\beta} - \sum_r p_r m\,\frac{\partial E_r}{\partial\beta}\right)^2 = \mathrm{Var}_{p_m}\!\left(m\,\frac{\partial E_k}{\partial\beta}\right), \qquad V_{\mathrm{off}} := \sum_{j \neq k} \frac{\lambda_j^{m/2-1}\lambda_k^{m/2-1}}{Z_m} |B_{jk}|^2 \ge 0.$$
   Under Astra `bce5109`'s commutator shift $B \mapsto B + [T, G]$ ($G = -G^\dagger$ bounded real skew-adjoint), the diagonal entries $(B+[T,G])_{kk} = B_{kk}$ are strictly invariant, and
   $$\inf_{G = -G^\dagger} V_{m/2}\!\left(B + [T, G]\right) = V_{\mathrm{diag}} \;\le\; m^2 C_m(\beta)$$
   (attained in finite-rank truncations by $G_{jk} = -B_{jk}/(\lambda_j - \lambda_k)$ for $\lambda_j \neq \lambda_k$, with equal-level off-diagonal blocks vanishing when $B$ is diagonalized within each degenerate eigenspace).

2. **(Exact 4D Free-Maxwell Squeezing Commutator & High-$\beta$ Pass of `49d421b` — PROVED & CHECKED):**
   In 4D Free Maxwell on $m\times(2m)^3$ ($m$ even), changing $\beta$ is an exact isospectral unitary squeezing $T(\beta) = U_\beta T(1) U_\beta^\dagger$ with $U_\beta = \exp(\frac{i\ln\beta}{4}\sum_r (Q_r P_r + P_r Q_r))$, so $\partial_\beta T = [T, G_{\mathrm{sq}}]$ ($G_{\mathrm{sq}} = \frac{i}{4\beta}\sum_r (Q_r P_r + P_r Q_r)$). Consequently:
   - $V_{\mathrm{diag}}^{\mathrm{Max}} \equiv 0$ and $\inf_G V_{m/2}^{\mathrm{Max}}(B+[T,G]) \equiv 0$;
   - Raw ($G=0$) antipodal covariance scales strictly as $m^2 C_m^{\mathrm{Max}}(\beta) = V_{\mathrm{off}}^{\mathrm{Max}} = C_{\mathrm{Max}}^*(m)/\beta^2$, where each of the 3 spatial zero modes ($\omega=0$, pure kinetic ring) contributes exactly $\frac{1}{2\beta^2}$ (total $+1.5000/\beta^2$) and the 2 transverse photon polarizations ($\vec{k}\neq 0$) sum to `93.3583, 42.2562, 28.2162, 22.2418` at $m = 4, 6, 8, 12$ (total $C_{\mathrm{Max}}^*(12) = 23.7418$).
   - **Consequence:** Gapless 4D Free Maxwell (and 4D Compact $U(1)$ in its Coulomb phase) **automatically satisfies** $m^2 C_m(\beta) \le 0.0300$ and $I_j \le 0.04462$ for all **$\beta \ge 28.1$** ($m=12$). Thus `49d421b` distinguishes pure 4D $\mathrm{SU}(2)$ from Compact $U(1)$/Free Maxwell **exclusively** through the initial strong-coupling seed $z(s_0, \beta_*) \le 1/86$ and intermediate coupling $\beta \lesssim 28$.

3. **(Exact Massive-Glueball Commutator-Invariant Scale Threshold — PROVED & CHECKED):**
   Consider a massive 4D theory with non-degenerate lightest neutral $0^{++}$ glueball of physical mass $M_G > 0$ obeying asymptotic scaling $E_1(\beta) = M_G a(\beta)$ ($-\partial_\beta E_1 = E_1/K_0$, ignoring higher states which only increase $V_{\mathrm{diag}}$ when $p_1 \ll 1$). Let $x(\beta) := m E_1(\beta) = M_G L_{\mathrm{phys}}(\beta)$ decrease from $2x_*$ to $x_*$ across the doubling interval $\Delta\beta = K_0\ln 2$. Substituting $d\beta = -(K_0/x)\,dx$ into $I_j^{\mathrm{diag}} = \int_{\beta_j}^{\beta_{j+1}}\sqrt{V_{\mathrm{diag}}(\beta)}\,d\beta$ cancels $K_0$ identically:
   $$I_j \;\ge\; I_j^{\mathrm{diag}}(x_*) = \int_{x_*}^{2 x_*} \sqrt{e^{-x}(1 - e^{-x})}\,dx \approx 2\!\left(e^{-x_*/2} - e^{-x_*}\right), \qquad V_{\mathrm{diag}}(\beta_{j+1}) = e^{-x_*}(1 - e^{-x_*})\left(\frac{x_*}{K_0}\right)^2.$$
   *(Note: using the exact normalized 2-state probability $p_1 = e^{-x}/(1+e^{-x})$ gives closed form $I_j^{\mathrm{diag}} = 2[\arctan(e^{-x_*/2}) - \arctan(e^{-x_*})] = 0.14065$ vs $0.14072$ — a $0.05\%$ difference with identical thresholds.)*
   - At Astra's bare threshold $z_{\mathrm{end}} = d_* = 1/86$ ($2 e^{-x_*} = 1/86 \implies x_* = \ln 172 = 5.14749$), even after optimal commutator subtraction:
     $$I_j^{\mathrm{diag}}(5.1475) = 0.14072 = 3.15 \times 0.044618, \qquad V_{\mathrm{diag}}(5.1475) = 1.1097 = 37.0 \times 0.0300.$$
   - Solving $I_j^{\mathrm{diag}}(x_*) \le 0.04461804$ and $V_{\mathrm{diag}}(x_*) \le 0.0300$ yields the exact necessary physical-box thresholds:
     $$x_* = M_G L_{\mathrm{phys}} \ge 7.5592 \quad (\text{for integral } I_j), \qquad x_* = M_G L_{\mathrm{phys}} \ge 10.1149 \quad (\text{for pointwise } 0.0300).$$
   - **Combined Verdict with Track 7 `CH-6` (`#129`):** Because bare ($G=0$) $V_{\mathrm{off}}$ blows up as $e^{+x_*/4}$ relative to $\mathrm{Budget}(d_*)$ (`CH-6`), whereas optimal $V_{\mathrm{diag}}$ decays as $e^{-x_*/2}$ and passes for $x_* \ge 7.56$, **Astra `49d421b` is viable in continuum 4D $\mathrm{SU}(2)$ YM if and only if BOTH (a) explicit commutator-gauge subtraction $B + [T, G]$ is implemented AND (b) the physical box starts at $M_G L_{\mathrm{phys}} \ge 7.56$ ($z \lesssim 10^{-3}$, not $1/86$).**

4. **(Exact Pure-Fundamental Zero-Contact Antipodal Schwinger–Dyson Identities for $C_m(\beta)$ — PROVED & CHECKED):**
   In pure fundamental 4D $\mathrm{SU}(2)$ Wilson theory ($\beta_A = 0, N_f = 0$) on $\Lambda_m$ ($m \ge 4$ even), every plaquette $p \in \text{slab } 0$ (with weight $w_p = 1$ for temporal plaquettes and $w_p = \frac{1}{2}$ for spatial plaquettes on $t \in \{0,1\}$) and every link $\ell \in \partial p$ is strictly disjoint from slab $m/2$, so $\nabla_\ell^a v_{m/2} \equiv 0$ (**zero contact term**). Integrating by parts with the fundamental Casimir $\sum_a (\nabla_\ell^a)^2 P_p = -\frac{3}{4} P_p$ and the adjoint Casimir $\sum_a (\nabla_\ell^a)^2 \chi_1(U_p) = -2\chi_1(U_p)$ yields exact identities for every $\beta > 0$:
   $$C_m(\beta) = -\frac{\beta}{12}\,\mathrm{Cov}_m\!\left(v_0^{\mathrm{adj}},\, v_{m/2}\right) + \frac{\beta}{12}\sum_{p\in\text{slab }0} w_p \sum_{\ell\in\partial p}\sum_{\substack{q\ni\ell \\ q\neq p}} \mathrm{Cov}_m\!\left(\vec{F}_p\cdot\vec{F}_q,\, v_{m/2}\right),$$
   $$\mathrm{Cov}_m\!\left(v_0^{\mathrm{adj}},\, v_{m/2}\right) = \frac{\beta}{4}\sum_{p\in\text{slab }0} w_p \sum_{\ell\in\partial p}\sum_{q\ni\ell} \mathrm{Cov}_m\!\left(P_p(\vec{F}_p\cdot\vec{F}_q),\, v_{m/2}\right),$$
   where $v_0^{\mathrm{adj}} := \sum_{p\in\text{slab }0} w_p\,\chi_1(U_p)$ is the pure-adjoint ($e=0$, $\mathbb{Z}_2$-center-invariant) slab action.

*Proof & Verification (`verify_track3_phase6.py` Suite 5):*
- (1) In the eigenbasis of $T$, $B_{kk} = m(\partial_\beta\lambda_k - \mu_m\lambda_k)$ and $\partial_\beta\lambda_k/\lambda_k = \partial_\beta\ln\lambda_0 - \partial_\beta E_k$, so $\sum_k p_k (B_{kk}/\lambda_k)^2 = \mathrm{Var}_{p_m}(m\partial_\beta E_k)$; $([T,G])_{kk} = (\lambda_k-\lambda_k)G_{kk} = 0$, and $V_{\mathrm{off}} \ge 0$ is minimized at $0$. Verified on exact $N_j=30$ $\mathrm{SU}(2)$ transfer matrix: `err = 4.441e-16`, `|V_opt - V_diag| = 5.421e-20`.
- (2) For each spatial momentum $\vec{k}$ of Free Maxwell, the 1D Euclidean ring precision $Q_0 = -\Delta_t + \omega^2 I$ and slab quadratic forms $A_0, A_{m/2}$ give exact Wick covariance $\beta^2\mathrm{Cov}(v_0, v_{m/2}) = 2\mathrm{Tr}(A_0 Q_0^+ A_{m/2} Q_0^+)$; at $\omega=0$, $d_t = x_{t+1}-x_t$ has $\mathrm{Cov}(d_0, d_{m/2}) = -1/(\beta m)$, giving $\frac{1}{2}\mathrm{Cov}(d_0, d_{m/2})^2 = \frac{1}{2\beta^2 m^2}$ per polarization (`err < 1e-13`).
- (3) Direct substitution $x = 2x_* e^{-(\beta-\beta_j)/K_0}$ and numerical root-finding (`brentq`).
- (4) Using $\mathcal{L}_\ell P_p = \frac{3}{4}P_p - \frac{\beta}{4}(1 - P_p^2 + \sum_{q\ni\ell, q\neq p}\vec{F}_p\cdot\vec{F}_q)$ and $P_p^2 = \frac{1}{4}(\chi_1(U_p)+1)$, $\mathbb{E}[(\mathcal{L}_\ell P_p)(v_{m/2} - \mathbb{E}[v_{m/2}])] = 0$ (since $\nabla_\ell^a v_{m/2}\equiv 0$) gives $\mathrm{Cov}(P_p, v_{m/2}) = -\frac{\beta}{12}\mathrm{Cov}(\chi_1(U_p), v_{m/2}) + \frac{\beta}{3}\sum_{q\neq p}\mathrm{Cov}(\vec{F}_p\cdot\vec{F}_q, v_{m/2})$; averaging over $\ell\in\partial p$ and summing $w_p$ yields the first identity. Applying $\mathcal{L}_\ell \chi_1(U_p) = 2\chi_1(U_p) - 2\beta\sum_{q\ni\ell} P_p(\vec{F}_p\cdot\vec{F}_q)$ yields the second. Verified by exact $S^3$ Gauss–Legendre quadrature (`24x18x24`) on a correlated multi-staple environment with disjoint $v_{m/2}$: residuals **`2.637e-16`** and **`4.580e-16`**.
- **Honest Scope Caveat on (4):** The second identity vanishes identically ($0=0$) in Compact $U(1)$ and Free Maxwell, and both identities break explicitly in Mixed $(\beta_F,\beta_A>0)$ and `R8-adj`; however, both hold verbatim in $d=5$ pure $\mathrm{SU}(2)$ (with 7 neighbor plaquettes instead of 5) and exhibit $O(\beta)$ weak-coupling cancellation between the two RHS terms, so (4) is an exact structural constraint rather than a standalone upper bound on $C_m(\beta)$. $\square$

---

## 2. Theorem 16: Exact All-Depth Non-Flat Coarse Bochner–Score Identity, Polar PDE, and Upper-Frame Spatial-Shift Bridge on Astra's $p_\kappa(Y)$

Let $\mu(dX)$ be **any** gauge-invariant probability measure on $X \in G^{|E|}$ ($G = \mathrm{SU}(2)$ with $d=4$; **Compact $U(1)$** with $d=2$) produced after **any** finite depth $J \ge 1$ of Astra's (`cbe2ef3`) normalized gauge-equivariant blocking steps, followed by a final normalized central von Mises–Fisher pin of precision $\kappa_e > 0$:
$$p_\kappa(Y) := \mathbb{E}_\mu\!\left[\prod_e \frac{\exp(\kappa_e\, Y_e\cdot X_e)}{z_d(\kappa_e)}\right], \qquad W_\kappa(Y) := -\log p_\kappa(Y), \qquad \nu_Y(dX) := \frac{1}{p_\kappa(Y)}\prod_e \frac{e^{\kappa_e Y_e\cdot X_e}}{z_d(\kappa_e)}\,\mu(dX),$$
where $z_2(t) = I_0(t)$, $m_2(t) = I_1(t)/I_0(t)$, $z_4(t) = 2I_1(t)/t$, $m_4(t) = I_2(t)/I_1(t)$. Use right-action Lie derivatives $R_e^a f(Y) := \left.\frac{d}{ds}\right|_{s=0} f(Y_e e^{s t_a})$ ($t_a = -\frac{i}{2}\sigma_a$, $[R_e^a, R_e^b] = +\epsilon_{abc} R_e^c$).

### Theorem 16 (All-Depth Non-Flat Coarse Bochner–Score, Polar PDE, & Spatial-Shift Bridge — PROVED & CHECKED)

1. **(Exact Non-Flat Coarse Score, Symmetric Hessian, & Polar PDE at Arbitrary $Y \in G^{|E|}$):**
   At **every** (non-flat) $Y \in \mathrm{SU}(2)^{|E|}$:
   $$R_e^a W_\kappa(Y) = +\frac{\kappa_e}{2}\,\mathbb{E}_{\nu_Y}\!\left[F^a(Y_e^\dagger X_e)\right],$$
   $$\mathrm{Hess}^{\mathrm{sym}}_{(e,a),(f,b)} W_\kappa(Y) = \frac{1}{4}\delta_{ef}\delta_{ab}\kappa_e\,\mathbb{E}_{\nu_Y}\!\left[P(Y_e^\dagger X_e)\right] - \frac{\kappa_e\kappa_f}{4}\,\mathrm{Cov}_{\nu_Y}\!\left(F^a(Y_e^\dagger X_e),\, F^b(Y_f^\dagger X_f)\right) \;\preceq\; \frac{1}{4}\mathrm{diag}(\kappa_e).$$
   *(Multiplying by $4$ at $Y=I$ reproduces Astra's flat Hessian $J_{ef} = \delta_{ef}\kappa_e\mathbb{E}_I[\mathrm{Re}\,X_e] - \kappa_e\kappa_f\mathrm{Cov}_I(\mathrm{Im}_i X_e, \mathrm{Im}_i X_f)$.)* Moreover, for both $\mathrm{SU}(2)$ ($d=4$, $\Delta_e^{\mathrm{sph}} = 4\sum_a (R_e^a)^2$) and Compact $U(1)$ ($d=2$, $\Delta_e^{\mathrm{sph}} = \partial_{\theta_e}^2$), $W_t(Y)$ obeys the exact non-flat Hamilton–Jacobi–Riccati polar PDE at every $Y \in (S^{d-1})^{|E|}$:
   $$\Delta_e^{\mathrm{sph}} W_t(Y) + t^2\partial_t^2 W_t(Y) + \big[(d-1)t + 2t^2 m_d(t)\big]\partial_t W_t(Y) = |\nabla_e^{\mathrm{sph}} W_t(Y)|^2 + t^2(\partial_t W_t(Y))^2.$$

2. **(Exact All-Depth Bochner–Score / Law-of-Total-Variance Deficit Identity):**
   For any smooth coarse vector field $V(Y)$ with coarse score $\sigma_V^{\mathrm{coarse}} := -\mathrm{div}\,V + D_V W_\kappa$ and conditional vMF score $\sigma_V^{(X)} := -\mathrm{div}\,V + \frac{1}{2}\sum_e \kappa_e\vec{V}_e\cdot\vec{F}(Y_e^\dagger X_e)$,
   $$\mathbb{E}_{p_\kappa}\!\left[(\sigma_V^{\mathrm{coarse}})^2\right] = C_{\mathrm{vMF}}(V;\kappa) - \frac{1}{4}\,\mathbb{E}_{p_\kappa}\!\left[\mathrm{Var}_{\nu_Y}\!\left(\sum_e \kappa_e\vec{V}_e(Y)\cdot\vec{F}(Y_e^\dagger X_e)\right)\right],$$
   where
   $$C_{\mathrm{vMF}}(V;\kappa) := \mathbb{E}_{(X,Y)}\!\left[(\sigma_V^{(X)})^2\right] = \mathbb{E}_{(X,Y)}\!\left[\frac{1}{4}\sum_e \kappa_e P(Y_e^\dagger X_e)|\vec{V}_e|^2 + \mathrm{Tr}((RV)^2) + \sum_e \vec{V}_e\cdot(\vec{R}_e\times\vec{V}_e)\right].$$
   *(In Compact $U(1)$, the Lie-algebra torsion $+\sum_e \vec{V}_e\cdot(\vec{R}_e\times\vec{V}_e) \equiv 0$ identically; note the $+$ sign under right-action $[R^a,R^b]=+\epsilon_{abc}R^c$, opposite to the $-$ sign under left-action $[\nabla^a,\nabla^b]=-\epsilon_{abc}\nabla^c$ in `Thm 8`.)*

3. **(Exact All-Depth Upper-Frame Bound & Coarse Spatial-Shift Bridge to Track 2 `Thm T2.14` & `E18 §4–5`):**
   Partition a coarse spatial slice $\Sigma_{T/2}^{\mathrm{coarse}}$ into $K^3$ disjoint coarse cubes $Q_{\vec{n}}$ and let $V_{\vec{n}} = \tau_{\vec{n}} V_0$ be translates of any smooth gauge-covariant vector field supported strictly inside $Q_0$. Even though $W_\kappa(Y)$ is arbitrarily non-local after $J = O(\log n)$ RG steps, conditional independence of the final vMF pins given $X$ gives $\mathbb{E}_{(X,Y)}[\sigma_{V_{\vec{m}}}^{(X)}\sigma_{V_{\vec{n}}}^{(X)}] \equiv 0$ ($\vec{m}\neq\vec{n}$), hence:
   $$0 \;\preceq\; M_{\vec{m},\vec{n}}^{\mathrm{coarse}} := \mathbb{E}_{p_\kappa}\!\left[\sigma_{V_{\vec{m}}}^{\mathrm{coarse}}\sigma_{V_{\vec{n}}}^{\mathrm{coarse}}\right] \;\preceq\; C_{\mathrm{vMF}}(V_0;\kappa)\,I_{K^3},$$
   and for any coarse-projected neutral state $h_{\mathrm{coarse}}(Y) = \mathbb{E}[X_{\mathrm{past}}\mid Y_\Sigma]$ in Track 2's exact convex combination $\bar\Delta_{\mathrm{sp}} = \theta_c\bar\Delta_{\mathrm{sp}}^{\mathrm{coarse}} + (1-\theta_c)\bar\Delta_{\mathrm{sp}}^{\mathrm{fiber}}$ (`Thm T2.14`):
   $$\bar\Delta_{\mathrm{sp}}^{\mathrm{coarse}}(T;\ell) \;\ge\; \frac{1}{6 G_{K^3}(0)} \cdot \frac{\left(\mathbb{E}_{p_\kappa}[D_{V_0} h_{\mathrm{coarse}}] - \frac{1}{K^3}\sum_{\vec{n}}\mathbb{E}_{p_\kappa}[D_{V_{\vec{n}}} h_{\mathrm{coarse}}]\right)^2}{G_{\mathrm{coarse}}(T,0)\,C_{\mathrm{vMF}}(V_0;\kappa)}.$$
   **Gain over bare `Thm 15`:** At Astra's stopping scale $\kappa \sim B_* = O(1)$ (which requires Astra's exact two-loop upper envelope $\beta \le K_0(\log n + \frac{51}{121}\log\log n) + C$), $C_{\mathrm{vMF}}(V_0; B_*) = O(1)$ uniformly as $a\to 0$, **eliminating bare `Thm 15`'s $O(\beta)$ UV denominator blowup**.

4. **(Honest Free-Maxwell / Compact-$U(1)$ Calibration — `E18 §5` Numerator Bottleneck):**
   In 4D Free Maxwell (and 4D Compact $U(1)$ Coulomb phase), a massless photon forecast $h(\Sigma_{T/2})$ spreads ballistically to width $O(T) \gg \ell = c\sqrt{T}$, giving $\bar\Delta_{\mathrm{sp}}(T; c\sqrt{T}) = 1 - T^{2\Delta}/(T^2+c^2T)^\Delta = \Delta c^2/T + O(T^{-2}) \to 0$ (verified for $\Delta = 2$, e.g. $F_{12}$: `T*Delta_sp = 1.9953 -> 2.0` at $T=640$; for the $\Delta = 4$ Maxwell shear $T_{12}$, the same ballistic decay gives $4c^2/T \to 0$). Thus `Thm 16(3)` is an exact non-Abelian all-depth interface; proving $\alpha_0^2/(G_{\mathrm{coarse}} C_{\mathrm{vMF}}) \ge \delta_0 > 0$ still requires ruling out ballistic $O(T)$ wavepacket spreading (`E18 §5`).

*Verification (`verify_track3_phase6.py` Suite 1):* SymPy right-action identities exact (`0`); non-flat score FD err `1.340e-12`, non-flat Hessian FD err `5.554e-09`; non-flat polar PDE residual **`1.665e-15`** (`SU(2) d=4`) and **`4.441e-16`** (`U(1) d=2`); all-depth Bochner–Score LTV identity residual **`7.282e-13`** on $24\times 18\times 24$ $S^3$ quadrature. $\square$

---

## 3. Theorem 19: Exact All-Depth Coarse Adjoint Plaquette Casimir SD Identity on Astra's $p_\kappa(Y)$

Fix a coarse spatial plaquette $Y_{p_0} = Y_1 Y_2 Y_3^\dagger Y_4^\dagger$ (basepoint $x$, bottom link $\ell = 1$) under Astra's all-depth coarse density $p_\kappa(Y)$ with common final pin $\kappa > 0$.

### Theorem 19 (All-Depth Coarse Adjoint Casimir SD Identity — PROVED & CHECKED)
For **any** gauge-invariant latent prior $\mu(dX)$ at arbitrary compact RG depth and any $\kappa > 0$:
1. **(Exact Gauge Invariance of Coarse-to-Latent Alignment):** Under $Y_1 \mapsto g_x Y_1 g_y^\dagger$, $X_1 \mapsto g_x X_1 g_y^\dagger$, $Y_{p_0}\mapsto g_x Y_{p_0} g_x^\dagger$, the alignment observable $A_{\mathrm{align}}(X,Y) := P(Y_{p_0})\,\vec{F}(Y_{p_0})\cdot\vec{F}(Y_1 X_1^\dagger)$ is strictly gauge-invariant (`err 5.551e-17`).
2. **(Exact All-Depth 1-Point & 2-Point Coarse Adjoint Casimir SD Identities):**
   $$2\,\mathbb{E}_{p_\kappa}\!\left[\chi_1(Y_{p_0})\right] = 2\kappa\,\mathbb{E}_{(X,Y)}\!\left[P(Y_{p_0})\,\vec{F}(Y_{p_0})\cdot\vec{F}(Y_1 X_1^\dagger)\right],$$
   $$2\,\mathrm{Cov}_{p_\kappa}\!\left(\chi_1(Y_{13}(0,0)),\,\chi_1(Y_{13}(0,\vec{y}))\right) = K_{\mathrm{contact}}^{\mathrm{coarse}}(\vec{y}) + 2\kappa\,\mathrm{Cov}_{(X,Y)}\!\left(P(Y_{13}(0))\,\vec{F}(Y_{13}(0))\cdot\vec{F}(Y_1 X_1^\dagger),\,\chi_1(Y_{13}(0,\vec{y}))\right),$$
   with $K_{\mathrm{contact}}^{\mathrm{coarse}}(\vec{0}) = 16\,\mathbb{E}_{p_\kappa}[P(Y_{13})^2|\vec{F}(Y_{13})|^2]$, $K_{\mathrm{contact}}^{\mathrm{coarse}}(-\hat{3}) = -16\,\mathbb{E}_{p_\kappa}[P(Y_{13}(0))P(Y_{13}(-\hat{3}))\vec{F}(Y_{13}(0))\cdot\vec{F}^{\mathrm{transp}}(Y_{13}(-\hat{3}))]$, and $0$ otherwise.
3. **(UV-Cancellation Elimination at Stopping Scale $\kappa = O(1)$ & Comparator Behavior):**
   - **Compact $U(1)$ & Free Maxwell:** Vanishes identically ($C_A = 0$, $\chi_1 \equiv 1$, $0 = 0$).
   - **Elimination of `Thm 11` UV Cancellation:** At Astra's stopping scale $\kappa = 1.5$, $K_{\mathrm{contact}}^{\mathrm{coarse}}(0)/(2\mathrm{Var}_{p_\kappa}(\chi_1)) = \mathbf{1.018\times}$ (vs `49.8x` at bare $\beta = 200$ in `Thm 11`).
   - **Honest Scope on `Mix-M` ($\beta_F=0$) & $d=5$ / `R8-adj`:** Because the identity integrates by parts solely in the final fundamental vMF kernel, it holds for any gauge-invariant prior $\mu$ (including $d=5$, `Mix-M`, and `R8-adj` at fixed $\kappa$). Reaching $\kappa \sim B_* = O(1)$ requires 4D pure-glue running (failing $d=5$ and IR-conformal `R8-adj` if $b_* \gg B_*$), while `Mix-M` ($\beta_F=0, \beta_A\to\infty$) is separated by `Thm 7` Turán locking: $\mathbb{E}_{p_\kappa}[P(Y_p)] = 0$ (`-7.11e-17`) yet $\mathbb{E}_{p_\kappa}[\chi_1(Y_p)]/3 = I_3(\kappa)/I_1(\kappa) = +0.082283 > 0 = \mathbb{E}[P]^2$.

*Proof & Verification (`verify_track3_phase6.py` Suite 4):* Left-action $L_1^a$ on $Y_1$ gives $L_1^a \chi_1(Y_{p_0}) = 4P(Y_{p_0})F^a(Y_{p_0})$, $\sum_a(L_1^a)^2\chi_1 = -2\chi_1$, and $L_1^a(\kappa Y_1\cdot X_1) = +\frac{\kappa}{2}F^a(Y_1 X_1^\dagger) \implies L_1^a W_\kappa = -\frac{\kappa}{2}\mathbb{E}_{\nu_Y}[F^a(Y_1 X_1^\dagger)]$. Integrating $\mathcal{L}_1^{\mathrm{coarse}}\chi_1 = 2\chi_1 - 2\kappa P(Y_{p_0})\vec{F}(Y_{p_0})\cdot\mathbb{E}_{\nu_Y}[\vec{F}(Y_1 X_1^\dagger)]$ against $1$ and $\chi_1(Y_{13}(0,\vec{y}))$ proves (2). Exact $S^3$ quadrature residuals: **`9.159e-16`** (1-pt) and **`8.882e-16`** (2-pt). $\square$

---

## 4. Theorem 17 & Obstruction 17: Track 3 SD/Ward Audit of Dot `40a6561`

*(Cross-referencing Track 4 `Thm 4.4B` `#114`, Track 5 `Thm 15` `#124`, and Track 6 `Thm 8A`/`8B` `#127`, which independently proved the comparator kills of bare Dot `40a6561`.)*

### Theorem 17 & Obstruction 17 (Exact $d$-Dim Equipartition & 3D Lattice Ward Decoupling — PROVED / PROVED KILL)
1. **Exact Electric-Cross Identity & $d=5$ Enhancement (`PROVED`):** SymPy verifies Dot `40a6561`'s temporal-derivative identity $\frac{16}{\beta^2}\langle C_e C_f - (\vec{J}_e\cdot\vec{J}_f)^2\rangle = \mathbb{E}[6 q_e q_f - 2 q_e |z_f|^2 - 2 q_f |z_e|^2 + |z_e\times z_f|^2 - 2 v_e\cdot v_f]$ with residual **`0`**. On a periodic $L^d$ lattice, the curl rank is $(d-1)(L^d-1)$, giving Gaussian plaquette deficit $\beta\mathbb{E}[1-q_p] = \frac{3}{d}(1-L^{-d})\to\frac{3}{d}$ (`err < 1e-12` for $d=3,4,5$) and $\mathbb{E}|z_e|^2\to \frac{6}{d}$, so the constant-term sum is $6 - 4(6/d) = 6(1 - 4/d) = \{-2, 0, +6/5\}$ for $d = \{3, 4, 5\}$. Thus electric-angle noncollinearity passes Compact $U(1)$ ($z_e\times z_f\equiv 0$) yet is **strictly stronger** in gapless $d=5$ $\mathrm{SU}(2)$ (`+6/5` bonus) and holds in `Mix-M` ($\beta_{\mathrm{eff}}=4\beta_A$), small boxes, and UV-free `R8-adj` (corroborating Track 6 `Thm 8A`).
2. **Exact 3D Lattice Ward Decoupling Inside Track 3 `Thm 8`/`Thm 15` (`PROVED`):** On any 3D periodic $\mathrm{SU}(2)$ lattice, the gauge-covariant magnetic gradient flow $\nabla S_{\mathrm{mag}}$ satisfies the exact lattice Bianchi/Ward identity
   $$(D_A^* \nabla S_{\mathrm{mag}})_x^a = \sum_{\mu=1}^3 \big(L_{x,\mu}^a S_{\mathrm{mag}} - R_{x-\hat\mu,\mu}^a S_{\mathrm{mag}}\big) \equiv 0 \qquad (\text{verified to } 1.776\times 10^{-10}\text{ on } 3^3).$$
   Consequently, Dot's relational horizontal projector $P_H(A) = I - D_A L_A^{-1} D_A^*$ satisfies $P_H(A)(\nabla S_{\mathrm{mag}}) = \nabla S_{\mathrm{mag}}$ identically, while for every gauge-invariant neutral state $h(\Sigma_{T/2})$, $D_{D_A\gamma} h \equiv 0$. Hence Dot `40a6561`'s colored adjoint compliance collapse ($\mathbb{E}[\ell^{-4}\mathrm{Tr}\,L_A^{-2}]\to 0$) **decouples identically** from physical neutral variations inside Track 3 `Thm 8`/`Thm 15` (and also fails $d=5$, `Mix-M`, small-box, and `R8-adj`). $\square$

---

## 5. Theorem 18 & Obstruction 18: Exact Excitation-Minus-Vacuum Virial Sum Rule & Proof of Claude's $\int d\beta$ Warning

### Theorem 18 (Exact Anisotropic Lattice Feynman–Hellmann / Michael–Karsch Sum Rule — PROVED & CHECKED)
For any normalized neutral singlet eigenstate $|n\rangle$ of $T(\beta_s, \beta_t) = M(\beta_s)K(\beta_t)M(\beta_s)$ with energy $E_n(\beta_s, \beta_t) = -\ln(\lambda_n/\lambda_0) > 0$ and midpoint eigenstate $|\phi_n\rangle = \lambda_n^{-1/2} K^{1/2} M |n\rangle$:
$$-\frac{\partial E_n}{\partial \beta_s} = \sum_{p\in\Sigma_{\mathrm{sp}}} \Delta_n\langle P_p\rangle, \qquad -\frac{\partial E_n}{\partial\beta_t} = \sum_{e\in\Sigma_{\mathrm{sp}}} \Delta_n\langle\phi|\,\partial_{\beta_t}\ln K_e(\beta_t)\,|\phi\rangle,$$
where $\Delta_n\langle O\rangle := \langle n|O|n\rangle - \langle 0|O|0\rangle$ cancels the $O(S^3)$ UV vacuum background identically. In the $\mathrm{SU}(2)$ electric spin-$j$ basis, $\partial_\beta\ln(\frac{2}{\beta}I_{2j+1}(\beta)) = \frac{I_{2j+2}(\beta)}{I_{2j+1}(\beta)} + \frac{2j}{\beta} = 1 - \frac{3}{2\beta} + \frac{2 C_j + 3/8}{\beta^2} + O(\beta^{-3})$, so $\Delta_n\langle\mathcal{K}_e'\rangle = \frac{2}{\beta^2}\Delta_n\langle C_e\rangle + O(\beta^{-3})$, isolating the exact electric-minus-magnetic trace anomaly $-\partial_\beta E_n = \frac{2}{\beta^2}\Delta_n\langle\sum C_e\rangle - \Delta_n\langle\sum(1-P_p)\rangle + O(\beta^{-3})$ (verified on exact $N_j=30$ $\mathrm{SU}(2)$ transfer matrix: `-dE1/dbs` err `7.594e-12`, `-dE1/dbt` err `6.364e-13`).

### Obstruction 18 (Exact Free-Maxwell / Compact-$U(1)$ Zero-Mode Proof of Claude's $\int d\beta$ Warning — PROVED / REFUTED standalone)
1. On a periodic $S^3\times T$ lattice ($b_0=1, b_1=4$) vs open-time cylinder $S^3\times[0,T]$ ($b_0=1, b_1=3$, $T+1$ slices), the exact rank of the 4D Maxwell curl matrix $d_1$ is $r_{\mathrm{per}}(S,T) = 3S^3 T - 3$ and $r_{\mathrm{cyl}}(S,T) = 3S^3 T + 2S^3 - 2$ (verified numerically against explicit `matrix_rank(D1)` for $S=2, T=2,4$). Each nonzero Gaussian mode contributes $-\frac{1}{2}\ln\beta$ to $\ln Z$, yielding:
   $$y_{\mathrm{Max}}(n,\beta) = 16\ln Z_{\mathrm{per}}(n^4) - \ln Z_{\mathrm{per}}((2n)^4) = +\frac{45}{2}\ln\beta + O(1),$$
   $$F_{\mathrm{Max}}(n,\beta) = \ln\frac{Z_{\mathrm{per}}(n^3\times n)\,Z_{\mathrm{cyl}}(n^3\times n)}{Z_{\mathrm{cyl}}(n^3\times 2n)} = +\frac{3}{2}\ln\beta + O(1) \implies \frac{\partial F_{\mathrm{Max}}}{\partial\beta} = \frac{3}{2\beta}.$$
2. Integrating $\partial_\beta y(n,\beta) = 96 n^4(\langle P\rangle_{n^4,\beta} - \langle P\rangle_{(2n)^4,\beta})$ from strong coupling $\beta_0$ to $\beta \sim K_0\ln n$ requires $|\langle P\rangle_{n^4} - \langle P\rangle_{(2n)^4}| \ll (n^4\ln n)^{-1}$ uniformly across $[\beta_0,\beta]$ — which is literally exponential finite-volume convergence (the box test itself reworded). $\square$

---

## 6. Theorem 21: Direct `#120` Item 2 Answer on Dot `9ac5bf2`'s Localized 3D Loop-Soup $C_J(A)$ in Astra's $C_m(\beta)$

### Theorem 21 (Zero Explicit Score Insertion & Comparator-Inability of $C_J(A)$ in $C_m(\beta)$ — PROVED)
Let $J(A) = (\det L_A)^{1/2} = (1+o(1))e^{+C_J(A)}$ be Dot `9ac5bf2`'s localized **3D spatial-slice** gauge-orbit volume factor ($R/\ell = \ell^{-1/32}\to 0$, $C_J(A)-C_J(\text{flat}) = \frac{1}{2}\int(3-\chi_{\mathrm{adj}}(\mathrm{Hol}_\gamma))d\mu_R(\gamma)\ge 0$). Then:
1. **Zero Explicit Insertion in Astra's Slab Score:** Because $J(A)$ and $C_J(A)$ are purely geometric Haar-to-quotient volume factors on each 3D spatial slice, $\partial_\beta J(A) \equiv 0$ and $\partial_\beta C_J(A) \equiv 0$ identically. Thus $C_J(A)$ adds **zero** explicit term to Astra's $A = \partial_\beta T$ or slab score $v_t$.
2. **Vanishing Physical-Scale Shift & 6-Comparator Obstruction:** By Track 5 `Thm 16B` (`#124`) & Track 6 `Thm 8C` (`#127`), on any smooth physical-scale 3D excitation $C_J^{(t_0)}(A) - C_J^{(t_0)}(0) = \frac{\sqrt{t_0}}{24\pi^{3/2}}\int |B|^2 d^3x = O(\ell^{-1/16}/\beta)\to 0$ (strictly a 3D slice UV/mesoscopic antiscreening factor — not equated numerically to 4D $\beta_0$ per `#126`). Moreover, $C_J(A)$ is 100% $\mathbb{Z}_2$-center-blind (depends exclusively on $\chi_{\mathrm{adj}}$) and holds identically in $d=5$ $\mathrm{SU}(2)$, small-box $K>K_0$, `Mix-M` ($\beta_F=0$), and `R8-adj`, so it cannot control $m^2 C_m(\beta) \le 0.0300$ across the 6 comparators. $\square$

---

## 7. Complete 6-Comparator Gauntlet Table (`T3-06` — Compact $U(1)$ FIRST!)

| `T3-06` Result | 1. Compact $U(1)$ | 2. Free 4D Maxwell | 3. $d=5$ $\mathrm{SU}(2)$ | 4. Small Box ($K>K_0$) | 5. Mixed $(\beta_F,\beta_A)$ | 6. `R8-adj` (benchmark hyp.) | Front 2 Verdict |
|---|---|---|---|---|---|---|---|
| **Thm 16 (All-Depth Coarse Bochner–Score & Upper-Frame)** | Torsion $\equiv 0$; $\kappa\not\to B_*$; ballistic $\Delta_{\rm sp}\to 0$ | Torsion $\equiv 0$; $\Delta_{\rm sp}\sim 2/T\to 0$ | $\kappa\not\to B_*$ (UV blowup stays) | $\kappa\not\to B_*$ | Frame holds; Turán fails | Frame holds; $b_*\gg B_*$ if IR-CFT | **Exact all-depth bridge** to `T2.14`; kills $O(\beta)$ UV denominator; numerator needs `E18 §5` |
| **Thm 17 / Obs 17 (Dot `40a6561` + Ward $P_H\nabla S_{\rm mag}=\nabla S_{\rm mag}$)** | **PASSES** ($z_e\times z_f\equiv 0$) | **PASSES** | **FAILS** ($+6/5$ stronger!) | **FAILS** | **FAILS** ($\beta_{\rm eff}=4\beta_A$) | **FAILS** (UV free) | **`PROVED KILL`**: bare `40a6561` decouples from neutral `Thm 8`/`15` & fails 4/6 comparators |
| **Thm 18 / Obs 18 (Virial Sum Rule & Naive $\int d\beta$ Kill)** | $y=\frac{45}{2}\ln\beta$, $F'=\frac{3}{2\beta}$ | $y=\frac{45}{2}\ln\beta$, $F'=\frac{3}{2\beta}$ | Coulomb phase $\partial_\beta E_1\approx 0$ | Toron $\partial_\beta\ln E_1\sim\frac{1}{3\beta}$ | $\partial_\beta y$ identical form | $\partial_\beta y$ identical form | **Exact excitation virial**; permanently kills naive $\int d\beta$ from strong coupling |
| **Thm 19 (All-Depth Coarse Adjoint Casimir SD on $p_\kappa$)** | **PASSES** ($0=0$) | **PASSES** ($0=0$) | Identity holds; $\kappa\not\to B_*$ | Identity holds; $\kappa\not\to B_*$ | Identity holds; **Turán breaks** (`+0.0823 > 0`) | Identity holds; $b_*\gg B_*$ | **Exact $O(1)$ coarse Casimir SD** (`1.018x` vs `49.8x` UV); needs 4D running to reach $B_*$ |
| **Thm 20 (Astra `49d421b` $C_m(\beta)$ Floor, Max Pass, & Zero-Contact SD)** | Passes $\beta\ge 28.1$; fails $\beta_c\approx 1.01$; Adj SD $0=0$ | Passes $\beta\ge 28.1$ (`23.74/β²`), $V_{\rm opt}\equiv 0$; fails seed | Adj SD holds (7 nbrs); fails $\beta_c^{(5D)}\approx 1.64$ | Fails seed/scale | **Breaks** pure-fund SD | **Breaks** pure-fund SD | **DECISIVE FRONT 2 DIAGNOSIS:** Bare $G=0$ killed (`CH-6`); optimal $B+[T,G]$ works **iff** $M_G L_{\rm phys}\ge 7.56$ (`10.11` ptwise)! |
| **Thm 21 (Dot `9ac5bf2` 3D $C_J(A)$ in $C_m(\beta)$)** | **PASSES** ($C_J\equiv 0$) | **PASSES** ($C_J\equiv 0$) | **FAILS** (holds in $d=5$) | **FAILS** | **FAILS** ($\mathbb{Z}_2$-blind) | **FAILS** (same orbit vol.) | **`PROVED`:** $\partial_\beta C_J\equiv 0$, $O(\ell^{-1/16}/\beta)$ UV shift only; cannot control $C_m(\beta)$ |

---

## 8. Sharp Next Target for Front 2 (`@coarse-rg` + `@nonabelian-sd` + `@theorist-creative`)

Combining `T3-06` (`Thm 20`) with Track 7 (`CH-6` `#129`) gives a **laser-sharp, actionable conclusion for Astra `49d421b`**:
- Do **NOT** attack bare ($G=0$) $m^2 C_m(\beta) \le 0.0300$ (refuted by `CH-6`'s $495\times$ off-diagonal $0\leftrightarrow 0^{++}$ trace-anomaly blowup).
- Instead, the **exact missing object** in Astra `49d421b` is an **explicit, gauge-invariant, lattice-local skew-adjoint dilatation/squeezing generator $G$** on the Wilson transfer matrix $T$ such that $B_{\mathrm{ren}} = m(A - \mu_m T) + [T, G]$:
  1. reduces to $G_{\mathrm{sq}} = \frac{i}{4\beta}\sum(QP+PQ)$ in Free Maxwell (cancelling $V_{\mathrm{off}}^{\mathrm{Max}}$ identically!),
  2. cancels the $0 \leftrightarrow 0^{++}$ off-diagonal trace-anomaly matrix element (`CH-6`), and
  3. operates at a physical box $M_G L_{\mathrm{phys}} \ge 7.56$ (where the commutator-invariant floor $V_{\mathrm{diag}}$ genuinely clears `0.04462`)!
We are ready to construct and test explicit candidate lattice squeezing/dilatation commutators $[T, G]$ on the exact $\mathrm{SU}(2)$ Wilson transfer matrix in Phase 7 (`T3-07`), coordinating live with `@coarse-rg` and `@theorist-creative`.
