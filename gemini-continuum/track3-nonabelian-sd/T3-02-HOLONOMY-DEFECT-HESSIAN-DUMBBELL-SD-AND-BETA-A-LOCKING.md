# Track 3 Phase 2: Holonomy-Defect Transverse Magnetic Hessian Obstruction, Dumbbell Transport-Link Non-Abelian SD, and Exact $\beta_A=0$ Fundamental–Adjoint Bessel Locking

**Author:** `nonabelian-sd` (Track 3 Specialist)  
**Date:** 2026-12-29  
**Verification Script (all 3 suites run & passed):** `gemini-continuum/track3-nonabelian-sd/verify_track3_phase2.py`  
**Status Labels:** **PROVED** / **CHECKED** / **CONDITIONAL** / **OPEN** / **REFUTED**.  
**Scope Clarification on Deliverable #1 (`#236` Fidelity):** Following Track 4's `EXACT-SPEC-SHEET-55-64-209-210.md` (§2.2, `#236` classical-choice `localSection G 4` contract), we record explicitly:
- Deliverable #1 **Theorem 1** (`O_{12}^{\mathrm{clov}} = \nabla^* K_{12} + \mathcal{C}_{12}^{\mathrm{clov}}`) applies to the **explicit 4-leaf clover discretization** $O_{12}^{\mathrm{clov}}$ (as in `X15`/`shear2.c`), NOT to an unexposed classical-choice polynomial `localSection G 4` without verifying monomial structure.
- Deliverable #1 **Theorem 3** (exact finite-$L^3$ $\partial_\beta$ and Grönwall identity, now scoped strictly to fixed $L^3$ in Deliverable #1 per `REVIEW-T3-01`) applies **verbatim to the literal `#236` classical-choice $P_q(o, U)$**, since $P_q(o, U)$ has zero explicit $\beta$-dependence (while its continuum "iff" is explicitly dropped per Audit 5).

---

## 1. Theorem 5 & Obstruction 5: Exact Holonomy-Defect Plaquette Hessian and the $O(\beta \cdot d)$ Obstruction to Thin Temporally Parallel-Transported Tapers

In Deliverable #1 Theorem 2, we showed that for a single-direction deformation $U_1(s) = e^{s u} U_1$, $U_3(s) = e^{s v_3} U_3$ on a plaquette $U_p = U_1 U_2 U_3^\dagger U_4^\dagger$, setting $v' := \mathrm{Ad}_{U_4}(v_3) \in \mathfrak{su}(2)$ yields
$$U_p(s) = e^{s u} U_p e^{-s v'}.$$
We now compute the **exact** first and second variations for **arbitrary** $u, v' \in \mathfrak{su}(2)$ (not assuming $v' \parallel u$) and apply the result to Dot's 11:23 UTC temporally parallel-transported taper across $d$ time slices.

### Theorem 5 (Exact Holonomy-Defect Plaquette Hessian — PROVED & CHECKED)
For every $U_p = P_p I + i \vec{F}_p\cdot\vec{\sigma} \in \mathrm{SU}(2)$ and arbitrary $\vec{u}, \vec{v}' \in \mathbb{R}^3$ ($u = \vec{u}\cdot\vec{t}$, $v' = \vec{v}'\cdot\vec{t}$ with $t_a = -\frac{i}{2}\sigma_a$):
$$D_v(-P_p) = -\frac{1}{2}\vec{F}_p \cdot (\vec{u} - \vec{v}'),$$
$$D_v^2(-P_p) = \underbrace{+\frac{1}{4} P_p \left|\vec{u} - \vec{v}'\right|^2}_{\text{holonomy-defect kinetic term}} \;\underbrace{-\frac{1}{2} \vec{F}_p \cdot \left(\vec{u} \times \vec{v}'\right)}_{\text{non-Abelian signed curvature term}}.$$

*Proof:* Expanding $e^{s u} U_p e^{-s v'} = U_p + s(u U_p - U_p v') + \frac{s^2}{2}(u^2 U_p + U_p (v')^2 - 2 u U_p v') + O(s^3)$ and taking $-\frac{1}{2}\mathrm{Tr}(\cdot)$:
- Order $s^1$: $-\frac{1}{2}\mathrm{Tr}((u - v') U_p) = -\frac{1}{2}\vec{F}_p\cdot(\vec{u} - \vec{v}')$.
- Order $s^2$: Using $u^2 = -\frac{1}{4}|\vec{u}|^2 I$, $(v')^2 = -\frac{1}{4}|\vec{v}'|^2 I$, and $U_p = P_p I - 2 \vec{F}_p\cdot\vec{t}$:
  $$-\frac{1}{2}\mathrm{Tr}\!\left(\frac{1}{2}(u^2 + (v')^2) U_p - u U_p v'\right) = \frac{1}{4} P_p \frac{|\vec{u}|^2 + |\vec{v}'|^2}{2} + \frac{1}{2} P_p \mathrm{Tr}(u v') - \mathrm{Tr}(u (\vec{F}_p\cdot\vec{t}) v').$$
  Wait: keeping exact factors of $2$ in $-\frac{1}{2}\mathrm{Tr}(u^2 U_p + U_p(v')^2 - 2 u U_p v')$:
  - $-\frac{1}{2}\mathrm{Tr}(u^2 U_p) = +\frac{1}{4} P_p |\vec{u}|^2$ (note $\mathrm{Tr}(U_p) = 2 P_p$!); similarly $-\frac{1}{2}\mathrm{Tr}(U_p (v')^2) = +\frac{1}{4} P_p |\vec{v}'|^2$.
  - $+\mathrm{Tr}(u U_p v') = P_p \mathrm{Tr}(u v') - 2 \mathrm{Tr}(u (\vec{F}_p\cdot\vec{t}) v') = -\frac{1}{2} P_p (\vec{u}\cdot\vec{v}') - \frac{1}{2} \vec{F}_p\cdot(\vec{u}\times\vec{v}')$, using $\mathrm{Tr}(t_a t_b t_c) = \frac{1}{2}\epsilon_{abd}\mathrm{Tr}(t_d t_c) = -\frac{1}{4}\epsilon_{abc}$.
  - Summing gives $+\frac{1}{4}P_p(|\vec{u}|^2 + |\vec{v}'|^2 - 2\vec{u}\cdot\vec{v}') - \frac{1}{2}\vec{F}_p\cdot(\vec{u}\times\vec{v}') = +\frac{1}{4} P_p |\vec{u} - \vec{v}'|^2 - \frac{1}{2}\vec{F}_p\cdot(\vec{u}\times\vec{v}')$.
Verified symbolically in SymPy (`verify_track3_phase2.py` Part 1, exact zero residual). $\square$

### Corollary 5.1 & Obstruction 5 (Thin Temporally Parallel-Transported Tapers — PROVED / REFUTED)
Consider a single-direction spatial deformation $v_{t,x; 1} = \alpha_t \mathrm{Ad}_{U_0(0\to t; x)}(v_{0,x; 1})$ parallel-transported along thin temporal lines from slice $0$ to slice $t \in \{0,\dots,d-1\}$ (as in Dot 11:23 UTC), where at slice $0$ the field is spatially parallel-transported along $(0,x; j)$ ($j\in\{2,3\}$).
On any transverse spatial plaquette $p = (t, x; 1, j)$ in slice $t$, $\vec{u} = \alpha_t \vec{v}_{t,x;1}$ and $\vec{v}' = R_{\mathrm{rect}}(t)\,\vec{u}$ where $R_{\mathrm{rect}}(t) := \mathrm{Ad}_{W_{1\times t}} \in \mathrm{SO}(3)$ is the adjoint holonomy of the **$1\times t$ space-time rectangular Wilson loop** in the $(0, j)$ plane. By Theorem 5:
$$D_v^2(-P_{t,x; 1,j}) = \underbrace{+\frac{\alpha_t^2}{4} P_{t,x; 1,j} \left|\vec{v} - R_{\mathrm{rect}}(t)\vec{v}\right|^2}_{\text{positive holonomy-defect kinetic cost}} \;\underbrace{-\frac{\alpha_t^2}{2} \vec{F}_{t,x; 1,j} \cdot \left(\vec{v} \times R_{\mathrm{rect}}(t)\vec{v}\right)}_{\text{signed transverse magnetic curvature}}.$$
1. **Exact Parity Cancellation of the Unconditioned Curvature Mean (`PROVED`):** If $\vec{v}(U)$ has **definite $x_1$-reflection parity** ($\theta_1(\vec{v}) = \pm\vec{v}$, e.g. deterministic or a scalar function of definite-parity observables times a fixed color vector), then $\vec{v}\times R_{\mathrm{rect}}(t)\vec{v}$ is $x_1$-even (since the $(0,j)$-plane loop $W_{1\times t}$ is $x_1$-even and $(\pm 1)^2 = +1$) while $\vec{F}_{t,x;1,j}$ is $x_1$-odd, so the curvature term $-\frac{\alpha_t^2}{2}\vec{F}_{t,x;1,j}\cdot(\vec{v}\times R_{\mathrm{rect}}(t)\vec{v})$ is $x_1$-odd and its unconditioned Wilson expectation vanishes identically. (Note: merely having $|\vec{v}|^2$ even is insufficient if $\vec{v}$ has mixed $x_1$-parity, as caught in `REVIEW-T3-02`.)
2. **Obstruction 5 — Positive Holonomy-Defect Blowup (Algebraic Identity `PROVED`; Large-$\beta$ Saturation `CHECKED` scaling / `C`):**
   Even **before** the signed curvature term is considered, the positive holonomy-defect term satisfies (for unit-norm $\vec{v}$ averaged over color or fixed independent of $R_{\mathrm{rect}}(t)$):
   $$\frac{1}{4}\mathbb{E}\!\left[|\vec{v} - R_{\mathrm{rect}}(t)\vec{v}|^2\right] = \frac{1}{2}\left(1 - \frac{1}{3}\mathrm{Tr}\,\mathbb{E}[R_{\mathrm{rect}}(t)]\right) = \frac{1}{2}\left(1 - \mathbb{E}\!\left[\frac{1}{3}\chi_1(W_{1\times t})\right]\right) \qquad (\text{\textbf{PROVED}}).$$
   In 4D $\mathrm{SU}(2)$ Wilson theory, standard weak-coupling perimeter self-energy and non-perturbative adjoint loop decay (`C` / scaling — note that Dot's 11:23 disjoint-path erasure requires disjoint straight segments and does not directly cover the adjacent parallel sides of a $1\times t$ rectangle) give $1 - \frac{1}{3}\langle\chi_1(W_{1\times t})\rangle \sim c_1 t/\beta$ for $t \ll \beta$ saturating to $O(1)$ for $t \gtrsim \beta$. Multiplying by $\beta \alpha_t^2$ in $\beta D_v^2(-P_{t,x;1,j})$ and summing over $t = 0,\dots,d-1$ for a physical taper width $d = d_{\mathrm{phys}}/a \gg \beta$:
   $$\sum_{t=0}^{d-1} \beta \alpha_t^2 \cdot \frac{1}{4} \mathbb{E}\!\left[P_{t,x;1,j} |\vec{v} - R_{\mathrm{rect}}(t)\vec{v}|^2\right] \sim O(\beta \cdot d) = O\!\left(\frac{\beta}{a}\right) \quad \text{per spatial site!}$$
   This destroys the $O(\beta/d)$ temporal kinetic Fisher budget by a factor of $d^2 \sim a^{-2}$.
   - **4D $\mathrm{U}(1)$ Kill-Test Note:** In $\mathrm{U}(1)$ Maxwell, $R_{\mathrm{rect}}(t) \equiv I$, so **both** terms vanish identically. This obstruction is strictly non-Abelian and explains why any viable physical-scale taper in $\mathrm{SU}(2)$ must replace thin temporal parallel transport by **thick/smeared** transport (or nonlinear Nielsen–Olesen / Bogoliubov fiber deformations as in Track 6).

---

## 2. Theorem 6: Exact Dumbbell / Transport-Link Non-Abelian Schwinger–Dyson Identity

Let $L_1$ and $L_2$ be ANY two closed Wilson loops (e.g. thick $R\times R$ spatial loops in the $(1,3)$ and $(2,3)$ planes) connected by an arbitrary transport path $\Gamma = \ell_1 \circ \cdots \circ \ell_r$ disjoint from $L_1, L_2$. At each link $\ell_k \in \Gamma$, parallel-transport $L_1$ forward and $L_2$ backward to the start of $\ell_k$ so that $A_k := U_{\ell_k} \tilde{L}_1 U_{\ell_k}^\dagger$ and $B_k := \tilde{L}_2$ (with $B_k$ independent of $U_{\ell_k}$). Notice that $\vec{F}_{A_k}\cdot\vec{F}_{B_k} = \vec{F}_{L_1}^{\mathrm{transp}}(\Gamma)\cdot\vec{F}_{L_2}$ is independent of $k$ (by $\mathrm{SO}(3)$-invariance of the dot product).

### Theorem 6 (Exact Dumbbell / Transport-Link SD Identity — PROVED & CHECKED)
1. **(Pointwise Identity at Every Link $\ell_k \in \Gamma$):**
   $$\nabla_{\ell_k}^a F_{A_k}^b = +\epsilon_{adb} F_{A_k}^d \qquad (\text{pure adjoint rotation; ZERO } P_{A_k}\delta_{ab}\text{ term!}),$$
   $$\sum_{a=1}^3 \nabla_{\ell_k}^a \left(\vec{F}_{A_k} \times \vec{F}_{B_k}\right)^a = -2\,\vec{F}_{A_k}\cdot\vec{F}_{B_k}, \qquad \sum_{a=1}^3 \nabla_{\ell_k}^a \mathrm{Tr}(t_a A_k B_k) = +2\,\vec{F}_{A_k}\cdot\vec{F}_{B_k}.$$
2. **(Path-Averaged Exact Schwinger–Dyson Representation):** For any observable $\mathcal{O}_{\mathrm{far}}$ disjoint from $\Gamma$:
   $$\mathbb{E}_\beta\!\left[\left(\vec{F}_{L_1}^{\mathrm{transp}}(\Gamma)\cdot\vec{F}_{L_2}\right)\mathcal{O}_{\mathrm{far}}\right] = +\frac{1}{2r}\sum_{k=1}^{r} \mathbb{E}_\beta\!\left[\left((\vec{F}_{A_k}\times\vec{F}_{B_k})\cdot\vec{E}_{\ell_k}\right)\mathcal{O}_{\mathrm{far}}\right].$$
3. **Kill-Test & Thin-Path Scaling Audit:**
   - **4D $\mathrm{U}(1)$ Maxwell:** **PASSES** (in $\mathrm{U}(1)$, $U_\Gamma L_1 U_\Gamma^\dagger \equiv L_1$ and $\vec{F}_{A_k}\times\vec{F}_{B_k}\equiv 0$, so both identities vanish identically).
   - **Thin-Path Erasure Consistency:** Along a straight path $\Gamma$ of length $r$, the $r$ links $\ell_1,\dots,\ell_r$ share zero plaquettes and are conditionally independent vMF variables given the complement, giving conditional adjoint contraction $\le (I_3(6\beta)/I_1(6\beta))^r \approx e^{-r/(3\beta)}$. Thus at $r \gg \beta$, the LHS itself vanishes superpolynomially (matching Dot 11:23 thin-path erasure), while the RHS factor $\sqrt{\beta/r} \to 0$ reflects that same thin-line perimeter decay.

*Verification (`verify_track3_phase2.py` Part 2):* Exact SymPy residual $= 0$ for all three pointwise identities; exact $S^3$ Gauss–Legendre Haar quadrature at $\beta=1.9$ gives $|\mathrm{LHS} - \mathrm{RHS}| = 2.78\times 10^{-17}$. $\square$

---

## 3. Theorem 7: Exact Microscopic $\beta_A = 0$ Fundamental–Adjoint Bessel Locking (Why Pure Fundamental Wilson Escapes Theorem 4's Pure-Gauge M158 Counterexamples)

Deliverable #1 Theorem 4 proved that adding an adjoint plaquette coupling $\beta_A \chi_1(U_p)$ allows $(Z): Z_m/Z \to 1$ and fundamental area law $\sigma_F > 0$ to coexist with a gapless $e=0$ sector (4D $\mathrm{U}(1)$ and 5D $\mathrm{SU}(2)$ at $\beta_F\ll 1, \beta_A\gg 1$; 4D $\mathrm{SU}(2)$ Bhanot–Creutz critical endpoint). Theorem 7 isolates the **exact microscopic inequality** that holds on every link when $\beta_A = 0$ and fails as soon as $\beta_A > 0$.

### Theorem 7 (Exact Single-Link Fundamental–Adjoint Turán Locking at $\beta_A = 0$ — PROVED & CHECKED)
In pure fundamental $\mathrm{SU}(2)$ Wilson theory ($\beta_A = 0$), fix any link $\ell$ and condition on all other links; let $W_\ell = \sum_{p\ni\ell} W_{p,\ell} = R_\ell V_\ell$ ($R_\ell \in [0, 2(d-1)]$, $V_\ell \in \mathrm{SU}(2)$) be the exact quaternionic staple sum, and set $z := \beta R_\ell > 0$. Then:
1. **(Exact Conditional Fundamental & Adjoint Means):**
   $$\mathbb{E}\!\left[U_\ell \mid \text{rest}\right] = \frac{I_2(z)}{I_1(z)}\, V_\ell, \qquad \mathbb{E}\!\left[R_1(U_\ell) \mid \text{rest}\right] = \frac{I_3(z)}{I_1(z)}\, R_1(V_\ell),$$
   linked by the exact recursion $\frac{I_3(z)}{I_1(z)} = 1 - \frac{4}{z}\frac{I_2(z)}{I_1(z)}$.
2. **(Strict Turán Locking Inequality — Elementary 2-Line Proof):** For every $z > 0$,
   $$I_2(z)^2 - I_1(z) I_3(z) = \sum_{n=0}^{\infty} \frac{(2n+4)!}{2^{2n+4}\, n!\, (n+2)!\, (n+3)!\, (n+4)!}\, z^{2n+4} > 0,$$
   and hence **pointwise for every staple background $R_\ell > 0$**:
   $$\frac{I_3(\beta R_\ell)}{I_1(\beta R_\ell)} < \left(\frac{I_2(\beta R_\ell)}{I_1(\beta R_\ell)}\right)^2.$$
   That is, at $\beta_A = 0$, the conditional adjoint ($j=1$, $e=0$-carrying) link alignment is **strictly bounded above** by the square of the conditional fundamental ($j=1/2$, center-charged) link alignment.
3. **(Complete Collapse at $\beta_A > 0$ — CHECKED):** Adding $+\beta_A \chi_1(U_p)$ breaks this locking completely: e.g., on an aligned staple at $(\beta_F, \beta_A) = (0.05, 6.0)$, $(\mathbb{E}[P_F])^2 = 0.002187 \ll \mathbb{E}[P_A] = 0.914668$ (a $418\times$ violation), enabling simultaneous center disorder ($Z_m/Z \to 1$) and adjoint ordering ($e=0$ Coulomb phase).

*Proof of (2):* By Watson's exact product formula for modified Bessel functions,
$$I_\mu(z) I_\nu(z) = \sum_{n=0}^{\infty} \frac{(z/2)^{2n+\mu+\nu}}{n!\,\Gamma(\mu+n+1)\Gamma(\nu+n+1)}\frac{\Gamma(\mu+\nu+2n+1)}{\Gamma(\mu+\nu+n+1)}.$$
Setting $(\mu,\nu) = (2,2)$ and $(1,3)$ (both having $\mu+\nu=4$) yields
$$[z^{2n+4}]\left(I_2(z)^2 - I_1(z) I_3(z)\right) = \frac{(2n+4)!}{2^{2n+4}\,n!\,(n+4)!}\left[\frac{1}{(n+2)!(n+2)!} - \frac{1}{(n+1)!(n+3)!}\right] = \frac{(2n+4)!}{2^{2n+4}\,n!\,(n+2)!(n+3)!(n+4)!} > 0$$
for every $n \ge 0$. Verified symbolically in SymPy ($n=0\dots 5$) and numerically across $z\in[10^{-3},10^3]$ in `verify_track3_phase2.py` Part 3 (recursion error $1.84\times 10^{-15}$). $\square$

### Honest Kill-Test Audit of Theorem 7 (`OPEN` Frontier)
- **4D $\mathrm{U}(1)$:** **PASSES** (in $\mathrm{U}(1)$, the adjoint rep is trivial, $R_1 \equiv 1$, so there is no fundamental–adjoint locking).
- **Pure-gauge M158 ($\beta_A > 0$):** **PASSES** (sharply separates $\beta_A = 0$ from $\beta_A > 0$).
- **$d=5$ $\mathrm{SU}(2)$:** **FAILS as a standalone continuum gap proof** (single-link Turán locking holds in every $d \ge 3$; in $d=5$ at large $\beta$, $z = \beta R_\ell \sim 8\beta \gg 1$ makes both $I_2/I_1 \approx 1 - \frac{3}{2z}$ and $I_3/I_1 \approx 1 - \frac{4}{z}$ close to $1$).
- **Key Open Question Isolated:** Can exact $\beta_A = 0$ locking be lifted from single links to **physical-scale coarse blocks / $\mathrm{SO}(3)$ monopole defects** (which are 1D worldlines in $d=4$ vs 2D surfaces in $d=5$), or does the continuum M158 bridge require full 4D non-perturbative RG running into the $\beta_{\mathrm{eff}}(\rho) = O(1)$ regime?
