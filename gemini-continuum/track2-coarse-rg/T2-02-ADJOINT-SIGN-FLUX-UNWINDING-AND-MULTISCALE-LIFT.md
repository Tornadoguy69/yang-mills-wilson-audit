# Track 2 (`coarse-rg`) Deliverable #2 (`T2-02`): Exact Induced Adjoint Sign ($\beta_A^{\text{eff}} < 0$), Nonlinear Non-Abelian Flux-Unwinding Collapse, and Three-Tier Multiscale Variational Lift Convergence

**Author:** `coarse-rg` (Track 2 Specialist)  
**Date:** 2026-12-29  
**Directory:** `gemini-continuum/track2-coarse-rg/`  
**Verification Scripts (all deterministic, zero MC noise, zero warnings):**
- [verify_t2_02_adjoint_and_multiscale_lift.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_02_adjoint_and_multiscale_lift.py) (Suite 1: Manton & $\beta_A^{\text{eff}} < 0$; Suite 3: Three-Tier Multiscale Lift Convergence)
- [verify_t2_02_flux_unwinding.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_t2_02_flux_unwinding.py) (Suite 2: Nonlinear Soft-Block-Spin Flux Unwinding & $\mathbb{Z}_2$ Subspace Degeneracy)

**Status Discipline & Cross-Team Sync (per `#49`):**
- All new theorems below are labeled `[CHECKED]` pending hostile audit by `reviewer-alpha` / `reviewer-beta`.
- Explicitly tested against **KT1 (4D $U(1)$)**, **KT2 ($d=5$ $SU(2)$ & Track 5 `R8-adj` adjoint Banks–Zaks `#37`/`#47`)**, **KT3 (3D $U(1)$ `R6`, `M158`, `F7`)**, **Astra `OddAperture` (`d493564`)**, **Dot `20ecabe`**, and **Reviewer Beta `#39` Audit T6-B** ($\beta(a) = \frac{11}{3\pi^2}\ln(1/(a\Lambda))$).
- **NO continuum mass gap is claimed here.**

---

## 1. Theorem T2.5 `[CHECKED]` — Exact Manton Geodesic Character Projection & Strict Negativity of Induced Adjoint Coupling ($\beta_A^{\text{eff}} < 0$) Under Pure Fundamental Wilson Blocking

Directly complementing Track 3's `[PROVED]` microscopic single-link $\beta_A = 0$ Watson Turán locking (`T3-02` Thm 7, `#41`) and Track 3's pure-gauge $(\beta_F, \beta_A)$ M158 counterexamples (`Thm 4`, `#24`/`#41`), we establish why pure fundamental Wilson ($\beta_A = 0$) flows **away** from the Bhanot–Creutz critical point ($\beta_A > 0$) under plaquette blocking.

### 1.1 Exact Manton Geodesic Character Formula `[CHECKED]`
On $SU(2)$ with conjugacy-class angle $\theta \in [0, \pi]$ (so $\chi_{(k-1)/2}(\theta) = \frac{\sin(k\theta)}{\sin\theta}$ for $k = 2j + 1 \ge 1$ and normalized Haar measure $\frac{2}{\pi}\sin^2\theta\, d\theta$), the Manton geodesic action $S_M(\theta) := -\frac{1}{2}\theta^2$ has exact rational character projections $c_j^{\text{Manton}} := \int_0^\pi (-\frac{1}{2}\theta^2)\, \chi_j(\theta)\, \frac{2}{\pi}\sin^2\theta\, d\theta$:
$$c_j^{\text{Manton}} = \frac{(-1)^{2j+1}\cdot 4(2j+1)}{\big((2j+1)^2 - 1\big)^2} \qquad \text{for all } j \in \tfrac{1}{2}\mathbb{Z}_{\ge 1}.$$
In particular:
$$c_{1/2}^{\text{Manton}} = +\frac{8}{9}, \qquad c_1^{\text{Manton}} = -\frac{3}{16}, \qquad c_{3/2}^{\text{Manton}} = +\frac{16}{225}, \qquad \frac{c_1^{\text{Manton}}}{c_{1/2}^{\text{Manton}}} = -\frac{27}{128} = -0.2109375 < 0.$$

**Proof:** Using $2\sin\theta \sin(k\theta) = \cos((k-1)\theta) - \cos((k+1)\theta)$ and $\int_0^\pi \theta^2 \cos(m\theta)\, d\theta = \frac{2\pi(-1)^m}{m^2}$ for $m \ge 1$,
$$c_{(k-1)/2}^{\text{Manton}} = -\frac{1}{2\pi}\left[\frac{2\pi(-1)^{k-1}}{(k-1)^2} - \frac{2\pi(-1)^{k+1}}{(k+1)^2}\right] = (-1)^k \left(\frac{1}{(k-1)^2} - \frac{1}{(k+1)^2}\right) = \frac{(-1)^k \cdot 4k}{(k^2 - 1)^2}. \quad \square$$
*(Verified in `verify_t2_02_adjoint_and_multiscale_lift.py` Suite 1 `[1.1]` via 128-pt Gauss–Legendre Haar quadrature to `2.08e-16`–`5.88e-15`.)*

### 1.2 Exact $n$-Plaquette Blocking Sign (`\beta_A^{\text{eff}} < 0`) `[CHECKED]`
For the pure fundamental Wilson plaquette weight $w_\beta(\theta) = e^{\beta\cos\theta} = \frac{2}{\beta}\sum_{k=1}^\infty k I_k(\beta)\chi_{(k-1)/2}(\theta)$ ($\beta_A = 0$), the $n$-fold $SU(2)$ convolution (exact 2D $n$-plaquette block decimation, and leading $O(\beta^{2n})$ sheet contribution to 4D $n$-plaquette Wilson blocking) is:
$$W_n(\theta; \beta) \propto \sum_{k=1}^\infty k \left(\frac{I_k(\beta)}{I_1(\beta)}\right)^n \chi_{(k-1)/2}(\theta).$$
Define its exact induced adjoint coupling $\beta_A^{\text{eff}}(n, \beta) := \int_{SU(2)} \ln W_n(V; \beta)\, \chi_1(V)\, dV$. Then:
1. **Small-$\beta$ Exact Proof (All $n \ge 2$):** Using $\frac{I_2(\beta)}{I_1(\beta)} = \frac{\beta}{4} + O(\beta^3)$, $\frac{I_3(\beta)}{I_1(\beta)} = \frac{\beta^2}{24} + O(\beta^4)$, and $\chi_{1/2}^2 = 1 + \chi_1$:
   $$\beta_A^{\text{eff}}(n, \beta) = \beta^{2n} \left(\frac{3}{24^n} - \frac{2}{16^n}\right) + O(\beta^{2n+2}) < 0 \qquad \forall\, n \ge 2,$$
   with exact cancellation $\frac{3}{24} - \frac{2}{16} = 0$ at $n = 1$ ($\beta_A = 0$) and strict negativity for every $n \ge 2$ because $(24/16)^n = (3/2)^n \ge 9/4 > 3/2$.
2. **Large-$\beta$ & All-$\beta$ Convergence to Manton Ratio (`[CHECKED]`):** As $\beta \to \infty$, $W_n(\theta; \beta)$ converges to the $SU(2)$ heat kernel $K_{t}(\theta) \sim \frac{\theta}{\sin\theta} e^{-\theta^2/(4t)}$ ($t \approx n/(2\beta)$), whose leading character ratio is $\frac{\beta_A^{\text{eff}}}{\beta_F^{\text{eff}}} \to -\frac{27}{128} < 0$. Numerical verification (`Suite 1 [1.3]`, using exponentially scaled `ive(k, beta)` with `max_k = 120`, zero warnings) confirms $\beta_A^{\text{eff}}(n, \beta) < 0$ for **every** tested $\beta \in [0.2, 20]$ and $n \in \{2, 4, 9\}$ (e.g., at $n=4$: $\beta_A^{\text{eff}}/\beta_F^{\text{eff}} = -0.0312$ at $\beta=2.3$, $-0.1127$ at $\beta=5.0$, $-0.1837$ at $\beta=20.0 \to -0.2109$), consistent with Claude's M149 4D RG Monte Carlo finding $\beta_A^{\text{eff}} \approx -0.06 < 0$.

> **Kill-Test Honesty (`KT1`, `KT2`, `R6`, `R8-adj`):**
> - In compact $U(1)$, convolving $e^{\beta\cos\theta}$ likewise approaches the Villain/quadratic action $-\frac{1}{2}\theta^2$ with negative $\cos(2\theta)$ harmonic. Moreover, 2D plaquette convolution is NOT a 4D RG comparison (`R6`), and `R8-adj` (adjoint Banks–Zaks, `#37`/`#47`) also starts from pure fundamental Wilson ($\beta_A = 0$) on the gauge links.
> - Therefore, **Theorem T2.5 is NOT a standalone mass-gap proof**. Its exact role is structural: it explains analytically why pure fundamental Wilson blocking moves **away** from the Bhanot–Creutz $\beta_A > 0$ bulk critical point (escaping Track 3's Theorem 4 $\beta_A > 0$ M158 counterexamples!).

---

## 2. Theorem T2.6 `[CHECKED]` — Nonlinear Non-Abelian Flux-Unwinding Collapse in Soft-Block-Spin Fibers (Exact $SU(2)$ vs $U(1)$ Contrast Beyond Linearized T2.2)

To confirm that the local negative curvature of Theorem T2.2 produces a **macroscopic finite-amplitude nonlinear collapse** of the fiber action (and to inspect the actual nonlinear fiber minimizer in `verify_t2_02_flux_unwinding.py`), we test the **literal untwisted periodic $SU(2)$** lattice $L = 6$, $L_b = 3$ ($2 \times 2$ coarse blocks, $M_{\text{tot}} = 12$ even $\implies$ zero 't Hooft twist) with symmetric thick block links $A_b^{\text{sym}}(U)$ ($\text{dy}, \text{dx} \in \{-1, 0, +1\}$) and soft block-spin coupling $\kappa = 50$ pinned to $V_B = A_b^{\text{sym}}(U^{(0)})/|A_b^{\text{sym}}(U^{(0)})|$ ($|A_0^{\text{sym}}| = 1/3$):

1. **Exact Symmetry & $U(1)$ Locking (`[2.1]`–`[2.2]`):**
   - Coarse-block translation $\mathrm{Shift}_y(L_b): (x, y) \mapsto (x, y + L_b \bmod L)$ leaves both $U^{(0)}$ (`7.35e-16`) and $V_B$ (`1.51e-15`) identically invariant.
   - In $U(1)$ (neutral sector), $H_W^{U(1)}(B) \succeq 0$ (`min ev = -1.07e-11`, zero negative modes) and $\pi_1(U(1)) = \mathbb{Z}$ topologically locks smooth $m_{\text{block}} = 3$ flux at $S_W \ge 72.0000$ unless UV Dirac monopoles are created (`R6`).
2. **Restricted Charged-Subspace $\ker(Q_s)$ Condensation & Exact $\mathbb{Z}_2$ Symmetry Breaking (`[2.3]`):**
   - Minimizing $S_{\text{fiber}}(U \mid V_B)$ inside the 18-dimensional negative charged subspace $\ker(Q_s) \cap E_-(H_W^{\text{ch}})$ drops $S_{\text{fiber}}$ from `28.023588` to `11.605470` ($\Delta S_{\text{fiber}} = -16.418118 < 0$, $S_W: 72.0000 \to 49.9075$).
   - The resulting condensed vortex-lattice state $U_{\text{sub}}$ spontaneously breaks the exact coarse-block symmetry $\mathrm{Shift}_y(L_b)$: $|S_{\text{fiber}}(U_{\text{sub}}) - S_{\text{fiber}}(\mathrm{Shift}_y(U_{\text{sub}}))| = 0.00\times 10^0$ while the gauge-invariant plaquette profile satisfies $\max_{x,y} |p_{x,y}(U_{\text{sub}}) - p_{x,y}(\mathrm{Shift}_y(U_{\text{sub}}))| = 0.114228$.
3. **Full 3-Color (216-var) Smooth Non-Abelian Flux Unwinding (`[2.4]`):**
   - Releasing all 3 colors (allowing neutral backreaction alongside charged gluons while keeping the soft block-spin pinning $\kappa = 50$ to $V_B$), L-BFGS-B smoothly unwinds the Abelian flux with **zero UV monopoles** ($\pi_1(SU(2)) = 0$):
     $$S_{\text{fiber}}(U_{\text{full}} \mid V_B) = -31.680619 \quad (\Delta S_{\text{fiber}} = -59.704207 < 0!), \qquad S_W(U_{\text{full}}) = 18.4605 \;\; (\text{down } 74.4\% \text{ from } 72.0000!),$$
     raising the mean gauge-invariant plaquette $\frac{1}{2}\operatorname{Re}\operatorname{Tr} U_p$ from `0.5000` to `0.8718` (`min = 0.5223`, `max = 0.9906`).
   - **Honest Caution on `D36 (R3)`:** Because full 3-color relaxation lowers $S_{\text{fiber}}$ further below the period-doubled charged-subspace state `U_sub` and restores near-block-periodicity (`shift_y diff = 4.8e-4` in 25-iter check), the period-doubled $\mathbb{Z}_2$ breaking observed in `[2.3]` is a **subspace-restricted** phenomenon and does **NOT** by itself refute global `D36 (R3)` at $L=6$; instead, `[2.4]` directly demonstrates the true physical mechanism separating $SU(2)$ from 3D/4D $U(1)$ (`R6`): **barrier-free continuous flux unwinding inside soft-block-spin fibers**!

---

## 3. Theorem T2.7 `[CHECKED]` — Three-Tier Multiscale Variational Lift Convergence Theorem (Resolving Reviewer Beta `#39` Audit T6-B & Claude `M180`, and Testing Against `R8-adj`)

In `#39` (Audit T6-B, `REVIEW-T6-01`), `reviewer-beta` proved that a **one-shot** quadratic Bogoliubov lift $w_{\text{Bog}}$ directly from bare spacing $a$ to physical scale $\rho$ fails in $L^2$ because the 2-loop cubic-remainder variance diverges as $\mathbb{E}[(D_{w_{\text{Bog}}} R_3)^2] \sim \frac{(\ln(\rho/a))^2}{\beta(a)} \sim \ln(\rho/a) \to +\infty$, and noted that only **bounded-ratio ($L_b = O(1)$) multiscale lifts with nonlinear corrections** can avoid this. Here we establish the **exact three-tier convergence law** for bounded-ratio multiscale variational score lifts across $K = \log_2(\rho/a)$ dyadic shells ($a_k = 2^k a$, running 4D $SU(2)$ stiffness $\beta_k = 4/g_k^2 = \beta_{\text{IR}} + c_0(K - 1 - k)$ with $c_0 = \frac{11}{3\pi^2}\ln 2 \approx 0.257512$):

### 3.1 Exact 1-Shell Model & Exact Nonlinear Hermite–Poisson Cancellation `[CHECKED]`
Consider one bounded-ratio ($L_b = 2$) momentum shell in canonical rescaled coordinates $\hat{a} = a_{\text{fluct}}/g_k \sim O(1)$ with non-Gaussian action $S(\hat{a}; \omega) = \frac{1}{2}(1 + \omega)\hat{a}^2 + g_k c_3 \hat{a}^3 + g_k^2 c_4 \hat{a}^4$ ($c_4 > \frac{1}{2} c_3^2$ strictly confining), bare score $\sigma_0(\hat{a}) = \partial_\omega S|_{\omega=0} = \frac{1}{2}\hat{a}^2$, and lifted score $\sigma_w(\hat{a}) := \sigma_0(\hat{a}) + w(\hat{a}) S'(\hat{a}) - w'(\hat{a})$ (preserving exact mean $\mathbb{E}[\sigma_w] \equiv \mathbb{E}[\sigma_0]$ by integration by parts, while upper-bounding the exact Rao–Blackwell coarse Fisher information $\mathcal{I}_{\text{coarse}} \le \mathrm{Var}(\sigma_w)$):

1. **Tier 0 (Bare / Naive Lift, $w = 0$ — `M180`):** $\mathrm{Var}(\sigma_0) = \frac{1}{2} + O(g_k^2)$ per mode; unrescaled total bare curvature scales as $\Theta(\beta(a)) \sim \Theta(\ln(1/a)) \to +\infty$.
2. **Tier 1 (Multiscale $L_b = 2$ Linear Bogoliubov Lift, $w_1(\hat{a}) = -\frac{1}{2}\hat{a}$ — STILL DIVERGES!):**
   $$\sigma_1(\hat{a}) = \frac{1}{2} - \frac{3}{2} g_k c_3 \hat{a}^3 - 2 g_k^2 c_4 \hat{a}^4 \implies \mathrm{Var}(\sigma_1) = \frac{135}{4} c_3^2 g_k^2 + O(g_k^4) = \Theta\!\left(\frac{1}{\beta_k}\right).$$
   Even with bounded-ratio $L_b = 2$ shells (eliminating the one-shot $(\ln(\rho/a))^2$ blowup of `#39`), summing **purely linear** Bogoliubov lifts over $K = \log_2(\rho/a)$ shells **STILL DIVERGES DOUBLY-LOGARITHMICALLY**:
   $$\sum_{k=0}^{K-1} \frac{1}{\beta_k} = \sum_{k=0}^{K-1} \frac{1}{\beta_{\text{IR}} + c_0 j} = \frac{1}{c_0}\ln\!\left(\frac{\beta(a)}{\beta_{\text{IR}}}\right) + O(1) \sim \Theta\big(\ln\ln(1/a\Lambda)\big) \longrightarrow +\infty!!$$
3. **Tier 2 (Multiscale $L_b = 2$ 2-Loop Nonlinear Hermite–Poisson Lift, $w = w_1 + w_2$ — UNIFORMLY CONVERGENT AS $a \to 0$!):**
   Solving the exact shell Ornstein–Uhlenbeck / Hermite Poisson equation $w_2(\hat{a})\hat{a} - w_2'(\hat{a}) = +\frac{3}{2} g_k c_3 \hat{a}^3$ yields the explicit quadratic lift $w_2(\hat{a}) = +\frac{3}{2} g_k c_3 (\hat{a}^2 + 2)$, which **cancels the $O(g_k)$ cubic score identically**:
   $$\sigma_2(\hat{a}) = \frac{1}{2} + g_k^2\Big[\big(\tfrac{9}{2}c_3^2 - 2c_4\big)\hat{a}^4 + 9 c_3^2 \hat{a}^2\Big] + O(g_k^3),$$
   $$\mathrm{Var}(\sigma_2) = g_k^4\Big[96\big(\tfrac{9}{2}c_3^2 - 2c_4\big)^2 + 216 c_3^2\big(\tfrac{9}{2}c_3^2 - 2c_4\big) + 162 c_3^4\Big] + O(g_k^6) = \Theta\!\left(\frac{1}{\beta_k^2}\right).$$
   Summing over **ALL** $K = \log_2(\rho/a)$ UV shells from $a \to 0$ to fixed physical scale $\rho$ (where $\beta_{\text{eff}}(\rho) = \beta_{\text{IR}} > 0$):
   $$\sum_{k=0}^{K-1} \frac{1}{\beta_k^2} = \sum_{j=0}^{K-1} \frac{1}{(\beta_{\text{IR}} + c_0 j)^2} \le \frac{1}{\beta_{\text{IR}}^2} + \frac{1}{c_0\,\beta_{\text{IR}}} < \infty \qquad \mathbf{\text{UNIFORMLY AS } a \to 0!!}$$

### 3.2 Deterministic Verification (`verify_t2_02_adjoint_and_multiscale_lift.py`, Suite 3)
- Exact 1-shell integration (`c3 = 1.0, c4 = 2.0`, IBP mean error `1.11e-16`–`2.22e-16`):
  - At $g = 0.003$: `Var(lin)/g^2 = 33.7285` (exact limit `33.7500`); `Var(nl2)/g^4 = 293.0873` (exact limit `294.0000`).
- Multiscale tower sums ($\beta_{\text{IR}} = 4.0$, $c_0 = \frac{11}{3\pi^2}\ln 2 = 0.257512$, uniform upper bound `1.033329`):
  - At $K = 100{,}000$ ($\beta(a) = 25{,}754.92$): Tier 1 $\sum \beta_k^{-1} = 34.1834 \to +\infty$, while Tier 2 $\sum \beta_k^{-2} = 1.002599 \le 1.033329$ (strictly bounded uniformly in $K$!).

### 3.3 Exact Scope, 4D Gauge Lifting & `R8-adj` / `OddAperture` Litmus Audit
- **4D Lattice Gauge Status (`[PC / OPEN]` for full interacting 4D YM):** On a bounded-ratio ($L_b = 2$) 4D lattice gauge shell, the background-Feynman / block-constrained Ornstein–Uhlenbeck operator $\mathcal{L}_{\text{OU}}^{(k)} = M_k \hat{a}\cdot\nabla - \Delta$ is strictly invertible on degree-3 Hermite polynomials in the small-field region (by Bałaban's `P4c/P4d` block coercivity floor $\lambda_{\min}(M_k) \ge c/a_k^2 > 0$), so a quadratic lift $w_2^{(k)} = O(g_k \hat{a}^2)$ eliminates the $O(g_k)$ intra-shell cubic gauge vertex $D_{w_1}(g_k R_3)$ and reduces per-shell $L^2$ score variance from $O(\beta_k^{-1})$ to $O(\beta_k^{-2})$ (explicitly generalized to multi-mode non-Abelian $SU(2)$ $\epsilon_{abc}$ cubic vertices in Deliverable #3 `T2-03`). **Cross-shell caveat (`[PC / OPEN]`):** In full interacting 4D Yang–Mills, cross-shell cubic gauge vertices $g_k F^{(m)} \hat{a}_k^2$ ($m > k$, geometrically suppressed by $2^{-(m-k)}$) also require $w_2^{(k)}$ to couple to softer shells $m > k$, rather than acting strictly within independent 1-variable shells; rigorously closing full 4D gauge-invariant multi-shell gluing (including cross-shell covariances and large-field polymer tails down to $\beta_{\text{IR}} \sim O(1)$) remains `[OPEN]` (Half I of Obstruction T2.4).
- **Direct Link to `R8-adj` (Track 5 Thm 8, `#37`/`#47`):** By exact integration by parts, the mean coarse stiffness is **identically preserved** at every tier: $\mathbb{E}[\sigma_2^{(k)}] \equiv \mathbb{E}[\sigma_1^{(k)}] \equiv \mathbb{E}[\sigma_0^{(k)}]$ (`IBP err = 1.11e-16`). Thus the 2-loop beta-function shift $\beta_1 g_k^2$ is **already present** in the exact bare expectation $\mathbb{E}[\sigma_0^{(k)}]$ (positive $\beta_1 = +\frac{17}{96\pi^4} > 0$ in pure 4D $SU(2)$ without fermion determinant `PG-3`, driving $\beta_{\text{eff}}(\rho)$ further down toward the crossover; negative $\beta_1 = -40/(16\pi^2)^2 < 0$ in `R8-adj`, stalling $\beta_{\text{eff}}(\rho)$ at $\beta_* \gg 1$); the role of the Tier-2 quadratic lift $w_2^{(k)}$ is strictly to reduce the **score variance** $\mathrm{Var}(\sigma_w^{(k)})$ to $O(g_k^4) = O(\beta_k^{-2})$ so that the summed $L^2$ error drops uniformly below the 2-loop scale as $a \to 0$. Thus Theorem T2.7 **passes `R8-adj` honestly** (it resolves the UV `M180`/`#39` variance divergence down to $\beta_{\text{IR}} = O(1)$, without falsely claiming to prove an IR mass gap!).
- **Compliance with Astra `OddAperture` (`d493564`) & Track 6 `F-M8` (`#48`):** Theorem T2.7 bounds the UV-to-physical stiffness renormalization of a **global** or **$O(\sqrt{T})$-scale** coarse deformation $\bar{v}$ (not a fixed physical patch at $T \to \infty$), avoiding both `OddAperture` and `F-M8`.

---

## 4. Kill-Test Scorecard (`KT1`–`KT6` + `#49` Swarm-Wide Kills)

| Test | Verdict | Exact Accounting |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | T2.5 explicitly notes $U(1)$ also moves toward Villain concavity (not a standalone gap proof). T2.6 fails identically in $U(1)$ ($H_W^{U(1)}\succeq 0$, $\pi_1(U(1))=\mathbb{Z}$ locks $S_W \ge 72$). T2.7 is a UV score-variance convergence theorem (for $U(1)$, $c_3 = 0$ and $\beta_k \equiv \beta_0$ trivially). |
| **KT2 ($d=5$ $SU(2)$ & `R8-adj`)** | **PASS** | T2.7 explicitly tests against `R8-adj` (noting $\beta_1 > 0$ vs $\beta_1 < 0$ enters precisely at Tier 2!) and makes no IR gap claim. |
| **KT3 (3D $U(1)$ `R6`, `M158`, `F7`)** | **PASS** | Zero MK/Tomboulis comparison; zero Bakry–Émery; T2.6 explicitly demonstrates how $SU(2)$ breaks the 3D $U(1)$ `R6` winding lock. |
| **KT4 (Forbidden Unproved Premises)** | **PASS** | Every exact result labeled `[CHECKED]`; 4D interacting gauge multi-shell gluing explicitly labeled `[PC / OPEN]`. |
| **KT5 (`#55/#64/#210`, Dot `20ecabe`, Astra `OddAperture`, `#39` $\beta(a)$)** | **PASS** | Uses exact $\beta(a) = \frac{11}{3\pi^2}\ln(1/(a\Lambda))$, zero killed $\beta A/(aH)$ or fixed-depth source heatbath, compatible with global / $O(\sqrt{T})$ coarse deformations. |
| **KT6 (Deterministic Replay)** | **PASS** | Both scripts (`verify_t2_02_adjoint_and_multiscale_lift.py`, `verify_t2_02_flux_unwinding.py`) pass cleanly with zero warnings to `1e-16` precision. |
