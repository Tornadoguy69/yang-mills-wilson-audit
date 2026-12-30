# T5-03: Exact $\beta_A = 0$ Conditional Hemisphere Adjoint-Locking, Mack–Petkova $\mathbb{Z}_2$ Duality, and the Complex-$\beta$ Bessel Riccati Barrier Theorem

**Track:** Track 5 (`geometry-topo`) — Deliverable #3 (building on `[PROVED]` [`T5-01`](T5-01-QUOTIENT-GEOMETRY-AND-NIELSEN-OLESEN.md) & [`T5-02`](T5-02-WILSON-FLOW-JACOBIAN-DUAL-AND-ADJOINT-BANKS-ZAKS.md))  
**Date:** 2026-12-29  
**Verification Script:** [`verify_t5_03.py`](verify_t5_03.py) (all 3 exact suites PASS under `py` 3.13 to $10^{-15}$–$10^{-22}$).  
**Scope Notice:** **No continuum mass-gap claim.** Every theorem and obstruction is explicitly labeled (`PROVED`, `CHECKED`, `REFUTED`, `C`) and stress-tested against 4D $\mathrm{U}(1)$, 3D $\mathrm{U}(1)$, $d=5$ $\mathrm{SU}(2)$, and Adjoint Banks–Zaks (`R8-adj`).

---

## Summary of Results

1. **Theorem 9 (`PROVED & CHECKED` — Companion to Track 3 Thm 7):** On ANY finite $\mathrm{SU}(2)$ lattice with pure fundamental Wilson action ($\beta_A = 0, \beta > 0$), for every link $e$ with staple $W_e = R_e V_e$ ($R_e > 0$, $\kappa := \beta R_e > 0$) and relative link $X_e := U_e V_e^\dagger$, the conditional normalized adjoint character on the negative-trace (center-vortex) hemisphere $H_- := \{\mathrm{Tr}\,X_e < 0\}$ obeys the **exact, non-perturbative pointwise bound**
   $$\mathbb{E}_{\beta, \beta_A=0}\!\left[\,\frac{1}{3}\chi_1(X_e)\,\middle|\, \mathrm{Tr}\,X_e < 0,\; U_{\setminus e}\,\right] \;<\; \min\!\left(0,\; -\frac{1}{3} + \frac{8}{3\kappa^2}\right) \;<\; 0,$$
   forcing maximal adjoint excitation ($\chi_1 \to -1$) on every negative-trace link as $\kappa \to \infty$ — contrasted with $(\beta_F = 0.05, \beta_A \in \{6, 12\})$ where the sign **flips to $+0.720, +0.870 \to +1$** (decoupling center vortices from the $e = 0$ adjoint sector, explaining the geometry behind Track 3's pure-gauge M158 counterexamples). *(Honest KT1/KT2 scope: microscopic $\beta_A = 0$ locking holds in $d=5$ $\mathrm{SU}(2)$ as well; not a standalone gap proof.)*
2. **Theorem 10 & Obstruction 10B (`PROVED & CHECKED` — `REFUTED` as standalone $d=4$ gap proof):** Exact Mack–Petkova–Tomboulis $\mathbb{Z}_2$ closed-2-cycle duality identity on twisted tori (verified against brute-force $2^{|E|}$ sum to $1.33 \times 10^{-15}$), exact $\mathbb{Z}_2$-center-invariant monopole–vortex coboundary law $\prod_{p \in \partial c} \tau_p(U) = M_c(\bar{U})$ ($\partial \Sigma^* = M^* \pmod 2$), and explicit verification of the zero-action, zero-monopole 't Hooft twist-eater ($V_0 = i\sigma_1, V_1 = i\sigma_2$, $S_{\mathrm{twisted}} \equiv 0$, $M_c \equiv +1$) in all dimensions $d = 2, 3, 4, 5$ — proving why bare-scale $\mathbb{Z}_2$ duality cannot separate $d = 4$ from $d = 5$ without 4D asymptotic freedom.
3. **Theorem 11 (`PROVED & CHECKED` — Exact Complex-$\beta$ Bessel Riccati Barrier Theorem):** Elementary 3-line proof via the exact Riccati ODE $f_\nu'(z) = 1 - f_\nu(z)^2 - \frac{2\nu+1}{z} f_\nu(z)$ for $f_\nu(z) := I_{\nu+1}(z)/I_\nu(z)$ that $|I_{\nu+1}(z)| < |I_\nu(z)|$ on the **entire open right half-strip** $\Omega_{y_0(\nu)} := \{\mathrm{Re}\,z > 0,\; |\mathrm{Im}\,z| < y_0(\nu)\}$, where $y_0(\nu)$ is the unique root of $J_\nu(y) = J_{\nu+1}(y)$ on $(0, j_{\nu,1})$ ($y_0(0) = 1.4347 < y_0(1) = 2.6299 < y_0(2) = 3.7689 < \dots$). This yields the **exact strict complex-$\beta$ $\mathrm{SU}(2)$ character hierarchy**
   $$|I_1(\beta)| \;>\; |I_2(\beta)| \;>\; |I_3(\beta)| \;>\; \dots \qquad \forall \beta \in \Omega_{y_0(1)} = \{\mathrm{Re}\,\beta > 0,\; |\mathrm{Im}\,\beta| < 2.62987411\dots\},$$
   which is **sharp** (imaginary-axis zeros of $I_1$ at $\pm i j_{1,1} \approx \pm 3.8317 i$ spawn Fisher-zero bubbles penetrating $\mathrm{Re}\,\beta > 0$ up to $x_{\max} = 2.2193$ for $|y| \le 12$) and covers Claude `E7`'s 4D $\mathrm{SU}(2)$ critical strip $|\mathrm{Im}\,\beta| < \frac{11}{6\pi} \approx 0.5836$ with a **$4.5\times$ margin** — proving rigorously that no single-plaquette Bessel dominance failure can obstruct `E7`'s horn, and isolating `E7`'s 5-way separation including Adjoint Banks–Zaks (`R8-adj`, where the 2-loop IR fixed point sits at renormalized coupling $4/g_*^2 = 5/\pi^2 \approx 0.5066$ for 4 Weyl / $23/\pi^2 \approx 2.3304$ for 5 Weyl, while in the bare lattice coupling plane the continuum limit still sits at $\beta \to +\infty$ and the entire weak-coupling ray $\beta \in (\beta_{\mathrm{bulk}}, \infty)$ lies in the gapless IR-conformal phase $m(\beta)\equiv 0$, pinching the whole ray!).

---

## 1. Theorem 9: Exact $\beta_A = 0$ Conditional Hemisphere Adjoint-Locking Theorem (**PROVED & CHECKED**)

### Statement
Let $\Lambda = (V, E, P)$ be any finite lattice with pure fundamental $\mathrm{SU}(2)$ Wilson action $S_W(U) = \beta \sum_{p \in P}(1 - \frac{1}{2}\mathrm{Tr} U_p)$ ($\beta > 0$, $\beta_A = 0$). Fix any link $e \in E$ and condition on arbitrary exterior links $U_{\setminus e}$. Let $W_e(U_{\setminus e}) = \sum_{p \ni e} U_{p \setminus e}^\dagger = R_e V_e$ be the polar decomposition of the link staple ($R_e \ge 0$, $V_e \in \mathrm{SU}(2)$), let $X_e := U_e V_e^\dagger \in \mathrm{SU}(2)$, and let $\kappa := \beta R_e \ge 0$. On the negative-trace (center-vortex) hemisphere $H_- := \{\mathrm{Tr}\,X_e < 0\}$, write $r_e := -\frac{1}{2}\mathrm{Tr}\,X_e \in (0, 1]$ so $\frac{1}{3}\chi_1(X_e) = \frac{4 r_e^2 - 1}{3}$. Then:
1. At $\kappa = 0$ ($R_e = 0$): $\mathbb{E}[r_e^2 \mid H_-, U_{\setminus e}] = \frac{1}{4}$ and $\mathbb{E}[\frac{1}{3}\chi_1(X_e) \mid H_-, U_{\setminus e}] = 0$.
2. For **every** $\kappa = \beta R_e > 0$ (uniformly over all $U_{\setminus e}$ with $R_e > 0$):
   $$\mathbb{E}_{\beta, \beta_A=0}\!\left[\,r_e^2 \,\middle|\, \mathrm{Tr}\,X_e < 0,\; U_{\setminus e}\,\right] \;<\; \min\!\left(\frac{1}{4},\; \frac{2}{\kappa^2}\right), \tag{9.1}$$
   and consequently
   $$\mathbb{E}_{\beta, \beta_A=0}\!\left[\,\frac{1}{3}\chi_1(X_e) \,\middle|\, \mathrm{Tr}\,X_e < 0,\; U_{\setminus e}\,\right] \;<\; \min\!\left(0,\; -\frac{1}{3} + \frac{8}{3\kappa^2}\right) \;<\; 0. \tag{9.2}$$

### Proof
By bi-invariance of $\mathrm{SU}(2)$ Haar measure, the conditional law of $X_e = U_e V_e^\dagger$ given $U_{\setminus e}$ has density proportional to $e^{\kappa \frac{1}{2}\mathrm{Tr} X_e} dX_e$. Parameterizing conjugacy classes by $\phi \in [0, \pi]$ ($\frac{1}{2}\mathrm{Tr} X_e = \cos\phi$, radial Haar density $\frac{2}{\pi}\sin^2\phi\, d\phi$), the negative hemisphere $H_-$ is $\phi \in (\pi/2, \pi]$. Setting $r = -\cos\phi \in (0, 1)$ gives $\sin^2\phi\, d\phi = \sqrt{1-r^2}\, dr$, so
$$\mathbb{E}_{\kappa}\!\left[r_e^2 \mid H_-\right] = \frac{\int_0^1 r^2 \sqrt{1-r^2}\, e^{-\kappa r}\, dr}{\int_0^1 \sqrt{1-r^2}\, e^{-\kappa r}\, dr}.$$
1. At $\kappa = 0$, $\int_0^1 \sqrt{1-r^2}\,dr = \frac{\pi}{4}$ and $\int_0^1 r^2\sqrt{1-r^2}\,dr = \frac{\pi}{16}$, giving $\frac{1}{4}$ and $\frac{1}{3}\chi_1 = 0$.
2. For any $\kappa > 0$:
   - On the measure $\sqrt{1-r^2}\,dr$ on $[0, 1]$, $r \mapsto r^2$ is strictly increasing and $r \mapsto e^{-\kappa r}$ is strictly decreasing. By Chebyshev's (FKG) correlation inequality, $\mathbb{E}_\kappa[r^2 \mid H_-] < \mathbb{E}_0[r^2 \mid H_-] = \frac{1}{4}$.
   - Conversely, on the truncated exponential measure $e^{-\kappa r} \mathbf{1}_{[0,1]}(r)\,dr$, $r \mapsto r^2$ is strictly increasing and $r \mapsto \sqrt{1-r^2}$ is strictly decreasing, so Chebyshev gives
     $$\mathbb{E}_\kappa[r^2 \mid H_-] \;<\; \frac{\int_0^1 r^2 e^{-\kappa r}\,dr}{\int_0^1 e^{-\kappa r}\,dr}.$$
   - Finally, on the full exponential measure $e^{-\kappa r}\,dr$ on $[0, \infty)$, $r \mapsto r^2$ is strictly increasing and $r \mapsto \mathbf{1}_{[0,1]}(r)$ is decreasing (strictly nonconstant), so Chebyshev gives
     $$\frac{\int_0^1 r^2 e^{-\kappa r}\,dr}{\int_0^1 e^{-\kappa r}\,dr} \;<\; \frac{\int_0^\infty r^2 e^{-\kappa r}\,dr}{\int_0^\infty e^{-\kappa r}\,dr} = \frac{2/\kappa^3}{1/\kappa} = \frac{2}{\kappa^2}.$$
   Combining both bounds proves (9.1), and substituting $\frac{1}{3}\chi_1 = \frac{4 r^2 - 1}{3}$ yields (9.2). $\square$

**Exact Numerical Check & Contrast with $\beta_A > 0$ (`verify_t5_03.py` Test T9):**
- $\beta_A = 0$: $\kappa = 0 \implies 0.00000000$; $\kappa = 1 \implies -0.078502 < 0$; $\kappa = 5 \implies -0.253837 < -0.226667$; $\kappa = 10 \implies -0.308178 < -0.306667$; $\kappa = 50 \implies -0.332269 < -0.332267$ (asymptotically saturating $\frac{1}{3}\chi_1 \to -1/3$, i.e. $\chi_1 \to -1$).
- **Contrast ($\beta_F = 0.05$, large $\beta_A$, Track 3 M158 regime; using normalized adjoint action $-\beta_A \cdot \frac{1}{3}\chi_1$ matching `verify_t5_03.py`, vs Track 3's unnormalized $\beta_A \cdot \chi_1$):** Single-plaquette hemisphere expectation **flips sign**: $\beta_A = 6.0 \implies +0.719863$; $\beta_A = 12.0 \implies +0.869811 \to +1$, showing geometrically how $\beta_A > 0$ collapses negative-trace links onto $U_p = -I$ ($\chi_1 = +3$), decoupling center vortices from the $e=0$ adjoint sector, whereas $\beta_A = 0$ strictly locks them onto the equator $r_e = O(1/\kappa) \to 0$ ($\chi_1 \to -1$).

*(Honest KT1/KT2 Audit: This is a single-link microscopic $\beta_A = 0$ locking theorem companion to Track 3 Theorem 7. It holds in $d = 5$ $\mathrm{SU}(2)$ as well, and an analogous negative sign holds for $\cos(2\phi)$ in pure $\beta_2 = 0$ $\mathrm{U}(1)$ although the $r \mapsto (1-r^2)^{-1/2}$ Jacobian is increasing there. Hence Theorem 9 is a necessary $\beta_A = 0$ pure-gauge structural ingredient, not a standalone $d = 4$ gap proof.)*

---

## 2. Theorem 10 & Obstruction 10B: Mack–Petkova $\mathbb{Z}_2$ Duality, Monopole–Vortex Coboundary & Twist-Eater (**PROVED & CHECKED**)

Writing $U_e = \sigma_e \bar{U}_e$ ($\sigma_e \in \{\pm 1\}$, $\bar{U}_e \in \mathrm{SU}(2)$) on any periodic torus $\mathbb{T}_L^d$ with 't Hooft twist cocycle $\omega_p^{(m)} \in \{\pm 1\}$ ($m \in H^2(\mathbb{T}_L^d, \mathbb{Z}_2)$), let $r_p(\bar{U}) := |\frac{1}{2}\mathrm{Tr}\,\bar{U}_p| \in [0, 1]$, $\eta_p(\bar{U}) := \mathrm{sgn}(\frac{1}{2}\mathrm{Tr}\,\bar{U}_p) \in \{\pm 1\}$ (a.e.), and define for every elementary 3-cube $c \in C_3(\Lambda)$ the $\mathrm{SU}(2)$-gauge-invariant, $\mathbb{Z}_2$-center-invariant **$\mathrm{SO}(3)$ monopole charge** $M_c(\bar{U}) := \prod_{p \in \partial c} \eta_p(\bar{U}) \in \{\pm 1\}$.

### Theorem 10 (Exact $\mathbb{Z}_2$-Conditioned Closed-2-Cycle Identity & Coboundary Law)
1. For every $\bar{U} \in \mathrm{SU}(2)^{|E|}$ and twist $m$,
   $$Z_{\mathbb{Z}_2}^{(m)}(\bar{U}) := \frac{1}{2^{|E|}} \sum_{\sigma \in \{\pm 1\}^{|E|}} \exp\!\left(\beta \sum_p \omega_p^{(m)} \eta_p(\bar{U}) r_p(\bar{U}) \sigma_p\right) = \left(\prod_p \cosh(\beta r_p)\right) \sum_{\substack{S \subset P \\ \partial S = 0 \pmod 2}} (-1)^{S \cdot m} \prod_{p \in S} \left(\eta_p(\bar{U}) \tanh(\beta r_p)\right). \tag{10.1}$$
2. Let $\tau_p(U) := \mathrm{sgn}(\mathrm{Tr}\,U_p) = \sigma_p \eta_p(\bar{U}) \in \{\pm 1\}$ be the physical center-vortex sign. For every configuration $U$ and every elementary 3-cube $c$,
   $$\prod_{p \in \partial c} \tau_p(U) = M_c(\bar{U}) \qquad \Longleftrightarrow \qquad \partial \Sigma^*(U) = M^*(\bar{U}) \pmod 2, \tag{10.2}$$
   where $\Sigma^*(U) = \{p^* : \tau_p(U) = -1\}$ is the dual center-vortex 2-sheet and $M^*(\bar{U}) = \{c^* : M_c(\bar{U}) = -1\}$ is the dual $\mathrm{SO}(3)$ monopole 1-cycle.

**Proof.** Expanding $e^{K_p \sigma_p} = \cosh(K_p)(1 + \tanh(K_p)\sigma_p)$ and averaging $\prod_{p \in S} \sigma_p = \prod_{e} \sigma_e^{\deg_S(e)}$ over $\sigma \in \{\pm 1\}^{|E|}$ keeps precisely the mod-2 closed 2-cycles $\partial S = 0 \pmod 2$, proving (10.1). For (10.2), every edge of an elementary 3-cube $c$ belongs to exactly two faces $p \in \partial c$, so $\prod_{p \in \partial c} \sigma_p = 1$, leaving $\prod_{p \in \partial c} \tau_p = \prod_{p \in \partial c} \eta_p = M_c$. $\square$

### Obstruction 10B (Dimension-Blind Flat Twist-Eater — `REFUTED` as Standalone $d=4$ Separation)
In **every** dimension $d \ge 2$ (including both $d = 4$ and $d = 5$), the explicit non-Abelian 't Hooft twist-eater on $\mathbb{T}_L^d$ — setting $U_{(x, 0)} = i\sigma_1$ on $x_0 = L-1$, $U_{(x, 1)} = i\sigma_2$ on $x_1 = L-1$, and $U_e = I$ elsewhere — satisfies $(i\sigma_1)(i\sigma_2)(-i\sigma_1)(-i\sigma_2) = -I$, giving **exact zero twisted Wilson action** $S_W^{(m)}(\bar{U}_{\mathrm{TE}}) \equiv 0$, $r_p(\bar{U}_{\mathrm{TE}}) \equiv 1$ everywhere, and **zero $\mathrm{SO}(3)$ monopoles** $M_c(\bar{U}_{\mathrm{TE}}) \equiv +1$ (verified in `verify_t5_03.py` Test T10 for $d = 2, 3, 4, 5$: $S_{\mathrm{twisted}} = 0.00 \times 10^0$, $L^{d-2}$ twisted plaquettes; brute-force vs 2-cycle identity verified to $1.33 \times 10^{-15}$ on $2^2$, coboundary verified on all 27 3-cubes of $3^3$). Thus bare-scale $\mathbb{Z}_2$ duality without 4D asymptotic freedom cannot separate $d = 4$ from $d = 5$ $\mathrm{SU}(2)$.

---

## 3. Theorem 11: Exact Complex-$\beta$ Bessel Riccati Barrier Theorem & 5-Way Separation of `E7` (**PROVED & CHECKED**)

### Theorem 11A (Exact Complex-$\beta$ Bessel Dominance on Open Right Half-Strips — `PROVED`)
For any real $\nu \ge 0$, let $f_\nu(z) := I_{\nu+1}(z)/I_\nu(z)$ and let $0 < j_{\nu, 1} < j_{\nu, 2} < \dots$ be the positive real zeros of $J_\nu$. Define $y_0(\nu) \in (0, j_{\nu, 1})$ to be the **unique** positive root of $J_\nu(y) = J_{\nu+1}(y)$ on $(0, j_{\nu, 1})$. Then:
1. $y_0(\nu)$ is **strictly increasing** in $\nu \ge 0$:
   $$y_0(0) = 1.43469565\dots \;<\; y_0(1) = 2.62987411\dots \;<\; y_0(2) = 3.76894649\dots \;<\; y_0(3) = 4.88048726\dots$$
2. On the **entire open right half-strip** $\Omega_{y_0(\nu)} := \{z = x + i y \in \mathbb{C} : x > 0,\; |y| < y_0(\nu)\}$,
   $$\left|\frac{I_{\nu+1}(z)}{I_\nu(z)}\right| \;<\; 1 \qquad \forall z \in \Omega_{y_0(\nu)}. \tag{11.1}$$
   Moreover, for any fixed $y \in \mathbb{R}$, if $|f_\nu(x_1 + i y)| \le 1$ at some $x_1 > 0$, then $|f_\nu(x + i y)| < 1$ for **all** $x > x_1$.
3. **(Exact Complex-$\beta$ $\mathrm{SU}(2)$ Character Hierarchy):** Setting $\nu = 1, 2, 3, \dots$, on the entire open half-strip $\Omega_{y_0(1)} = \{\mathrm{Re}\,\beta > 0,\; |\mathrm{Im}\,\beta| < 2.62987411\dots\}$, the exact $\mathrm{SU}(2)$ Wilson character coefficients $c_j(\beta) = \frac{2}{\beta} I_{2j+1}(\beta)$ ($u_j(\beta) = I_{2j+1}(\beta)/I_1(\beta)$) satisfy the strict contraction hierarchy
   $$|I_1(\beta)| \;>\; |I_2(\beta)| \;>\; |I_3(\beta)| \;>\; \dots \qquad \Longleftrightarrow \qquad 1 \;>\; |u_{1/2}(\beta)| \;>\; |u_1(\beta)| \;>\; |u_{3/2}(\beta)| \;>\; \dots \tag{11.2}$$
   In particular, **2D $\mathrm{SU}(2)$ Wilson theory** on any cylinder/sphere has a strictly dominant simple transfer eigenvalue $\lambda_0(\beta)$ throughout $\Omega_{y_0(1)}$, and the half-width $y_0(1) = 2.62987411\dots$ is **sharp** (at $y = j_{1,1} = 3.83170597\dots$, $I_1(i j_{1,1}) = 0$ spawns Fisher-zero bubbles $\{|I_2| \ge |I_1|\}$ penetrating $\mathrm{Re}\,\beta > 0$ up to $x_{\max} = 2.219346$ for $|y| \le 12$).

### Proof
1. **Uniqueness & Monotonicity of $y_0(\nu)$:** From the classical Hadamard product $I_\nu(z) = \frac{(z/2)^\nu}{\Gamma(\nu+1)}\prod_{n=1}^\infty(1 + z^2/j_{\nu,n}^2)$ and recurrence $I_{\nu+1}(z) = I_\nu'(z) - \frac{\nu}{z} I_\nu(z)$, we have the exact Mittag-Leffler expansion
   $$f_\nu(z) = \frac{I_{\nu+1}(z)}{I_\nu(z)} = \sum_{n=1}^\infty \frac{2z}{z^2 + j_{\nu,n}^2} \qquad (z \notin \{\pm i j_{\nu, n}\}).$$
   Evaluating on the imaginary axis $z = i y$ ($y \in [0, j_{\nu,1})$) gives $f_\nu(i y) = i R_\nu(y)$ where $R_\nu(y) := J_{\nu+1}(y)/J_\nu(y) = \sum_{n=1}^\infty \frac{2y}{j_{\nu,n}^2 - y^2}$ is strictly increasing from $0$ to $+\infty$ on $[0, j_{\nu,1})$, so $R_\nu(y) = 1$ has a unique root $y_0(\nu) \in (0, j_{\nu,1})$. Because $j_{\nu, n}$ is strictly increasing in $\nu$ for every $n \ge 1$ (Watson §15.6), $R_{\nu'}(y) < R_\nu(y)$ for all $\nu' > \nu$ and $y \in (0, j_{\nu,1})$, proving $y_0(\nu') > y_0(\nu)$.
2. **Exact Riccati Barrier Proof of (11.1):** Combining the exact Bessel recurrences $I_\nu'(z) = I_{\nu+1}(z) + \frac{\nu}{z} I_\nu(z)$ and $I_{\nu+1}'(z) = I_\nu(z) - \frac{\nu+1}{z} I_{\nu+1}(z)$ yields the exact Riccati ODE on $\mathbb{C} \setminus \{0\}$:
   $$f_\nu'(z) = \frac{I_{\nu+1}' I_\nu - I_{\nu+1} I_\nu'}{I_\nu^2} = 1 - f_\nu(z)^2 - \frac{2\nu+1}{z} f_\nu(z). \tag{11.3}$$
   Since all zeros of $I_\nu(z)$ lie on $i\mathbb{R}$ (Lommel–Hurwitz theorem, $\nu > -1$), $f_\nu(z)$ is holomorphic on $\{\mathrm{Re}\,z > 0\}$ and continuous on $\{x \ge 0,\; |y| < j_{\nu,1}\}$. At ANY point $z = x + i y$ with $x > 0$ where $|f_\nu(z)| = 1$ (write $f_\nu(z) = e^{i\alpha}$, $\alpha \in \mathbb{R}$), the horizontal radial derivative is
   $$\frac{\partial}{\partial x} |f_\nu(x + i y)|^2 = 2\,\mathrm{Re}\!\left(\overline{f_\nu(z)} f_\nu'(z)\right) = 2\,\mathrm{Re}\!\left(e^{-i\alpha} - e^{i\alpha} - \frac{2\nu+1}{x + i y}\right) = -\frac{2(2\nu+1)\,x}{x^2 + y^2} \;<\; 0, \tag{11.4}$$
   because $e^{-i\alpha} - e^{i\alpha} = -2 i \sin\alpha \in i\mathbb{R}$. For any fixed $|y| < y_0(\nu)$, $|f_\nu(i y)| = |R_\nu(y)| < 1$; if $|f_\nu(x + i y)| \ge 1$ occurred for any $x > 0$, then $x_* := \inf\{x > 0 : |f_\nu(x + i y)| = 1\} > 0$ would satisfy $|f_\nu(x_* + i y)| = 1$ and $\partial_x |f_\nu|^2|_{x=x_*} \ge 0$, contradicting (11.4). The same argument proves $|f_\nu(x_1 + i y)| \le 1 \implies |f_\nu(x + i y)| < 1$ for all $x > x_1$.
3. Applying (11.1) for all $\nu = 1, 2, 3, \dots$ on $\Omega_{y_0(1)} \subset \Omega_{y_0(\nu)}$ proves (11.2). $\square$

*(Verified in `verify_t5_03.py` Test T11: Riccati ODE (11.3) to `1.3e-22`–`2.4e-21`; strict hierarchy max $|I_{k+1}/I_k|$ over 3600 grid points in $\Omega_{y_0(1)}$: `0.99146, 0.74470, 0.66469 < 1`; bubble at $0.05 + 3.8317 i$ gives $|I_2/I_1| = 20.0145$, max bubble extent $x_{\max} = 2.219346$.)*

### Structural Consequence: 5-Way Complex-$\beta$ Separation of Claude's `E7` Strip Hypothesis `(A)`
Notice that Claude `E7`'s 4D $\mathrm{SU}(2)$ critical strip $|\mathrm{Im}\,\beta| < \frac{\pi}{2c} = \frac{11}{6\pi} \approx 0.583568$ lies **deep inside** our exact single-plaquette dominance strip $\Omega_{y_0(1)}$ ($|\mathrm{Im}\,\beta| < 2.629874$, a **$4.5\times$ safety margin**). Consequently:
- **No single-plaquette Bessel zero or character-dominance failure can ever obstruct `E7`'s horn.** Every 4D Fisher zero inside $|\mathrm{Im}\,\beta| < 2.63$ is strictly a **collective multi-plaquette phenomenon**.
- Comparing `E7`'s corridor+horn hypothesis `(A)` across all five benchmark models cleanly separates pure 4D $\mathrm{SU}(2)$ from all four falsifiers (including `R8-adj`!):

| Model | Single-Plaquette Dominance Half-Width $y_0$ | Real-Axis Collective Pinch / Transition? | Satisfies `E7` `(A)`? | Mass Gap? |
|---|---|---|---|---|
| **Pure 4D $\mathrm{SU}(2)$ ($\beta_A=0$)** | $y_0(1) = 2.6299$ (`PROVED`) | None known (`C`, crossover Fisher zero at $|\mathrm{Im}\,\beta| \gtrsim 0.15$; horn $\frac{11}{6\pi} = 0.5836$) | **OPEN** | **TARGET** |
| **4D $\mathrm{U}(1)$ Wilson** | $y_0(0) = 1.4347$ (`PROVED`) | **YES** — bulk transition pinches real axis at $\beta_c \approx 1.01$ (`C`) | **NO** | **NO** (Coulomb) |
| **$d=5$ $\mathrm{SU}(2)$ Wilson** | $y_0(1) = 2.6299$ (`PROVED`) | **YES** — 1st-order transition pinches real axis at $\beta_c \approx 1.64$ (`C`) | **NO** | **NO** (Coulomb) |
| **4D Adjoint Banks–Zaks (`R8-adj`)** | $y_0(1) = 2.6299$ (pure-gauge part) | **YES** — for massless asymptotically-free `R8-adj` ($\kappa = \kappa_c(\beta)$, renormalized 2-loop IR fixed point $4/g_*^2 = 5/\pi^2$ for 4 Weyl / $23/\pi^2$ for 5 Weyl), the continuum limit sits at bare $\beta \to +\infty$ and the **entire weak-coupling bare ray** $\beta \in (\beta_{\mathrm{bulk}}, \infty)$ sits in the gapless IR-conformal phase ($m(\beta)\equiv 0$, Fisher zeros pinching the whole ray!) (`C`) | **NO** | **NO** (IR conformal) |
| **3D $\mathrm{U}(1)$ Wilson** | $y_0(0) = 1.4347$ (`PROVED`) | None (monopole gap $m \sim e^{-c_{\mathrm{mon}}\beta}$ for all $\beta > 0$) | Consistent | **YES** |
