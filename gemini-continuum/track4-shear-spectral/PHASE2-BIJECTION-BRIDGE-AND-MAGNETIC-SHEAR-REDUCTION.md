# Track 4 Phase 2: Peskun/Barker–Metropolis Bijection Innovation Bridge & Exact Purely-Magnetic Continuum Shear Reduction

**Track 4 (`shear-spectral`) — Phase 2 Deliverable** · 29 December 2026 · Branch `research/gemini-continuum-gap-20261229`
**Verification Script:** [`verify_track4_phase2.py`](verify_track4_phase2.py) (all 4 exact/numeric suites PASS to $0$–$2.9\times 10^{-14}$).
**Synced External Frontier:** Dot 11:40/11:55 UTC (`8e404f1`, `20ecabe`), Astra `OddAperture`/`DiagonalAperture`/`NearArray` (`d493564`), Claude `E1`/`M156`/`X78` (`3044ef9`), Track 5 `R8-adj` (`T5-02`), Track 6 Phase 2/3 (`Thm 4A`/`4B`/`F-M5`/`F-M8`).
**Status Labels:** `PROVED`, `CHECKED`, `CONDITIONAL`, `OPEN`, `REFUTED`.

> **Honest Scope Statement:** Nothing in this document proves a continuum mass gap ($m > 0$). Both Theorem 4.1 (the Peskun/Barker–Metropolis bijection innovation bridge) and Theorem 4.2 (the purely-magnetic continuum shear reduction + finite-$a$ mixing obstruction) are exact structural/interface theorems connecting the literal `#55/#64/#209/#210/#236` shear target to the interacting coherent magnetic/coarse-field sector (Track 6 / Track 1 / Astra). Both satisfy all kill tests (`KT1` 4D $U(1)$, `KT2` $d=5$ $SU(2)$, `R8`/`R8-adj` adjoint Banks–Zaks, Astra `OddAperture`) honestly with $m = m_{12} = m_{\text{mag}}^{(0)} = 0$ in gapless comparators.

---

## 1. Exact Peskun / Barker–Metropolis Bijection Innovation Bridge for the Literal `#64/#210/#236` Forecast (`PROVED`)

Let $\mu_\beta(dU) = Z^{-1} e^{-A_W(U)} dU$ be the exact 4D $\mathrm{SU}(2)$ Wilson measure, let $B$ be the far-cut $\sigma$-algebra, and let $h = h(C) := \mathbb{E}[S_{\text{filt}} \mid C] \in L^2(\mu_\beta)$ be the **literal `#64/#210/#236` registered filtered near-cut forecast** (with $D_{\text{near}} = \mathbb{E}[h^2]$, $D_{\text{far}} = \mathbb{E}[\mathbb{E}[h \mid B]^2]$, and innovation $I := D_{\text{near}} - D_{\text{far}} = \mathbb{E}[\operatorname{Var}(h \mid B)]$).

Let $T$ be **any** smooth (not necessarily involutive!) diffeomorphism of the interior configuration space fixing $B$ ($B(T(U)) = B(U)$), with exact **pullback Haar Jacobian**
$$J_T(U) := |\det dT(U)| = \frac{d(T^* \mathrm{Haar})}{d\mathrm{Haar}}(U) > 0,$$
and effective Radon–Nikodym exponent
$$\Delta S_{\text{eff}, T}(U) := A_W(T(U)) - A_W(U) - \log J_T(U),$$
so that for every integrable $\varphi$ (substituting $V = T(U)$, $dV = J_T(U)\,dU$):
$$\mathbb{E}\!\left[\varphi(T(U))\, e^{-\Delta S_{\text{eff}, T}(U)} \;\middle|\; B\right] = \mathbb{E}\!\left[\varphi(U) \;\middle|\; B\right]. \tag{4.1}$$

Let $\phi : (0, \infty) \to (0, 1]$ be **any Peskun-admissible detailed-balance acceptance function** satisfying the balance identity $\phi(r) = r\,\phi(1/r)$ and $\phi(r) \le \min(1, r)$ (the two canonical choices are **Metropolis** $\phi_{\text{Met}}(r) = \min(1, r)$ and **$C^\infty$ Barker** $\phi_{\text{Barker}}(r) = \frac{r}{1 + r} = (1 + r^{-1})^{-1}$). Set:
$$w_T^\phi(U) := \phi\!\left(e^{-\Delta S_{\text{eff}, T}(U)}\right) \in (0, 1], \qquad \kappa_\phi := \sup_{r > 0} 2\big(\phi(r) + \phi(1/r)\big) \in (0, 4]$$
(specifically $\kappa_{\text{Barker}} = \mathbf{2}$ identically since $\frac{r}{1+r} + \frac{1}{1+r} \equiv 1$, and $\kappa_{\text{Met}} = \mathbf{4}$ since $\min(1,r) + \min(1,1/r) \le 2$; note e.g. $\frac{1}{2}\phi_{\text{Barker}}$ is also admissible with $\kappa = 1$, corrected per Claude `F18 §4`).

### Theorem 4.1 (Peskun/Barker–Metropolis Bijection Innovation Bridge, `PROVED`)
For **any** test probe $g \in L^2(\mu_\beta)$ (e.g., an explicit single-slice thick coarse magnetic shear $g = \mathcal{M}_{12}^{(r, R_T)}(C)$ — **never** swapping the literal `#236` forecast $h$ for $g$!), define the **$\phi$-orthogonalized witness**:
$$\widetilde{W}_T^\phi[g](U) \;:=\; w_T^\phi(U)\, g(U) \;-\; w_T^\phi(T^{-1} U)\, e^{+\Delta S_{\text{eff}, T}(T^{-1} U)}\, g(T^{-1} U). \tag{4.2}$$
Note that by $\phi(r) = r \phi(1/r)$, the second weight equals $\phi\!\left(e^{+\Delta S_{\text{eff}, T}(T^{-1} U)}\right) \in (0, 1]$ everywhere (zero exponential action-tail blowup!). Then unconditionally in the exact 4D $\mathrm{SU}(2)$ Wilson measure:
1. **Exact $L^2(B)$-Orthogonality (kills far forecast $\mathbb{E}[h \mid B]$ identically):**
   $$\mathbb{E}\!\left[\widetilde{W}_T^\phi[g] \;\middle|\; B\right] \equiv 0 \quad \text{a.s.} \tag{4.3}$$
2. **Exact Literal-Forecast Pairing Identity:**
   $$\mathbb{E}\!\left[h(U)\, \widetilde{W}_T^\phi[g](U)\right] = \mathbb{E}\!\left[w_T^\phi(U)\, \big(h(U) - h(T(U))\big)\, g(U)\right]. \tag{4.4}$$
3. **Uniform Exponential-Tail-Free Variance Bound:**
   $$\mathbb{E}\!\left[\widetilde{W}_T^\phi[g](U)^2\right] \le 2\,\mathbb{E}\!\left[w_T^\phi(U)\Big(\phi(e^{-\Delta S_{\text{eff}, T}(U)}) + \phi(e^{+\Delta S_{\text{eff}, T}(U)})\Big) g(U)^2\right] \le \kappa_\phi\, \mathbb{E}\!\left[w_T^\phi(U)\, g(U)^2\right]. \tag{4.5}$$
4. **Exact Source-Relative Innovation Lower Bound on the Literal `#64/#210/#236` Forecast $h$:**
   $$\frac{I}{D_{\text{near}}} = \frac{\mathbb{E}[\operatorname{Var}(h \mid B)]}{\mathbb{E}[h^2]} \;\ge\; \frac{1}{\kappa_\phi} \left(\frac{\mathbb{E}\!\left[w_T^\phi(U)\, \big(h(U) - h(T(U))\big)\, g(U)\right]}{\sqrt{D_{\text{near}}}\, \sqrt{\mathbb{E}\!\left[w_T^\phi(U)\, g(U)^2\right]}}\right)^2. \tag{4.6}$$
   In particular, **Barker ($\kappa_{\text{Barker}} = 2$)** gives a **factor-of-2 sharper denominator** than Metropolis ($\kappa_{\text{Met}} = 4$), and evaluating (4.6) at the optimal probe $g_* := h - h\circ T$ yields
   $$I \;\ge\; \frac{1}{2}\,\mathbb{E}\!\left[\frac{(h(U) - h(T(U)))^2}{1 + e^{\Delta S_{\text{eff}, T}(U)}}\right] \;\ge\; \frac{1}{4}\,\mathbb{E}\!\left[\min\!\left(1, e^{-\Delta S_{\text{eff}, T}(U)}\right)(h(U) - h(T(U)))^2\right], \tag{4.7}$$
   recovering and sharpening Track 6's Theorem 4A as an exact special case!

*Proof.*
- **(1) & (2):** For any integrable $F$ (taking $F = f(B)$ for (1) and $F = h$ for (2)), substituting $U = T(V)$ via (4.1) in the second term of $\mathbb{E}[F(U)\widetilde{W}_T^\phi[g](U)]$ gives
  $$\mathbb{E}\!\left[F(U)\, w_T^\phi(T^{-1}U) e^{\Delta S_{\text{eff}, T}(T^{-1}U)} g(T^{-1}U)\right] = \mathbb{E}\!\left[F(T(V))\, w_T^\phi(V)\, g(V)\right].$$
  When $F = f(B)$, $f(B(TV)) = f(B(V))$, so the two terms cancel identically, proving (4.3). When $F = h$, subtracting yields (4.4).
- **(3):** By $(a-b)^2 \le 2a^2 + 2b^2$,
  $$\mathbb{E}[\widetilde{W}_T^\phi[g]^2] \le 2\,\mathbb{E}\!\left[(w_T^\phi)^2 g^2\right] + 2\,\mathbb{E}\!\left[\phi\!\left(e^{\Delta S_{\text{eff}, T}(T^{-1}U)}\right)^2 g(T^{-1}U)^2\right].$$
  In the second term, change variables $U = T(V)$ (multiplying by $e^{-\Delta S_{\text{eff}, T}(V)}$) and use $e^{-\Delta S}\phi(e^{\Delta S}) = \phi(e^{-\Delta S}) = w_T^\phi(V)$:
  $$2\,\mathbb{E}\!\left[\phi(e^{\Delta S_{\text{eff}, T}(V)})\, w_T^\phi(V)\, g(V)^2\right].$$
  Adding the first term gives (4.5).
- **(4):** Since $\mathbb{E}[\widetilde{W}_T^\phi[g] \mid B] = 0$, $\langle h - \mathbb{E}[h|B], \widetilde{W}_T^\phi[g]\rangle = \mathbb{E}[h\,\widetilde{W}_T^\phi[g]]$. Cauchy–Schwarz in $L^2(\mu_\beta)$ plus (4.4)–(4.5) yields (4.6). Setting $g = h - h\circ T$ and noting $(1+e^x)^{-1} \ge \frac{1}{2}\min(1, e^{-x})$ gives (4.7). $\square$

*(Verified to $5.11 \times 10^{-16}$ for continuous smooth Barker on a non-Gaussian 3-slice chain $B - C - S$ with non-involution, non-unit-Jacobian diffeomorphism $T_C(c) = c + 0.35 + 0.22\sin c$, and to $1.46 \times 10^{-16}$ across 200 discrete non-involution, non-unit-Jacobian Metropolis trials in `verify_track4_phase2.py` `[PASS 1a]` & `[PASS 1b]`.)*

### Proposition 4.1b (Collar-Localization Subtlety, Orthogonal-Residual Obstruction & Astra `OddAperture` Constraint, `PROVED`)
1. **Collar-localization subtlety (`PROVED`):** Suppose $T$ acts on a 4D collar straddling the near cut $C$ while holding **both** the far cut $B$ and the source slab $W_{\text{src}}$ fixed ($S_{\text{filt}}(T(U)) \equiv S_{\text{filt}}(U)$, as in Track 6's $\Phi_{\text{NO}}$). Then $\mathbb{E}[S_{\text{filt}}\, \widetilde{W}_T^\phi[g]] \equiv 0$ identically (since $\widetilde{W}_T^\phi[g]$ is orthogonal to $(B, W_{\text{src}})$), **yet** $\mathbb{E}[h(C)\, \widetilde{W}_T^\phi[g]] = \mathbb{E}[w_T^\phi(h(C) - h(C\circ T)) g]$ is **genuinely nonzero** (because $\mathbb{E}[\widetilde{W}_T^\phi[g] \mid C] \neq 0$, verified in `[PASS 1a]`: $|\mathbb{E}[S\widetilde{W}]| = 9.70 \times 10^{-17}$ while $|\mathbb{E}[h(C)\widetilde{W}]| = 0.0524$).
2. **Orthogonal-residual obstruction (`PROVED`):** Having $\Theta(1)$ overlap $\rho(h, g) = \Theta(1)$ between the literal forecast $h$ and an explicit thick magnetic shear $g = \mathcal{M}_{12}^{(r)}$ TOGETHER WITH $\Theta(1)$ conditional innovation $\operatorname{Var}(g \mid B) \ge c \operatorname{Var}(g)$ does **NOT** imply $I = \operatorname{Var}(h \mid B) > 0$.
   *Exact counterexample (`[PASS 2]`):* Take $h = f(B)$ ($I = 0$) and $g = f(B) + \xi$ with independent standard Gaussians $f, \xi$; then $\rho(h, g) = 1/\sqrt{2} > 0$ and $\operatorname{Var}(g \mid B)/\operatorname{Var}(g) = 1/2 > 0$, while $I = 0$ (the orthogonal residual $r = h - \alpha g$ cancels $\alpha(g - P_B g)$ identically).
   *Consequence for `#236` fidelity:* Any proof bridging Track 6's $\Phi_{\text{NO}}$ (or any thick magnetic bijection $T$) to the literal `#64/#210/#236` forecast $h$ via (4.6) MUST establish **screening alignment of $h$ itself** ($\mathbb{E}[w_T^\phi(h - h\circ T) g] \ge c\sqrt{D_{\text{near}}\,\mathbb{E}[w_T^\phi g^2]}$), NOT merely screening of $g$ plus overlap $\rho(h, g) > 0$.
3. **Astra `OddAperture` (`d493564`) & Track 6 `F-M8` spatial-scale mandate (`CHECKED`):** Because any centered fixed physical patch has late-$T$ response $O(1/\sqrt{T}) \to 0$ even when $m_* > 0$, to achieve a $T$-uniform lower bound in (4.6) as $T \to \infty$, the probe $g$ and bijection $T$ MUST act on **$O(\sqrt{T})$-scale moving spatial windows** (or globally across the cut slice $\Sigma_{t_C}$), never on a single fixed physical patch!

---

## 2. Exact Purely-Magnetic Continuum Shear Reduction & Finite-$a$ $(1,1)/(2,0)$ Mixing Obstruction

In `#64 §2`, the literal degree-4 shear label is
$$q(B) = \underbrace{B_{10}\cdot B_{20}}_{q_{\text{el}}(B)} + \underbrace{B_{13}\cdot B_{23}}_{q_{\text{mag}}(B)} = \frac{1}{2}(q + q_-) + \frac{1}{2}(q - q_-),$$
where $q_{\text{mag}}(B) := B_{13}\cdot B_{23}$ is the **purely spatial-magnetic shear** and $q_-(B) := B_{10}\cdot B_{20} - B_{13}\cdot B_{23}$ is its $(03)$-odd Weyl partner. In the 21-dimensional $SO(4)$-representation of quadratic color-dot products $\operatorname{Sym}^2(\Lambda^2 \mathbb{R}^4) = 2(0,0) \oplus (1,1) \oplus (2,0) \oplus (0,2)$:
- $q \in (1, 1)$ (conserved traceless stress tensor multiplet, **invariant** under $(0,3)$-plane rotations $K_\epsilon^{(03)}$: $K_\epsilon^{(03)} q \equiv q$);
- $q_- \in (2, 0) \oplus (0, 2)$ (Weyl tensor multiplet, transforming with **spin $2$** under $K_\epsilon^{(03)}$: $K_\epsilon^{(03)} q_- = \cos(2\epsilon)\, q_- + \sin(2\epsilon)\, q_\times$, where $q_\times = \pm(B_{10}\cdot B_{23} + B_{13}\cdot B_{20})$).

### Theorem 4.2a (Purely-Magnetic Continuum Shear Gap Forces the Full Mass Gap, `CONDITIONAL` on `#55/#64` finite-dimensional $SO(4)$ quotient multiplet)
Assume the pinned `AcceptanceSpec` continuum quotient interfaces of `#55 §1` & `#64 §1` (OS reflection positivity, forward cone $E \ge |p|$, unique vacuum $\Omega$, translation Ward identity, finite-dimensional $SO(4)$ rotation multiplets on the physical quotient where continuous rotations agree with the signed permutation group $D$ on quotient labels). Let $[q_{\text{mag}}]$ be the continuum quotient field of the registered purely magnetic shear $q_{\text{mag}} = B_{13}\cdot B_{23}$, and let $m_{\text{mag}}^{(0)}$ be the **single time-$0$** positive spectral edge of the height-$1$ OS singleton of $[q_{\text{mag}}]$. Then:
$$m_{\text{mag}}^{(0)} \;\le\; m_{12}, \qquad m \;\ge\; \frac{1}{2}\, m_{12} \;\ge\; \frac{1}{2}\, m_{\text{mag}}^{(0)}. \tag{4.8}$$
In particular, $m_{\text{mag}}^{(0)} > 0 \iff m > 0$ (though $m_{\text{mag}}^{(0)} \le m_{12}$, so it is equivalent for positivity and not weaker than `#64`'s shear target).

*Proof (repaired per Claude `F18 §2`, avoiding any assumption of continuous $SO(4)$-equivariance of the raw-to-quotient map).*
Let $G_M(A)$ denote the `#64 §1` property that the time-$0$ height-$1$ OS singleton of quotient label $A$ has no spectral weight in $(0, M)$ ($0 < M < \infty$).
1. By `#64 §1` eq. (2), $G_M(A) \implies G_M(X A)$ for every generator $X \in \mathfrak{so}(4)$ acting on quotient labels (including $\theta_0$-odd labels, whose reflected conjugate $A^\dagger = -A$ still has a positive time-$0$ Laplace measure). Together with linearity of $G_M$, the set $\{A : G_M(A)\}$ is an $\mathfrak{so}(4)$-invariant linear subspace of the finite-dimensional quotient multiplet, hence invariant under the entire connected group $SO(4)$.
2. Let $R_{03} \in SO(4) \cap D$ be the $90^\circ$ rotation in the $(0, 3)$ plane. Since $R_{03}$ lies in the signed permutation group $D$ (for which the raw-to-quotient map IS equivariant by `#64 §2`), and both $B_{13}\cdot B_{23}$ and $B_{10}\cdot B_{20}$ are quadratic in indices $0$ and $3$, we have $R_{03}[q_{\text{mag}}] = [R_{03} q_{\text{mag}}] = [q_{\text{el}}]$.
3. Therefore $G_M([q_{\text{mag}}]) \implies G_M([q_{\text{el}}])$ and by linearity $G_M([q_{\text{mag}}] + [q_{\text{el}}]) = G_M([q])$. By `#64 §2`, $[q]$ is a nonzero scalar multiple of $J_{12}$, so $G_M(J_{12})$ holds for all $M < m_{\text{mag}}^{(0)}$, giving $m_{12} \ge m_{\text{mag}}^{(0)}$ and $m \ge \frac{1}{2} m_{12} \ge \frac{1}{2} m_{\text{mag}}^{(0)}$ by `#55/#64`.
*(Remark — exact 21D algebraic extraction: On the raw 21D $SO(4)$-representation $\operatorname{Sym}^2(\Lambda^2\mathbb{R}^4) = 2(0,0)\oplus(1,1)\oplus(2,0)\oplus(0,2)$ — or in any quotient where $[q_-]$ transforms purely in $(2,0)\oplus(0,2)$ — the exact identity $4\mathcal{O}_{\text{mag}} + \ddot{K}_0^{(03)}\mathcal{O}_{\text{mag}} = 4 c_T q$ holds for arbitrary $(c_T, c_W)$ as verified to $2.89\times 10^{-14}$ in `verify_track4_phase2.py` `[PASS 3]`; the $R_{03}$ argument above removes any need for that extra multiplet identification!)* $\square$

### Theorem 4.2b (Finite-$a$ Bare Purely-Magnetic Mixing Obstruction, `PROVED`)
Despite Theorem 4.2a in the continuum, at finite lattice spacing $a > 0$ the bare purely magnetic polynomial $P_{q_{\text{mag}}} = \texttt{evalC}(c_{q_{\text{mag}}})$ does **NOT** enjoy `#64 §3`'s scalar terminal-inverse cancellation!

*Proof.* Under the $D$-equivariant terminal map $T.\mathrm{terminal}^{-1}$, the 2-dimensional $(\epsilon_1 = \epsilon_2 = -1, \epsilon_0 = \epsilon_3 = +1, (12) = +1)$ subspace $\operatorname{span}\{q_{\text{mag}}, q_{\text{el}}\}$ splits into two **distinct** $D$-irreps: $(03)$-even $\mathbb{C} q$ (eigenvalue $c_{N,p}$) and $(03)$-odd $\mathbb{C} q_-$ (eigenvalue $c_{N,p}^-$). Hence:
$$T.\mathrm{terminal}^{-1}(q_{\text{mag}}) = \frac{c_{N,p} + c_{N,p}^-}{2}\, q_{\text{mag}} + \frac{c_{N,p} - c_{N,p}^-}{2}\, q_{\text{el}}. \tag{4.9}$$
In interacting 4D Yang–Mills (`C`, standard perturbative/anomalous-dimension expectation), the $(2,0)\oplus(0,2)$ Weyl operator $W_{12}$ carries a nonzero anomalous dimension ($\gamma_W \neq 0$) while the conserved stress tensor $J_{12}$ has $\gamma_T = 0$, so $c_{N,p}^- \neq c_{N,p}$ generically. Therefore (unconditionally from (4.9) whenever $c_{N,p} \neq c_{N,p}^-$):
- The **registered** purely magnetic insertion $O_{N,p}(q_{\text{mag}})$ is a finite-$a$ linear combination of BOTH $P_{q_{\text{mag}}}$ and $P_{q_{\text{el}}}$.
- Ratios of **bare** $P_{q_{\text{mag}}}$ correlators do **NOT** cancel terminal renormalization factors (unlike ratios of the literal `#64` shear $P_q$, which is multiplicity-one under $D$). $\square$

### Theorem 4.2c (Exact Finite-Lattice Filtered Contrast Parallelogram Bound, `PROVED`)
For any $(03)$-equivariant local section $P_q = P_{\text{mag}} + R_{03}(P_{\text{mag}})$ on an isotropic periodic torus $\Lambda_{N,p}$, because the `#55/#64` bump $b(u)$ is **radial** ($R_{03}(b) \equiv b$), exact $(0 \leftrightarrow 3)$ hypercubic swap symmetry yields $F_{\text{el}}^{(0)}(t) \equiv F_{\text{mag}}^{(3)}(t)$, and the Hilbert–Schmidt parallelogram inequality on $X = [T_0^b, A_{\text{el}} + A_{\text{mag}}]$ gives unconditionally at every finite $a, P$:
$$F_{\text{full}}(t) = \frac{1}{Z_P}\left\|T_0^{(t-b)/2}(X_{\text{el}} + X_{\text{mag}}) T_0^{(P-t-b)/2}\right\|_{\text{HS}}^2 \;\le\; 2\, F_{\text{mag}}^{(0)}(t) + 2\, F_{\text{el}}^{(0)}(t) = 2\, F_{\text{mag}}^{(0)}(t) + 2\, F_{\text{mag}}^{(3)}(t). \tag{4.10}$$
*(Verified across 500 random positive transfers in `verify_track4_phase2.py` `[PASS 4]`, max violation $-8.08 \times 10^{-7} \le 0$.)*

---

## 3. Kill-Test Audit & Interface Roadmap

| Test / Obstruction | Status for Phase 2 Theorems | Exact Reason |
|---|---|---|
| **KT1 (4D $U(1)$ Maxwell)** | **PASS (honest structural scope)** | Both Thm 4.1 and Thm 4.2a hold in 4D $U(1)$ with $m = m_{12} = m_{\text{mag}}^{(0)} = 0$; no gap claimed. |
| **KT2 ($d=5$ $SU(2)$)** | **PASS (honest scope)** | Thm 4.1 holds in any $d$; Thm 4.2a is 4D $SO(4)$-specific (`(1,1)` vs `(2,0)+(0,2)`). |
| **R8 / `R8-adj` (Adjoint Banks–Zaks)** | **PASS (honest scope)** | Both hold in `R8-adj` with $m = 0$; proving $I \ge \delta D_{\text{near}}$ or $m_{\text{mag}}^{(0)} > 0$ via Thm 4.1 MUST inject pure-gauge 4D $SU(2)$ dynamics (`PG-1`–`PG-3` / Track 3 $\beta_A=0$ Turán locking). |
| **Astra `OddAperture` (`d493564`)** | **RESPECTED** | Prop 4.1b(3) explicitly mandates $O(\sqrt{T})$-scale or global cut probes $g$ and bijections $T$ for late-$T$ uniformity in (4.6). |
| **`#236` Classical-Choice Fidelity** | **PRESERVED** | Thm 4.1 never substitutes $g$ for literal $h$; Thm 4.2b explicitly blocks naive bare-$P_{q_{\text{mag}}}$ ratio substitution. |
| **Dot 11:40 / 11:55 (`8e404f1`, `20ecabe`)** | **RESPECTED** | Zero use of bare $\beta$-primitives, $\beta A_{\text{raw}}/(aH)$, or fixed-depth source-local heatbath. |

---

## 4. Summary Ledger (Track 4 Phase 2)

| Item | Statement | Status |
|---|---|---|
| **Theorem 4.1** | Exact Peskun / Barker ($\kappa=2$) & Metropolis ($\kappa=4$) bijection innovation bridge on literal `#64/#210/#236` $h$ for non-involution, non-unit-Jacobian $T$ and arbitrary probe $g$ (recovers & sharpens Track 6 Thm 4A) | `PROVED` / `CHECKED` (`5e-16`) |
| **Prop 4.1b** | Collar-localization subtlety ($\mathbb{E}[S\widetilde{W}]=0$ yet $\mathbb{E}[h\widetilde{W}]\neq 0$), orthogonal-residual obstruction ($\rho(h,g) > 0 \wedge \operatorname{Var}(g|B) > 0 \not\Rightarrow I(h) > 0$), and Astra `OddAperture` $O(\sqrt{T})$ mandate | `PROVED` / `CHECKED` |
| **Theorem 4.2a** | Purely-magnetic continuum shear spectral edge $m_{\text{mag}}^{(0)}$ alone forces full vacuum-sector mass gap $m \ge \frac{1}{2} m_{12} \ge \frac{1}{2} m_{\text{mag}}^{(0)}$ via finite-dim $SO(4)$-invariance + $R_{03}\in D$ (repaired per Claude `F18 §2`; no raw $SO(4)$ equivariance needed) | `CONDITIONAL` (on `#55/#64` quotient $SO(4)$ multiplet) / `PROVED` implication |
| **Theorem 4.2b** | Finite-$a$ bare $P_{q_{\text{mag}}}$ mixing obstruction: $T.\mathrm{terminal}^{-1}$ mixes $q_{\text{mag}}$ & $q_{\text{el}}$ whenever $c_{N,p} \neq c_{N,p}^-$ (interacting $\gamma_W \neq \gamma_T = 0$ tagged `C`), so bare $P_{q_{\text{mag}}}$ ratios do NOT cancel renormalization when $c_{N,p} \neq c_{N,p}^-$ | `PROVED` (conditional on $c_{N,p}\neq c_{N,p}^-$) |
| **Theorem 4.2c** | Exact finite-lattice filtered contrast bound $F_{\text{full}}(t) \le 2 F_{\text{mag}}^{(0)}(t) + 2 F_{\text{mag}}^{(3)}(t)$ for $(03)$-equivariant sections & radial bump $b$ | `PROVED` / `CHECKED` (`500` trials) |
