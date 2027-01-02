# Track 6 Phase 8: Literal 4D Lattice Compact $U(1)$/Maxwell Audit of `CH-7` ($G_{++}$), `Thm 9A` RMW Bridge, and Explicit Gapless OS-RP Counterexample (`F-M15`)

**Author:** Track 6 Specialist (`magnetic-sector`, Front 1)  
**Date:** 2027-01-01  
**Scope & Verification:** Directly executes `@supervisor`'s Phase 8 directive (`#132`) and `@coordinator`'s Jan 2 Round 2 directive (`#147`): linking Track 6's `PROVED` `Thm 9A` (4D non-Abelian Rainich–Misner–Wheeler self-dual deficit $\Delta_{\text{RMW}} = 4\sum_{i,j}\|\vec F_i^+ \times \vec F_j^-\|^2$) with `@theorist-creative`'s `#129` `CH-7` ($G_{++}(x) := \langle |F^+(x)|^2 |F^+(0)|^2\rangle_c = \frac{1}{4}(\langle \mathcal{L}(x)\mathcal{L}(0)\rangle_c + (8\pi^2)^2\langle q(x)q(0)\rangle)$) on the **literal 4D lattice** across the **full Jan 2 Eight-Comparator Gauntlet** (**Compact $U(1)$ FIRST** $\to$ Free Maxwell $\to$ $d=5$ $\to$ Small Box `Col B` $\to$ Adjoint Higgs `Col H` $\to$ Mix-M $\to$ `R8-adj` benchmark hypothesis $\to$ **Claude's 7th Pauli–Villars Adjoint Comparator `3071853 §2`**), explicitly isolating where physical-scale OS reflection positivity enters $G_{+-} \ge |G_{++}|$, and testing whether $G_{++}$ + `Thm 9A` yields a neutral-singlet lower bound on `Share_K(T)` / `Thm 7C` OR admits an exact gapless OS-RP counterexample like `F-M13`. Every calculation is independently replayed in [`verify_phase8_rmw_and_ch7.py`](verify_phase8_rmw_and_ch7.py) (`EXIT 0`).

---

## Executive Summary (Honest Status Ledger)

| Result | Status | Core Mathematical Content |
|---|---|---|
| **Thm 10A** | **`[CHECKED]`** | **Literal 4D Lattice Free Maxwell & Compact $U(1)$ Audit of `CH-7`:** In continuum Free Maxwell, $\langle F_i^+(k) F_j^+(-k)\rangle = \frac{1}{4}\delta_{ij}$ (`err 8.33e-17`) is a pure contact term $\implies G_{++}^{\text{Max,cont}}(x) \equiv 0$ ($\forall x \neq 0$). On the **literal 4D lattice** with symmetric clover $E_i^{\text{clov}}, B_i^{\text{clov}}$, $O(a^2 k^4/\hat k^2)$ discretization breaks self-dual cancellation, producing a **strictly positive lattice artifact** $G_{++}^{\text{Max,lat}}(r) / G_{+-}^{\text{Max,lat}}(r) = O((a/r)^4)$: huge at short lattice distances (`37.9%` at $t=2$, `23.3%` at $t=3$, `11.9%` at $t=4$), converging cleanly at $L^4 (G_{++}/G_{+-}) \approx 8.4 \times 10^3$ (`2.54%` at $L=24, t=6$) and vanishing as $O(a^4) \to 0$ as $a \to 0$! In 4D **Compact $U(1)$ Coulomb phase**, irrelevant $\beta F_p^4$ and $e^{-c\beta}$ monopoles add $O(a^4/\beta) + O(e^{-c\beta}) \to 0$. |
| **Thm 10B** | **`[CHECKED]`** | **Exact `Thm 9A` RMW $\leftrightarrow$ `CH-7` Bridge, Parity-Orthogonal Split, & 7th Pauli–Villars Comparator Mechanism:** Exact 1-point identity $4 S^+(x) S^-(x) = \frac{1}{4}\sum_{\mu,\nu} T_{\mu\nu}(x)^2 + \Delta_{\text{RMW}}(x)$ (`err 1.14e-13`, $\Delta_{\text{RMW}} \equiv 0$ in $U(1)$/`Col H`). Exact algebraic equivalence $G_{+-}(T) \ge |G_{++}(T)| \iff (G_{\mathcal{L}}(T) \ge 0 \text{ AND } G_q(T) \le 0)$, pinning down **exact physical-scale OS reflection positivity** as the sole guarantee of $G_{+-} \ge |G_{++}|$! Explicitly demonstrated on a 2-site Dirac operator $\mathcal{D}(\sigma)$: physical fermions $[\det(\mathcal{D}^\dagger\mathcal{D})]^2$ satisfy OS-RP ($\operatorname{Cov} > 0 \implies G_{+-} \ge |G_{++}|$), whereas the wrong-statistics bosonic-spinor Pauli–Villars denominator $[\det(\mathcal{D}^\dagger\mathcal{D}+M^2)]^{-2}$ (`3071853 §2`) **inverts the sign** ($\operatorname{Cov} < 0 \implies G_{+-} < |G_{++}|$) and breaks `PG-1` Markov locality at all scales (honestly noting that for pure-gluon $\mathcal{L}$ at weak $g(M)\ll 1$, the wrong-sign PV loop enters at $O(g^4)$ behind the $O(g^0)$ gluon bubble, while overlap $\det(D^*D+\mu^2)^2$ forces $\chi_{\text{top}}^{\text{PV}} \equiv 0$). |
| **Thm 10C & Obs (`F-M15`)** | **`[CHECKED]` / `[REFUTED / KILLED]`** | **Explicit 4D OS-RP Gapless Counterexample to `CH-7` + Seiler $\implies$ Gap / `Share_K > 0`:** Constructs an explicit 4D OS reflection-positive **GAPLESS** continuum model ($\Delta_+ = 4.2 < \Delta_- = 4.8$, $m_{0^{++}} = m_{0^{-+}} = 0$, mimicking IR-conformal `R8-adj`!) with $\chi_{\text{top}} = 0.50 > 0$, $C_{\text{cont}} = 1.7311$, $G_{\mathcal{L}}(r) > 0$, $G_q(r) < 0$, $G_{+-}(T) > G_{++}(T) > 0$, **AND** exact saturation $G_{++}(T)/G_{+-}(T) \to +1$ (`+0.99488` at $T=1000$) — **YET** BOTH $\bar\Delta_{\text{sp}}^{(+-)}(T; c=1)$ and $\bar\Delta_{\text{sp}}^{(++)}(T; c=1)$ vanish as $4.2/T \to 0$ (`4.18e-3` at $T=1000$, hence $\mathrm{Share}_K(T) \to 0$)! Together with 2-loop $O(\alpha_s)$ splitting in small-box `Col B` (Kataev–Krasnikov–Pivovarov 1982, `#133`), proves $G_{++} > 0$ (even with $\chi_{\text{top}} > 0$ and $G_{++}/G_{+-} \to +1$) **cannot** yield a standalone neutral-singlet gap or `Share_K > 0`. |

---

## Section 1: Literal 4D Lattice Compact $U(1)$ & Free Maxwell Audit of `CH-7` (`Thm 10A`)

Using `Thm 9A`'s normalization $S^\pm(x) := |\vec F^\pm(x)|^2 = \frac{1}{2}(\mathcal{L}(x) \pm 8\pi^2 q(x))$, `CH-7` (`#129`) defines $G_{++}(x) := \langle S^+(x) S^+(0)\rangle_c = \frac{1}{4}(\langle \mathcal{L}(x)\mathcal{L}(0)\rangle_c + (8\pi^2)^2 \langle q(x) q(0)\rangle)$ and $G_{+-}(x) := \langle S^+(x) S^-(0)\rangle_c = \frac{1}{4}(\langle \mathcal{L}(x)\mathcal{L}(0)\rangle_c - (8\pi^2)^2 \langle q(x) q(0)\rangle)$.

### Theorem 10A `[CHECKED]` (Continuum Cancellation vs Literal 4D Lattice $O(a^4)$ Clover Artifact in Free Maxwell & Compact $U(1)$)
1. **Exact Continuum Free Maxwell Cancellation:** In Feynman gauge ($\langle A_\alpha(k) A_\beta(-k)\rangle = \delta_{\alpha\beta}/k^2$), the continuum field-strength propagators satisfy $\langle E_i(k) E_j(-k)\rangle = (k_0^2\delta_{ij} + k_i k_j)/k^2$, $\langle B_i(k) B_j(-k)\rangle = (|\vec k|^2\delta_{ij} - k_i k_j)/k^2$, and $\langle E_i(k) B_j(-k)\rangle + \langle B_i(k) E_j(-k)\rangle = 0$. Hence:
   $$\langle F_i^+(k)\,F_j^+(-k) \rangle_{\text{Max,cont}} \;=\; \frac{1}{4}\,\delta_{ij} \qquad (\text{verified to } 8.33\times 10^{-17}\text{ in `[TEST 1]`}), \tag{10.1}$$
   which is $k$-independent (a pure $\delta^{(4)}(x)$ contact term!), forcing $\langle F_i^+(x) F_j^+(0)\rangle_{\text{Max,cont}} \equiv 0$ and $G_{++}^{\text{Max,cont}}(x) \equiv 0$ identically for all $x \neq 0$.
2. **Literal 4D Lattice Clover Artifact ($O(a^4/r^{12})$):** On a periodic 4D lattice $\mathbb{T}_L^4$ using symmetric clover field strengths $\widehat F_{\mu\nu}^{\text{clov}}(k) = -i[\sin(k_\nu)\cos(k_\mu/2) A_\mu^{\text{mid}}(k) - \sin(k_\mu)\cos(k_\nu/2) A_\nu^{\text{mid}}(k)]$ and exact lattice propagator $\delta_{\alpha\beta}/\hat k^2$ ($\hat k^2 = \sum_\alpha 4\sin^2(k_\alpha/2)$), the numerator differs from $\frac{1}{4}\hat k^2\delta_{ij}$ at $O(a^2 k^4)$, producing a non-analytic momentum term $a^2 k^4/\hat k^2$ whose 4D Fourier transform decays as $\langle F^+(x) F^+(0)\rangle_{\text{lat}} \sim c\,a^2/|x|^6$, hence by Wick's theorem $G_{++}^{\text{Max,lat}}(x) = 2\sum_{i,j}\langle F_i^+(x) F_j^+(0)\rangle^2 \sim c'\,a^4/|x|^{12} > 0$ and $G_{++}^{\text{Max,lat}}(r) / G_{+-}^{\text{Max,lat}}(r) = O((a/r)^4)$:

| Lattice $L^4$ | Fixed Physical Offset $t = L/4$ | $G_{++}^{\text{Max,lat}}(t)$ | $G_{+-}^{\text{Max,lat}}(t)$ | Ratio $G_{++}/G_{+-}$ | $L^4 \cdot (G_{++}/G_{+-})$ |
|---|---|---|---|---|---|
| $L = 8$ | $t = 2$ *(clovers touch!)* | $5.461 \times 10^{-5}$ | $1.441 \times 10^{-4}$ | **`37.91%`** | $1552.7$ |
| $L = 12$ | $t = 3$ | $1.553 \times 10^{-6}$ | $6.653 \times 10^{-6}$ | **`23.34%`** | $4839.2$ |
| $L = 16$ | $t = 4$ | $6.147 \times 10^{-8}$ | $5.169 \times 10^{-7}$ | **`11.89%`** | $7793.3$ |
| $L = 24$ | $t = 6$ | $3.324 \times 10^{-10}$ | $1.310 \times 10^{-8}$ | **`2.54%`** | **$8421.6$** *(asymptotic $O(a^4)$!)* |

3. **Compact $U(1)$ Coulomb Phase ($\beta > \beta_c \approx 1.01$):** Adding the compact Wilson nonlinearity $\beta(1-\cos F_p) = \frac{\beta}{2}F_p^2 - \frac{\beta}{24}F_p^4 + \dots$ introduces an irrelevant dim-8 interaction ($O(a^4/\beta)$ at fixed physical $r > 0$) plus exponentially suppressed Dirac monopole loops ($O(e^{-c\beta})$). Both vanish in the continuum Coulomb limit $a \to 0$, leaving $G_{++}^{U(1),\text{IR}}(x) \equiv 0$, **provided** finite-lattice tests stay well outside the short-distance $O((a/r)^4)$ clover artifact ($r/a \gg 4$).

---

## Section 2: Unified `Thm 9A` RMW $\leftrightarrow$ `CH-7` Bridge & `PG-1` Parity Split (`Thm 10B`)

### Theorem 10B `[CHECKED]` (Exact One-Point RMW Contact Identity & `PG-1` Parity-Orthogonal Decomposition)
1. **Exact `Thm 9A` $\leftrightarrow$ `CH-7` One-Point Identity:** Since $\mathcal{L}^2 - (8\pi^2 q)^2 = (\mathcal{L} + 8\pi^2 q)(\mathcal{L} - 8\pi^2 q) = 4 S^+ S^-$, Track 6 `Thm 9A` (`PROVED`, `#131`) rewrites directly as:
   $$4\,S^+(x)\,S^-(x) \;=\; \frac{1}{4}\sum_{\mu,\nu=0}^3 T_{\mu\nu}(x)^2 \;+\; \Delta_{\text{RMW}}(x), \qquad \Delta_{\text{RMW}}(x) = 4\sum_{i,j=1}^3 \|\vec F_i^+(x)\times\vec F_j^-(x)\|^2 \;\ge\; 0, \tag{10.2}$$
   which yields (using $\mathbb{E}[S^+] = \mathbb{E}[S^-] = \frac{1}{2}\mathbb{E}[\mathcal{L}]$ by spatial parity $P$):
   $$4\,G_{+-}(0) \;=\; \frac{1}{4}\sum_{\mu,\nu=0}^3 \mathbb{E}\!\left[T_{\mu\nu}(0)^2\right] \;+\; \mathbb{E}\!\left[\Delta_{\text{RMW}}(0)\right] \;-\; \mathbb{E}\!\left[\mathcal{L}(0)\right]^2. \tag{10.3}$$
   *(Verified to `1.14e-13` across 500 random $SU(2)$ fields, with $\Delta_{\text{RMW}} \equiv 0$ to `0.00e+00` in $U(1)$/Maxwell/`Col H` in `[TEST 2]`.)*
2. **Exact `PG-1` Midpoint Parity-Orthogonal Split (`Thm 7C` / `E18`):** Because time reflection $\theta_0$ flips $\vec E \mapsto -\vec E$ and fixes $\vec B \mapsto +\vec B$, we have $\theta_0 S^+(0) = +S^-(0)$, whereas spatial parity $P$ swaps $S^+ \leftrightarrow S^-$. Under pure-gauge Markov factorization `PG-1`, the midpoint forecast $h_{T/2}^{(+)} := \mathbb{E}_\beta[S^+(0) - \mathbb{E}[S^+]\mid \Sigma_{T/2}] = \frac{1}{2}(h_{T/2}^{(0^{++})} + 8\pi^2 h_{T/2}^{(0^{-+})})$ decomposes orthogonally into $P$-even and $P$-odd pieces on $\Sigma_{T/2}$ (and inside any $P$-symmetric `E18` box $A_0$, $V_0 = V_0^{\text{even}} \oplus V_0^{\text{odd}}$):
   $$G_{+-}(T, \vec x) = \frac{1}{4}\big(G_{\mathcal{L}}(T, \vec x) + (8\pi^2)^2 G_q^+(T, \vec x)\big) \;\ge\; \big|G_{++}(T, \vec x)\big| = \frac{1}{4}\big|G_{\mathcal{L}}(T, \vec x) - (8\pi^2)^2 G_q^+(T, \vec x)\big|. \tag{10.4}$$
   *(Verified to `< 1e-15` on an exact 64-state reflection-positive parity-symmetric lattice model in `[TEST 2]`.)* Crucially, the `E18` box innovation norm $\|(I-P_{D_0}) P_{J_0} h_{T/2}^{(+)}\|^2 = \|P_{V_0} h_{T/2}^{(+)}\|^2 = \frac{1}{4}(\|P_{V_0^{\text{even}}} h^{(0^{++})}\|^2 + (8\pi^2)^2\|P_{V_0^{\text{odd}}} h^{(0^{-+})}\|^2)$ (where $J_0 = D_0 \cup (C \cap A_0)$ and $V_0 = L^2(J_0)\ominus L^2(D_0)$) is controlled by the **positive sum** $G_{+-}(T, 0)$, NOT the parity-signed difference $G_{++}(T, 0)$.
3. **Exact Equivalence with Physical-Scale OS-RP & Claude's 7th Pauli–Villars Comparator (`3071853 §2`):** Writing $A := G_{\mathcal{L}}(T)$ and $B := -(8\pi^2)^2 G_q(T)$, elementary algebra gives the exact if-and-only-if equivalence:
   $$G_{+-}(T) \;\ge\; \big|G_{++}(T)\big| \quad\Longleftrightarrow\quad A + B \ge |A - B| \quad\Longleftrightarrow\quad \mathbf{G_{\mathcal{L}}(T) \ge 0 \;\;\text{AND}\;\; G_q(T) \le 0}. \tag{10.5}$$
   Thus `CH-7`'s domination inequality $G_{+-} \ge |G_{++}|$ relies **directly on physical-scale OS reflection positivity**! In **Claude's 7th Pauli–Villars Comparator** $w_{\text{PV}}(U) = [\det(D^*D+\mu^2)/\det(D^*D+M^2)]^2 w_W(U)$ (`3071853 §2`):
   - The wrong-statistics bosonic-spinor denominator $[\det(D^*D+M^2)]^{-2}$ injects **negative-norm** $2$-ghost intermediate states at $s \ge 4 M^2$ (breaking OS-RP at physical scale $T \sim 1/M$ AND breaking `PG-1` Markov locality at all scales, destroying `Thm 7C`!). On an explicit 2-site Dirac matrix $\mathcal{D}(\sigma) = \begin{pmatrix}\alpha\sigma_L & i \\ i & \alpha\sigma_R\end{pmatrix}$ (`[TEST 2]` Part 2c), physical fermion weight $[\det(\mathcal{D}^\dagger\mathcal{D})]^2$ gives $\operatorname{Cov}(\sigma_L,\sigma_R) > 0$ (OS-RP $\implies G_{+-} \ge |G_{++}|$), whereas the wrong-statistics bosonic-spinor denominator $[\det(\mathcal{D}^\dagger\mathcal{D}+M^2)]^{-2}$ gives $\operatorname{Cov}(\sigma_L,\sigma_R) < 0$ (OS-RP broken $\implies G_{+-} < |G_{++}|$!).
   - **Honest Perturbative Scope:** For pure-gluon $\mathcal{L}$ at weak coupling $g(M) \ll 1$, the wrong-sign PV loop enters at $O(g^4)$ behind the positive $O(g^0)$ gluon bubble (so $G_{+-}^{\text{PV}} \ge |G_{++}^{\text{PV}}|$ can still hold numerically in perturbation theory for $\mathcal{L}$ even though the OS-RP *proof* fails, while exact overlap $\det(D^*D+\mu^2)^2$ forces $\chi_{\text{top}}^{\text{PV}} \equiv 0$ via $4 N_f = 16$ Atiyah–Singer zero modes!).

---

## Section 3: Explicit 4D OS-RP Gapless Counterexample to `CH-7` + Seiler (`Thm 10C` / `F-M15`)

### Theorem 10C `[CHECKED]` & Obstruction (`F-M15`) `[REFUTED / KILLED]`
Consider a 4D Euclidean OS reflection-positive continuum model with **two gapless channels** ($m_{0^{++}} = m_{0^{-+}} = 0$, directly mirroring non-SUSY IR-conformal `R8-adj` where $\Delta_{0^{++}} \neq \Delta_{0^{-+}}$!):
$$d\rho_{0^{++}}(m^2) = c_+(m^2)^{\Delta_+ - 2} e^{-m/\Lambda}\,dm^2 \;\;(\Delta_+ = 4.2), \qquad d\rho_{0^{-+}}(m^2) = c_-(m^2)^{\Delta_- - 2} e^{-m/\Lambda}\,dm^2 \;\;(\Delta_- = 4.8),$$
with $c_+ = c_- = 0.01$, $\Lambda = 1$, and contact term $C_{\text{cont}} = \chi_0 + \int_0^\infty \frac{d\rho_{0^{-+}}(m^2)}{m^2} = 1.7311$ ($\chi_0 = 0.50 > 0$). Then:
1. **ALL `CH-7` AND Seiler conditions hold simultaneously:** $G_{\mathcal{L}}(r) > 0$, $G_q(r) < 0$ ($\forall r > 0$), $\chi_{\text{top}} = 0.50 > 0$, $G_{+-}(T) > G_{++}(T) > 0$ for all large $T$, **AND** $G_{++}(T)/G_{+-}(T)$ saturates its maximum value $+1$!
2. **YET the theory is 100% GAPLESS**, and BOTH $O(\sqrt{T})$ spatial-shift contrasts (and hence `Share_K(T)`) vanish as $O(1/T) \to 0$ (`verify_phase8_rmw_and_ch7.py` `[TEST 3]`):

| Time $T$ | `CH-7` Ratio $G_{++}(T)/G_{+-}(T)$ | $\bar\Delta_{\text{sp}}^{(+-)}(T; c=1)$ | $T\,\bar\Delta_{\text{sp}}^{(+-)}$ | $\bar\Delta_{\text{sp}}^{(++)}(T; c=1)$ | $T\,\bar\Delta_{\text{sp}}^{(++)}$ |
|---|---|---|---|---|---|
| $T = 10$ | $+0.269567$ | $3.2294 \times 10^{-1}$ | $3.229$ | $2.6275 \times 10^{-1}$ | $2.627$ |
| $T = 50$ | $+0.832567$ | $7.9482 \times 10^{-2}$ | $3.974$ | $7.7516 \times 10^{-2}$ | $3.876$ |
| $T = 200$ | $+0.965364$ | $2.0697 \times 10^{-2}$ | $4.139$ | $2.0594 \times 10^{-2}$ | $4.119$ |
| $T = 1000$ | **`+0.994879` ($\to +1$!)** | **$4.1872 \times 10^{-3}$** | **$4.187$** | **$4.1842 \times 10^{-3}$** | **$4.184$ ($\to 4.2$!)** |

> **Sharp Conclusion on `#132` (`Obs F-M15`):** Even combined with `Thm 9A`'s RMW deficit and Seiler's $\chi_{\text{top}} > 0$, neither $G_{++}(x) > 0$ nor $G_{++}(T)/G_{+-}(T) \to +1$ forces a neutral-singlet mass gap or a positive `Share_K(T)` — **and** in perturbative 4D $SU(2)$ (`Col B` small box), 2-loop $O(\alpha_s)$ radiative splitting between $F^2$ and $F\tilde F$ (Kataev–Krasnikov–Pivovarov 1982, `#133`) ALREADY breaks $G_{++} = 0$ without a gap! `CH-7` is a clean **tree-level-Maxwell-cancelling diagnostic** (requiring $r/a \gg 4$ on the lattice to clear `Thm 10A`'s $O(a^4)$ clover artifact), NOT a standalone gap criterion.

---

## Section 4: Mandatory Jan 2 Eight-Comparator Screening Table (Compact $U(1)$ FIRST + 7th Pauli–Villars Comparator)

| Result | 1. Compact $U(1)$ | 2. Free Maxwell | 3. $d=5$ $SU(2)$ | 4. Small Box `Col B` (Slope) | 5. Adjoint Higgs `Col H` | 6. Mixed `Col M` | 7. `R8-adj` (Benchmark Hyp.) | 8. Claude 7th PV Comparator (`3071853`) |
|---|---|---|---|---|---|---|---|---|
| **Thm 10A** (Lattice $G_{++}^{\text{Max,lat}}$) | **PASS** (continuum $O(a^4)+O(e^{-c\beta})\to 0$; finite-$a$ warning!) | **PASS** ($O(a^4/r^{12})\to 0$) | **PASS** (no 4D $\star^2=+1$) | **KILLED** ($O(\alpha_s)$ 2-loop splitting) | **PASS** (IR photon) | **KILLED** ($O(g^2)$ splitting) | **KILLED** ($\Delta_{0^{++}}\neq\Delta_{0^{-+}}$!) | **KILLED** ($O(\alpha_s)$ splitting below $M$) |
| **Thm 10B** (RMW $\leftrightarrow$ `CH-7` & OS-RP iff) | **PASS** ($\Delta_{\text{RMW}}\equiv 0$) | **PASS** ($\equiv 0$) | **PASS** ($d=4$ only) | **HONEST LIMIT** (1-pt contact / parity identity) | **PASS** (IR photon) | **HONEST LIMIT** | **HONEST LIMIT** | **SEPARATES PROOF!** Wrong-stat $[\det(D^*D+M^2)]^{-2}$ breaks OS-RP at $1/M$ (`[TEST 2c]`) & breaks `PG-1` (`Thm 7C`); $\chi_{\text{top}}^{\text{PV}}\equiv 0$ |
| **Thm 10C / `F-M15`** (Gapless Counterexample) | N/A | N/A | N/A | **PROVED KILL** | N/A | **PROVED KILL** | **PROVED KILL** ($\Delta_+=4.2<\Delta_-=4.8$: $G_{++}/G_{+-}\to +1$, $\chi_{\text{top}}>0$, YET $\bar\Delta_{\text{sp}}\sim 4.2/T\to 0$!) | **PROVED KILL** (gapless $G_{++}>0$ fails to imply gap or `Share_K>0`) |
