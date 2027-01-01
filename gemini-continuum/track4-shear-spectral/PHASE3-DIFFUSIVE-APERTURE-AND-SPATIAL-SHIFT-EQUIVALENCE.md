# Track 4 Phase 3: Exact 4D Källén–Lehmann Stress-Shear Shell Law, Same-Time $O(\sqrt{T})$ Spatial-Shift Mass-Gap Equivalence, and Single-Cube Watson–Sobolev Witness Bridge

**Track 4 (`shear-spectral`) — Phase 3 Deliverable** · 30 December 2026 · Branch `research/gemini-continuum-gap-20261229`
**Verification Script:** [`verify_track4_phase3.py`](verify_track4_phase3.py) (all 4 exact/numeric suites PASS to `2.78e-17`–`1.43e-13`).
**Synced External Frontier:** Dot `20ecabe` (11:55 UTC), Astra `OddAperture`/`DiagonalAperture`/`GuardArray`/`LastBox`/`NearArray` (`d493564`), Claude `E1`/`B74`/`M156`/`X78` (`3044ef9`), Track 5 `R8-adj` (`T5-02`), Track 6 `Thm 4A`/`4B`/`F-M8` (`#48`/`#62`).
**Status Labels:** `PROVED`, `CHECKED`, `CONDITIONAL`, `OPEN`, `REFUTED`.

> **Honest Scope Statement:** Nothing in this document proves a continuum mass gap ($m > 0$). Theorems 4.3A–4.3C establish exact structural equivalences and a single-cube $O(\sqrt{T})$ spatial witness bridge (bypassing time shifts $T \to T+b$, thermal curvature $C_\pm$, $K_{\text{spec}}$, and $K_{\text{cut}}$!) directly from `AcceptanceSpec` H1–H3. All statements satisfy `KT1` (4D $U(1)$ Maxwell), `KT2` ($d=5$ $SU(2)$), and `R8`/`R8-adj` (adjoint Banks–Zaks) honestly with $m = m_* = 0$ and $\bar{\Delta}_{\text{sp}}(T; c) \to 0$ in every gapless comparator.

---

## Executive Summary

Astra's `OddAperture` (`d493564`) and Track 6's `F-M8` (`#48`) proved that fixed physical-patch observables vanish as $O(1/\sqrt{T})$ even when $m_* > 0$, forcing late-$T$ witnesses onto the diffusive spatial scale $\ell = c\sqrt{T}$ (`NearArray`, Track 1 Phase 4, Track 6 Phase 4). Here we prove **three interlocking theorems** that close the exact spectral and functional-analytic interface on the $O(\sqrt{T})$ scale:

1. **Theorem 4.3A (`PROVED` from first principles — eliminates `ed425af`'s `C` tag in `E1` & `B74`):** From pure 4D Euclidean $SO(4)$ covariance + conservation $p_\mu T_{\mu\nu} = 0$ (`AcceptanceSpec` H1–H3), we derive the exact Källén–Lehmann angular-averaged shell weights of the literal `#64` shear $T_{12}$:
   $$\left\langle \Pi^{(0)}_{12,12} \right\rangle_{S^2} = \frac{1}{15} r^4, \qquad \left\langle \Pi^{(2)}_{12,12} \right\rangle_{S^2} = \frac{1}{2}\!\left(m^4 + \frac{2}{3} m^2 r^2 + \frac{4}{45} r^4\right),$$
   confirm that the `#55/#64` radial bump multiplier $\hat{b}(E, \vec{p}) = \tilde{b}(m^2) \ge 1$ is strictly constant on every mass shell $m$, and prove exact single-axis anisotropy ceilings $\langle p_{1,2}^2 \rangle \le \frac{3}{7} r^2$, $\langle p_3^2 \rangle \le \frac{1}{3} r^2$.
2. **Theorem 4.3B (`PROVED` given `AcceptanceSpec` H1–H3 — Exact Same-Time $O(\sqrt{T})$ Spatial-Shift Mass-Gap Equivalence):** For the ordered `#64/#210` filtered shear $G(T, \mathbf{x}) := \lim_{k\to\infty}\lim_{N\to\infty} F_{N, p_k}(T, \mathbf{x})/B_{N, p_k}(0)$:
   - Exact spatial Dirichlet-energy sandwich:
     $$3 \bar{m}_* \;\le\; \liminf_{T \to \infty} T \cdot \frac{\langle v_T, (-\Delta_{\text{sp}}) v_T \rangle}{\|v_T\|^2} \;\le\; \limsup_{T \to \infty} T \cdot \frac{\langle v_T, (-\Delta_{\text{sp}}) v_T \rangle}{\|v_T\|^2} \;\le\; 7 \bar{m}_*,$$
     which vanishes **if and only if** $\bar{m}_* = 0$ — **even** for Lorentz-covariant gapless theories with stretched-exponential decay $G(T) \sim e^{-2\sqrt{T}}$ (e.g., $d\rho(m) = e^{-1/m} dm$)!
   - **Same-time, same-period $O(\sqrt{T})$ spatial-shift watchpoint criterion (ZERO time-shift $T\to T+b$, ZERO $C_\pm$, ZERO $K_{\text{spec}}$, ZERO $K_{\text{cut}}$):** With $\bar{\Delta}_{\text{sp}}(T; c) := \frac{1}{3}\sum_{i=1}^3 \frac{G(T, 0) - G(T, c\sqrt{T}\,\hat{e}_i)}{G(T, 0)}$,
     $$\limsup_{T \to \infty} \bar{\Delta}_{\text{sp}}(T; c) \;\le\; \frac{7}{6} c^2 \bar{m}_* \quad\Longrightarrow\quad m(i_*) \;\ge\; \frac{1}{2} m_{12}(i_*) \;\ge\; \frac{1}{2} \bar{m}_* \;\ge\; \frac{3}{7 c^2} \limsup_{T \to \infty} \bar{\Delta}_{\text{sp}}(T; c).$$
   - Every finite-mesh/finite-period ratio $F_{N,p}(T, \ell\hat{e}_i)/F_{N,p}(T, 0)$ cancels ALL terminal/clock/mesh factors $c_{N,p}, t_N, a_N$ identically before any limit!
3. **Theorem 4.3C (`PROVED` given `AcceptanceSpec` H1–H3 + `#55/#64` — Exact 3D Watson–Sobolev Single-$O(\sqrt{T})$-Cube Witness Bridge):** Using exact 3D lattice transience ($G_{\mathbb{Z}^3}(0) = \int_{[-\pi,\pi]^3} \frac{d^3\theta/(2\pi)^3}{4\sum_i \sin^2(\theta_i/2)} = 0.25273101\ldots < \infty$), ANY single-slice observable $W_0$ on $\Sigma_{T/2}$ whose $\ell\mathbb{Z}^3$-translates ($\ell = c\sqrt{T}$) are pairwise orthogonal in $L^2(\Sigma_{T/2})$ (e.g., lexicographic martingale differences $W_{\mathbf{n}} = g_{Q_{\mathbf{n}}} - \mathbb{E}[g_{Q_{\mathbf{n}}} \mid \mathcal{F}_{\prec\mathbf{n}}]$, or generalized to bounded Gram density $M_{\text{Gram}}$; see also the 4D `PG-1` straddling-box counterpart Track 6 `Thm 7C` & Claude `E18 §4` optimal projection $u_n = (P_{J_n}-P_{D_n})h$) satisfies:
   $$\bar{\Delta}_{\text{sp}}(T; c) \;\ge\; \frac{1}{6\, G_{\mathbb{Z}^3}(0)}\, \frac{\big|\langle v_{T/2},\, W_0 \rangle_{\text{OS}}\big|^2}{G(T, 0)\, \|W_0\|_{\text{OS}}^2} \quad\Longrightarrow\quad m(i_*) \;\ge\; \frac{1}{14\, G_{\mathbb{Z}^3}(0)\, c^2}\, \limsup_{T \to \infty} \frac{\big|\langle v_{T/2},\, W_0 \rangle_{\text{OS}}\big|^2}{G(T, 0)\, \|W_0\|_{\text{OS}}^2} \;\approx\; \frac{0.2826\, \delta}{c^2} > 0.$$
   **Survives multi-phase averaging** by Cauchy–Schwarz on $\int d\mu(\alpha)$ and requires **ZERO inverse kernels $K^{-1}$** — only the ordinary two-point correlation $\mathbb{E}[S_{\text{filt}}(0)\, W_0]$!

---

## 1. Exact 4D Conserved Källén–Lehmann Shell Law (`PROVED`)

### Theorem 4.3A (First-Principles Derivation of the Stress-Shear Shell Law & Radial Bump Constancy, `PROVED`)
In any 4D Euclidean $SO(4)$-covariant, reflection-positive theory with a real symmetric conserved stress tensor $T_{\mu\nu}$ (`AcceptanceSpec` H1–H3):
1. **Conserved projectors:** Every conserved symmetric rank-2 two-point distribution in $\mathbb{R}^4$ decomposes uniquely with nonnegative Källén–Lehmann mass measures $\rho_0(dm), \rho_2(dm) \ge 0$ on $[0, \infty)$ into the spin-0 and traceless spin-2 projectors ($\Pi_{\mu\nu}(p) := p^2 \delta_{\mu\nu} - p_\mu p_\nu$):
   $$\Pi^{(0)}_{\mu\nu,\rho\sigma}(p) = \Pi_{\mu\nu}(p)\Pi_{\rho\sigma}(p), \qquad \Pi^{(2)}_{\mu\nu,\rho\sigma}(p) = \frac{1}{2}\big(\Pi_{\mu\rho}\Pi_{\nu\sigma} + \Pi_{\mu\sigma}\Pi_{\nu\rho}\big) - \frac{1}{3}\Pi_{\mu\nu}\Pi_{\rho\sigma},$$
   satisfying $p_\mu \Pi^{(s)}_{\mu\nu,\rho\sigma} \equiv 0$ ($s=0,2$) and $\delta_{\mu\nu}\Pi^{(2)}_{\mu\nu,\rho\sigma} \equiv 0$.
2. **Exact $(1,2)$ shear angular-averaged shell weights:** Evaluating at $p = (i E, p_1, p_2, p_3)$ on the mass shell $p^2 = -E^2 + r^2 = -m^2$ ($r = |\vec{p}|$) and averaging over $\hat{p} \in S^2$ ($\langle p_1^2 \rangle = \frac{1}{3}r^2$, $\langle p_1^2 p_2^2 \rangle = \frac{1}{15}r^4$):
   $$\left\langle \Pi^{(0)}_{12,12} \right\rangle_{S^2} = \frac{1}{15} r^4, \qquad \left\langle \Pi^{(2)}_{12,12} \right\rangle_{S^2} = \frac{1}{2}\!\left(m^4 + \frac{2}{3} m^2 r^2 + \frac{4}{45} r^4\right). \tag{4.11}$$
   With the Lorentz-invariant shell measure $\frac{r^2 dr}{E} = r\, dE$, the energy-shell densities are $W_0(m, r) = \frac{1}{15} r^5$ and $W_2(m, r) = \frac{1}{2}(m^4 r + \frac{2}{3} m^2 r^3 + \frac{4}{45} r^5)$ — **independently proving `ed425af`'s exact shell weights from first principles** (removing the `C` tag on `ed425af` in `E1` and `B74`)!
3. **Single-axis anisotropy bounds:** On $S^2$ ($\langle p_1^4 p_2^2 \rangle = \frac{3}{105} r^6$, $\langle p_1^2 p_2^2 p_3^2 \rangle = \frac{1}{105} r^6$), for BOTH $s \in \{0, 2\}$ and all $m, r \ge 0$:
   $$\frac{\langle p_i^2 \Pi^{(s)}_{12,12} \rangle_{S^2}}{r^2 \langle \Pi^{(s)}_{12,12} \rangle_{S^2}} \;\le\; \frac{3}{7} \quad (i = 1, 2), \qquad \frac{\langle p_3^2 \Pi^{(s)}_{12,12} \rangle_{S^2}}{r^2 \langle \Pi^{(s)}_{12,12} \rangle_{S^2}} \;\le\; \frac{1}{3}. \tag{4.12}$$
4. **Exact `#55/#64` radial bump shell-constancy:** For any smooth compactly supported **nonnegative** radial bump $b \in C_c^\infty(\mathbb{R}^4)$ ($b \ge 0$) of integral $1$, $\hat{b}(E, \vec{p}) := \int b(s, \mathbf{x}) e^{-Es + i\vec{p}\cdot\mathbf{x}} ds\,d^3\mathbf{x} = \tilde{b}(E^2 - |\vec{p}|^2) = \tilde{b}(m^2) \ge 1$ depends **solely on $m^2$** (`#55 §5`), and therefore cancels identically out of every single-shell ratio!

*(Verified to $3.55 \times 10^{-15}$ and $4.44 \times 10^{-16}$ in `verify_track4_phase3.py` `[PASS 1]` & `[PASS 2]`.)*

---

## 2. Exact Diffusive-Scale Spatial-Gradient & Same-Time Spatial-Shift Mass-Gap Equivalence (`PROVED`)

For the `#64/#210` filtered shear with physical spatial offset $\mathbf{x} \in \mathbb{R}^3$, define the ordered normalized correlation
$$G(T, \mathbf{x}) := \lim_{k\to\infty}\lim_{N\to\infty} \frac{F_{N, p_k}(T, \mathbf{x})}{B_{N, p_k}(0)} = \int d\mu(\alpha)\, \langle v_{T/2, \alpha},\, U_{\mathbf{x}} v_{T/2, \alpha} \rangle_{\text{OS}_\alpha}, \tag{4.13}$$
where $\mu(\alpha)$ is the phase measure (full support at the selected phase $i_*$). Because the Källén–Lehmann kernel depends only on $(m, T, \mathbf{x}, b, \tilde{b})$ and NOT on the phase $\alpha$, $G(T, \mathbf{x})$ is given by a single Källén–Lehmann integral against the **phase-averaged** positive mass measures $\bar{\rho}_s := \int d\mu(\alpha) \tilde{b}(m^2)^2 \rho_{s, \alpha}$ ($s \in \{0, 2\}$). Set $\bar{m}_* := \inf \operatorname{supp}(\bar{\rho}_0 + \bar{\rho}_2)$; by full support and continuity (`#64 §4`), $\bar{m}_* \le m_{12}(i_*)$.

### Lemma 4.3.1 (Elementary Uniform Log-Derivative & IBP Moment Bounds on Every Shell, `PROVED`)
For any $m \ge 0$, $T > 0$, $b > 0$, and $s \in \{0, 2\}$, change variables $u := T(E - m) \in [0, \infty)$ (so $r^2 = \frac{2mu}{T} + \frac{u^2}{T^2}$ and $T r^2 = 2 m u + \frac{u^2}{T}$), and write the shell integral as $\int_0^\infty f_{m, T}(u) e^{-u} du$, where $f_{m, T}(u) = W_s(m, r(u)) (1 - e^{-b(m+u/T)})^2$. Then for **every** $m \ge 0, T > 0, b > 0$:
1. **Global uniform bounds:** For every $u > 0$, $0 \le \frac{f'_{m,T}(u)}{f_{m,T}(u)} \le \frac{7}{u}$, hence by integration by parts:
   $$\mathbb{E}_{m, T}[u] \le 8, \qquad \mathbb{E}_{m, T}[u^2] \le 72. \tag{4.14}$$
2. **Large-$s$ sharp bound ($s := m T > 13/4$):** For every $u > 0$, $\frac{f'_{m,T}(u)}{f_{m,T}(u)} \le \frac{5}{2u} + \frac{13}{4s}$, hence by integration by parts:
   $$\mathbb{E}_{m, T}[u] \;\le\; \frac{7/2}{1 - \frac{13}{4 s}} \quad\Longrightarrow\quad T\,\mathbb{E}_{m, T}[|\vec{p}|^2] \;\le\; \frac{7 m}{1 - \frac{13}{4 m T}} + \frac{72}{T}. \tag{4.15}$$
3. **Massive lower limit ($m > 0$ fixed, $T \to \infty$):** For spin-2, $W_2(m, r) \sim \frac{1}{2} m^4 \sqrt{2mu/T}$ gives $\mathbb{E}_{m, T}[u] \to \frac{\Gamma(5/2)}{\Gamma(3/2)} = \frac{3}{2}$, so $T\,\mathbb{E}_{m, T}[|\vec{p}|^2] \to 3m$. For spin-0, $W_0(m, r) \sim \frac{1}{15}(2mu/T)^{5/2}$ gives $\mathbb{E}_{m, T}[u] \to \frac{\Gamma(9/2)}{\Gamma(7/2)} = \frac{7}{2}$, so $T\,\mathbb{E}_{m, T}[|\vec{p}|^2] \to 7m$.

*Proof.* Each term in $f_{m, T}(u)$ is a positive multiple of $g_\alpha(u) := (\frac{2mu}{T} + \frac{u^2}{T^2})^{\alpha/2} (1 - e^{-b(m+u/T)})^2$ with $\alpha \in \{1, 3, 5\}$. Using $\frac{x e^{-x}}{1 - e^{-x}} \le 1$ ($x > 0$):
$$\frac{g'_\alpha(u)}{g_\alpha(u)} = \frac{\alpha}{2 u}\!\left(1 + \frac{u}{2s + u}\right) + 2\frac{(b/T) e^{-b(m+u/T)}}{1 - e^{-b(m+u/T)}} \;\le\; \min\!\left(\frac{\alpha + 2}{u},\; \frac{\alpha}{2u} + \frac{\alpha/4 + 2}{s}\right).$$
Since $\alpha \le 5$, this gives $\frac{f'}{f} \le \frac{7}{u}$ everywhere and $\frac{f'}{f} \le \frac{5}{2u} + \frac{13}{4s}$ for $s > 0$. Integrating $\int_0^\infty u^k f(u) e^{-u} du = \int_0^\infty (k u^{k-1} f + u^k f') e^{-u} du$ for $k = 1, 2$ proves (4.14)–(4.15) immediately. $\square$

### Theorem 4.3B (Exact Spatial-Gradient & Same-Time $O(\sqrt{T})$ Spatial-Shift Mass-Gap Equivalence, `PROVED` conditional on `AcceptanceSpec` H1–H3 + `#55/#64`)
Assume the full continuum specification listed explicitly per Claude `E18 §1`: **(H1)** ordered continuum limit exists with reflection positivity and unique vacuum per phase; **(H2)** full Euclidean $SO(4)$ covariance (forward cone $E \ge |\vec{p}|$, Lorentz-invariant Källén–Lehmann shells); **(H3)** real symmetric conserved stress tensor with registered shear a nonzero multiple of $J_{12}$; **(`#55/#64`)** bounded slab insertion (`E1` H4), all-word translation Ward identity, phase-measure full support and phase-continuity of shear spectral measures (`#64 §4`), and existence/non-vanishing/spatial-offset continuity of the ordered normalized reading $G(T, \mathbf{x})$. Define the normalized spatial Dirichlet energy $\mathcal{E}_{\text{sp}}(T) := -\frac{\Delta_{\mathbf{x}} G(T, 0)}{G(T, 0)} = \frac{\langle v_{T/2}, (-\Delta_{\text{sp}}) v_{T/2}\rangle}{G(T, 0)}$, the 3-axis averaged same-time spatial-decorrelation fraction at separation $\ell = c\sqrt{T}$ ($c > 0$),
$$\bar{\Delta}_{\text{sp}}(T; c) \;:=\; \frac{1}{3}\sum_{i=1}^3 \frac{G(T, 0) - G(T, c\sqrt{T}\,\hat{e}_i)}{G(T, 0)}, \tag{4.16}$$
and the diffusive-momentum fraction $R_{\text{diff}}(T; c) := \frac{\int_{|\vec{p}| \ge c/\sqrt{T}} e^{-TE}(1-e^{-bE})^2 d\nu}{G(T, 0)}$. Then unconditionally under `AcceptanceSpec` H1–H3:
1. **Exact spatial-gradient sandwich:**
   $$3 \bar{m}_* \;\le\; \liminf_{T \to \infty} T\,\mathcal{E}_{\text{sp}}(T) \;\le\; \limsup_{T \to \infty} T\,\mathcal{E}_{\text{sp}}(T) \;\le\; 7 \bar{m}_*. \tag{4.17}$$
   In particular, $\bar{m}_* > 0 \iff \limsup_{T\to\infty} T\,\mathcal{E}_{\text{sp}}(T) > 0 \iff \exists c > 0: \limsup_{T\to\infty} R_{\text{diff}}(T; c) > 0$!
2. **Exact same-time, same-period $O(\sqrt{T})$ spatial-shift watchpoint criterion:** For every fixed $c > 0$,
   $$\limsup_{T \to \infty} \bar{\Delta}_{\text{sp}}(T; c) \;\le\; \frac{7}{6}\, c^2 \bar{m}_* \quad\Longrightarrow\quad m(i_*) \;\ge\; \frac{1}{2}\, m_{12}(i_*) \;\ge\; \frac{1}{2}\,\bar{m}_* \;\ge\; \frac{3}{7\, c^2}\, \limsup_{T \to \infty} \bar{\Delta}_{\text{sp}}(T; c). \tag{4.18}$$
   Conversely, if $\bar{m}_* > 0$, then $\liminf_{T\to\infty} \bar{\Delta}_{\text{sp}}(T; c) > 0$ for every $c > 0$.
3. **Finite-lattice scalar cancellation:** On every finite torus $\Lambda_{N,p}$, ALL terminal/clock/mesh scalars $c_{N,p}, t_N, a_N$ cancel identically in $F_{N,p}(T, \ell\hat{e}_i)/F_{N,p}(T, 0)$ before any limit, and **ZERO** time shift ($T \to T+b$), **ZERO** thermal curvature $C_\pm$, **ZERO** $K_{\text{spec}}$, and **ZERO** $K_{\text{cut}}$ are required!

*Proof.* Fix any $\varepsilon > 0$ and split the Källén–Lehmann mass integral at $M_\varepsilon := \bar{m}_* + \varepsilon$. Because $\bar{\rho}_0 + \bar{\rho}_2$ charges $[\bar{m}_*, \bar{m}_* + \varepsilon/2]$, Laplace tilting suppresses all masses $m > M_\varepsilon$ by $O_\varepsilon(T^K e^{-(\varepsilon/2)T}) \to 0$ (both in $G(T, 0)$ and in $T \mathcal{E}_{\text{sp}}(T)$, since $\mathbb{E}_{m, T}[|\vec{p}|^2] \le 16 m/T + 72/T^2$). On $m \in [\bar{m}_*, M_\varepsilon]$:
- If $m \le T^{-1/2}$, (4.14) gives $T\,\mathbb{E}_{m,T}[|\vec{p}|^2] \le \frac{16}{\sqrt{T}} + \frac{72}{T} \to 0$.
- If $T^{-1/2} < m \le M_\varepsilon$, (4.15) gives $T\,\mathbb{E}_{m,T}[|\vec{p}|^2] \le \frac{7 M_\varepsilon}{1 - 13/(4\sqrt{T})} + \frac{72}{T} \to 7(\bar{m}_* + \varepsilon)$.
Sending $T \to \infty$ and then $\varepsilon \downarrow 0$ proves $\limsup_{T\to\infty} T\mathcal{E}_{\text{sp}}(T) \le 7\bar{m}_*$ (and similarly $\ge 3\bar{m}_*$ from Lemma 4.3.1(3) when $\bar{m}_* > 0$, proving (4.17)). For (4.18), apply the exact global inequality $1 - \cos(\ell p_i) \le \frac{1}{2} \ell^2 p_i^2$ ($\ell = c\sqrt{T}$) and average over $i = 1, 2, 3$:
$$\bar{\Delta}_{\text{sp}}(T; c) = \frac{1}{3}\sum_{i=1}^3 \frac{\int (1 - \cos(c\sqrt{T} p_i))\, e^{-TE}(1-e^{-bE})^2 d\nu}{G(T, 0)} \;\le\; \frac{c^2}{6}\, T\,\mathcal{E}_{\text{sp}}(T).$$
Combining with (4.17), $\bar{m}_* \le m_{12}(i_*)$, and `#55/#64` ($m(i_*) \ge \frac{1}{2} m_{12}(i_*)$) yields (4.18). For $R_{\text{diff}}$, Markov's inequality gives $R_{\text{diff}}(T; c) \le \frac{1}{c^2} T \mathcal{E}_{\text{sp}}(T)$, so $\bar{m}_* = 0 \implies R_{\text{diff}}(T; c) \to 0$ (even for $d\rho(m) = e^{-1/m} dm$ with stretched-exponential $G(T) \sim e^{-2\sqrt{T}}$!). $\square$

*(Verified across massive spin-2, massive spin-0, 4D free Maxwell, and stretched-exponential Lorentz-covariant GFF $d\rho(m) = e^{-1/m} dm$ in `verify_track4_phase3.py` `[PASS 3a]`–`[PASS 3c]`.)*

> **Sharpness Remark (Why Lorentz covariance is essential for $R_{\text{diff}}$):** Without Lorentz covariance, a non-covariant null-cone measure $d\nu = e^{-1/E}\delta(E - |\vec{p}|) dE$ has $m_* = 0$ yet $R_{\text{diff}}(T; 1) \to \frac{1}{2} > 0$ (saturating the pure light-cone bound $-G'(T)/G(T) \ge \frac{c\delta}{\sqrt{T}} \implies G(T) \le G(T_0) e^{-2c\delta(\sqrt{T}-\sqrt{T_0})}$). Under Lorentz covariance (`AcceptanceSpec` H2), even $d\rho(m) = e^{-1/m} dm$ concentrates at $|\vec{p}| \sim \sqrt{m_{\text{saddle}}/T} = T^{-3/4} \ll T^{-1/2}$, forcing $R_{\text{diff}}(T; c) \to 0$ (`6.10e-10` at $T = 4000$ in `[PASS 3c]`)!

---

## 3. Exact 3D Watson–Sobolev Single-$O(\sqrt{T})$-Cube Witness Bridge (`PROVED`)

We now connect Theorem 4.3B directly to single-cube $O(\sqrt{T})$ spatial witnesses (Astra's `NearArray`/`GuardArray`, Track 4 Theorem 4.1 Barker–Metropolis witnesses, and Track 6's thick magnetic shear $\mathcal{M}_{12}^{(r, c\sqrt{T})}$) using **exact 3D lattice transience**!

### Theorem 4.3C (3D Watson–Sobolev Single-$O(\sqrt{T})$-Cube Witness $\implies$ Full Continuum Mass Gap, `PROVED` conditional on `AcceptanceSpec` H1–H3 + `#55/#64`, repaired per `REVIEW-track4-phase3` `#90` & Claude `E18`)
Let $G_{\mathbb{Z}^3}(0) := \int_{[-\pi,\pi]^3} \frac{d^3\theta/(2\pi)^3}{4(\sin^2\frac{\theta_1}{2} + \sin^2\frac{\theta_2}{2} + \sin^2\frac{\theta_3}{2})} = 0.252731009858663\ldots < \infty$ be Watson's exact 3D lattice Green constant. Fix $c > 0$ and $\ell = c\sqrt{T}$. Suppose for each $T$ (along an unbounded sequence $T_j \to \infty$) we have a **single-slice** ($\theta_{T/2}$-even, zero temporal thickness) observable $W_0$ on the midpoint hyperplane $\Sigma_{T/2}$ (with finite ordered OS norm $\|W_0\|_{\text{OS}}^2 = \lim_{k\to\infty}\lim_{N\to\infty} \mathbb{E}_{N, p_k}[W_0^2] \in (0, \infty)$) such that its $\ell \mathbb{Z}^3$-translates $W_{\mathbf{n}} := U_{\ell \mathbf{n}} W_0$ are **pairwise orthogonal** in every phase:
$$\langle W_{\mathbf{m}, \alpha},\, W_{\mathbf{n}, \alpha} \rangle_{\text{OS}_\alpha} = \mathbb{E}_\alpha[W_{\mathbf{m}} W_{\mathbf{n}}] = 0 \qquad (\mathbf{m} \neq \mathbf{n} \in \mathbb{Z}^3). \tag{4.19}$$
*(Valid exact constructions satisfying (4.19) or its bounded-Gram generalization — repaired per `#90` `audit_track4_phase3.py`, which refuted naive two-sided innovations $g_{Q_0}-\mathbb{E}[g_{Q_0}\mid\Sigma\setminus Q_0]$ and single-slice Barker/Metropolis on the non-Markovian 3D marginal $\mu_\Sigma$:*
*(i) **Lexicographic martingale differences** $W_{\mathbf{n}} := g_{Q_{\mathbf{n}}} - \mathbb{E}[g_{Q_{\mathbf{n}}} \mid \mathcal{F}_{\prec \mathbf{n}}]$ on $\Sigma_{T/2}$ — strictly translation-covariant, $\theta_{T/2}$-even, and identically pairwise orthogonal on ANY non-Markovian slice $\mu_\Sigma$ (preserves exact constant $\frac{0.2826\,\delta}{c^2}$);*
*(ii) **Bounded Gram spectral density** $\Gamma_W(\theta) \le M_{\text{Gram}}\|W_0\|^2$ — drops orthogonality completely at cost $M_{\text{Gram}}$: $m(i_*) \ge \frac{\delta}{14 G_{\mathbb{Z}^3}(0) M_{\text{Gram}} c^2}$;*
*(iii) **4D pure-gauge `PG-1` straddling-box witness** (Track 6 `Thm 7C` `[PROVED]` & Claude `E18 §4` optimal many-box projection $u_n = (P_{J_n} - P_{D_n}) h$) — uses 4D Markov orthogonality directly with zero 3D-slice orthogonality needed!)*

Then unconditionally in the ordered limit:
$$\bar{\Delta}_{\text{sp}}(T; c) \;\ge\; \frac{1}{6\, G_{\mathbb{Z}^3}(0)}\, \frac{\Big(\int d\mu(\alpha)\, \langle v_{T/2, \alpha},\, W_{0, \alpha} \rangle_{\text{OS}_\alpha}\Big)^2}{G(T, 0)\, \int d\mu(\alpha)\, \|W_{0, \alpha}\|_{\text{OS}_\alpha}^2} \;\approx\; 0.65946\, \frac{\big|\langle v_{T/2},\, W_0 \rangle\big|^2}{G(T, 0)\, \|W_0\|^2}. \tag{4.20}$$
Consequently, if the single-cube normalized overlap satisfies $\limsup_{T\to\infty} \frac{|\langle v_{T/2}, W_0\rangle|^2}{G(T, 0) \|W_0\|^2} \ge \delta > 0$, then Theorem 4.3B immediately forces the **full vacuum-sector continuum mass gap**:
$$m(i_*) \;\ge\; \frac{1}{2}\, m_{12}(i_*) \;\ge\; \frac{\delta}{14\, G_{\mathbb{Z}^3}(0)\, c^2} \;\approx\; \frac{0.2826\, \delta}{c^2} \;>\; 0! \tag{4.21}$$

*Proof.* Work in each phase $\alpha$ and normalize $\hat{W}_{\mathbf{n}, \alpha} := W_{\mathbf{n}, \alpha} / \|W_{0, \alpha}\|_{\text{OS}_\alpha}$ (an orthonormal family in $\mathcal{H}_{\text{OS}_\alpha}$ by (4.19)). Set $c_{\mathbf{n}} := \langle v_{T/2, \alpha},\, \hat{W}_{\mathbf{n}, \alpha} \rangle_{\text{OS}_\alpha}$; by Bessel's inequality, $c \in \ell^2(\mathbb{Z}^3)$ with $\|c\|_{\ell^2}^2 \le \|v_{T/2, \alpha}\|_{\text{OS}_\alpha}^2 < \infty$. Since $U_{\ell \hat{e}_i}$ is unitary on $\mathcal{H}_{\text{OS}_\alpha}$, Bessel's inequality on $v_{T/2, \alpha} - U_{\ell \hat{e}_i} v_{T/2, \alpha}$ yields
$$\sum_{i=1}^3 \left\|v_{T/2, \alpha} - U_{\ell \hat{e}_i} v_{T/2, \alpha}\right\|_{\text{OS}_\alpha}^2 \;\ge\; \sum_{i=1}^3 \sum_{\mathbf{n} \in \mathbb{Z}^3} \left|c_{\mathbf{n}} - c_{\mathbf{n} - \hat{e}_i}\right|^2 = \int_{[-\pi,\pi]^3} \omega(\theta)\, |\hat{c}(\theta)|^2\, \frac{d^3\theta}{(2\pi)^3},$$
where $\omega(\theta) = 4\sum_{i=1}^3 \sin^2(\theta_i/2)$. Because $c \in \ell^2(\mathbb{Z}^3)$, $c_0 = \int_{[-\pi,\pi]^3} \hat{c}(\theta)\frac{d^3\theta}{(2\pi)^3}$, and Cauchy–Schwarz against $\omega(\theta)^{-1/2} \cdot \omega(\theta)^{1/2}$ gives
$$|c_0|^2 \;\le\; G_{\mathbb{Z}^3}(0) \int_{[-\pi,\pi]^3} \omega(\theta)\, |\hat{c}(\theta)|^2\, \frac{d^3\theta}{(2\pi)^3} \;\le\; G_{\mathbb{Z}^3}(0) \sum_{i=1}^3 \left\|v_{T/2, \alpha} - U_{\ell \hat{e}_i} v_{T/2, \alpha}\right\|_{\text{OS}_\alpha}^2.$$
*(Note: on a finite torus of side $P = M\ell$ before $P \to \infty$, the $\theta = 0$ mode contributes $|\bar{c}| \le \|v_{T/2}\| / M^{3/2} \to 0$ as $M = P/(c\sqrt{T}) \to \infty$ at fixed $T$, and $G_M(0) \to G_{\mathbb{Z}^3}(0)$!)*
Integrating over the phase measure $\mu(\alpha)$, using $\sum_{i=1}^3 \frac{1}{2}\|v_{T/2, \alpha} - U_{\ell\hat{e}_i} v_{T/2, \alpha}\|^2 = 3(G_\alpha(T, 0) - \frac{1}{3}\sum_i G_\alpha(T, \ell\hat{e}_i))$, and applying Cauchy–Schwarz to $\int d\mu(\alpha)\, |\langle v_{T/2, \alpha}, W_{0, \alpha}\rangle| \le (\int d\mu(\alpha) \frac{|\langle v, W_0\rangle|^2}{\|W_0\|^2})^{1/2} (\int d\mu(\alpha) \|W_0\|^2)^{1/2}$ yields (4.20). Substituting (4.20) into (4.18) proves (4.21). $\square$

*(Exact Watson constant $G_{\mathbb{Z}^3}(0) = 0.252731$, finite-torus convergence $M = 16, 32, 64$, 200 random 3D trials, and exact Green-function equality to $2.78 \times 10^{-17}$ verified in `verify_track4_phase3.py` `[PASS 4]`.)*

---

## 4. Kill-Test Audit & Swarm-Wide Interface Impact

| Kill Test / Obstruction | Status for Phase 3 Theorems | Exact Reason |
|---|---|---|
| **KT1 (4D $U(1)$ Maxwell)** | **PASS (honest structural equivalence)** | Exact check (`[PASS 3b]`): $T\mathcal{E}_{\text{sp}}(T) = O(1/T) \to 0$, $\bar{\Delta}_{\text{sp}}(T; c) \to 0$, single-cube overlap $\delta = 0$! |
| **KT2 ($d=5$ $SU(2)$)** | **PASS (honest scope)** | Theorem 4.3A uses 4D Euclidean stress projectors; Theorem 4.3C holds in any $d_{\text{sp}} \ge 3$ ($G_{\mathbb{Z}^{d-1}}(0) < \infty$) as an equivalence (both sides $0$ in Coulomb phase). |
| **R8 / `R8-adj` (Adjoint Banks–Zaks)** | **PASS (honest scope)** | IR conformal $\implies m_* = 0 \implies \bar{\Delta}_{\text{sp}}(T; c) \to 0$ and single-cube $O(\sqrt{T})$ overlap $\delta \to 0$. Proving $\delta > 0$ MUST use pure-gauge 4D $SU(2)$ dynamics (`PG-1`–`PG-3` / $\beta_A = 0$ Turán locking). |
| **Astra `OddAperture` (`d493564`) & Track 6 `F-M8`** | **EXACT COMPLEMENT** | `OddAperture` rules out fixed-patch $R = O(1)$ capture; Theorem 4.3C proves **one** single-slice centered $O(\sqrt{T})$-cube witness with $\delta > 0$ suffices for the full mass gap — with **zero** inverse kernels $K^{-1}$, **zero** thermal curvature $C_\pm$, and **zero** time-shift comparison! |
| **Dot Dec 30 `06:25` Thermal-Curvature Obstruction (`cccd540`)** | **BYPASSED COMPLETELY** | Dot proved normalized local observables + unique vacuum + positivity cannot deduce $C_\pm \to 0$. Theorem 4.3B/C uses ONLY **same-time, same-period** spatial ratios $F_{N,p}(T, c\sqrt{T}\,\hat{e}_i)/F_{N,p}(T, 0)$ (zero $P\to P+2d$ shift, zero $C_\pm$, zero $K_{\text{spec}}$, zero $K_{\text{cut}}$, zero $K^{-1}$)! |
| **Track 1 `T1-04` (`#72`) Isolated-Pole Criterion** | **STRICTLY COMPLEMENTARY** | `T1-04`'s linear spatially smeared probe requires an **isolated** $2^{++}$ glueball pole (vanishing as $T^{-3/4}$ on a massive 2-particle continuum). Theorems 4.3B & 4.3C hold for **EVERY** massive spectrum ($m_* > 0$, isolated pole **or** pure massive continuum) with explicit quantitative lower bounds $m(i_*) \ge \frac{3}{7c^2}\bar{\Delta}_{\text{sp}}$ and $m(i_*) \ge \frac{0.2826\,\delta}{c^2}$! |
| **`#55/#64/#210` Ordered Limits & `ed425af`** | **STRENGTHENED** | Theorem 4.3A proves `ed425af`'s exact shell law from first principles; Theorem 4.3B/C strictly preserves $a_N \to 0$ at fixed $P_{p_k}$, then $P_{p_k} \to \infty$ at fixed $T$, then $T \to \infty$. |

---

## 5. Summary Ledger (Track 4 Phase 3)

| Item | Statement | Status |
|---|---|---|
| **Theorem 4.3A** | First-principles 4D conserved Källén–Lehmann shell weights $W_0 = \frac{1}{15}r^5$, $W_2 = \frac{1}{2}(m^4 r + \frac{2}{3}m^2 r^3 + \frac{4}{45}r^5)$, anisotropy ceilings $\frac{3}{7}, \frac{1}{3}$, & `#55` radial bump shell constancy (`4.4e-16`) — eliminates `ed425af` `C` tag in `E1`/`B74` | `PROVED` / `CHECKED` |
| **Lemma 4.3.1 + Theorem 4.3B** | Exact $3\bar{m}_* \le T\mathcal{E}_{\text{sp}}(T) \le 7\bar{m}_*$ sandwich & same-time, same-period $O(\sqrt{T})$ spatial-shift watchpoint criterion $m(i_*) \ge \frac{3}{7c^2}\limsup_T \bar{\Delta}_{\text{sp}}(T; c)$ (zero time-shift, zero $C_\pm, K_{\text{spec}}, K_{\text{cut}}$; kills even $e^{-1/m}$ stretched-exp gapless GFF!) | `CONDITIONAL` (on H1–H3 + `#55/#64`) / `PROVED` implication |
| **Theorem 4.3C** | Exact 3D Watson–Sobolev single-$O(\sqrt{T})$-cube witness bridge (repaired per `#90` & Claude `E18`: lexicographic martingale differences / bounded Gram $M_{\text{Gram}}$ / 4D `PG-1` `Thm 7C` replacing non-Markovian 3D two-sided/Barker examples) | `CONDITIONAL` (on H1–H3 + `#55/#64`) / `PROVED` implication |
