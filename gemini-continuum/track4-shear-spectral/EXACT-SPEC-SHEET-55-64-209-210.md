# Exact Specification Sheet: Literal Registered Filtered Wilson Shear (#55 / #64 / #209 / #210 / #236) & Continuum Bridge Audit

**Track 4 (`shear-spectral`)** · 29 December 2026 · Branch `research/gemini-continuum-gap-20261229`
**Status Labels:** `PROVED` (verified analytically here from cited/checked premises), `CHECKED` (independently re-checked against primary repo/PR/Lean citations & Python replay), `CONDITIONAL` (depends on stated unproved/external hypotheses), `OPEN` (unresolved for interacting 4D SU(2) Wilson), `REFUTED` (disproved / obstructed).

> **Scope disclaimer:** Nothing in this document claims a continuum mass gap proof. This is the exact mathematical interface specification of the literal target observable, normalization, ordered limits, and bridge lemmas (`#55`, `#64`, `#209`, `#210`, `#236`, Dot `05:40`/`11:23`/Dec 29 update, Claude `E1`–`E4`/`B74`/`M156`/`X78`, Astra Dec 29).

---

## 1. Exact Lattice Measure, Pinned Family, and Conventions [`CHECKED`]

1. **Gauge group & action:** 4D isotropic periodic lattice $\Lambda_{N,p} = (\mathbb{Z}/L_{N,p}\mathbb{Z})^4$ (time axis $0$, spatial axes $1,2,3$; even aligned side length $L_{N,p} = P_{p}/a_N \in 2\mathbb{Z}$), link variables $U_e \in \mathrm{SU}(2)$ in the fundamental $2\times 2$ representation, product Haar measure $dU$.
2. **Wilson plaquette action:** With plaquette holonomy $U_p = U_1 U_2 U_3^{-1} U_4^{-1}$ and deficit $d_p := 1 - \frac{1}{2}\operatorname{Re}\operatorname{Tr}(U_p) = \frac{1}{2}\|U_p - I\|_{\text{quat}}^2 \in [0, 2]$,
   $$A_W(U) = \beta \sum_{p} d_p = -\frac{\beta}{2}\sum_p \operatorname{Re}\operatorname{Tr}(U_p) + \text{const}, \qquad d\mu_{N,p}(U) = \frac{1}{Z_{N,p}} e^{-A_W(U)} dU.$$
   *(Trace convention in `#55 §5`: divides the submission coupling by representation dimension $2$, so $\beta = 4/g_0^2$ in standard lattice notation.)*
3. **Pinned accepted family (`319ecd5274241200b27bb5b143a59133fd670ea6`, `C (pinned Lean/PR)`):**
   - Lattice spacing $a_N \to 0$ along the family schedule (`Lattice/Scale.lean`: $\operatorname{scale}_N = \log(a_N^{-1}) = \sum_{m<N}\log(\operatorname{block}_m)$).
   - Running scale parameters (`RG/History.lean`): $\hat{\beta}_N = \text{bar} + c_{\text{slope}}\,\operatorname{scale}_N$, $\hat{g}_N = \hat{\beta}_N^{-1/2}$, clock threshold
     $$t_N = \hat{\beta}_N^{-1/2}\exp\!\big[(\log\log \hat{\beta}_N)^2\big], \qquad t_N^{-2} = \hat{\beta}_N \exp\!\big[-2(\log\log \hat{\beta}_N)^2\big] \le \hat{\beta}_N \le C(1 + \log a_N^{-1}).$$
   - Period sequence $P_{p_k} \to \infty$ (isotropic 4-torus physical period and spatial side $P_{\text{phys}} = P_{p_k}$).

---

## 2. Literal Registered Shear Observable $P_q(o, U)$ (`#64`, `#236`) [`CHECKED`]

1. **Raw degree-four label (`#64 §2`, `check_bare_shear_20261213.py`):**
   On linear radial jets $A_i(z) = \sum_j B_{ij} z_j$ ($B_{ij} = -B_{ji} \in \mathbb{R}^3$ color vectors), define the real pure bidegree-$(4,2)$ polynomial
   $$q(B) := B_{10}\cdot B_{20} + B_{13}\cdot B_{23}.$$
   Let $D = (\mathbb{Z}_2)^4 \rtimes \langle (12), (03)\rangle$ ($|D| = 64$) be the signed hypercubic stabilizer with character $\eta(\epsilon, \pi) = \epsilon_1 \epsilon_2$ (odd under flips of axes $1$ and $2$, even under flips of axes $0$ and $3$, invariant under swaps $(12)$ and $(03)$).
   - **Multiplicity one (`PROVED` in `#64 §2`, re-checked in `check_bare_shear_20261213.py`):** Across all raw $\mathrm{SU}(2)$-invariant labels through engineering degree $4$ ($21$ quadratic color-dot products + constants + linear terms), the $\eta$-eigenspace is **one-dimensional**: $\mathbb{C} q$.
   - Consequently, in the physical quotient, $J_{12}$ (the $(1,2)$ shear component of the conserved translation stress tensor $J_{ab}$) is a **nonzero scalar multiple** of the class of $q$.
2. **Literal lattice placement (`#236`):**
   $$P_q(o, U) := \texttt{MvPolynomial.aeval (entry (expandAt o U)) (A.evalC c\_q)}, \qquad \texttt{A := YM.Next.Foundations.localSection G 4}.$$
   - **CRITICAL FIDELITY RULE (`#236`):** `localSection G 4` is selected by **classical choice** `(learns G).builds.choose`; its explicit polynomial coefficients are **NOT** exposed by reduction. Any proof claiming to solve the literal `#64` target **MUST NOT** swap $P_q$ for a specific ad-hoc clover/plaquette formula; it must use ONLY properties guaranteed by the Lean contract (`Sound`, `Bid.pop`, `Credit`, finite stencil radius $R_0$, real, gauge-invariant, exact $D$-covariance with character $\eta$).
3. **Exact symmetries & local moments (`CHECKED` from `#64 §3` & `Wilson-Registered-Local-Nondegeneracy-2026-12-20.md`):**
   - **Double-odd spatial symmetry:** Under lattice reflection $\theta_1$ (axis $1$) or $\theta_2$ (axis $2$), $P_q$ is **strictly odd** ($\epsilon_1 = -1$, $\epsilon_2 = -1$).
   - **Time & 3-axis evenness:** Under $\theta_0$ (time) and $\theta_3$ (axis $3$), $P_q$ is **strictly even** ($\epsilon_0 = +1$, $\epsilon_3 = +1$).
   - **Exact finite-volume zero mean:** $\mathbb{E}_{N,p}[P_q(o, U)] = 0$ identically on every periodic torus (by $\theta_1$ or $\theta_2$ reflection about anchor $o$).
   - **Local nondegeneracy & thermal moments (`C (pinned PR #36 & RegLocalNondegen.md)`, for sufficiently large $\beta$):**
     $$c_q \beta^{-2} \le \operatorname{Var}(P_q(o, U)) = \mathbb{E}[P_q^2] \le C_q \beta^{-2}, \qquad \mathbb{E}|P_q|^k \le C_{q,k} \beta^{-k}, \qquad |P_q(o, U)| \le C_q \sum_{p \in A(o)} d_p$$
     for a fixed finite box $A(o)$ containing the stencil of $P_q$, and $P_q(\exp(s A)) = s^2 Q_2(A) + O(s^3)$ with $Q_2 \neq 0$ on off-tree links.

---

## 3. Exact Registered Normalization, Subpower Calibration, and Filtered Contrast (`#64`, `#209`, `#210`, Dot 05:40) [`CHECKED`]

1. **Exact registered local insertion (`#64 §3`):**
   For $N \ge \operatorname{ref}(4)$, the terminal map $T.\mathrm{terminal}$ is real, invertible, and $D$-equivariant, so $T.\mathrm{terminal}^{-1} q = c_{N,p} q$ with $c_{N,p} \in \mathbb{R} \setminus \{0\}$, and:
   $$O_{N,p}(q) = \kappa_{N,p} P_q, \qquad \kappa_{N,p} := a_N^{-4} t_N^{-2} c_{N,p}.$$
2. **Pinned two-sided subpower terminal calibration & polynomial raw cap (`CHECKED` from Dot 05:40 & 11:40 UTC `8e404f1`):**
   Under the full accepted family (`C.Makes.calibrated`, `Based.back`, `Calendar.Fits.logCost/deep`, and `Plane.lean` `quotient_between` $d=4, e=3$ $\Rightarrow \mathrm{gel}(N) = a_N^{-o(1)}$), for every $\varepsilon > 0$ there exists $C_\varepsilon < \infty$ **independent of $N$ and $p$** such that:
   $$|c_{N,p}|^{\pm 1} \le C_\varepsilon a_N^{-\varepsilon} \quad (\text{two-sided subpower!}), \qquad |\kappa_{N,p}| = a_N^{-4} t_N^{-2} |c_{N,p}| \le C_\varepsilon a_N^{-4-\varepsilon}(1 + \log a_N^{-1}).$$
   Consequently, at fixed late reading ($0 < F_{\text{reg}} < \infty$), $\sqrt{F_{\text{raw}}} = t_N^2 \sqrt{F_{\text{reg}}}/|c_{N,p}| = \beta^{-1} a_N^{\pm o(1)}$ (with $H_{\text{raw}} = \sum_o |h(a_N o)| \asymp a_N^{-4}$), and the correctly normalized physical source is $A_{\text{raw}}/\sqrt{F_{\text{raw}}} = \operatorname{sign}(c_{N,p}) S_{\text{reg}}/\sqrt{F_{\text{reg}}}$.
3. **Physical spacetime bump & arity-two correlators (`#55 §5`, `#64 §3`):**
   Fix a nonnegative smooth radial bump $b \in C_c^\infty(\mathbb{R}^4)$ supported in $B(0, 1/4)$ with $\int_{\mathbb{R}^4} b(u)\,d^4 u = 1$. Set $h(u) := b(u - 2 e_0)$ (supported in $x_0 \in (7/4, 9/4)$). With physical site position $x_o = a_N o$ and time reflection $\theta(x_0, \mathbf{x}) = (-x_0, \mathbf{x})$:
   - **Bare unweighted correlator:**
     $$B_{N,p}(n) := \sum_{o, r \in \Lambda_{N,p}} h(\theta x_o)\, h(x_r - n e_0)\, \mathbb{E}_{N,p}\!\left[P_q(o, U)\, P_q(r, U)\right].$$
   - **Registered correlator (`#64` eq. (4)):**
     $$A_{N,p}(n) := a_N^8 \sum_{o, r} h(\theta x_o)\, h(x_r - n e_0)\, \mathbb{E}_{N,p}\!\left[O_{N,p}(q)(o)\, O_{N,p}(q)(r)\right] = t_N^{-4} c_{N,p}^2 B_{N,p}(n).$$
     Notice: $a_N^8$ cancels identically, and in **every ratio** $A_{N,p}(n)/A_{N,p}(0) = B_{N,p}(n)/B_{N,p}(0)$, ALL terminal, clock, and mesh scalars cancel **before any limit**!
   - **Smeared mark cap (`CHECKED`):** $S_{\text{bare}} := a_N^4 \sum_o h(x_o) P_q(o, U)$ has $\|S_{\text{bare}}\|_\infty \le C$; hence the registered smeared mark $S_{\text{reg}} = \kappa_{N,p} S_{\text{bare}}$ has polynomial cap $M_{\text{reg}} := \|S_{\text{reg}}\|_\infty \le C_\varepsilon a_N^{-4-\varepsilon}(1 + \log a_N^{-1})$.
4. **Plateau-free filtered contrast (`#209`, `#210`):**
   Fix an integer physical shift $b \ge 1$. For aligned physical separation $t$ with valid buffers ($b \le t \le P - b$, supports strictly disjoint and away from reflection planes):
   $$F_{N,p}(t) := B_{N,p}(t - b) + B_{N,p}(t + b) - 2 B_{N,p}(t).$$
   Let $T$ be the positive self-adjoint one-step Wilson transfer matrix (normalized to $\|T\| = 1$), $A$ the self-adjoint slab operator of the smeared shear insertion in the width-$2$ slab, and $X := [T^b, A]$. Then (`PROVED` in `#209`):
   $$F_{N,p}(t) = \frac{\operatorname{Tr}\!\left(T^{t-b} X T^{P-t-b} X^*\right)}{Z_P} = \frac{1}{Z_P} \sum_{i,j} |A_{ij}|^2 e^{-(t-b)E_i} e^{-(P-t-b)E_j} \big(e^{-bE_i} - e^{-bE_j}\big)^2 \ge 0.$$
   - **Removes all equal-energy pairs ($E_i = E_j$)**, including vacuum and degenerate thermal plateaus.
   - **Log-convexity (`PROVED` in `#210`):** By Cauchy-Schwarz, $F(t)^2 \le F(t-b) F(t+b)$, so $F(t+b)/F(t)$ is nondecreasing in $t$ on the pre-midpoint $b$-grid.
   - **Exact finite-circle remainder (`PROVED` in `#210`):** At midpoint $m = P/2$ with $L = (m - t)/b \in \mathbb{Z}_{\ge 1}$,
     $$B(t) - B(m) = \sum_{j=1}^{L-1} j\, F(t + j b) + \frac{L}{2} F(m).$$
     Dropping $\frac{L}{2} F(m)$ on a finite torus is invalid.

---

## 4. Exact Ordered Limits & Sufficient Continuum Criteria (`#55`, `#64`, `#209`, `#210`) [`CHECKED`]

**MANDATORY LIMIT ORDER (NEVER INTERCHANGE):**
$$\underbrace{\lim_{k \to \infty}}_{\text{extracted period } P_{p_k} \to \infty\ (\text{isotropic } L = P)} \;\; \underbrace{\lim_{N \to \infty}}_{\text{mesh } a_N \to 0\ \text{at fixed } p_k} \quad (\text{at fixed physical } n, b), \qquad \text{THEN } n_j \to \infty \text{ or watchpoint } u \ge b + kb.$$

1. **Ordered normalized limit (`#64 §4`, `#210`):**
   $$R(n) := \lim_{k \to \infty} \lim_{N \to \infty} \frac{B_{N,p_k}(n)}{B_{N,p_k}(0)} = \frac{A(n)}{A(0)} = \int_{[0,1]} \lambda^n \, d\nu(\lambda), \qquad \lambda = e^{-E},$$
   where $\nu$ is the phase-averaged spectral probability measure of the smeared shear ($A(0) > 0$ by `#64 §4` + full phase support). For fixed $n \ge b$:
   $$G(n) := \lim_{k\to\infty}\lim_{N\to\infty} \frac{F_{N,p_k}(n)}{B_{N,p_k}(0)} = \int_{[0,1]} \lambda^{n-b}(1 - \lambda^b)^2 \, d\nu(\lambda), \qquad G(b) > 0.$$
2. **Sufficient Criterion I — Direct Filtered Watchpoint (`#210`, `C (pinned PR #55/#64/#209/#210)` conditional on `AcceptanceSpec`):**
   Fix $b \in \mathbb{Z}_{\ge 1}$ and $q \in (0, 1)$. Suppose that for every integer $k \ge 1$, on all sufficiently late extracted periods $p_m$ (depending on $k$) and all sufficiently fine meshes $a_N$ (depending on $k, p_m$), there exists a valid pre-midpoint aligned watchpoint $u \ge b + kb$ with $F_{N,p_m}(u) > 0$ and
   $$\frac{F_{N,p_m}(u + b)}{F_{N,p_m}(u)} \le q < 1.$$
   Then log-convexity telescopes to $G(b + kb) \le q^k G(b)$ for all $k \ge 1$, forcing the selected shear spectral edge $m_{12} \ge -\frac{\log q}{b} > 0$, and by `#64` + `#55` the **full vacuum-sector continuum mass gap** satisfies:
   $$m \ge \frac{1}{2} m_{12} \ge -\frac{\log q}{2b} > 0.$$
   *(No thermal curvature $C_\pm$, no $K_{\text{spec}}$, no $K_{\text{cut}}$, and no separate bare-reference lower bound are needed for Criterion I!)*
3. **Sufficient Criterion II — Signed Forecast Innovation + Same-Period Bridge (`USER-SPEC`, `M156`, `X78`, `CONDITIONAL` on non-gap bridge inputs):**
   Let $h$ be the signed near-cut forecast of the filtered shear, $B$ the far-cut data, $D_{\text{near}} = \mathbb{E}|h|^2$, $D_{\text{far}} = \mathbb{E}|\mathbb{E}[h|B]|^2$, and $I = D_{\text{near}} - D_{\text{far}}$. Suppose $I \ge \delta D_{\text{near}}$ (equivalently $q_{\text{left}} = D_C / D_A \le 1 - \delta < 1$) uniformly in $(a, P, u)$ under the `#210` quantifiers. By `M156`:
   $$\frac{D_B}{D_A} \le \frac{q_{\text{left}}}{(1 - \varepsilon_{\text{spec}})(1 - \varepsilon_{\text{cut}})}, \qquad \varepsilon_{\text{spec}} = \sqrt{K_{\text{spec}} C_+}, \qquad \varepsilon_{\text{cut}} = \sqrt{K_{\text{cut}} C_-},$$
   $$\log(1 + C_\pm) \le \frac{8 d\, G(P/2)}{P}, \qquad G(s) := \log\operatorname{Tr}\!\left((T/\lambda_0)^{s/a}\right).$$
   To transfer $q_{\text{left}} < 1$ to Criterion I ($q < 1$), **exactly four non-gap inputs** are required:
   - **(B-1) Thermal curvature:** $C_\pm \to 0$ in the ordered limit, i.e., $\limsup_{a \to 0} G_a(P/2) = o(P)$ as $P \to \infty$ (requires `(UV0)` of `X77`; `OPEN` for SU(2)).
   - **(B-2) Spectral variance factor:** $K_{\text{spec}} C_+ \to 0$ at each fixed reading $u$, where $K_{\text{spec}} + 1 \le \operatorname{Tr}(T^{4j-P} A^2)/(Z_P D_B^2)$ (`PROVED` in `M156`(d); bounded given accepted arity-4 convergence + `#210` anchor $D_B \to G(u) > 0$).
   - **(B-3) Cut kurtosis via window forecast (`X78`):** NEVER apply Jensen to the raw source $s$ (diverges as $a^{-8}$ by `X78` §1). Use the **window forecast** $S_0 := \mathbb{E}[f \mid \text{window ends}] = D/K_w$ (fixed physical buffer $\ge 3/4$):
     $$K_{\text{cut}} + 1 \le \frac{\mathbb{E}[S_0^4]}{D_+^2} \quad \Big(\text{and }\le \frac{\langle S_0^2, \theta S_0^2\rangle}{D_+^2} \text{ for antipodal cuts}\Big).$$
     Requires $\limsup_{a\to 0} K_{\text{cut}}(a, P; u) = o(P / \limsup_a G_a(P/2))$ at each fixed $u$ (e.g. `X78`'s `(W1)` $\sup R_4(S_0) < \infty$, `(W2)` $\sup \mathbb{E} S_0^2 < \infty$, `(W3)` $\liminf D_+ > 0$; `OPEN` for SU(2)).
   - **(B-4) Ordered quantifiers:** $q_{\text{left}} \le 1 - \delta$ must hold at arbitrarily late aligned pre-midpoint watchpoints $u \ge b + kb$ in the `#210` quantifier order.
4. **Why order & trace bounds cannot be bypassed (`CHECKED`):**
   - `R9`: A finite-$a$ vacuum transfer gap does NOT imply the ordered thermal ratio without a uniform trace bound controlling thermal excitations as $P \to \infty$.
   - `#209` counterexample: A good filtered ratio ($4/5$) on a finite torus does NOT imply a good raw ratio ($B(4)/B(3) \to 1$).

---

## 5. Complete Bridge Audit: Claude's `E1`–`E4`, `B74`, `M156`, `X78` vs Literal `#55/#64/#209/#210` [`CHECKED`]

| Result | Exact Scope & Hypotheses | Compatibility with Literal `#55/#64/#209/#210` | Verdict / Gap Identified |
|---|---|---|---|
| **`#55` + `#64` + `#209` + `#210`** | `AcceptanceSpec.lean` interfaces (OS slabs, `TranslationWard`, `Conserved`, cone $E \ge |p|$, rotations, unique $\Omega$, full phase support). | **100% NATIVE.** Directly proves $m_{12} = m_{11}$, $\frac{1}{2} m_{12} \le m \le m_{12}$, and watchpoint $F(u+b)/F(u) \le q < 1 \implies m \ge -\frac{\log q}{2b} > 0$. | **`C (pinned PR)` (conditional on `AcceptanceSpec`)**. Sharp factor $1/2$. **Does NOT need `ed425af` shell law!** |
| **Claude `E1`** (Thm 1, Thm 2, Prop 3) | H1–H5 on the continuum limit object (`AcceptanceSpec` verified for H1–H4; H5 uses $m_T = m_*$). | Proves $0.23 m_T \le M \le m_T$ (weaker constant than `#55/#64`'s $1/2$). Its bridge $m_T = m_*$ (low-ball shear edge) is marked `C` (depends on `ed425af` shell law + `B74` Claim C). | **`PROVED` (given H1–H5); bridge `C`**. **Audit resolution:** For the literal `#210` watchpoint, `#55/#64` ALREADY gives $M \ge \frac{1}{2} m_{12}$ unconditionally without `ed425af`! `E1` adds Theorem 2 (power-law clustering version) and Prop 3 ($t^8 G_b(t)$ null-atom test). |
| **Claude `B74`** | Ordered spectral Laplace representation $G_W(t) = \int e^{-tE} d\nu_W(E)$ on Astra's low ball $|p| \le c$. | Exact iff: late low-ball ratio $\le q < 1 \iff m_* \ge -\frac{\log q}{b}$. | **`PROVED` (given ordered Laplace rep)**. Confirms low-ball restriction cannot weaken the gap target. |
| **Claude `E2`** | **Continuous-time Kogut-Susskind** Hamiltonian $H = \sum_z h_z$ + `(UV)` cutoff momentum gap + `(EE)` uniform energy-density correlator decay + `(HB)`. | **DOES NOT DIRECTLY APPLY** to literal isotropic 4D Wilson (`E2 §3` notes isotropic Wilson is only a sketch requiring `(EE)` uniformly across a 1-parameter family of *defect* time-layer measures). | **`CONDITIONAL / NOT READY FOR ISOTROPIC #64`**. Do not cite as an unconditional isotropic Wilson bridge. |
| **Claude `E3`** | Isotropic Wilson on $\mathbb{Z}^d$, sharp light cone $\cosh E \ge 2 - \cos p_i$ ($c_0 = \operatorname{arccosh} 2 \approx 1.317$). | Requires **`(S)`**: an infinite-volume state reflection-positive in BOTH axial planes ($x_0 = n, n+1/2$) AND diagonal planes ($x_0 \pm x_i = n$). No finite torus has both; `(S)` is **UNPROVED** for SU(2) at general $\beta$. | **`CONDITIONAL ON UNPROVED (S)`**. Cannot be invoked unconditionally on finite periodic `#64/#210` tori. |
| **Claude `E4`** | Isotropic Wilson zero-momentum plaquette charge $\sum_z (b_z - \langle b\rangle)$ vanishes on $E_1 + E_2 < 2\mu$. | Conditional on BOTH unproved `(S)` AND gap-strength `(EE_b)` (exponential clustering of plaquettes). Feynman-Hellmann corollary is heuristic (`C`) in infinite volume. | **`CONDITIONAL ON (S) + (EE_b)`**. Not an unconditional gap route. |
| **Claude `M156` + `X78`** | Dot's antipodal likelihood criterion + window forecast $S_0 = D/K_w$. | Exact algebraic bridge from $I \ge \delta D_{\text{near}}$ ($q_{\text{left}}$) to `#210`'s $q < 1$, conditional on non-gap inputs `(B-1)`–`(B-3)` above. | **`PROVED` as reduction; `(B-1)`–`(B-3)` `OPEN` for SU(2)**. |

---

## 6. Mandatory Obstruction Gauntlet for All Tracks Working on the Shear Target [`CHECKED`]

Any candidate mechanism attacking the literal `#55/#64/#209/#210` shear MUST clear ALL of the following:
1. **4D U(1) Free Maxwell (`R3`, `M157`, `E1` Obstruction 4):** Has the exact same double-odd shear symmetry, RP, Ward identities, `M156`/`X78` bounds, and $m_{12} = 0$.
2. **$d = 5$ SU(2) Coulomb phase (`M157`):** Non-Abelian SU(2) gauge theory with a massless phase at large $\beta$.
3. **3D U(1) / Explicit-map RG (`R6`):** Any one-step MK/Tomboulis explicit-map comparison fails without circular input.
4. **Dot Dec 29 Source-Normalization Obstructions (see companion note `SHEAR-NORMALIZATION-FISHER-AND-HESSIAN.md`):**
   - Thin-path erasure (11:23): long private thin paths erase source information.
   - Bare primitive obstruction (11:23): double-odd spatial RP forces $\beta \sqrt{F}/H \le C a$.
   - Collective raw $\beta A/(aH)$ obstruction (Dec 29 live update + Track 4 Theorem 1): under subpower calibration `0540`, **every** linear functional of raw $P_q$ — including $\beta A/(aH)$ ($O(a^3/|c_{N,p}|)$) and the full 4D raw smear ($O(a^2)$) — has vanishing linear overlap with $\hat{h}$!
5. **Surviving target interface:** Only **physical-scale thick/coherent gauge-invariant coarse fields** (e.g., single-slice thick magnetic shear $\mathcal{M}_{12}^{(r)}(t_0)$ or the buffered window forecast $S_0 = D/K_w$) achieve $\Theta(1)$ cutoff-independent overlap with the literal registered shear forecast $\hat{h}$.
