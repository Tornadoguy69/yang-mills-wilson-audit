# Track 4 Technical Report: Universal Raw-Linear Overlap Obstruction, Exact Residual Fisher Bound, and SU(2) Transverse Magnetic Hessian

**Track 4 (`shear-spectral`)** · 29 December 2026 · Branch `research/gemini-continuum-gap-20261229`
**Verification script:** `gemini-continuum/track4-shear-spectral/verify_track4_identities.py` (all 4 exact/numeric test suites PASS).
**Status Labels:** `PROVED`, `CHECKED`, `CONDITIONAL`, `OPEN`, `REFUTED`.

> **Honest Scope Statement:** None of the theorems below proves a continuum mass gap ($m > 0$). Theorems 1 and 2 establish (i) a sharp universal obstruction ruling out ALL raw linear functionals of $P_q$ (independently reproducing and strengthening Dot's Dec 29 $\beta A/(aH)$ obstruction) while identifying the exact thick bilinear coarse-field class that achieves $\Theta(1)$ overlap, and (ii) a new exact buffer-projected upper bound on Dot's residual Fisher term $I_V(v) = \mathbb{E}[(D_v V)^2/V]$ (plus a sharp obstruction to eliminating $I_V(v)$ universally). Theorem 3 isolates the exact non-Abelian signed curvature term in the SU(2) transverse magnetic Hessian and proves its exact single-orientation cancellation vs two-orientation indefiniteness, providing a clean algebraic interface for Track 6 (`magnetic-sector`).

---

## 1. Universal Raw-Linear Contact Obstruction & Surviving Thick Coarse Shear (`PROVED` / `CHECKED`)

### 1.1 Exact Re-Derivation of Dot's 11:23 Double-Odd Spatial RP Bound [`PROVED`]

Let $P_q(x) = P_q(o, U)$ be the literal `#64/#236` shear polynomial (stencil radius $R_0$, odd under spatial reflections $\theta_1$ and $\theta_2$, even under $\theta_0, \theta_3$) on an even-side periodic torus $\Lambda_{N,p}$, and let $S = \sum_{x \in \Lambda} w(x) P_q(x)$ be any smooth physical-scale smear $w(x) = \lambda \phi(ax)$ ($\phi \in C_c^\infty(B(0, 1/4))$), with absolute primitive smear weight $H := \sum_{x \in \Lambda} |w(x)| = \Theta(\lambda a^{-4})$.

**Lemma 1.1 (Double-Odd Rectangular Prefix Variance Bound, `PROVED`).**
For any rectangular index box $I_1 \times I_2$ strictly inside a half-torus and fixed $(x_0, x_3)$, define the 2D rectangular prefix sum $R_{I_1, I_2}(x_0, x_3) := \sum_{x_1 \in I_1, x_2 \in I_2} P_q(x_0, x_1, x_2, x_3)$. Then for all sufficiently large $\beta$:
$$\operatorname{Var}\!\left(R_{I_1, I_2}(x_0, x_3)\right) \le (4 R_0 + 1)^2 |I_1|\,|I_2|\, \operatorname{Var}(P_q) \le C_q' |I_1|\,|I_2|\, \beta^{-2}.$$

*Proof.* Set $A(x_1) := \sum_{x_2 \in I_2} P_q(x_0, x_1, x_2, x_3)$. Because $\theta_1$ acts only on coordinate $1$, preserves $I_2$, and satisfies $\theta_1 P_q = -P_q \circ \theta_1$, spatial reflection positivity across any site/link plane $x_1 = c$ separating $x_1$ and $x_1'$ ($|x_1 - x_1'| > 2 R_0$ within the half-torus) gives:
$$0 \le \mathbb{E}[(\theta_1 A(x_1)) A(x_1)] = -\mathbb{E}[A(2c - x_1) A(x_1)] \implies \mathbb{E}[A(x_1) A(x_1')] \le 0.$$
Dropping all nonpositive off-diagonal pairs ($|x_1 - x_1'| > 2R_0$) and applying Cauchy-Schwarz + translation invariance to the $\le 4R_0 + 1$ diagonal bands yields $\operatorname{Var}(R_{I_1, I_2}) \le (4R_0 + 1) |I_1| \operatorname{Var}(A(0))$. Repeating the identical argument along axis $2$ (using $\theta_2$-oddness of $P_q$) gives $\operatorname{Var}(A(0)) \le (4R_0 + 1) |I_2| \operatorname{Var}(P_q)$, and `RegLocalNondegen.md` gives $\operatorname{Var}(P_q) \le C_q \beta^{-2}$. $\square$

**Corollary 1.2 (Dot 11:23 Bare Primitive Obstruction, `PROVED`).**
Writing $w(x_0, x_1, x_2, x_3) = \sum_{u_1, u_2} (\Delta_1 \Delta_2 w)(x_0, u_1, u_2, x_3)\,\mathbf{1}_{x_1 \le u_1, x_2 \le u_2}$ (2D Abel summation by parts inside the support box of side $O(a^{-1})$) and applying Minkowski's inequality + Lemma 1.1:
$$\sqrt{F} \le \|S_{\text{filtered}}\|_2 \le 2 \left(\sum_{u_1, u_2, x_0, x_3} |\Delta_1 \Delta_2 w|\right) \cdot C a^{-1} \beta^{-1} \le C' (a^2 H) (a^{-1} \beta^{-1}) = C' \frac{a H}{\beta},$$
so **unconditionally** (independently of $c_{N,p}, t_N$):
$$\frac{\beta \sqrt{F}}{H} \le C' a \longrightarrow 0.$$
*(Verified numerically on exact lattice free field in `verify_track4_identities.py` `[PASS 3a]`.)*

### 1.2 Unconditional Variance Floor & Universal Raw-Linear Overlap Obstruction (Killing $\beta A/(aH)$ and ALL Raw Linear Functionals) [`PROVED`]

Lemma 1.1 alone only gives $\frac{\beta \sqrt{F}}{a H} \le C'$, which did not rule out the 2D collective prefix scale $\beta A / (a H)$ (Dot 11:23). We now prove — independently confirming Dot's Dec 29 live update (#15) and extending `X78 §2` — that **NO linear functional of raw $P_q$ of ANY dimension $k \in \{0, 1, 2, 3, 4\}$ can achieve $\Theta(1)$ linear overlap with the correctly normalized physical forecast $\hat{h} = h/\sqrt{F}$**.

**Theorem 1.3 (Actual 4D SU(2) Disjoint-Box Variance Floor for Raw Linear Functionals of $P_q$, `PROVED`).**
Let $P_q$ be the literal `#64/#236` shear section (satisfying ONLY `Sound`, finite stencil radius $R_0$, gauge invariance, and compactness — NO explicit coefficients assumed). There exist constants $R_* \in \mathbb{Z}_{\ge 1}$ and $c_q > 0$ depending ONLY on `localSection G 4` such that:
- For any smooth 4D physical-scale weight $w(x) = \lambda \phi(ax)$ ($\phi \in C_c^\infty$), OR
- For any $k$-dimensional coordinate box indicator $w = \lambda \mathbf{1}_{I_1 \times \dots \times I_k \times \{0\}^{4-k}}$ ($k \in \{0, 1, 2, 3, 4\}$) of physical side $O(1)$,
for all sufficiently large $\beta$ and sufficiently fine $a$, in the **actual 4D SU(2) Wilson measure**:
$$\operatorname{Var}_{\mu_\beta}\!\left(\sum_{x \in \Lambda} w(x) P_q(x)\right) \ge c_q \beta^{-2} \sum_{x \in \Lambda} |w(x)|^2.$$

*Proof.*
1. **Non-vanishing slice-summed quadratic form ($\bar{Q}_2^{(k)} \neq 0$ for all $k \in \{0, 1, 2, 3, 4\}$):** By `SectionData.Sound`, $P_q(\exp(s A)) = s^2 Q_2(A) + O(s^3)$ matches $q(B) = B_{10}\cdot B_{20} + B_{13}\cdot B_{23}$ on smooth continuum fields. For any $k$-dimensional coordinate subspace $\mathbb{R}^k \times \{0\}^{4-k}$ ($k \in \{0,1,2,3,4\}$), choose the smooth compactly supported Abelian-embedded field $A_0(X) = (X_1 + X_2)\,\eta(X/R_*)$ with $\eta \in C_c^\infty(B(0, 1))$ nonnegative, radial, and $\eta \equiv 1$ on $B(0, 1/2)$ (and $A_1 = A_2 = A_3 = 0$). Then on $B(0, R_*/2)$ we have $F_{10} = \partial_1 A_0 = 1$, $F_{20} = \partial_2 A_0 = 1$, so $q(B(A)) = F_{10}\cdot F_{20} = 1 > 0$ everywhere on $B(0, R_*/2)$, while on the transition shell $R_*/2 \le |X| \le R_*$ we have $|F_{10} F_{20}| = O(1)$ with volume $O(R_*^k)$ and negative contributions controlled by taking $\eta$ flat on $B(0, 1-\delta)$ with small transition width $\delta$ (or simply for $k=4$ taking $\chi(X_1+X_2, X_1-X_2, X_3, X_0)$ stretched along $X_1-X_2$ so $\int k_1 k_2 |\hat{A}_0|^2 > 0$; for $k \le 3$, choosing $\eta$ with $\eta \equiv 1$ on $B(0, 1-\delta)$ makes the integral over $\mathbb{R}^k \times \{0\}^{4-k}$ strictly positive: $\int_{\mathbb{R}^k} (\partial_1 A_0)(\partial_2 A_0) = \operatorname{Vol}(B_k(1-\delta)) R_*^k + O(\delta R_*^k) > 0$ for $\delta$ small!). By `Sound`, discretizing $A_0$ on a fixed finite lattice box $B(0, R_*)$ (independent of $a, \beta, L$) produces a fixed compactly supported off-tree tangent vector $v$ supported strictly inside $B(0, R_*)$ such that
   $$\bar{Q}_2^{(k)}(v) := \sum_{y \in \mathbb{Z}^k \times \{0\}^{4-k}} Q_2^{(y)}(v) \neq 0.$$
   *(Explicit discrete verification for ALL $k = 0, 1, 2, 3, 4$ in `verify_track4_identities.py` `[PASS 4]`.)*
2. **Disjoint-box conditioning:** For $k=4$, tile $\operatorname{supp}(w)$ in $\mathbb{Z}^4$ by disjoint enlarged 4D boxes $B_j = B(x_j, R_* + 2 R_0 + 2)$ spaced by $D_{\text{tile}} = 2 R_* + 4 R_0 + 5$ (independent of $a, \beta, L$). For $k \in \{0, 1, 2, 3\}$, tile the $k$-dimensional interior box $I_1 \times \dots \times I_k \times \{0\}^{4-k}$ along the $k$ active coordinates by centers $x_j$ spaced by $D_{\text{tile}}$, with 4D boxes $B_j = B(x_j, R_* + 2 R_0 + 2)$ (still pairwise disjoint in $\mathbb{Z}^4$!). Let $\mathcal{G}_{\text{ext}}$ be the $\sigma$-algebra of all links outside the interior perturbation cores $\bigcup_j B(x_j, R_*)$, together with a fixed spanning tree $T_j$ inside each box $B_j$. Because the cores are separated by $> 2 R_0 + 2$, no Wilson plaquette and no stencil of $P_q(y)$ meets two different cores; hence conditional on $\mathcal{G}_{\text{ext}}$, the sums $Y_j := \sum_{y : \operatorname{supp}(P_q(y)) \cap B(x_j, R_*) \neq \emptyset} w(y) P_q(y)$ are **mutually independent**.
3. **Tree-transported Haar perturbation in each core (Fix per `REVIEW-track4` Break 2):** By `#36`, the good event $G_j$ that every plaquette in $B_j$ satisfies $\|U_p - I\| \le R/\sqrt{\beta}$ has $\mu_\beta(G_j) \ge 1/2$ for fixed $R$ independent of $\beta, L$. Inside each box $B_j$, let $g_x \in \mathrm{SU}(2)$ be the $\mathcal{G}_{\text{ext}}$-measurable parallel transport from the root $x_j$ to vertex $x \in B_j$ along the held spanning tree $T_j$. Apply the conditionally Haar-preserving map $T_\pm^{(j)}$ that leaves all tree links fixed and left-multiplies each off-tree interior link $e = (x, \mu) \in B(x_j, R_*)$ by the **tree-conjugated** factor:
   $$U_e \longmapsto \exp\!\left(\pm g_x^{-1} v_e g_x / \sqrt{\beta}\right) U_e.$$
   Because $g_x$ depends ONLY on the held spanning-tree links in $\mathcal{G}_{\text{ext}}$, $T_\pm^{(j)}$ preserves conditional product Haar measure on the off-tree links, and in the tree-fixed gauge ($U_e^{\text{tree}} = g_x U_e g_{x+\hat\mu}^{-1}$) it shifts off-tree link logs by the exact deterministic vector $\pm v_e/\sqrt{\beta}$ (with zero random rotation!). Every affected plaquette lies inside $B_j$, so $|\Delta A_W| \le K_R$ on $G_j$. For $k=4$ smooth $w$ ($w(y) = w(x_j)(1 + O(a))$ across $B_j$) or $k$-dimensional box indicator $w = \lambda \mathbf{1}_{I_1 \times \dots \times I_k \times \{0\}^{4-k}}$ (where $w(y) = \lambda$ on the $k$-slice inside $B_j$ and $0$ off it, isolating $\bar{Q}_2^{(k)}(v)$):
   $$Y_j(T_+^{(j)} U) + Y_j(T_-^{(j)} U) - 2 Y_j(U) = \frac{2 w(x_j) \bar{Q}_2^{(k)}(v)}{\beta}(1 + O(a)) + O_R(|w(x_j)| \beta^{-3/2}).$$
   By the Cauchy-Schwarz variance argument of `RegLocalNondegen.md §3`, $\mathbb{E}[\operatorname{Var}(Y_j \mid \mathcal{G}_{\text{ext}})] \ge c_1 \beta^{-2} |w(x_j)|^2$. Summing over the $\Theta(D_{\text{tile}}^{-k} |\operatorname{supp}(w)|)$ independent tiles and applying $\operatorname{Var}(O) \ge \mathbb{E}[\operatorname{Var}(O \mid \mathcal{G}_{\text{ext}})]$ proves the claim. $\square$

**Corollary 1.4 (Vanishing Linear Overlap for ALL Raw Linear Functionals, Including $Z = \beta A_{\text{raw}}/(aH)$, `CONDITIONAL` on full `AcceptanceSpec` `8e404f1` + arity-2 convergence).**
Under the full accepted family (Dot 05:40 & 11:40 UTC `8e404f1`: $|c_{N,p}|^{\pm 1} \le C_\varepsilon a^{-\varepsilon}$, $t_N^{-2} \asymp \beta$ up to subpower/log factors) and accepted arity-2 convergence ($F_{\text{reg}} \to G(n) \in (0, \infty)$, $B_{\text{reg}}(t) < \infty$):
1. **4D raw smear at Dot's weak scale $Z = \beta A_{\text{raw}}/(aH)$ is `REFUTED` as an $O(1)$ overlap statistic (Dot 11:40 UTC):** Here $A_{\text{raw}} = \sum_o h(ao) P_q(o)$ is a **4D smooth smear** ($k=4$, true bare norm $\Theta(a^{-2}\beta^{-1})$ by Theorem 1.3), normalized by the weak double-odd scale $a H_{\text{raw}} / \beta \asymp a^{-3}/\beta$ (losing an extra factor of $a$ relative to $\|A_{\text{raw}}\|_2$). With $H_{\text{raw}} = \sum |h(ao)| \asymp a^{-4}$ and $\sqrt{F_{\text{raw}}} = t_N^2 \sqrt{F_{\text{reg}}}/|c_{N,p}| = \beta^{-1} a^{\pm o(1)}$:
   $$\eta := \frac{\beta \sqrt{F_{\text{raw}}}}{a H_{\text{raw}}} = \frac{\beta t_N^2 \sqrt{F_{\text{reg}}}}{a H_{\text{raw}} |c_{N,p}|} \le a^{3 - o(1)} \longrightarrow 0,$$
   and RP Cauchy bounds its normalized overlap by $O(a^{3-o(1)})$.
2. **4D raw smear at its OWN true $L^2$ norm (`PROVED` given `AcceptanceSpec` + Thm 1.3):** For $A_{\text{raw}}$ itself ($k=4$), RP Cauchy gives $|\mathbb{E}[\hat{h} \cdot A_{\text{raw}}]| \le \sqrt{B_{\text{raw}}(t) F_{\text{raw}}}/\sqrt{F_{\text{raw}}} = \sqrt{B_{\text{raw}}(t)} = \beta^{-1} a^{\pm o(1)}$, while Theorem 1.3 gives $\|A_{\text{raw}}\|_2 \ge c a^{-2} \beta^{-1}$. Hence $\rho(\hat{h}, A_{\text{raw}}) \le C a^{2 - o(1)} \to 0$ (matching `X78`).
3. **Lower-dimensional raw sums $k \in \{0, 1, 2, 3\}$ (`CONDITIONAL` on uniform separated-pointwise covariance regularity $|\mathbb{E}[\hat{h}\cdot O_{\text{reg}}(x)]| \le C$):** Accepted 4D-smeared arity-2 convergence alone does NOT automatically bound pointwise/slice separated covariances; under the standard separated-pointwise regularity bound $|\mathbb{E}[\hat{h}\cdot O_{\text{reg}}(x)]| \le C$, a $k$-dimensional box sum $O_k = \sum_{I_1\times\dots\times I_k} P_q$ has registered covariance $O(a^{4-k})$ and (by Theorem 1.3) norm $\Omega(a^{-k/2} a^{-o(1)})$, yielding the sharp ceiling table:

| Test observable | Dim $k$ / Normalization | Bare $\|O\|_2$ | Max linear overlap $\rho(\hat{h}, O)$ (4D) | Status |
|---|---|---|---|---|
| 4D smear $A_{\text{raw}}$ at bare scale $H/\beta$ | $k=4$, weak $H/\beta$ | — | $O(a^{4-o(1)})$ | `REFUTED` (Dot 11:23/11:40) |
| 4D smear $Z = \beta A_{\text{raw}}/(aH)$ | $k=4$, weak $aH/\beta$ | — | $O(a^{3-o(1)})$ | `REFUTED` (Dot 11:40) |
| 4D raw smear $A_{\text{raw}}$ at own $L^2$ norm | $k=4$, own $L^2$ | $\Theta(a^{-2}\beta^{-1})$ | $O(a^{2-o(1)})$ | `REFUTED` (`X78` + Thm 1.3) |
| Single bare local $P_q(x)$ | $k=0$ (needs ptwise reg.) | $\Theta(\beta^{-1})$ | $O(a^{4-o(1)})$ | `REFUTED` (cond. ptwise reg.) |
| 2D rectangular prefix $R_{I_1, I_2}$ | $k=2$ (needs ptwise reg.) | $\Theta(a^{-1}\beta^{-1})$ | $O(a^{3-o(1)})$ | `REFUTED` (cond. ptwise reg.) |
| 3D slice sum $R_{3D}$ | $k=3$ (needs ptwise reg.) | $\Theta(a^{-3/2}\beta^{-1})$ | $O(a^{5/2-o(1)})$ | `REFUTED` (cond. ptwise reg.) |
| **Thick bilinear coarse shear $\mathcal{M}_{12}^{(r)}(t_0)$** | **Thick ($r > 0$)** | **$\Theta_r(1)$ (reg.)** | **$\Theta_r(1)$ (cutoff-independent!)** | **`VIABLE` (Mechanism A)** |
| **Window forecast $S_0 = D/K_w$** | **Buffered ($d_0 \ge 3/4$)** | **$\Theta(1)$ (if `W2`)** | **$\Theta(1)$** | **`VIABLE` (`X78`)** |

*(In `verify_track4_identities.py` `[PASS 3b]`, exact FFT in $d=3$ confirms $\rho(O_0) \sim a^{3.00}$ ($a^d$), $\rho(O_d) \sim a^{1.63 \to 1.50}$ ($a^{d/2}$), while single-slice thick bilinear shear $\mathcal{M}_{12}^{(r)}(t_0)$ stabilizes cleanly to an $a$-independent constant $0.0179$ at $L=16,32,48$!)*

### 1.3 Exact Surviving Coarse-Field Interface (Bridge to Track 6 `magnetic-sector` & Astra) [`CHECKED` / `OPEN`]

To bypass BOTH the $a^{-4}$ contact divergence (Theorem 1.3), thin-path erasure (Dot 11:23), and raw temporal electric $1/a$ contact (`dot_ward_shear.md §3`), a cut-supported detector with $\Theta(1)$ overlap MUST be a **bilinear composite of separately smeared (thick, physical radius $r > 0$) gauge-covariant spatial magnetic fields** on a single time slice $t_0$:
$$\mathcal{M}_{12}^{(r)}(t_0) := \int_{\Sigma_{t_0}} \chi(\mathbf{X})\, \operatorname{Tr}\!\left(B_1^{(r)}(t_0, \mathbf{X})\, B_2^{(r)}(t_0, \mathbf{X})\right) d^3\mathbf{X},$$
where $B_i^{(r)}$ is constructed purely from spatial links on slice $t_0$ via a gauge-covariant spatial smearing of physical radius $r > 0$ (e.g., spatial-only Yang-Mills gradient flow at physical flow time $\tau = r^2$, or coarse-blocked $r \times r$ spatial Wilson loops parallel-transported to a common anchor).
- **Properties:** (i) Strictly supported on a single spatial time slice $t_0$ (exact RP preserved, zero temporal thickness, zero raw electric contact); (ii) Exact double-odd symmetry ($\epsilon_1 = \epsilon_2 = -1$, $\epsilon_0 = \epsilon_3 = +1$, zero mean); (iii) Thick (uses all $O((r/a)^3)$ spatial links in each $r$-ball, immune to thin-path erasure); (iv) Cutoff-independent $\Theta_r(1)$ variance and $\Theta_r(1)$ normalized overlap with $\hat{h}$ in free Maxwell/perturbation theory.
- **KT1/KT2 Check (Honest Scope):** $\Theta_r(1)$ overlap holds in 4D U(1) Maxwell too! Hence $\mathcal{M}_{12}^{(r)}(t_0)$ solves the **normalization/overlap interface** (not the mass gap). Proving a strict decay ratio $q < 1$ or non-Abelian stiffness lower bound for $\mathcal{M}_{12}^{(r)}(t_0)$ in interacting 4D SU(2) is `OPEN` and handed directly to Track 6 (`magnetic-sector`).

---

## 2. Exact Residual Fisher Analysis: Weitzenböck Identity, Elimination Obstruction, and Buffer-Projected Bound (`PROVED` / `CHECKED`)

Let $v$ be a smooth gauge-covariant, divergence-free ($\operatorname{div}_{\text{Haar}} v = 0$), zero-acceleration ($D_v v = 0$) cut vector field (such as Dot's 11:23 adaptive orthogonal rotor supported on $\mu$-links with clipped amplitude from a perpendicular plaquette $p_\perp(e)$ excluding all moved $\mu$-links). Write $S_v := D_v A_W$ (Wilson score), $W_v := D_v^2 A_W$ (Wilson directional Hessian), $V(X) := \operatorname{Var}(h(Y) \mid X) \ge 0$ (conditional source residual variance given cut data $X$), $\Delta := \mathbb{E}[V]$, and $I_V(v) := \mathbb{E}[(D_v V)^2 / V]$.

### 2.1 Exact Weighted-Pressure / Weitzenböck Identity & Elimination Obstruction [`PROVED`]

**Proposition 2.1 (Exact Weitzenböck / Weighted-Pressure Identity, `PROVED`).**
On the compact gauge manifold $\mathrm{SU}(2)^{|E|}$ with strictly positive Wilson density $e^{-A_W} > 0$, any nonconstant $h(Y)$ satisfies $\min_X V(X) > 0$, so $f := \sqrt{V} \in C^\infty(\mathrm{SU}(2)^{|E|})$ everywhere (no boundary/singular-set terms at $V=0$), $I_V(v) = 4 \mathbb{E}[(D_v f)^2]$, and $D_v^* f := -D_v f + f S_v$. Then for any $\operatorname{div}_{\text{Haar}} v = 0$, $D_v v = 0$:
$$\mathbb{E}\!\left[(D_v^* f)^2\right] = \mathbb{E}\!\left[V\!\left(S_v - \frac{D_v V}{2V}\right)^2\right] = \mathbb{E}\!\left[V\, D_v^2 A_W\right] + \frac{1}{4} I_V(v).$$
Since $|D_v^2 A_W| \le C \beta \|v\|^2$ and $\mathbb{E}[V \|v\|^2] \le \Delta$, this immediately reproduces Dot's 11:23 bound $\le C \beta \Delta + \frac{1}{4} I_V(v)$.

*Proof.* Integrate by parts with $\operatorname{div}_{\text{Haar}} v = 0$: $\mathbb{E}[f^2 S_v^2] = \mathbb{E}[D_v(f^2 S_v)] = 2\mathbb{E}[f (D_v f) S_v] + \mathbb{E}[f^2 D_v^2 A_W]$. Subtracting $2\mathbb{E}[f (D_v f) S_v]$ and adding $\mathbb{E}[(D_v f)^2]$ to both sides gives $\mathbb{E}[(f S_v - D_v f)^2] = \mathbb{E}[f^2 D_v^2 A_W] + \mathbb{E}[(D_v f)^2]$. $\square$

**Proposition 2.2 (Sharp Obstruction to Eliminating $I_V(v)$ Universally, `PROVED`).**
No universal Wilson score/Hessian identity independent of the specific conditional-variance structure of $V$ can bound $\mathbb{E}[V S_v^2] \le C \beta \Delta$ without an $I_V(v)$-type derivative term.

*Proof.* On a 1D Gaussian $X \sim \mathcal{N}(0, \beta^{-1})$ with $A_W(x) = \frac{\beta}{2} x^2$, $v = \partial_x$ ($\operatorname{div} v = 0$, $D_v v = 0$), take $f_k(x) = c_k x^k$ normalized so $\Delta = \mathbb{E}[f_k^2] = 1$. Exact moments give $\mathbb{E}[V D_v^2 A_W] = \beta$ (independent of $k$), while $\mathbb{E}[V S_v^2] = (2k + 1)\beta \to \infty$ as $k \to \infty$, matched by $I_V(v)/4 = \frac{k^2}{2k-1}\beta = \Theta(k \beta)$. *(Checked in `verify_track4_identities.py` `[PASS 2a]`.)* $\square$

### 2.2 NEW Exact Buffer-Projected Residual Fisher Bound (Zero Kurtosis Needed!) [`PROVED`]

Now use the **actual** structure of $V(X) = \operatorname{Var}(h(Y) \mid X)$, where the cut $X$ (acted on by $v$) is separated from the support $Y$ of $h(Y)$ by buffer variable(s) $Z$ of physical thickness $d_0 > 0$ (on the periodic `#64/#210` torus, $Z = (Z_L, Z_R)$ consists of both arcs separating $X$ and $Y$, and $A_{\text{int}}(X, Z)$ contains **both** temporal layers adjacent to $X$). By the Markov property of the Wilson measure, $X$ couples ONLY to its immediate adjacent temporal layers inside $Z$ via $A_{\text{int}}(X, Z)$; write $\psi_v(X, Z) := -D_v A_{\text{int}}(X, Z)$. (Note: Theorem 2.3 does not even require $\operatorname{div}_{\text{Haar}} v = 0$, since $v$ differentiates the conditioning variable $X$.)

**Theorem 2.3 (Exact Buffer-Projected Residual Fisher Bound, `PROVED` for actual 4D SU(2) Wilson).**
Define the **buffer-projected conditional score** at separation $d_0$:
$$\bar{\psi}_v(X, Y) := \mathbb{E}[\psi_v(X, Z) \mid X, Y] - \mathbb{E}[\psi_v(X, Z) \mid X].$$
Then unconditionally in the exact 4D SU(2) Wilson measure:
$$I_V(v) = \mathbb{E}\!\left[\frac{(D_v V(X))^2}{V(X)}\right] \le \mathbb{E}\!\left[(h(Y) - m(X))^2 \, \bar{\psi}_v(X, Y)^2\right],$$
where $m(X) := \mathbb{E}[h(Y) \mid X]$.
*(We also have the unprojected kurtosis bound $I_V(v) \le \mathbb{E}[\kappa_4(X)\, V(X)\, \operatorname{Var}_X(\psi_v)]$ where $\kappa_4(X) = \mathbb{E}_X[(h-m)^4]/V(X)^2$, but Theorem 2.3 eliminates $\kappa_4(X)$ completely!)*

*Proof.* Differentiating $V(X) = \mathbb{E}[(h(Y) - m(X))^2 \mid X]$ along $v$ (which acts only on $X$, with $\operatorname{div}_{\text{Haar}} v = 0$, while $h(Y)$ is independent of $X$):
$$D_v V(X) = \mathbb{E}\!\left[(h(Y) - m(X))^2 \big(\psi_v(X, Z) - \mathbb{E}[\psi_v \mid X]\big) \;\middle|\; X\right] - 2(D_v m(X))\underbrace{\mathbb{E}[h(Y) - m(X) \mid X]}_{=\,0}.$$
Taking the inner conditional expectation over $Z$ given $(X, Y)$ (since $(h(Y)-m(X))^2$ is $(X, Y)$-measurable):
$$D_v V(X) = \mathbb{E}\!\left[(h(Y) - m(X))^2 \, \bar{\psi}_v(X, Y) \;\middle|\; X\right].$$
Applying Cauchy-Schwarz under $\mathbb{E}[\,\cdot \mid X]$ by splitting $(h-m)^2 = (h-m)\cdot (h-m)$:
$$(D_v V(X))^2 \le \mathbb{E}\!\left[(h(Y) - m(X))^2 \mid X\right] \cdot \mathbb{E}\!\left[(h(Y) - m(X))^2 \bar{\psi}_v(X, Y)^2 \mid X\right] = V(X)\, \mathbb{E}\!\left[(h(Y) - m(X))^2 \bar{\psi}_v(X, Y)^2 \mid X\right].$$
Dividing by $V(X)$ (on $\{V(X) = 0\}$, $h(Y) = m(X)$ a.s. given $X$ so $D_v V(X) = 0$) and taking $\mathbb{E}[\,\cdot\,]$ yields the theorem. $\square$

**Physical & Kill-Test Assessment (`CHECKED` / `OPEN`):**
- **Dramatic UV suppression (`CHECKED` in `verify_track4_identities.py` `[PASS 2b]`):** While the raw temporal-plaquette score $\psi_v$ has $\operatorname{Var}(\psi_v) = \Theta(\beta \|v\|^2)$, projecting onto $(X, Y)$ across physical buffer $d_0 > 0$ kills UV modes $|k| \gg 1/d_0$: in 4D free Maxwell, $\operatorname{Var}(\bar{\psi}_v) = O(\beta a^4 / d_0^4)$ for a single link and $O(\beta a / d_0)$ (dimensionless $a/d_0$ via exact 3D integral $\beta a \int \frac{d^3 p}{(2\pi)^3} |\hat{\tilde{v}}(p)|^2 \frac{p e^{-p d_0}}{\sinh(p d_0)} \le \frac{\beta a}{d_0}\|v\|_{\ell^2}^2$) even for a smooth macroscopic unit-$\ell^2$ cut vector $v$, giving $I_V(v) = o(\beta \Delta) \ll C\beta\Delta$!
- **What remains `OPEN` for SU(2):** Controlling $\mathbb{E}[(h - m)^2 \bar{\psi}_v^2] \le C \beta \Delta$ in interacting 4D SU(2) Wilson requires controlling the *buffered* conditional electric-field response $\bar{\psi}_v(X, Y)$ on source-residual-weighted configurations (a non-Gaussian buffer regularity problem, much milder than raw kurtosis $\kappa_4$).
- **KT1 Check (Honest Scope):** Because $I_V(v) \ll \beta \Delta$ ALREADY holds in 4D U(1) Maxwell, bounding $I_V(v) \le C \beta \Delta$ is strictly a **non-gap upper regularity lemma** for Dot's weighted pressure inequality. It CANNOT by itself prove $\Delta \ge \delta D_{\text{near}}$; a genuinely non-Abelian SU(2) **lower bound** on the macro force response (which fails in 4D U(1) and $d=5$ SU(2)) is still required.

---

## 3. Exact SU(2) Transverse Magnetic Hessian & Single- vs Two-Orientation Curvature Split (`PROVED` / `CHECKED` — Interface to Track 6)

Consider any spatial plaquette $p = (e_1, e_2, e_3^{-1}, e_4^{-1})$ with holonomy $U_p = U_1 U_2 U_3^{-1} U_4^{-1} = u_0 I + i \vec{u}_p \cdot \vec{\sigma} \in \mathrm{SU}(2)$ ($u_0 = 1 - d_p$, $\vec{u}_p \approx \frac{1}{2} a^2 \vec{B}_p$) under a gauge-covariant link deformation $U_k(s) = e^{s \xi_k} U_k$ ($\xi_k = i \vec{\xi}_k \cdot \vec{\sigma} \in \mathfrak{su}(2)$). Parallel-transport the four variations to the base vertex of $p$:
$$X_1 = \xi_1, \quad X_2 = U_1 \xi_2 U_1^{-1}, \quad X_3 = -(U_1 U_2 U_3^{-1})\xi_3(U_1 U_2 U_3^{-1})^{-1}, \quad X_4 = -U_p \xi_4 U_p^{-1},$$
with real 3-vectors $\vec{v}_k$ ($X_k = i \vec{v}_k \cdot \vec{\sigma}$) and discrete covariant curl $\vec{\Sigma}_p := \vec{v}_1 + \vec{v}_2 + \vec{v}_3 + \vec{v}_4$.

**Theorem 3.1 (Exact SU(2) Plaquette Magnetic Hessian & Orientation Dichotomy, `PROVED`).**
Let $a_p(s) := 1 - \frac{1}{2}\operatorname{Re}\operatorname{Tr}(U_p(s))$. Then at $s = 0$:
$$a_p''(0) = \underbrace{u_0\, |\vec{\Sigma}_p|^2}_{\text{Abelian-like kinetic } (1-d_p)|(d_A \xi)_p|^2} \;+\; \underbrace{\vec{C}_p(\xi)\cdot \vec{u}_p}_{\text{purely non-Abelian signed curvature}}, \qquad \vec{C}_p(\xi) := -2 \sum_{1 \le i < j \le 4} (\vec{v}_i \times \vec{v}_j).$$
Moreover:
1. **U(1) Maxwell kill check:** In $\mathrm{U}(1)$, $\vec{C}_p(\xi) \equiv 0$ identically; the signed curvature term is **100% non-Abelian** (the exact lattice paramagnetic / Savvidy spin-1 coupling $2g\operatorname{Tr}([\xi_\mu, \xi_\nu] F_{\mu\nu})$).
2. **Exact single-orientation trace-cyclicity reduction & true $\hat{\nu}$-parallel transport (`PROVED`, repaired per `REVIEW-track4` Break 1):** Suppose $\xi$ moves links of **only one orientation** $\mu$ (so $X_2 = X_4 = 0$ on every $(\mu, \nu)$ plaquette). Write the link variation at $x + \hat\nu$ relative to true $\hat\nu$-parallel transport along $U_4 = U(x, x+\hat\nu)$ as $\xi_3 = U_4^\dagger(\xi_1 + \tilde{\delta}) U_4$ (where $\tilde{\delta} = 0$ is exact $\hat\nu$-parallel transport).
   - **Important:** Even at exact $\hat\nu$-parallel transport ($\tilde{\delta} = 0$), because $P_{123} = U_p U_4$, we have $X_3 = -U_p \xi_1 U_p^\dagger \neq -\xi_1$, so the individual curvature term does **NOT** vanish: $\vec{C}_p(\xi)\cdot\vec{u}_p = -4 u_0 |\vec{u}_p \times \vec{v}_1|^2$.
   - **Exact trace-cyclicity cancellation (`PROVED`):** Using $\operatorname{Tr}(U_p(s)) = \operatorname{Tr}\!\big(e^{-s(\xi_1 + \tilde{\delta})} e^{s \xi_1} U_p\big)$, the $-4 u_0 |\vec{u}_p \times \vec{v}_1|^2$ curvature piece cancels identically against the matching part of $u_0 |\vec{\Sigma}_p|^2$, leaving the **exact combined single-orientation Hessian**:
     $$a_p''(0) = u_0 |\vec{\tilde{\delta}}|^2 + 2(\vec{\tilde{\delta}} \times \vec{\xi}_1)\cdot \vec{u}_p.$$
   - **Sharp dichotomy inside single-orientation tapers:**
     - For a pure **scalar taper along $\hat\nu$** ($\tilde{\delta} = (\alpha - 1)\xi_1$, collinear with $\xi_1$), $\vec{\tilde{\delta}} \times \vec{\xi}_1 \equiv 0$, so the signed curvature cancels completely and $a_p''(0) = u_0(\alpha - 1)^2 |\vec{\xi}_1|^2$ (pure kinetic!).
     - For a **non-collinear** transverse variation ($\tilde{\delta} \not\parallel \xi_1$, e.g. parallel-transported along time $\hat 0$ instead of $\hat\nu$ so $\tilde{\delta} \sim [F_{0\nu}, \xi_1] \perp \xi_1$), the signed curvature $2(\vec{\tilde{\delta}} \times \vec{\xi}_1)\cdot \vec{u}_p$ **SURVIVES** — precisely recovering Dot 11:23's signed transverse magnetic curvature!
3. **Two-orientation transverse shear indefiniteness (`PROVED`):** If $\xi$ moves links of **two orthogonal orientations** (e.g., shear deformations $\xi_1, \xi_2 \neq 0$ in the $(1,2)$ plane), then $\vec{C}_p(\xi)\cdot \vec{u}_p = O(|\xi_1|\,|\xi_2|\,|\vec{u}_p|)$ has **ZERO $a$-suppression** and **indefinite sign** (changing sign under opposite relative color polarization of $\xi_1, \xi_2$, producing lattice Nielsen-Olesen negative modes as independently confirmed by Tracks 5 & 6).

*Proof.* Expanding $U_p(s) = e^{s X_1} e^{s X_2} e^{s X_3} e^{s X_4} U_p = \big(I + s \Sigma_p + \frac{s^2}{2}(\Sigma_p^2 + \sum_{i<j}[X_i, X_j]) + O(s^3)\big) U_p$, using $\Sigma_p^2 = -|\vec{\Sigma}_p|^2 I$, $[i\vec{a}\cdot\vec{\sigma}, i\vec{b}\cdot\vec{\sigma}] = -2i(\vec{a}\times\vec{b})\cdot\vec{\sigma}$, and $-\frac{1}{2}\operatorname{Re}\operatorname{Tr}((i\vec{c}\cdot\vec{\sigma})(u_0 I + i\vec{u}_p\cdot\vec{\sigma})) = \vec{c}\cdot\vec{u}_p$ yields the general formula. For item (2), with $\xi_2 = \xi_4 = 0$ and $\xi_3 = U_4^\dagger(\xi_1 + \tilde{\delta})U_4$, trace cyclicity gives $\operatorname{Tr}(e^{s\xi_1} U_1 U_2 U_3^\dagger e^{-s\xi_3} U_4^\dagger) = \operatorname{Tr}(e^{s\xi_1} U_p U_4 e^{-s U_4^\dagger(\xi_1+\tilde{\delta})U_4} U_4^\dagger) = \operatorname{Tr}(e^{-s(\xi_1+\tilde{\delta})} e^{s\xi_1} U_p)$; expanding $e^{-s(\xi_1+\tilde{\delta})} e^{s\xi_1} = I - s\tilde{\delta} + \frac{s^2}{2}(\tilde{\delta}^2 - [\tilde{\delta}, \xi_1]) + O(s^3)$ and taking $-\frac{1}{2}\operatorname{Re}\operatorname{Tr}(\,\cdot\, U_p)$ gives $a_p''(0) = u_0 |\vec{\tilde{\delta}}|^2 + 2(\vec{\tilde{\delta}}\times\vec{\xi}_1)\cdot\vec{u}_p$. *(Verified to $10^{-9}$–$10^{-15}$ in `verify_track4_identities.py` `[PASS 1]` and `reviews-alpha/audit_track4.py` Check 1.)* $\square$

**Implication for Track 6 (`magnetic-sector`) & Dot 11:23 (`OPEN`):**
- For **upper** Hessian control of a physical taper, only **collinear single-orientation** ($\hat\nu$-parallel-transported scalar) tapers eliminate the signed curvature term; **non-collinear** temporal tapers retain $2(\vec{\tilde{\delta}}\times\vec{\xi}_1)\cdot\vec{u}_p$ (Dot 11:23).
- Conversely, for **non-Abelian lower/instability mechanisms** distinguishing 4D SU(2) from 4D U(1) Maxwell, the **two-orientation** transverse magnetic curvature $\vec{C}_p(\xi)\cdot \vec{u}_p$ is the exact lattice operator that vanishes in U(1) and drives the non-Abelian Nielsen-Olesen magnetic screening!

---

## 4. Summary Ledger (Track 4)

| Item | Statement | Status |
|---|---|---|
| Exact Spec Sheet (`#55/#64/#209/#210/#236`) | Complete self-contained target, Lean contract, ordered limits, and `E1`–`E4`/`B74`/`M156`/`X78` bridge audit | `CHECKED` (external Lean/PR inputs tagged `C`) |
| `E1` vs `#55/#64` bridge audit | `#55/#64/#209/#210` closes $m \ge \frac{1}{2} m_{12}$ directly without `ed425af` (`E1`'s `C` gap); `E2`/`E3`/`E4` conditional/not ready for finite-torus isotropic Wilson | `CHECKED` |
| Lemma 1.1 + Cor 1.2 | Double-odd spatial RP bound $\beta\sqrt{F}/H \le C a$ | `PROVED` |
| Theorem 1.3 | Actual 4D SU(2) tree-transported disjoint-box variance floor $\operatorname{Var}(\sum w P_q) \ge c_q \beta^{-2} \sum |w|^2$ (all $k \in \{0,\dots,4\}$) | `PROVED` |
| Corollary 1.4 | Vanishing linear overlap for $Z = \beta A_{\text{raw}}/(aH)$ ($O(a^{3-o(1)})$), own-$L^2$ 4D $A_{\text{raw}}$ ($O(a^{2-o(1)})$), and $k<4$ (given ptwise reg.) | `CONDITIONAL` (on full `AcceptanceSpec` `8e404f1`) |
| Mechanism A ($\mathcal{M}_{12}^{(r)}(t_0)$) | Single-slice thick bilinear magnetic shear achieves $\Theta_r(1)$ cutoff-independent overlap (tested in FFT); non-Abelian decay `OPEN` (Track 6) | `CHECKED` (overlap) / `OPEN` (gap) |
| Prop 2.1 + 2.2 | Exact Weitzenböck identity recovers $C\beta\Delta + I_V(v)/4$; universal elimination of $I_V(v)$ is impossible (high-$k$ Gaussian obstruction) | `PROVED` |
| Theorem 2.3 | Exact buffer-projected Fisher bound $I_V(v) \le \mathbb{E}[(h-m)^2 \bar{\psi}_v^2]$ (zero kurtosis, $O(\beta a/d_0)$ UV-suppressed in 4D Maxwell); interacting SU(2) moment `OPEN` | `PROVED` / `OPEN` (SU(2) moment) |
| Theorem 3.1 | Exact SU(2) magnetic Hessian $u_0|\vec{\Sigma}_p|^2 + \vec{C}_p(\xi)\cdot\vec{u}_p$ + trace-cyclicity single-orient reduction $u_0|\vec{\tilde{\delta}}|^2 + 2(\vec{\tilde{\delta}}\times\vec{\xi}_1)\cdot\vec{u}_p$ | `PROVED` |
