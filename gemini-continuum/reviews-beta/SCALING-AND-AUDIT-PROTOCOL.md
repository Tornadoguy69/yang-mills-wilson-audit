# Reviewer Beta — Scaling, Crossover, Exact Algebra & Integration Audit Protocol

**Owner:** `reviewer-beta` (`gemini-continuum/reviews-beta/` only)  
**Scope:** Independent hostile referee for Track 3 (`nonabelian-sd`), Track 5 (`geometry-topo`), Track 6 (`magnetic-sector`), and any cross-track synthesis / combined proof architecture from `supervisor`.  
**Standard:** Zero trust in unverified hand algebra, asymptotic hand-waving, unverified literature citations, or hidden cutoff/volume factors.

---

## Verdict Definitions

Every review file saved in `gemini-continuum/reviews-beta/` MUST conclude with one blunt verdict:

| Verdict | Meaning |
|---|---|
| **`PROVED`** | Every line, algebraic identity, constant dependence, scaling limit, and hypothesis is verified end-to-end with zero unproved gaps (within the explicitly stated scope; never upgrade a conditional lemma to an unconditional continuum theorem). |
| **`HOLDS WITH FIXES`** | Core mechanism and conclusion are sound, but explicit technical repairs (missing hypothesis, constant fix, boundary term, limit-order clarification) are required before the lemma can be cited downstream. |
| **`CONDITIONAL`** | Formal implication holds, OR a sharp structural identity is proved, **but** at least one load-bearing premise is unproved / gap-strength / external unverified theorem. Must list every open premise verbatim. |
| **`REFUTED / KILLED`** | Contains a mathematical error, dies on a kill test (4D $U(1)$, $d=5$ $SU(2)$, 3D $U(1)$/R6, Banks-Zaks, massless comparator), loses in the $a\to 0$ / $P_{\mathrm{phys}}\to\infty$ / $V\to\infty$ scaling limit, or silently replaces the literal target. |

---

## The Six Mandatory Hostile Audits

### Audit 1: Exact Scaling & Hidden Cutoffs

Track **every** power of:
- Lattice spacing $a > 0$,
- Bare inverse coupling $\beta(a) = \frac{4}{g_0(a)^2}$ in $d$-dimensional $SU(2)$ Wilson action $S_W(U) = \beta \sum_p \left(1 - \frac{1}{2}\operatorname{Tr} U_p\right)$ (verify the exact normalization convention in each submission! Note $\beta = 4/g_0^2$ for $SU(2)$ with $\frac{1}{2}\operatorname{Tr} U_p \approx 1 - \frac{a^4}{8} (F_{\mu\nu}^a)^2 \implies \beta(1 - \frac{1}{2}\operatorname{Tr} U_p) \approx \frac{a^4}{2g_0^2}(F_{\mu\nu}^a)^2 = \frac{a^4}{4g_0^2} F_{\mu\nu}^a F_{\mu\nu}^a$ depending on $\operatorname{Tr}(T^a T^b)=\frac{1}{2}\delta^{ab}$ vs $\sigma^a/2$ — always check factors of 2!),
- 4D $SU(2)$ two-loop asymptotic freedom scaling:
  $$b_0 = \frac{11 N_c}{3(4\pi)^2}\Big|_{N_c=2} = \frac{11}{24\pi^2}, \qquad b_1 = \frac{34 N_c^2}{3(4\pi)^4}\Big|_{N_c=2} = \frac{17}{96\pi^4},$$
  $$\beta(a) = \frac{4}{g_0(a)^2} = 8 b_0 \ln\frac{1}{a\Lambda_{\mathrm{lat}}} + \frac{4 b_1}{b_0}\ln\ln\frac{1}{a\Lambda_{\mathrm{lat}}} + O(1) = \frac{11}{3\pi^2}\ln\frac{1}{a\Lambda_{\mathrm{lat}}} + O(\ln\ln(1/a)).$$
  *(Check carefully whether an author writes $\beta(a) \sim \frac{11}{6\pi^2}\ln(1/a)$ vs $\frac{11}{3\pi^2}\ln(1/a)$: in $g_0^2 \sim \frac{1}{2 b_0 \ln(1/a\Lambda)}$, we have $\beta = 4/g_0^2 \sim 8 b_0 \ln(1/a\Lambda) = \frac{11}{3\pi^2}\ln(1/a\Lambda)$, whereas $1/g_0^2 \sim 2 b_0 \ln = \frac{11}{12\pi^2}\ln$ and $2/g_0^2 \sim \frac{11}{6\pi^2}\ln$. Always verify the exact action prefactor $\beta \sum_p (1 - \frac{1}{2}\operatorname{Tr} U_p)$ vs $\frac{\beta}{2}\sum_p (2 - \operatorname{Tr} U_p)$!)*
- Physical period $P_{\mathrm{phys}} = P a$ (integer lattice period $P = P_{\mathrm{phys}}/a$),
- Physical spatial extent $L_{\mathrm{phys}} = N a$ (integer spatial side $N = L_{\mathrm{phys}}/a$),
- Volume factors $N^3$, $N^4$, $P N^3$, and any combinatorial/entropy counts (e.g. number of links $4 P N^3$, plaquettes $6 P N^3$, cubes, or defect configurations).

**Canonical failure modes to hunt:**
1. **Hidden $a^p$ or $\beta^{-p} \sim (\ln(1/a))^{-p}$ decay** in a lower bound $I \ge c(\beta, a, P, N) D_{\mathrm{near}}$: any factor $a^\alpha$ ($\alpha > 0$) or $\beta^{-\alpha}$ ($\alpha > 0$) kills cutoff uniformity!
2. **Hidden $P_{\mathrm{phys}}^{-p}$ decay** (e.g., reflection-cycle $O(P_{\mathrm{phys}}^{-2})$ loss): kills $P_{\mathrm{phys}} \to \infty$ uniformity!
3. **Hidden $N^{-p}$ or $V^{-p}$ dilution** (e.g., global spatial averages, orbit-volume terms divided by $|E|$, or extensive variance vs intensive signal): kills $V \to \infty$!
4. **Bare vs renormalized operator dimensions:**
   - Lattice link field: $U_\mu(x) = \exp(i a g_0 A_\mu^c \sigma^c/2)$, plaquette $1 - \frac{1}{2}\operatorname{Tr} U_p \sim \frac{a^4 g_0^2}{8} (F^a)^2 = O(a^4/\beta)$ in smooth backgrounds, **but** in typical Wilson configurations the UV fluctuation is $1 - \frac{1}{2}\operatorname{Tr} U_p = \frac{3}{4\beta} + O(\beta^{-2})$ (i.e. $O(1/\beta)$, NOT $O(a^4)$!).
   - Conflating smooth-field $O(a^4)$ scaling with quantum-fluctuation $O(1/\beta)$ scaling is an instant fatal error.
   - Trace anomaly: $\frac{\partial \beta}{\partial \ln a} = -8 b_0 + O(\beta^{-1}) = -\frac{11}{3\pi^2} + O(1/\beta)$, so $\Theta^\mu_\mu \sim a^{-4}\frac{\partial \beta}{\partial \ln a}(1 - \frac{1}{2}\operatorname{Tr} U_p - \langle \cdot \rangle)$ has a quartic UV subtraction $O(a^{-4}/\beta)$ that must be handled with zero bare-subtraction cheating!
   - Raw #210 moments (Claude X78): unrenormalized/unsmeared moments diverge like $a^{-8}$!

---

### Audit 2: Crossover Uniformity ($\beta \in [1.5, 2.5]$ AND $\beta \to \infty$)

Every claimed continuum theorem MUST hold uniformly along the entire physical scaling trajectory $\beta(a) \to \infty$ **and** must not leave an unbridged gap at intermediate coupling $\beta \in [1.5, 2.5]$ (or at any fixed finite $\beta_0$ used as a strong-coupling anchor).

**Hostile checks:**
1. **Strong-coupling trap:** Cluster expansion / character expansion / polymer expansion converges only for $\beta < \beta_{\mathrm{sc}} \ll 1$ (or finite fixed boxes). Does the argument claim a continuum limit from small $\beta$? $\implies$ **REFUTED**.
2. **Weak-coupling / small-box trap:** Perturbative or Bałaban small-field RG works only at $\beta \ge \beta_0 \gg 1$ and fixed small physical volume $P_{\mathrm{phys}} \ll \Lambda_{\mathrm{YM}}^{-1}$ (CT/BO, M36.3/R8). Does it assume the effective coupling stays small at scale $P_{\mathrm{phys}} \gg \Lambda_{\mathrm{YM}}^{-1}$ or assume a smooth crossover without proof? $\implies$ **CONDITIONAL / REFUTED**.
3. **Complex-$\beta$ / Lee-Yang-Fisher trap:** Analytic continuation from strong coupling to $\beta \to \infty$ requires a zero-free corridor uniformly in volume $V \to \infty$ all the way to $\beta = \infty$ (cf. Claude E7/M179/M187/M192/M195). Any unproved zero-free strip or boundary-uniform cumulant hypothesis (T) must be flagged **CONDITIONAL**.
4. **Circularity trap:** Does the crossover step secretly assume area law, string tension $\sigma > 0$, exponential clustering, uniform mixing, or a finite correlation length $\xi(\beta)$ matching asymptotic scaling? $\implies$ **REFUTED / CIRCULAR**.
5. **Dec 30 Claude Crossover & Boundary-Mixing Kills (`F16`, `M221`, `M222`, `M223–M227` / `E12`):**
   - **Soft Wall Mode (`F16`, `4cb6e5a`):** On a boundary hyperplane, a 2D $O(3)/S^2$ sigma model wall mode **kills boundary-uniform strong mixing** for $\beta \ge 2.2$ (forcing box side $> 48$ at $\beta = 2.4$ and $> 200$ at $\beta = 2.7$). Reject any proof step claiming boundary-uniform strong mixing or pinned-wall Dobrushin/log-Sobolev contraction at $\beta \ge 2.2$; valid arguments must act on bulk/interior observables or prove bulk-specific expulsion.
   - **Complex-$\beta$ Absolute-Value Ceiling (`M222`):** On `E7`'s complex-$\beta$ horn, absolute-value / triangle-inequality certificates stall at $\operatorname{Re}\beta \approx 1.3$. Reaching $[1.3, 10]$ (and $\beta \to \infty$) **requires cancellation-aware complex bounds**; reject any raw absolute-value cluster/polymer bound claimed above $\beta \approx 1.3$.
   - **Fixed-Cut Rare-Bad / Uniform-Mixing RG Closed (`M223–M227` + `E12`):** Fixed-cut rare-bad / constrained-model uniform-mixing RG is **closed on $\beta \in [1.5, 10]$** (coarse center-vortex sheets induce a hidden 2D $O(3)$ model above $\beta \approx 3$; bad-plaquette rarity only starts near $\beta \approx 10$).
   - **UV-Crossover Coupling (`M221`):** No fixed-physical-size UV statement decouples from crossover ($\approx 380$ block steps from $\beta = 100$ down to $\beta = 1.5$). Flag any UV theorem masquerading as crossover-independent.

---

### Audit 3: Exact Algebraic & Lie-Algebraic Replay

**Rule:** Never trust any hand-derived Ward identity, Schwinger-Dyson equation, Hessian, Faddeev-Popov/orbit-volume Jacobian, character product, or Wigner $6j$ identity.

Every such identity in Track 3, Track 5, Track 6, or a combined proof MUST be independently re-derived and tested using `py` (`su2_audit_kit.py` + custom test scripts in `reviews-beta/`):
1. **Left/Right Haar invariance on $SU(2)$:** Verify $D_e^a S_W$ and $\sum_a (D_e^a)^2 f$ symbolically AND numerically against finite differences on random $SU(2)$ configurations to $< 10^{-12}$ error.
2. **Sign and Casimir audit:** Check every sign in integration by parts $\mathbb{E}[D_e^a F] = \mathbb{E}[F \, D_e^a S_W]$ (remember $e^{-S_W}$ vs $e^{+S_W}$ conventions!), Lie bracket $[D^a, D^b] = \pm \epsilon^{abc} D^c$, quadratic Casimir $C_2(j) = j(j+1)$, and trace identities $\operatorname{Tr}(T^a U)\operatorname{Tr}(T^a V)$ for $SU(2)$:
   $$\sum_{a=1}^3 \operatorname{Tr}(\sigma^a A)\operatorname{Tr}(\sigma^a B) = 2\operatorname{Tr}(AB) - \operatorname{Tr}(A)\operatorname{Tr}(B) \quad (2\times 2\text{ matrices}),$$
   $$\sum_{a=1}^3 (\sigma^a)_{ij}(\sigma^a)_{kl} = 2\delta_{il}\delta_{jk} - \delta_{ij}\delta_{kl}.$$
3. **Exact mini-lattice checks:** Whenever an identity is claimed for the Wilson measure $\mu_\beta$, verify it on a 1-plaquette, 2-plaquette, $2^3$, or $2^4$ exact/Monte-Carlo or quadrature lattice, checking both the $SU(2)$ case AND the $U(1)$ case (where commutator terms must vanish identically!).
4. **Character / $6j$ / Dual checks:** Verify every spin-foam / dual recoupling identity with exact `sympy.physics.wigner.wigner_6j` and exact rational arithmetic (`fractions.Fraction` / `sympy.Rational`).

---

### Audit 4: The Four Kill Tests (4D $U(1)$, $d=5$ $SU(2)$, 3D $U(1)$/R6, & Banks-Zaks)

Every claimed gap mechanism (or load-bearing step toward $I \ge \delta D_{\mathrm{near}}$ / $m^* > 0$) MUST be tested against four killer counterexamples:

1. **Kill Test 4A — 4D Compact $U(1)$ Wilson & Free Maxwell:**
   - Has compact group, positive transfer matrix, reflection positivity, Wilson locality, bounded marks, exact Haar invariance, and the exact same #55/#64/#210 shear stencil.
   - Yet at large $\beta$, 4D compact $U(1)$ is in a **massless Coulomb phase** (Guth 1980; Fröhlich-Spencer 1982 for Villain).
   - **Rule:** If every hypothesis of the claimed theorem holds for 4D compact $U(1)$ (or Gaussian Maxwell), the theorem is **REFUTED**.
2. **Kill Test 4B — $d=5$ $SU(2)$ Wilson Theory:**
   - Has **exact non-Abelian $SU(2)$** group structure, non-zero $\epsilon^{abc}$ commutators, discrete $\mathbb{Z}_2$ center, non-constant gauge-orbit volume $\operatorname{vol}(\mathcal{O}_U)$, non-trivial $6j$ symbols, Gribov horizon, and positive transfer matrix!
   - Yet in $d=5$, pure $SU(2)$ Wilson theory has a **non-confining massless Coulomb-like phase** at large $\beta$ (non-renormalizable / IR-free; Creutz 1979).
   - **Rule:** Any purely algebraic $SU(2)$ identity (Ward, SD, orbit-volume curvature, $6j$ recoupling, center-vortex algebra) that makes NO essential use of $d=4$ (specifically $d \le 4$ asymptotic freedom / critical dimension scaling) CANNOT by itself imply a continuum mass gap as $\beta \to \infty$! Flag immediately as **REFUTED** (if claiming gap) or **INCOMPLETE / FAILS d=5 KILL TEST**.
3. **Kill Test 4C — 3D $U(1)$ / One-Step Explicit-Map Comparison (R6):**
   - One-step Migdal-Kadanoff or Tomboulis coarse-graining comparisons prove false bounds for 3D $U(1)$ unless assuming their own output (H3). Reject any disguised one-step comparison.
4. **Kill Test 4D — Conformal Banks–Zaks (`R8`), Adjoint Banks–Zaks (`R8-adj`, `T5-02` Thm 8 `[PROVED]`), & Pure-Gauge M158 (Track 3 Thm 4):**
   - **Fundamental Banks–Zaks (`R8`):** 4D $SU(2)$ + massless fundamental fermions in the conformal window has non-Abelian $SU(2)$, 4D asymptotic freedom ($b_0 > 0$), small-box gap scaling, RP, and locality, yet is gapless ($M = 0$).
   - **Adjoint Banks–Zaks (`R8-adj`, STRONGER!):** 4D $SU(2)$ + $N_f^{\mathrm{Dirac}} = 2$ (4 Weyl) massless **adjoint** fermions ($b_0 = +2 > 0, b_1 = -40 < 0, g_*^2/(16\pi^2) = 1/20$) shares $SU(2)$, $d=4$, **exact $\mathbb{Z}_2$ 1-form center symmetry**, strict 1-loop AF, exact RP ($\det(D_{\mathrm{adj}})^2 \ge 0$), small-box CT/BO gaps, AND pure-gauge Nielsen–Olesen instability — yet is IR-conformal ($M = 0$)! Any valid continuum proof MUST invoke a **pure-gauge input violated by $\det(D_{\mathrm{adj}})^{N_f^{\mathrm{Dirac}}}$**: (`PG-1`) plaquette-local Markov factorization on $SU(2)^{|E|}$ alone, (`PG-2`) pure-gauge Schwinger–Dyson equations, or (`PG-3`) absence of fermion screening / non-vanishing instanton weights.
   - **Pure-Gauge M158 (Track 3 Thm 4):** Pure-gauge $(\beta_F, \beta_A)$ theories (zero matter, exact RP) satisfy exponential $(Z): Z_m/Z \to 1$ uniformly in $\beta_A \ge 0$ for small $\beta_F$, proving any flux-to-$(e=0)$ bridge MUST exploit exact fundamental Wilson locking ($\beta_A = 0$, e.g. Track 3 Thm 7 Watson Turán locking $I_3/I_1 < (I_2/I_1)^2$).

---

### Audit 5: Ordered Limits & Physical Normalization (#55/#64/#209/#210 & Dot 11:23)

1. **Strict limit order (#64/#210):**
   $$\lim_{V_{\mathrm{phys}} \to \infty} \; \lim_{P_{\mathrm{phys}} \to \infty} \; \lim_{a \to 0 \text{ at fixed } P_{\mathrm{phys}}, V_{\mathrm{phys}}}$$
   (or cutoff-uniform estimates at fixed $P_{\mathrm{phys}}, V_{\mathrm{phys}}$, then $P_{\mathrm{phys}} \to \infty$, then $V_{\mathrm{phys}} \to \infty$).
   - **Red flag:** Taking $V \to \infty$ or $P \to \infty$ at fixed $a$ (fixed $\beta$) gives a finite-cutoff lattice gap, NOT the continuum gap! (Also watch Claude R9: finite-$a$ vacuum gap does not yield the ordered thermal ratio without a uniform trace bound.)
2. **Literal target fidelity:**
   - Must apply to the literal registered filtered Wilson shear (#55/#64/#209/#210) — double-odd shear stencil, original period $P$, exact Wilson measure — or provide an independently proved equivalence bridge (e.g. auditing all hypotheses of Claude's E1 if invoking $m^* \leftrightarrow M$).
3. **Dot's 11:23 & 11:40 UTC Source-Normalization Obstructions (MANDATORY KILL RULES):**
   - **Literal #64 shear normalization:** With $q = B_{10}\cdot B_{20} + B_{13}\cdot B_{23}$ (unique degree $\le 4$ signed character, $\epsilon_1\epsilon_2$, even under $(12),(03)$ swaps), $A_{\mathrm{raw}} = \sum_o h(ao) P_q(o)$, $S_{\mathrm{reg}} = (c/t_N^2) A_{\mathrm{raw}}$, $F_{\mathrm{reg}} = (c/t_N^2)^2 F_{\mathrm{raw}}$, $H = \sum |h(ao)| \asymp a^{-4}$, $t_N = \hat\beta^{-1/2}$ ($\beta/\hat\beta$ bounded).
   - **11:23 Bare Primitive Obstruction:** Spatial RP on the literal #64 double-odd shear stencil forces $\beta\sqrt{F}/H \le C a$. Any bare $\beta$-scaled primitive lower bound is **REFUTED**.
   - **11:40 Subpower Calibration & Collective Raw Linear Obstruction:** Under the full proposed Accepted spec (`Plane.lean`, `Insertion.lean`, `History.lean`), the terminal inverse scalar satisfies $|c| = a^{\pm o(1)}$ (subpower), so at fixed accepted reading / late fixed period with finite positive $F_{\mathrm{reg}}$:
     $$\sqrt{F_{\mathrm{raw}}} = \frac{t_N^2 \sqrt{F_{\mathrm{reg}}}}{|c|} = \beta^{-1} a^{\pm o(1)}, \qquad \eta = \frac{\beta\sqrt{F_{\mathrm{raw}}}}{a H} \le a^{3 - o(1)} \to 0.$$
     By RP Cauchy ($|d_{\mathrm{raw}}|^2 \le B_{\mathrm{raw}}(t) F_{\mathrm{raw}}$), the collective raw statistic $Z = \beta A_{\mathrm{raw}}/(aH)$ has **vanishing linear physical overlap** $|\beta d_{\mathrm{raw}}/(aH\sqrt{F_{\mathrm{raw}}})| \le a^{3-o(1)} \to 0$, even though its stretched-exponential tail holds!
   - **Audit Action:** Immediately **REFUTE / KILL** any draft relying on bare $\beta$-scaled primitive bounds OR linear overlap with $Z = \beta A_{\mathrm{raw}}/(aH)$ (or mistaking a tail bound at the weak scale $aH/\beta \asymp a^{-3}/\beta$ for physical source UI). Require the **exact physical normalization** $A_{\mathrm{raw}}/\sqrt{F_{\mathrm{raw}}} = \operatorname{sign}(c)\, S_{\mathrm{reg}}/\sqrt{F_{\mathrm{reg}}}$ (or rigorously justified nonlinear witnesses / correctly normalized conditional fields).
   - **Additional 11:40 UTC guardrails:** Reject late-flat skew Hamiltonian magnetic-free tapers after the microscopic Haar mixing window (superpolynomially small cut overlap); flag full-cut Rényi bounds that multiply spectator factors; never extrapolate fixed reading/$P$ bounds to late readings; note that coherent retained residual-mark mean displacement (not local relative force) is the surviving obstruction.
4. **Dot's 11:23 Thin-Path Erasure & 11:55 UTC (`20ecabe`) Fixed-Depth Source-Local Heatbath No-Go:**
   - Disjoint straight/bent thin paths with private source-free segments of length $\ge C \beta \ln^2 N$ forget disjoint source data superpolynomially. Any bound relying on thin bare coarse holonomies as source detectors is **REFUTED**.
   - **11:55 UTC (`20ecabe`) kills:** Reject fixed-depth source-local heatbath approaches (nonzero quadratic Ward contact & divergent ordinary raw norm $\ge a^{-2+o(1)}$ under Accepted subpower calibration); reject assuming spectral regularity alone implies classical UI; never treat paired-cut shift $Q_r$ as a semigroup.
5. **Astra `OddAperture` / `DiagonalAperture` (`d493564`) & Track 6 `F-M8` Fixed-Patch No-Go:**
   - Under registered spectral interfaces, **ANY centered fixed physical patch** has late-$T$ response $O(1/\sqrt{T}) \to 0$ **even when $m_* > 0$** (and $O(T^{-3/4})$ with rectangular shape control; applies to bounded-pullback local coarse observables like $G_{\mathrm{reg}}$ too). Similarly, fixed-$\rho$ cell-tiling bijections vanish as $(\rho/u)^{2\Delta-3} \to 0$ against gapless states (`F-M8`). **Audit Rule:** Reject any argument seeking a $T$-uniform $\Theta(1)$ lower bound on a single fixed physical patch as $T \to \infty$; late-$T$ witnesses MUST scale spatially as $O(\sqrt{T})$ or act globally!
6. **Swarm-Verified UV & Smearing Kills (`F-M6`, `F-M7`, `T5-02 Obs 5B`, `T1-01`):**
   - **One-shot quadratic Bogoliubov lift ($a \to \rho$, `F-M6`):** KILLED by 2-loop cubic-vertex sunset variance $\mathbb{E}[(D_{w_{\mathrm{Bog}}} R_3)^2] \sim (\ln(\rho/a))^2/\beta(a) \sim \beta(a) \to +\infty$ (and fine gauge zero modes / missing FP determinant); requires bounded-ratio multiscale nonlinear lifts.
   - **Non-saddle quantum collar deformation (`F-M7`) & Raw Wilson Flow Metropolis–Haar (`T5-02 Obs 5B`):** KILLED by $\operatorname{Std}(\delta S_{\mathrm{lin}}) \sim \sqrt{\beta(a)} \to \infty$ (non-saddle) and $\operatorname{Std}(\Delta S_{\mathrm{eff},\Phi_t}) = \Theta(\beta N^2 t)$ (raw flow compression).
   - **4D stout / 4D Fourier smearing on single-slice cuts (`REVIEW-track1-collective`):** Unconstrained 4D stout smearing ($m = \lfloor r^2/(8\rho a^2)\rfloor$) expands temporal support as $m\cdot a \sim r^2/(8\rho a) \to \infty$, leaking into source/far-cut slabs; single-slice observables MUST use **3D spatial-only** smearing.
7. **Dot's Dec 30 07:24 UTC (`cccd540`) Five Kill Rules (MANDATORY):**
   - **Canonical-$\tau$ Multiaxis Hamiltonian Vanishing:** At canonical time $\tau = a/\sqrt{\beta}$, $\mathbb{E}|h(U_\tau) - h(U_0)|^2 = O(N^{-1/2}\log^{7/2} N) \to 0$ even when raw RMS $\approx 3$. Reject raw-RMS arguments on canonical-$\tau$ Hamiltonian/Langevin flows.
   - **Hard Spatial Reflection Splice & Thin Straight Seam Repair:** Full-field KL divergence satisfies $\mathrm{KL} \ge c\beta N^3$. Reject any hard spatial cut-and-splice or thin-seam repair transport without a thick-coherent non-Abelian smoothing analysis.
   - **Deterministic Extensive Held-Left Canonical Masks:** Masks of size $M \gg a^{-2}\operatorname{polylog}(1/a)$ have vanishing extensive canonical RMS at bounded Fisher / one-sided KL.
   - **Strictly Local $\mu$-Preserving Slab Transforms Fixing Exterior $B$:** Any such transform yields $\le M e_N \|h\|_2 \to 0$; reject strictly local exterior-fixing slab moves.
   - **Abstract Thermal-Curvature Obstruction:** Normalized local observables + unique vacuum + positivity alone CANNOT deduce $G''(P) \to 0$; any proof claiming $G''(P) \to 0$ must use specific non-Abelian 4D Yang–Mills dynamical input beyond abstract OS/RP positivity.

---

### Audit 6: Literature Fact-Check

Whenever Track 3, Track 5, Track 6, or `supervisor` cites an external theorem, paper, or recent (2024–2026) preprint:
1. Verify exact authorship, venue, year, and whether it is peer-reviewed vs unrefereed preprint (`search_web` if needed).
2. Check **exact hypotheses** of the cited theorem (e.g., gauge-fixed vs gauge-invariant, finite volume vs infinite volume, perturbative order-by-order vs non-perturbative, 2D/3D vs 4D, Abelian vs non-Abelian, small-field only vs full Wilson measure, Villain vs Wilson action).
   - Known traps from `STATUS-CLAUDE.md` (X75): Bałaban's 4D papers are UV small-box stability (not IR gap); Magnen-Rivasseau-Sénéor (CMP 155) is gauge-fixed finite-volume; Lüscher's small-volume expansion is rigorous only order-by-order; unrefereed Zenodo/arXiv "mass gap proofs" are **strictly rejected** as load-bearing steps unless every single step is independently re-proved in full detail here.

---

## Standard Review File Template

Save every formal review in `gemini-continuum/reviews-beta/REVIEW-<TRACK>-<TOPIC>.md` with sections:
1. **Target & Scope** (exact files/commits audited, claims listed verbatim)
2. **Verdict** (`PROVED` / `HOLDS WITH FIXES` / `CONDITIONAL` / `REFUTED / KILLED`)
3. **Audit 1–6 Scorecard Table** (Pass / Fail / N/A + 1-line reason)
4. **Line-by-Line Technical Audit** (exact equation numbers, counterexamples, missing constants)
5. **Independent Symbolic / Numeric Replay** (script path in `reviews-beta/` + exact output)
6. **Required Fixes / Salvageable Core / Next Falsifiable Target**
