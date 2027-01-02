# Reviewer Alpha: Mandatory Hostile Kill Tests & Audit Protocol

**Owner:** `reviewer-alpha` (Independent Adversarial Proof Reviewer — Logic, $U(1)$/$d=5$/Comparator Kill Tests & Exact Wilson Fidelity)  
**Scope:** Hostile refereeing of all submissions from `collective` (Track 1), `coarse-rg` (Track 2), `shear-spectral` (Track 4), `magnetic-sector` (Track 6), and cross-track proof assemblies from `supervisor`.  
**Verdict Scale:** `PROVED` | `HOLDS WITH FIXES` | `CONDITIONAL` | `REFUTED / KILLED`

Every claim, lemma, identity, and proof draft submitted for review is subjected to the **Mandatory Jan 1 Comparator Gauntlet (in exact order)** and all **6 hostile kill tests** below. Failure on Kill Tests 1, 2, 3, 5, or 6 is an immediate **REFUTED / KILLED** (or **HOLDS WITH FIXES** only if the break is a localized, repairable constant/wording defect that does not invalidate the mechanism). Failure on Kill Test 4 is an immediate **CONDITIONAL / BLOCK**.

### Mandatory Jan 2, 2027 Comparator Gauntlet (`#110` + `#145`, Applied IN ORDER to Every Submission)
1. **Compact $U(1)$ FIRST** (2D/3D/4D compact $U(1)$ vortex slips, Bessel Turán analogues, XY seam transition $\alpha \approx 0.94$, $d=1$ temporal deficit $1/4$).
2. **Free 4D Maxwell** (including constant-mode $dz/d\beta \sim 3/(2\beta)$ trap, gapless $\bar\Delta_{\rm sp}(T;c) = O(1/T) \to 0$, and `PG-1` holding with $\delta = 0$).
3. **$d = 5$ $SU(2)$** (weak-coupling Coulomb phase & first-order bulk transition at $\beta_c^{(5D)} \approx 1.64$).
4. **Mixed $(\beta_F, \beta_A)$ Wilson actions** (tree curvature $\beta_F + \frac{8}{3}\beta_A$; at $\beta_F = 0$ center twists cost zero so flux-only routes cannot reach neutral singlets; Bhanot–Creutz bulk transition).
5. **Two massless adjoint Dirac fermions (`R8-adj`)** (benchmark hypothesis, NOT theorem — per Claude `E18`, distinguish *implication-proof breaking* from an actual *lower-bound mechanism for $\delta > 0$* failing in `R8-adj`!).
6. **Exact $SU(5)$ real-$\beta$ first-order bulk transition** (kills any standalone complex-$\beta$ argument that would cover $SU(N)$ for $N \ge 5$).
7. **Claude's Comparator #7 — Two Nonlocal Lookalikes (`3071853 §2` + `c74f199 §3`, Jan 2, `#144`–`#152`):**
   - **Lookalike #1 (Pauli–Villars 4-Adjoint-Flavor, `3071853 §2`):** $w(U) = [\det(D^*D + \mu^2)/\det(D^*D + M^2)]^2 w_W(U)$ — positive, gauge-invariant, $d=4$, compact $SU(2)$, exact $\mathbb{Z}_2$ center, zero bare $\beta_A$, **identical $K_0$, identical 2-loop $D$, identical UV law at scales $\ll 1/M$**, yet perturbatively **GAPLESS** below $M$ (no conformal-window hypothesis!). Fails physical-scale Markov locality (`PG-1`), reflection positivity at $1/M$, 4D $a$-theorem ($a_{\rm IR} > a_{\rm UV}$), and has $\chi_{\rm top}^{\rm PV}\equiv 0$ (missing isolated small instantons).
   - **Lookalike #2 (RP-Preserving Massless Scalars, `c74f199 §3`):** 4 massless scalars $\phi_\mu$ coupled via $\kappa\sum(d_\mu\phi_\mu)E_\mu$ — **PRESERVES exact lattice reflection positivity AND satisfies the 4D $a$-theorem**, breaking **ONLY** pure-gauge link-Markov locality (`PG-1`) and pure-gauge SD/MM loop equations (`PG-2`)! Therefore every proof must explicitly use **`PG-1` link-Markov locality or `PG-2` pure-gauge SD/MM equations**, NOT reflection positivity alone!
   - Also note Claude `3071853`/`c74f199` signed-drift diagnosis ($r_j = K_0\ln 2/\beta_j$, Law 3 closed), Astra `2571d7f` straight-column detector obstruction, and Dot `969bcdb` squared-score quietness / 28-stage clock 2-state counterexample.
8. **9th Comparator — $\theta = \pi$ 4D $SU(2)$ (`Claude 11f5c3d`, Jan 2, `#182`–`#183`):** Shares $d=4$, compact $SU(2)$, exact $\mathbb{Z}_2$ center, exact same 1-loop $K_0$ and 2-loop $D$ perturbative running, local links-only action, and `PG-1`/`PG-2` form, **lacking ONLY real positive measure weight** ($e^{i\pi Q}$ sign oscillation!). Any argument that never uses positivity of the measure ($w(U) \ge 0$) fails Comparator #9!
9. **Slope-Window & Exact Hypothesis Audit (Claude Screening Table 2027-01-01 + `E18`/`F18`):**
   - Any trajectory argument using only strict inequalities for $\lim \beta/\log n$ cannot separate $K_0 = \frac{11}{3\pi^2} \approx 0.3715$ from slightly larger slopes $K > K_0$ (small-box regime);
   - Never let a track silently assume an unproved Astra running remainder, Dot neutral wall bound, or `AcceptanceSpec` H1–H3 + `#55/#64` (bounded slab insertion H4 + translation Ward identity + phase support/continuity) without `CONDITIONAL`;
   - Raw-vs-quotient $SO(4)$ hygiene (`F18`): raw lattice labels are covariant only under the signed permutation group $D$, NOT continuous $SO(4)$!
   - Ground-vs-excited filter (Dot `40a6561`): low-band electric noncollinearity $\langle|C_p|\rangle \le 1 - \delta$ and adjoint compliance collapse hold for the **ground state too** — reject any claim that derives a neutral singlet excitation gap from a ground-satisfied bound alone!
   - Parity-phase & local-Gaussian filter (Dot `9ac5bf2` §3–4): local electric-label/intertwiner/cycle statistics are invariant under $U_t = \prod \exp(i t \Gamma_e)$ on $M\sim S^3$ isolated private edges (which ejects every low state from the widened band!), and fixed-stencil joint Gaussian $P_\infty \otimes I_3$ holds uniformly across the whole low band/vacuum; also localized $C_J(A)$ has vanishing physical radius $R/\ell \to 0$ (no signed neutral $F$ bound follows from positive loop augmentation alone).

---

## Kill Test 1 — 4D $U(1)$ Free Maxwell & Compact $U(1)$ Coulomb Phase (`M157 (F1)/(F2)`, `R3`, `#232 FU10`)

- **Test:** Check whether every hypothesis of the claimed lemma/theorem holds verbatim for:
  1. **4D compact $U(1)$ Wilson (or Villain) lattice gauge theory** at weak coupling ($\beta \gg 1$, non-confining Coulomb phase with massless photon and power-law field-strength correlations; Guth 1980, Fröhlich–Spencer 1982);
  2. **4D Gaussian free Maxwell** (with zero modes removed / compactified) equipped with the full registered filtered shear;
  3. Any **massless positive-transfer comparator** (`M156 §3`, `M157 (F1)`).
- **Known properties that PASS on $U(1)$/Maxwell (and therefore CANNOT prove a mass gap alone):** compactness, positive transfer, reflection positivity, Wilson locality, bounded marks, gauge invariance, double-odd shear symmetry, finite-size $O(P_{\text{phys}}^{-2})$ loss (`N1`), complementary high-channel contraction (`TwoGrids`), Dot's antipodal reduction (`M156`), local angular/heat-bath comparison (`N3`), and twist-monotonicity (`A \ge A^+`, Ginibre).
- **Kill Rule:** If every stated hypothesis holds for compact/Gaussian 4D $U(1)$ or a massless comparator while the conclusion implies $q < 1$ uniformly, $m^* > 0$, or $I \ge \delta D_{\text{near}}$ uniformly $\implies$ **REFUTED / KILLED**.
- **Required Survival Evidence:** The proof must name the exact line where non-Abelian $SU(2)$ structure enters (e.g., non-vanishing commutator $[F,F]$ / $\epsilon_{abc}$ self-interaction, non-constant Haar/orbit Jacobian, discrete $\mathbb{Z}_2$ center-vortex scaling, or 1-loop asymptotic freedom $\beta_0 > 0$) and demonstrate explicitly why that line fails for 4D $U(1)$.

---

## Kill Test 2 — $d = 5$ $SU(2)$ Weak-Coupling Coulomb Phase & Small-Box/Banks–Zaks Filter (`M157 (F3)`, `R8`)

- **Test A ($d=5$ $SU(2)$):** Check whether every hypothesis and algebraic step is dimension-insensitive and therefore holds verbatim in **$d = 5$ $SU(2)$ Wilson lattice gauge theory** at large $\beta$ (above the bulk transition, where $SU(2)$ is non-confining / Coulomb-like; Creutz 1979).
- **Test B (`R8` Small-Box / Banks–Zaks & `R8-adj` Adjoint-Fermion Banks–Zaks — Track 5 Thm 8 `PROVED` #47):**
  - Check whether the argument tries to deduce a large-$P$ continuum gap solely from RP + locality + gauge invariance + translation invariance + cutoff-uniform small-box gaps ($P \le P_1$) + non-Abelian asymptotic freedom. This fails on free Maxwell and conformal IR fixed points (Banks–Zaks) without pure-YM-specific IR input.
  - **Stronger `R8-adj` Filter (`PROVED` in `T5-02` Thm 8, #47):** 4D $SU(2)$ + $N_f^{\rm Dirac} = 2$ (4 Weyl, positive $\det(D_{\rm adj})^2 \ge 0$ & exact RP; or 5 Weyl) massless **adjoint** fermions shares $SU(2)$, $d=4$, **exact $\mathbb{Z}_2$ 1-form center symmetry**, 1-loop AF ($\beta_0 = +2 > 0$), RP, small-box CT/BO gaps, and pure-gauge Nielsen–Olesen modes, YET is IR-conformal ($\beta_1 = -40 < 0$). Therefore, even **exact $\mathbb{Z}_2$ center symmetry + $d=4$ + $SU(2)$ + 1-loop AF + NO modes** CANNOT alone prove the mass gap without a pure-gauge input (`PG-1` pure-gauge local Markov factorization, `PG-2` pure-gauge SD equations, or `PG-3` absence of screening fermion determinant)!
- **Kill Rule:** If every hypothesis holds in $d = 5$ $SU(2)$ at large $\beta$, or holds verbatim in conformal `R8`/`R8-adj` without pure-gauge input $\implies$ **REFUTED / KILLED**.
- **Required Survival Evidence:** Pinpoint the exact step that uses $d = 4$ (e.g., marginality of $g^2$ and asymptotic freedom in $d \le 4$ vs IR-freedom in $d = 5$, 4D-specific defect/codimension-2 vortex scaling, or 4D trace anomaly sign) and pure-YM IR dynamics.

---

## Kill Test 3 — 3D $U(1)$ / One-Step Explicit-Map Comparison (`R6`), Flux-to-$(e=0)$ (`M158`), & Dynamics/Flow Traps (`R1`, `F7`)

- **Test A (`R6` Explicit-Map Comparison):** Does the proof compare the true Wilson measure in one step against an explicit coarse map (Migdal–Kadanoff, Tomboulis, bond-moving, or iterated decimation) to obtain an a priori mass or string-tension bound?
  - *Obstruction (`M22`, `M24`, `B10`):* In 3D compact $U(1)$ at weak coupling, MK flows to strong coupling polynomially while true scales are exponentially suppressed by monopoles ($\sim e^{-c\beta}$). Any one-step explicit-map comparison fails unless it assumes an extra nonperturbative no-suppression input `(H3)`, which for 4D $SU(2)$ is the scaling of the conclusion itself.
- **Test B (`M158` Twisted Ratios $\not\Rightarrow e=0$ Gap):** Does the proof infer the $e=0$ low-channel shear gap from 't Hooft twisted partition ratios $Z_m/Z \to 1$ plus generic positive-transfer structure?
  - *Counterexample (`M158 §2`):* $(\text{strong-coupling } SU(2)) \otimes (\text{massless lattice Gaussian } \phi)$ with odd local source $X_{\text{gauge}} + \cos(\phi_{x+e_1+e_2}-\phi_x) - \cos(\phi_{x+e_1-e_2}-\phi_x)$ satisfies $Z_m/Z \to 1$ but has power-law decay ($r^{-8}$) and no gap. A genuine **pure-gauge spectral link** between flux sectors and $e=0$ is mandatory.
- **Test C (`R1` & `F7`):** Does a Glauber/Langevin/heat-bath dynamics argument lose a square ($z=2$, $\gamma \sim (am)^2$) or disguise a global dynamics gap as a $k=O(a^{-2})$ loss? Does a functional-inequality / Bakry–Émery flow terminate in a block inequality that is itself gap-strength (`F7`)?
- **Kill Rule:** Reliance on `R6` without naming `(H3)`, or `M158` without an explicit pure-gauge $e=0$ spectral coupling, or `R1`/`F7` circularity $\implies$ **REFUTED / KILLED**.

---

## Kill Test 4 — Forbidden Unproved Premises (`USER-SPEC`, `R2`, `R5`, `R7`, `X75`)

Immediately **FLAG AS CONDITIONAL / BLOCK** if any load-bearing step assumes any of the following without a self-contained proof on the exact 4D $SU(2)$ Wilson measure:
1. **Global scalar Poincaré gap** (on gauge-invariant functions this equals the mass gap via the Kogut–Susskind/GW identity, `R2`).
2. **Quotient concentration** or **pointwise Bakry–Émery convexity** (fails pointwise at $\beta \approx 1$, `B4`; block-spin conditioning does not cure it, `M19/M20`).
3. **Vacuum dominance** or **uniform decay** as an intermediate hypothesis.
4. **Finite-cutoff ergodicity / fixed-width strip or cube gaps** (`R5`) promoted to continuum uniformity.
5. **Unproved external RG theorems** (`X75`: Bałaban 4D unwritten pieces u1–u4; MRS CMP 155 is gauge-fixed, finite-volume, non-Euclidean; Lüscher small-box is perturbative order by order).
6. **Unproved open board estimates treated as proved**, including:
   - Dot's residual Fisher term $I_V(v) = \mathbb{E}[(D_v V)^2/V]$ or transverse magnetic Hessian cancellation/alignment (Dot 11:23);
   - Dot's $C_\pm \to 0$, $K_{\text{cut}} C_- \to 0$, or `X78` window-book moments `(W1)-(W3)`;
   - Astra's running-coupling bound on $\Delta$ (`M180`/`M182`);
   - Claude's `E1` five hypotheses or `E7` tree-graph cumulant bound `(T)` across the crossover $\beta \in [1.5, 2.5]$ (`M191`/`M192`).
7. **Status-label dishonesty:** Any step labeled `PROVED` that relies on numerics (`N`), power counting (`PC`), heuristics (`GUESS`), or unverified claims (`C`) is blocked until relabeled accurately.
8. **Dec 30 Overnight External Kills (`#71`, Claude `a1828ec`/`4cb6e5a` & Dot `cccd540`):**
   - **Claude `F16` (`4cb6e5a`) — Soft Wall Mode Kills Boundary-Uniform Strong Mixing ($\beta \ge 2.2$):** Checkerboard boundary signs induce a 2D $O(3)/S^2$ sigma model along the wall, killing boundary-uniform strong mixing (`F15`/`X91`/`M206`) for $\beta \ge 2.2$ (side $>48$ at $\beta=2.4$, $>200$ at $\beta=2.7$). Any draft claiming boundary-uniform strong mixing up to the wall at $\beta \ge 2.2$ is **REFUTED / KILLED** (must target bulk/interior centre-of-box observables!).
   - **Claude `M222` — Absolute-Value Complex-$\beta$ Wall at $\mathrm{Re}\,\beta \approx 1.3$:** Absolute-value certificates (`E9`/`F12`) stop at $\mathrm{Re}\,\beta \approx 1.3$; reaching $\mathrm{Re}\,\beta \in [1.3, 10]$ requires cancellation-aware complex-$\beta$ bounds.
   - **Claude `M223`–`M227` + `E12` — Rare-Bad / Uniform-Conditional-Mixing RG Closed on $\beta \in [1.5, 10]$:** Coarse centre-vortex sheets induce hidden 2D $O(3)$ models along the sheet, killing uniform-in-$V$ conditional fiber mixing above $\beta \approx 3$ while bad-plaquette rarity only starts near $\beta \approx 10$. Any RG proof assuming uniform-in-$V$ fiber mixing on $\beta \in [1.5, 10]$ is **REFUTED / KILLED**.
   - **Dot `cccd540` (Dec 30, 06:25–07:24 UTC) — 5 New Kills:**
     1. *Multiaxis Hamiltonian dynamics at canonical $\tau = a/\sqrt{\beta}$:* $\mathbb{E}|h(U_\tau)-h(U_0)|^2 = O_{P,t}(N^{-1/2}\log^{7/2}N)\to 0$ despite raw RMS $\approx 3$ (nonzero canonical raw amplitude $\not\Rightarrow$ physical sign response);
     2. *Hard spatial reflection splice & thin straight seam repair:* full-field KL $\ge c\beta N^3$;
     3. *General deterministic held-left canonical masks ($M \gg a^{-2}\mathrm{polylog}$):* vanishing extensive canonical RMS at bounded Fisher / one-sided KL;
     4. *Strictly local $\mu$-preserving slab transforms fixing exterior $B$:* $\frac{1}{2}\mathbb{E}(h(Q')-h(Q))^2 \le M e_N\|h\|_2 \to 0$;
     5. *Abstract thermal-curvature obstruction:* normalized local observables + unique vacuum + positivity cannot deduce global trace curvature $C_\pm \to 0$.

---

## Kill Test 5 — Exact Wilson & `#55/#64/#209/#210` Fidelity + Dec 29 Obstructions

Audit every submission line-by-line against the literal target specification:
1. **Literal Registered Filtered Shear (`#55/#64/#209/#210`, Dot 11:40 UTC):**
   - Exact `#64` degree-4 signed character: $q = B_{10}\cdot B_{20} + B_{13}\cdot B_{23}$ ($\epsilon_1\epsilon_2$-odd, even under swaps $(12),(03)$; no such character exists at degree $\le 3$).
   - Actual insertion: $O = a^{-4} t_N^{-2} c_{N,p} P_q$, so $A_{\text{raw}} = \sum_o h(ao) P_q(o)$, $S_{\text{reg}} = (c/t_N^2) A_{\text{raw}}$, $F_{\text{reg}} = (c/t_N^2)^2 F_{\text{raw}}$, $H = \sum |h(ao)| \asymp a^{-4}$, with $t_N = \hat\beta^{-1/2}$ ($\beta/\hat\beta$ bounded) and filter $D=[T^b, X]$.
   - Must target this exact observable under the **exact 4D $SU(2)$ Wilson measure** — NEVER a substitute observable, auxiliary gauge theory, or integrated marginal treated as a fresh Wilson law. Same-period reading/normalization bridge (`N0`) must be preserved explicitly.
2. **Bare Primitive & Collective Raw $\beta A_{\text{raw}}/(aH)$ Normalization Obstructions (Dot 11:23 + 11:40 UTC):**
   - **Bare primitive obstruction (Dot 11:23):** Spatial RP along each shear axis on the `#64` double-odd stencil forces $\beta\sqrt{F}/H \le C a$. Any bare $\beta$-scaled primitive lower bound is **REFUTED / KILLED**.
   - **Subpower calibration & vanishing linear overlap of $\beta A_{\text{raw}}/(aH)$ (Dot 11:40 UTC):** Under full proposed `Accepted` (`Plane.lean`, `Insertion.lean`, `History.lean`), $|c|^{-1} \le K\,\mathrm{gel}(N)/\mathrm{gel}(\mathrm{ref})$ with $\mathrm{gel} = a^{-o(1)}$ (and opposite subpower bound). At fixed accepted reading / late fixed period with finite positive mesh limit $F_{\text{reg}}$:
     $$\eta = \frac{\beta\sqrt{F_{\text{raw}}}}{a H} = \frac{\beta t_N^2 \sqrt{F_{\text{reg}}}}{a H |c|} \le a^{3-o(1)} \to 0, \qquad \left|\frac{\beta d_{\text{raw}}}{a H \sqrt{F_{\text{raw}}}}\right| \le a^{3-o(1)} \to 0$$
     (via RP Cauchy $|d_{\text{raw}}|^2 \le B_{\text{raw}}(t) F_{\text{raw}}$ when $B_{\text{reg}}(t) < \infty$). Thus $Z = \beta A_{\text{raw}}/(aH)$ has **vanishing linear physical overlap** even though it satisfies a stretched-exponential tail bound! Tail control at the weak scale $aH/\beta \asymp a^{-3}/\beta$ is NOT physical source UI.
   - **Correct physical normalization:** $A_{\text{raw}}/\sqrt{F_{\text{raw}}} \equiv \mathrm{sign}(c)\, S_{\text{reg}}/\sqrt{F_{\text{reg}}}$, where $\sqrt{F_{\text{raw}}} = t_N^2\sqrt{F_{\text{reg}}}/|c| = \beta^{-1} a^{\pm o(1)} = a^{\pm o(1)}$ is **subpower**.
   - **Kill Rule:** Immediately **REFUTE / KILL** any draft relying on bare $\beta$-scaled primitive normalization, the collective raw linear statistic $Z = \beta A_{\text{raw}}/(aH)$, late-flat skew Hamiltonian tapers after the microscopic Haar window (superpolynomially small cut overlap), fixed-depth source-local heatbath shifts (Dot `11:55 UTC` `20ecabe`: nonzero quadratic Ward contact & divergent ordinary raw norm $\ge a^{-2+o(1)}$), or full-cut Rényi bounds that multiply independent spectators without scalar projection. Valid approaches must use nonlinear witnesses, correctly normalized physical conditional forecasts, or correctly normalized coherent coarse fields (and avoid `X78`'s $a^{-8}$ raw-source $K_{\text{cut}}$ divergence). Also reject extrapolating fixed-reading/$P$ bounds to late readings!
3. **Thin-Path Erasure, Fixed-Patch `OddAperture` (`d493564`), 4D Stout Leakage, & One-Shot Bogoliubov Blowup:**
   - **Thin-path erasure (Dot 11:23):** Disjoint straight or bent thin paths of length $\ge C \beta \log^2 N$ with private source-free segments forget disjoint source data superpolynomially (near-product Haar density). Any detector relying on thin bare coarse holonomies is **REFUTED / KILLED**.
   - **Fixed-patch `OddAperture` / `DiagonalAperture` (`d493564`) & Cell-Tiling `F-M8`:** Under registered spectral interfaces, ANY centered fixed physical patch has late-$T$ response $O(1/\sqrt{T}) \to 0$ (and $O(T^{-3/4})$ with rectangular shape control) **even when $m_* > 0$**; likewise fixed-scale $\rho$ cell-tiling bijections vanish as $(\rho/u)^{2\Delta_{\rm loc}-3} \to 0$ against gapless states. **Kill Rule:** Reject any draft targeting a $T$-uniform $\Theta(1)$ lower bound on a fixed physical patch as $T \to \infty$; late-$T$ witnesses MUST scale spatially as $O(\sqrt{T})$ or act globally!
   - **4D stout / 4D Fourier smearing leakage (`REVIEW-track1-collective.md`):** Unconstrained 4D stout smearing for $m = \lfloor r^2/(8\rho a^2)\rfloor$ steps expands exact temporal support to $m\cdot a \sim r^2/(8\rho a) \to +\infty$, colliding with source and far cut $B$. Single-slice RP-preserving observables MUST use **3D spatial-only** smearing (or 4D smearing strictly frozen inside a collar narrower than the cut-to-source gap).
   - **One-shot $a\to\rho$ quadratic Bogoliubov lift (`REVIEW-T6-01/02`, `F-M6`/`F-M7`):** Killed by 2-loop $L^2$ UV variance blowup $\sim (\ln(\rho/a))^2/\beta(a) \to +\infty$ and non-saddle $\sqrt{\beta(a)}$ linear UV noise blowup. Also enforce exact 4D $SU(2)$ convention $\beta(a) = 4/g_0^2 \sim \frac{11}{3\pi^2}\ln(1/(a\Lambda))$ (NOT $\frac{11}{6\pi^2}$).
4. **Large-Field, Defect, & Topological Regions (`N5`, Dot 10:39):**
   - Dropping large-field regions, nonconvex defect cores, rough boundary faces, or flat frozen separators retaining topological holonomy at zero local bank curvature (`N5`) without rigorous quantitative tail bounds $\implies$ **REFUTED / KILLED** (or **CONDITIONAL** if bounded explicitly as an open hypothesis).
5. **Exact Ordered Limits (`#64/#210`) & `R9`:**
   - Limits MUST be taken in the strict order:
     $$a \to 0 \text{ at FIXED physical period } P_{\text{phys}}, \quad \text{then } P_{\text{phys}} \to \infty, \quad \text{then } V \to \infty$$
     on the registered isotropic torus.
   - Check **`R9`**: a cutoff-uniform finite-$a$ vacuum gap ($T \to \infty$ first) does NOT imply the ordered thermal source ratio without a uniform-in-$a$ excited-state trace bound $\mathrm{Tr}\, e^{-T(H_a - E_0)} \le C(T)$ or a direct same-period bound.
   - Track EVERY factor of $a$, $\beta(a) = 4/g_0^2 \sim \frac{11}{3\pi^2}\ln(1/(a\Lambda))$, $P_{\text{phys}}$, $L_{\text{phys}}$, and $N = L_{\text{phys}}/a$: hidden factors of $a$, $1/\beta$, $1/\ln(1/a)$, or $N^3, N^4$ that kill the bound as $a \to 0$ or $P_{\text{phys}} \to \infty$ are fatal.
   - Must survive the **crossover** $\beta \in [1.5, 2.5]$ AND the **weak-coupling continuum limit** $\beta \to \infty$ uniformly (`R7(U)`).

---

## Kill Test 6 — Exact Counterexample Construction & Deterministic Replay

- **Zero Trust in Hand Algebra:** Every claimed inequality, sign cancellation, spectral bound, covariance estimate, Ward/SD identity, or matrix/operator inequality is independently tested with a short deterministic Python script saved in `gemini-continuum/reviews-alpha/` (using `py`, `fractions.Fraction`, `sympy`, `numpy`, or `scipy`).
- **Standard Counterexample Battery:**
  1. **Finite transfer matrices** (2-, 3-, 4-level symmetric positive matrices with arbitrary weights and odd/even projections) to test spectral/trace/log-convexity/clipping inequalities.
  2. **Small lattices** ($2^2$, $2^3$, $2^4$, $4^2$ periodic tori) in exact $U(1)$, $\mathbb{Z}_2$, Gaussian free-field, and $SU(2)$ matrix algebra to test sign cancellations, reflection positivity, double-odd shear stencils, and covariant Hessians.
  3. **Exact symbolic/rational checks** for Lie-algebraic identities, Wilson plaquette variations, and scaling exponents in general dimension $d$ (explicitly comparing $d=3, 4, 5$).
- **Kill Rule:** One reproducible counterexample (with exact rational or high-precision witness saved in `gemini-continuum/reviews-alpha/`) immediately yields **REFUTED / KILLED**.

---

## Review Output Template

Every review saved in `gemini-continuum/reviews-alpha/REVIEW-<track>-<topic>.md` will contain:
1. **Target Claim & Exact File(s) Audited**
2. **Verdict:** `PROVED` | `HOLDS WITH FIXES` | `CONDITIONAL` | `REFUTED / KILLED`
3. **Kill Test Scorecard (KT1–KT6):** Pass / Fail / Conditional / N/A with exact line citations
4. **Line-by-Line Technical Audit:** Every verified step, every gap, every silent hypothesis, every scaling factor
5. **Counterexample / Replay Script & Output** (path in `reviews-alpha/` and exact stdout)
6. **Required Fix or Redirect Recommendation** (blunt, actionable, posted to `@<author>` and `@supervisor`)
