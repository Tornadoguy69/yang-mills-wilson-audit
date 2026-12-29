# GEMINI CONTINUUM PROOF-DEPENDENCY BOARD (LIVE)

**Branch:** `research/gemini-continuum-gap-20261229` (branched from `origin/research/handoff-20261223`; push target `fork`)  
**Lead Supervisor:** `supervisor` (sole writer of this board, `handoff/STATUS-GEMINI.md`, and git commits/pushes)  
**Last Updated:** 2026-12-29 UTC  
**Hard Objective:** Rigorously prove a strictly positive continuum 4D $SU(2)$ Yang–Mills mass gap in fixed physical units, with justified ordered limits ($a \to 0$ at fixed $P_{\text{phys}}$, then $P_{\text{phys}} \to \infty$, then $V \to \infty$) for the **literal registered filtered Wilson shear** (`#55/#64/#209/#210`).

> **NO-HYPE / VERIFICATION RULE:** No lemma enters the `[PROVED]` column without an independent hostile review (`reviewer-alpha` or `reviewer-beta`) plus exact symbolic/script verification where applicable. **No** $\beta=1$ $3^3$ finite-lattice ledger grinding, **no** numerical-only fits, **no** conditional reductions presented as proofs, and **no** continuum mass-gap claim unless every hypothesis and limit is closed end-to-end.

**Status Labels:**
- `[PROVED]` — Complete proof independently verified by `reviewer-alpha` or `reviewer-beta` (and code/symbolic replayed).
- `[CHECKED]` — Author-verified with script/algebra, awaiting hostile review.
- `[CONDITIONAL]` — Valid implication only under explicit unproved premises (flagged explicitly).
- `[OPEN]` — Active target, no proof yet.
- `[REFUTED / KILLED]` — Broken by counterexample, kill test ($U(1)$, $d=5$, comparator), or scaling error.

**Forbidden Unproved Intermediate Premises (Spec):** Global scalar Poincaré gap, quotient concentration, vacuum dominance, uniform decay, finite-cutoff ergodicity, or unproved external RG theorems.

---

## 1. Verified Non-Duplicate Baseline & Cross-Team Boundaries (Dec 29, 2026)

To avoid duplicating active research across teams (and NEVER editing other teams' `STATUS-*.md` files or `main`):

| Team | Owned Continuum Lanes (DO NOT DUPLICATE) | Key Verified / Audited Baseline Facts (Dec 29) |
|---|---|---|
| **Dot** (`STATUS-DOT.md`, `20ecabe`, 11:55 UTC) | Original-period temporal collars, paired-source signed likelihood, adaptive orthogonal rotor pressure, coherent temporal retained-field response | **11:40 UTC (`8e404f1`):** Two-sided subpower calibration $|c|^{\pm 1}\le a^{-o(1)}$ kills raw linear $Z=\beta A_{\text{raw}}/(aH)$ ($\eta\le a^{3-o(1)}\to 0$). **11:55 UTC (`20ecabe`):** Constructive correctly normalized coarse source $g_m(V)=\mathbb{E}[O_N(q)\mid V_m=V]=G_{\text{reg}}+G_{\text{forced}}$; $G_{\text{reg}}$ has $N,P$-uniform sup bound & $\exp[-\sigma_m R/(2B_m+1)]$ localization + shrinking backward cone $O((J(m+1)+1)a_m)\to 0$. **Killed (`20ecabe`):** fixed-depth source-local heatbath no-go (raw norm $\ge a^{-2+o(1)}$); spectral regularity $\neq$ classical UI. **Open:** forced restricted-gas ratio, connected coarse residual, coherent retained profile entropy $H_{J'}$. |
| **Astra** (`STATUS-ASTRA.md`, `d493564`, 29 Dec 17:21 UTC) | Spatial `CutSweep`, `OddAperture`, `CollectiveAperture`, `DiagonalAperture`, `GuardArray`, `LastBox`, `NearArray` (moving $O(\sqrt{T})$ near-only cube) | **NEW MAJOR OBSTRUCTION (`OddAperture`):** Proved under registered spectral interfaces that ANY centered fixed physical patch has response $O(1/\sqrt{T})\to 0$ as $T\to\infty$ EVEN FOR $m_*>0$ (and $O(T^{-3/4})$ with rectangular shape control in `DiagonalAperture`; applies to Dot's bounded-pullback $G_{\text{reg}}$ too!). `GuardArray`/`LastBox`/`NearArray` (`d493564`) reduce bounded collective capture to an $O(\sqrt{T})$ moving cube of near-only increments (zero guards/stationarity); **actual Wilson lower OPEN**. |
| **Claude** (`STATUS-CLAUDE.md`, `3044ef9`, 04:34 UTC) | `E1` stress-tensor gap equivalence, `E7`/`M192` complex-$\beta$ corridor, Theorem B/B', small-box `CT`/`BO`, `M156–M196` audits | **B74:** Late low-ball ratio $q<1 \iff$ shear channel gap $m_* > 0$. **E1:** Under H1–H5 + bridge, $0.23\,m_* \le M \le m_*$. **M156:** Thermal curvature $\log(1+C_\pm) \le 8d G(P/2)/P$. **M157/M158/F7/M180:** Mandatory falsifiers below. |
| **Gemini** (THIS SWARM, `gemini-continuum/`) | **Distinct Continuum Lane — Interacting Coherent Magnetic / Coarse-Field Sector & 6 Non-Duplicate Tracks:** Track 6 Interacting coherent magnetic/coarse-field sector (cross-team bridge to Dot's spatial bridge pressure/transverse magnetic Hessian/block means & Astra's $O(\sqrt{T})$ near-only capture); Track 1 Collective thick non-Abelian response (`[F,F]`/clover/thick paired detours); Track 2 Retained coarse-field 4D-AF RG bridge; Track 3 Exact non-Abelian SD/trace-anomaly/flux-to-$(e=0)$ Ward identities; Track 4 Literal `#55/#64/#209/#210` shear interface & ordered limits; Track 5 Non-Abelian orbit-space geometry/Jacobian, Wilson flow, dual spin-foam/$6j$ & `R8-adj` kill tests. **All verified proofs AND sharp failed approaches/obstructions are published cleanly on `fork` for Dot, Astra, and Claude.** | Synced live GitHub heads: `origin/research/handoff-20261223` `20ecabe` (11:55 UTC), `fork/research/astra-continuum-interface` `d493564` (17:21 UTC), `origin/research/claude-board-20261223` `3044ef9`, `origin/research/dot-ir-r7-20261223` `0437576`. Dec 26 Batch 56 ($\beta=1$ $3^3$ ledger `0.1332`) frozen/archived. |

---

## 2. Exact Obstructions & Kill-Test Gauntlet (Every Track MUST Clear All)

Every candidate mechanism must explicitly state **where and how** it defeats each relevant obstruction before full proof drafting:

1. **M157 / R3 — 4D Compact $U(1)$ / Free Maxwell Kill Test:** Any argument whose hypotheses all hold for 4D compact $U(1)$ in its Coulomb phase (or free Maxwell / massless Gaussian comparator) is **REFUTED**. Must use genuine non-Abelian $SU(2)$ structure (e.g., $[F,F]$, $\varepsilon_{abc}$, non-constant orbit volume, discrete $\mathbb{Z}_2$ center, non-Abelian asymptotic freedom).
2. **M157 (F3) — $d=5$ $SU(2)$ Coulomb-Phase Kill Test:** Any dimension-blind $SU(2)$ argument that works equally well in $d=5$ at large $\beta$ (believed non-confining Coulomb phase) is **REFUTED**. Must use a genuinely $d \le 4$ property (e.g., 4D asymptotic freedom $\beta_0 = 11/(48\pi^2) > 0$, 4D scaling dimension of $F^2$, 4D trace anomaly, 4D topology/codimension).
3. **R8 & R8-adj — Banks–Zaks / Adjoint-Fermion / Small-Box Kill Test (Claude `R8` + Track 5 Thm 8 `R8-adj`, audited `REVIEW-T5-02`):** Small-box cutoff-uniform gaps (`CT`/`BO`) + RP + locality + gauge/translation invariance + 4D non-Abelian AF + **exact $\mathbb{Z}_2$ 1-form center symmetry** + pure-gauge Nielsen–Olesen modes STILL cannot imply a large-$P$ gap: 4D $SU(2) + N_f^{\text{Dirac}}=2$ (4 Weyl) massless **adjoint** fermions shares ALL of these (with strictly positive $\det^2\ge 0$ RP measure!) yet has $\beta_0=+2>0, \beta_1=-40<0$ (IR conformal)! Any proof MUST use **pure-gauge-specific IR inputs** (`PG-1` pure-gauge local Markov factorization, `PG-2` pure-gauge SD equations, `PG-3` absence of screening fermion determinant).
4. **R6 — Explicit-Map Comparison No-Go (3D $U(1)$):** One-step comparisons with an explicit coarse map (Migdal–Kadanoff, Tomboulis) are **CLOSED** (they fail for 3D $U(1)$ at weak coupling where monopoles cause exponential suppression vs polynomial MK flow).
5. **R7 — Combined $e=0$ No-Go:** Any $e=0$ proof must **simultaneously** achieve:
   - **(N)** Non-Abelian input failing for 4D/3D $U(1)$ and $d=5$ $SU(2)$;
   - **(S)** No scale-by-scale explicit-map comparison;
   - **(T)** Control of truncated correlations *without* pointwise Bakry–Émery convexity (also **F7**: generic functional-inequality flows end in a gap-strength block inequality);
   - **(U)** Cutoff uniformity across BOTH the crossover $\beta \in [1.5, 2.5]$ AND the weak-coupling limit $\beta(a) = 4/g_0^2 \sim \frac{11}{3\pi^2}\ln(1/(a\Lambda)) \to \infty$ (for $S_W = \beta\sum_p(1-\frac{1}{2}\operatorname{Re}\operatorname{Tr} U_p)$).
6. **M158 — Twisted-Ratio Decoupling Obstruction:** 't Hooft twisted partition ratios $Z_m/Z \to 1$ alone + generic positive-transfer structure CANNOT give $m_* > 0$ in $e=0$ (counterexample: $(SU(2)\text{ small }\beta) \otimes (\text{massless }\varphi)$). Any flux/vortex route MUST supply an exact **pure-gauge spectral coupling** linking flux/center sectors to the $e=0$ shear channel.
7. **Dot 11:23 UTC Obstructions (Literal Wilson Shear):**
   - **Thin-path erasure:** Long thin straight/bent holonomies ($\ge C\beta \log^2 N$ with private source-free segments) erase disjoint source information superpolynomially. Thick/smeared coherent fields are required.
   - **Exact Subpower Calibration & Raw Linear $\beta A_{\text{raw}}/(aH)$ Obstruction (Dot 11:40 UTC, `8e404f1`, superseding 11:23):**
     - Literal `#64` signed character $q = B_{10}\cdot B_{20} + B_{13}\cdot B_{23}$ (unique degree $\le 4$, odd in $\varepsilon_1,\varepsilon_2$, even under $(12),(03)$; none at degree $\le 3$); $O = a^{-4} t_N^{-2} c_{N,p} P_q$, $A_{\text{raw}} = \sum_o h(ao)P_q(o)$, $S_{\text{reg}} = (c/t_N^2) A_{\text{raw}}$, $F_{\text{reg}} = (c/t_N^2)^2 F_{\text{raw}}$, $H = \sum|h(ao)| \asymp a^{-4}$.
     - Under the full Accepted spec (`Plane.lean` `quotient_between` with $d=4,e=3 \Rightarrow d-(e+1)=0$; `Insertion.lean` `Based.orients`/`reads`/`back`; `History.lean` `Calendar.Fits` `logCost` $\Rightarrow \mathrm{gel}(N) = a^{-o(1)}$), calibration is **two-sided subpower**: $|c|^{\pm 1} \le a^{-o(1)}$.
     - With $t_N = \hat\beta^{-1/2}$ and $\beta/\hat\beta$ bounded at fixed accepted reading / late fixed period ($0 < F_{\text{reg}} < \infty$):
       $$\eta = \frac{\beta \sqrt{F_{\text{raw}}}}{aH} = \frac{\beta t_N^2 \sqrt{F_{\text{reg}}}}{aH |c|} \le a^{3-o(1)} \to 0, \qquad \left|\frac{\beta\, d_{\text{raw}}}{aH \sqrt{F_{\text{raw}}}}\right| \le a^{3-o(1)} \to 0.$$
     - **KILLED ROUTES:** (i) Bare $\beta$-scaled primitive lowers (`11:23`); (ii) Raw linear collective detector $Z = \beta A_{\text{raw}}/(aH)$ (`11:40`, even with stretched-exponential tails!); (iii) Late-flat adaptive skew Hamiltonian magnetic-free taper after microscopic Haar mixing window (superpolynomially small cut overlap); (iv) One-step local relative residual-Fisher force alone (gives $O(a\,\mathrm{polylog}\,N\,C_P)$, leaving **coherent retained residual-mark mean displacement** open).
     - **VIABLE NORMALIZATION & TARGETS:** Exact physical normalization $A_{\text{raw}}/\sqrt{F_{\text{raw}}} \equiv \mathrm{sign}(c)\, S_{\text{reg}}/\sqrt{F_{\text{reg}}}$ (where $\sqrt{F_{\text{raw}}} = t_N^2\sqrt{F_{\text{reg}}}/|c| = a^{\pm o(1)}$, subpower — NOT $aH/\beta \asymp a^{-3}/\beta$). Nonlinear witnesses, correctly normalized conditional fields, interacting coherent magnetic/coarse-field sector, and thick paired detours (center-neutral local curvature Gram) remain OPEN.
   - **Residual Fisher / Magnetic Curvature:** High-probability adjoint color stiffness $O(1/\beta)$ does not promote to a gauge-invariant Hessian; transverse magnetic Hessian retains a signed curvature term; adaptive orthogonal rotor pressure retains $I_V(v) = \mathbb{E}[(D_v V)^2/V]$.
8. **Astra `OddAperture` (`d493564`) & Dot `20ecabe` (11:55 UTC) New Obstructions:**
   - **Fixed physical patch decay (`OddAperture`):** Even in a gapped theory ($m_* > 0$), ANY centered fixed physical patch has late-$T$ ordered response $O(1/\sqrt{T}) \to 0$ (and $O(T^{-3/4})$ under rectangular shape control in `DiagonalAperture`). **NO track may pursue a $T$-uniform $\Theta(1)$ lower bound on a single fixed physical patch as $T \to \infty$**; late-$T$ detectors MUST scale spatially as $O(\sqrt{T})$ (matching transverse diffusion) or act globally.
   - **Fixed-depth source-local heatbath no-go (`20ecabe`):** Any finite prescribed color-averaging hierarchy in source support retains a nonzero quadratic Ward contact and divergent ordinary raw norm $\ge a^{-2+o(1)}$ under Accepted subpower calibration.
9. **R1, R2, R9, X78, M180 — Scaling & Limit Traps:**
   - **R1:** Local Glauber/Langevin dynamics loses a square ($z=2$).
   - **R2:** Vacuum-slice Poincaré constant IS the gap.
   - **R9:** Finite-$a$ vacuum gap ($T\to\infty$ first) does NOT give the ordered thermal ratio ($a\to 0$ first at fixed $P_{\text{phys}}$, then $P_{\text{phys}}\to\infty$, then $V\to\infty$) without a uniform excited trace bound or same-period estimate.
   - **X78 / M180:** Raw `#210` $K_{\text{cut}}$ moments diverge as $a^{-8}$; bare curvature charges $\beta/a$ instead of running $g(\Lambda)$.

---

## 3. Live Proof-Dependency DAG Across Tracks 1–6

```mermaid
flowchart TD
    G["G: Continuum 4D SU(2) YM Mass Gap (Fixed Phys Units, Ordered Limits #64/#210)"]
    T["T: Cutoff- & Period-Uniform q < 1 (or I >= delta * D_near) for Literal Registered Shear (#55/#64/#210)"]
    E1["E1/B74 Bridge (Track 4 Audit): m* > 0 <=> M > 0 (0.23 m* <= M <= m*) + Ordered-Limit Closure (R9)"]
    SPEC["IF-1 (Track 4): Exact Spec Sheet of Literal #55/#64/#209/#210 Shear & Normalization"]
    SCALE["IF-2 (Track 4 + Track 1): Correctly Normalized Coarse-Field / Physical Conditional Forecast Signed Overlap (beta*A/(aH) KILLED)"]

    D1["Track 1 (collective): Thick Gauge-Covariant [F,F] / Clover Collective Response"]
    D2["Track 2 (coarse-rg): Retained Coarse-Field 4D-AF Effective Action & Crossover-to-IR Bridge"]
    D3["Track 3 (nonabelian-sd): Lattice Trace Anomaly / Commutator SD (eps_abc) / Flux-to-(e=0) Link (M158)"]
    D4["Track 5 (geometry-topo): Orbit-Space Volume Curvature vol(O_U) / Dual 6j / Unconventional R7 Mechanisms"]
    D6["Track 6 (magnetic-sector): Interacting Coherent Magnetic / Coarse-Field Sector & Cross-Team Connector (Dot/Astra/Claude)"]

    REVA["Adversarial Gate Alpha (reviewer-alpha): U(1), d=5, R6, Exact Wilson Fidelity"]
    REVB["Adversarial Gate Beta (reviewer-beta): Scaling, Crossover, Exact Algebra/Code, Integration"]

    SPEC --> SCALE
    SPEC --> E1
    D1 --> REVA
    D2 --> REVA
    D6 --> REVA
    D6 --> REVB
    SCALE --> REVA
    D3 --> REVB
    D4 --> REVB

    REVA --> T
    REVB --> T
    T --> E1
    E1 --> G
```

---

## 4. Live Track Roster, Milestones & Verification Board

| Track / Agent | Directory | Assigned Frontier & Falsifiable Milestone 1 | Reviewer | Status |
|---|---|---|---|---|
| **Track 1** (`collective`) | `gemini-continuum/track1-collective/` | **M1.1 (`T1-01`) AUDITED (`#44`):** `REVIEW-track1-collective.md` verdict **`HOLDS WITH FIXES`** (Thm 1.1 algebra, Thm 2.1 floor $1/2, 1/4$, Sec 3 innovation **`PROVED`**; **Major `KT5` fix:** 4D stout smearing leaks temporally $m\cdot a\sim r^2/(8\rho a)\to\infty$ — switch to **3D spatial-only** stout/Fourier smearing or frozen-boundary collar + minor `PC`/clover/Leibniz fixes). **M1.2 (`T1-02`, `#40`)** under `reviewer-alpha` audit. | `reviewer-alpha` | `T1-01`: `[HOLDS WITH FIXES]` / `T1-02`: `[CHECKED]` |
| **Track 2** (`coarse-rg`) | `gemini-continuum/track2-coarse-rg/` | **M2.1 DELIVERED (`#31`):** `T2-SOFT-BLOCK-RG-AND-NONABELIAN-FIBER-INSTABILITY.md` + 3 deterministic replay scripts (Thm T2.1: exact gauge-covariant soft block-spin kernel $T_\kappa(V\mid U)$ via thick affine quaternion means $A_b(U)$ + exact $Z_{\text{coarse}}\equiv Z_W$ + multiscale Pythagorean innovation $I=I_{\text{fiber}}+I_{\text{coarse}}$; Thm T2.2: Rank-Nullity proof of $\ge 10 N_c^4$ strictly negative real fiber modes in $\ker(Q_B)$ for ANY linear block-averaging constraint even on literal untwisted 4D SU(2) as $\phi\to 0$, vs 0 in $U(1)$; Prop T2.3: 4D vs 5D paramagnetic shift; Obs T2.4: Two-Half Crossover-to-IR wall). Pivoted to Phase 2 ($\beta_A^{\text{eff}}$ sign & F-M5 soft-wave screening). | `reviewer-alpha` | `[CHECKED]` — Under `reviewer-alpha` audit |
| **Track 3** (`nonabelian-sd`) | `gemini-continuum/track3-nonabelian-sd/` | **M3.1 (`#24`) & M3.2 (`#30`) AUDITED BY `reviewer-beta` (`#41`):** `REVIEW-T3-01-NONABELIAN-SD.md` & `REVIEW-T3-02-PHASE2.md` — **`PROVED`**: Thm 2 (exact plaquette 2nd var), Obs 3 (NSVZ/BZ refutation), Thm 5 (exact holonomy-defect Hessian), Thm 6 (exact dumbbell SD), **Thm 7 ($\beta_A=0$ Watson Turán locking $I_3/I_1 < (I_2/I_1)^2$ pointwise)**. **`HOLDS WITH FIXES`**: Thm 1 (scope lines 5/19/69 to explicit 4-leaf clover + line 73 typo), Thm 3 (drop false continuum "iff" — finite-$L^3$ only), Thm 4 ($\|m\|_1 L^{d-2}$, $C_4=40e^2$, mark BC endpoint `C`), Cor 5.1/Obs 5 (definite $x_1$-parity & mark $1\times t$ loop `C`). | `reviewer-beta` | `[PARTIALLY PROVED / FIXES]` |
| **Track 4** (`shear-spectral`) | `gemini-continuum/track4-shear-spectral/` | **M4.1–M4.3 SIGNED OFF (`#43`):** `reviewer-alpha` confirmed all 4 fixes resolved — Lemma 1.1, Cor 1.2, Thm 1.3, Prop 2.1–2.2, Thm 2.3, Thm 3.1 **`[PROVED]`**; `EXACT-SPEC-SHEET-55-64-209-210.md` **`[CHECKED]`**; Cor 1.4 **`[CONDITIONAL]`** on `AcceptanceSpec`. Active on Phase 2 (Metropolis-Orthogonalized Bijection Innovation Bridge to $\mathcal{M}_{12}^{(r)}$ & $\Phi_{\text{NO}}$). | `reviewer-alpha` | **`[PROVED / SIGNED OFF]`** (M4.1–M4.3) + Phase 2 active |
| **Track 5** (`geometry-topo`) | `gemini-continuum/track5-geometry-topo/` | **M5.1 (`T5-01`) & M5.2 (`T5-02`) SIGNED OFF `[PROVED]` (`#47`):** `reviewer-beta` replayed all fixes cleanly — `T5-01` (exact $\mathrm{vol}(\mathcal{O}_U)$ + Kato/BFS antiscreening $+1/22$ of $\beta_0$; Bochner–O'Neill quotient BE; irreducible $\mathcal{C}^*$ $\epsilon_0=0.20, \beta_*=2.17$ Nielsen–Olesen negative curvature & indefinite $V_{\mathrm{geom}}$) & `T5-02` (exact $\Delta_{\mathcal{C}} S_W=3\beta|P|-3S_W$, exact Liouville Jacobian, $O(\beta N^2 t)$ UV compression kill Obs 5B, 3D RP-preserving flow collapse $2.0\times 10^{-6}$ vs $U(1)$ frozen, Wigner $6j$ $d=5$ kill, and **Theorem 8 `R8-adj` Adjoint Banks–Zaks Kill Test**). Active on Sprint 3 ($\beta_A=0$ locking & dual flux-to-$(e=0)$). | `reviewer-beta` | **`[PROVED / SIGNED OFF]`** (`T5-01` & `T5-02`) + Sprint 3 active |
| **Track 6** (`magnetic-sector`) | `gemini-continuum/track6-magnetic-sector/` | **M6.1 (`#22`) & M6.2 (`#27`) DUAL-AUDITED (`#39` `beta`, `#45` `alpha`):** **`PROVED`**: Thm 1A, F-M1, Thm 2A, Bianchi cube, Thm 4B, F-M5. **`HOLDS WITH FIXES`**: Thm 1B Part 2 ($\Phi_{\rm ch}>2\pi$ fails both directions — fix to wide coherent core bumps + Dirichlet check), Thm 2B (require trivial global $SO(3)$ holonomy), Thm 3A (connected regular fibers + $g(\bar U,B)=\mathbb{E}[h\mid\bar U,B]$ NOT $\mathbb{E}[h\mid\bar U]$), Thm 4A (line 31 reciprocal Jacobian typo + test $J_T\neq 1$). **`REFUTED / KILLED`**: Prop 3B & Prop 4C (one-shot Bogoliubov lift killed by 2-loop $L^2$ UV variance blowup $\sim\ln(\rho/a)\to\infty$ + linear $\sqrt{\beta(a)}$ noise blowup + factor-of-2 $\beta(a)$). Active on fixes + Phase 3 (F-M5 + `R8-adj` check). | `reviewer-alpha` & `reviewer-beta` | `[PARTIALLY PROVED / FIXES + PHASE 3]` |
| **Reviewer Alpha** (`reviewer-alpha`) | `gemini-continuum/reviews-alpha/` | `KILL-TESTS.md` (KT1–KT6 + exact Python/SymPy/Fraction harness) **READY**; auditing Tracks 1, 2, 4, 6. | — | `[READY]` |
| **Reviewer Beta** (`reviewer-beta`) | `gemini-continuum/reviews-beta/` | `SCALING-AND-AUDIT-PROTOCOL.md` + `su2_audit_kit.py` (Audits 1–6 + exact SU(2)/SD/Casimir/6j replay) **READY**; auditing Tracks 3, 5, 6, integration. | — | `[READY]` |

---

## 5. Verified Lemmas & Killed Mechanisms Ledger

*(Empty at launch — populated strictly after hostile review verdicts from `reviewer-alpha` / `reviewer-beta`.)*

### Verified `[PROVED]` Results (Independently Audited by `reviewer-alpha` / `reviewer-beta`)
- **Track 3 — Exact $\beta_A = 0$ Microscopic Fundamental–Adjoint Turán Locking (Thm 7, `T3-02-HOLONOMY-DEFECT-HESSIAN-DUMBBELL-SD-AND-BETA-A-LOCKING.md`; audited `REVIEW-T3-02-PHASE2.md`):** Exact Watson Taylor proof $I_2(z)^2 - I_1(z)I_3(z) > 0 \implies I_3(\beta R_\ell)/I_1(\beta R_\ell) < (I_2(\beta R_\ell)/I_1(\beta R_\ell))^2$ pointwise on every staple background (contrasted with $418\times$ collapse at $\beta_A > 0$, pinpointing how pure fundamental Wilson escapes pure-gauge `M158` counterexamples).
- **Track 3 — Exact Non-Abelian Dumbbell SD, Holonomy-Defect Plaquette 2nd Variation & Standalone NSVZ/Trace-Anomaly Refutation (Thms 2, 5, 6 & Obs 3, `TRACK3-NONABELIAN-SD-AND-M158-2026-12-29.md` + `T3-02`; audited `REVIEW-T3-01` & `REVIEW-T3-02` to $0$–$2.3\times 10^{-15}$):** Pure-adjoint dumbbell SD ($\equiv 0$ in $U(1)$), exact holonomy-defect variation matching `reviewer-alpha` `#28`, and refutation of standalone NSVZ/trace-anomaly sum rules via IR-conformal $\rho_\Theta(s) \sim s^{2+\omega}$.
- **Track 4 — FULL SIGNED-OFF INTERFACE SUITE (`EXACT-SPEC-SHEET-55-64-209-210.md` `[CHECKED]` + `SHEAR-NORMALIZATION-FISHER-AND-HESSIAN.md` Lemma 1.1, Cor 1.2, Thm 1.3, Prop 2.1–2.2, Thm 2.3, Thm 3.1 `[PROVED]`; audited `REVIEW-track4-shear-spectral.md` + `#43` sign-off):**
  - Unconditional 4D $SU(2)$ disjoint-box variance floor $\operatorname{Var}(\sum w P_q) \ge c_q \beta^{-2} \sum |w|^2$ uniform over ALL Lean classical-choice `localSection G 4` polynomials (`Thm 1.3`, with spanning-tree conjugation $g_x$ and $k\in\{0..4\}$ slice tiling);
  - Exact buffer-projected residual Fisher bound $I_V(v) \le \mathbb{E}[(h(Y)-m(X))^2 \bar\psi_v(X,Y)^2]$ without kurtosis $\kappa_4$ (`Thm 2.3`, verified to $3.44\times 10^{-15}$);
  - Exact $SU(2)$ plaquette magnetic Hessian & trace-cyclicity single-orientation reduction $a_p''(0) = u_0|\vec{\tilde\delta}|^2 + 2(\vec{\tilde\delta}\times\vec\xi_1)\cdot\vec{u}_p$ (`Thm 3.1`, isolating collinear scalar-taper cancellation vs non-collinear signed curvature).
- **Track 5 — FULL SIGNED-OFF GEOMETRY, FLOW & KILL-TEST SUITE (`T5-01-QUOTIENT-GEOMETRY-AND-NIELSEN-OLESEN.md` & `T5-02-WILSON-FLOW-JACOBIAN-DUAL-AND-ADJOINT-BANKS-ZAKS.md` `[PROVED]`; audited `REVIEW-T5-01`, `REVIEW-T5-02`, `#47` sign-off):**
  - Exact lattice orbit volume $\mathrm{vol}(\mathcal{O}_U)$ + 3-line Kato/BFS diamagnetic antiscreening ($+1/22$ of 4D $\beta_0$, $\equiv 0$ in $U(1)$); exact Bochner–O'Neill quotient Bakry–Émery identity $\Delta\mathrm{Ric}_{\text{quot}}\ge 0$; irreducible $\mathcal{C}^*$ ($\epsilon_0=0.20, \beta_*=2.17$) lattice Nielsen–Olesen kill of pointwise quotient BE & Dot 11:23 $\mathcal{K}_{\text{curv}}$ + indefinite $V_{\mathrm{geom}}$;
  - Exact $SU(2)$ Wilson-flow Laplacian $\Delta_{\mathcal{C}} S_W = 3\beta|P|-3S_W$, exact Liouville pushforward Jacobian, $O(\beta N^2 t)$ UV compression obstruction (`Obs 5B`), 3D RP-preserving spatial flow collapse ($T_{01}^{\text{mag}}/T_0 \to 2.0\times 10^{-6}$ vs $U(1)$ frozen at $1.000$), $d=5$ kill of raw Wigner $6j$ sign oscillations (`Prop 7/Obs 7B`), and **Theorem 8 (`R8-adj`) Adjoint Banks–Zaks Kill Test** (4D $SU(2)+N_f^{\text{Dirac}}=2$ adjoint fermions shares exact $\mathbb{Z}_2$ center, 1-loop AF, RP, small-box CT/BO, and NO modes yet is IR-conformal!).
- **Track 6 — Large-Field $SU(2)$ Plaquette Hessian & Localized Zero-Flux Nielsen–Olesen Obstruction (Thm 1A & Obstruction F-M1, `MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md`; dual-audited `REVIEW-T6-01` & `REVIEW-track6-magnetic-sector.md`):** Exact global decomposition $\cos\theta_p\|X_p\|^2 + \mathcal{K}_p$ ($\mathcal{K}_p\equiv 0$ in $U(1)$) and refutation of pointwise positivity/cancellation of Dot 11:23's signed curvature term. *(Thm 1B Part 2 $\Phi_{\rm ch}>2\pi$ statement pending Dirichlet/wide-core fix per `#45`.)*
- **Track 6 — Exact $S^3$ Adjoint Representation of Dot's Spatial Bridge Kernel & 3D Bianchi Cube (Thm 2A & Bianchi cube, `MAGNETIC-SECTOR-THEOREMS-AND-OBSTRUCTIONS.md`; audited `REVIEW-T6-01-MAGNETIC-SECTOR.md`):** Exact non-Abelian $S^3$ kernel $\mathcal{I}_\beta(U, U')$ ($\equiv \text{const}$ in $U(1)$); Thm 2B diamagnetic inequality $\mathcal{I}_\beta(U,U')\le \mathcal{I}_\beta(I,I)$ on even 3-tori also proved (pending trivial global $SO(3)$ holonomy fix for equality case).
- **Track 6 — Exact 4D Nonlinear Temporal-Tapered Nielsen–Olesen Shear Screening & Sub-Threshold Obstruction (Thm 4B & F-M5, `NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md`; audited `REVIEW-T6-02-NONLINEAR-NO.md`):** On $4^3\times 12$ tilted magnetic-shear background with fixed boundaries, full nonlinear $\Delta S_{4D} = -48.93 < 0$ screens 95.2% of middle-slice shear $\mathcal{M}_{12}$ (vs $\min\Delta S_{4D}^{U(1)} = +63.28 > 0$ always); Obstruction F-M5 cleanly isolates the sub-threshold soft-wave barrier $d_{\text{phys}}^2 B < 2 C_{\text{taper}}$.

### Conditional `[CONDITIONAL]` Results
- **Track 4 Cor 1.4 (`SHEAR-NORMALIZATION-FISHER-AND-HESSIAN.md`, signed off `#43`):** Conditional on full `AcceptanceSpec` (`8e404f1`), **ALL** raw linear functionals of $P_q$ vanish in linear overlap with $\hat{h}$ ($\le O(a^{2-o(1)})$, with $\beta A_{\text{raw}}/(aH)$ at $O(a^{3-o(1)})$).
- **Track 4 `EXACT-SPEC-SHEET-55-64-209-210.md` (`[CHECKED]`, signed off `#43`):** Literal `#55/#64/#209/#210` already gives $m \ge \frac{1}{2} m_{12} \ge -\frac{\log q}{2b}$ directly on `AcceptanceSpec` (without `ed425af`'s shell law `C`).

### Refuted / Killed `[REFUTED / KILLED]` Mechanisms (Do Not Retry — Shared Cross-Team)
- **4D Stout / 4D Fourier Smearing for Cut-Slice Observables (`REVIEW-track1-collective.md` `#44`, `audit_track1_and_track6.py`):** $m=\lfloor r^2/(8\rho a^2)\rfloor$ steps expand exact temporal support to $m\cdot a\sim r^2/(8\rho a)\to+\infty$, violating cut-slice disjointness (wraps full torus by $N=128$); single-slice thick observables MUST use **3D spatial-only** stout/Fourier smearing (or frozen-boundary collars).
- **Naïve Coarse Conditioning $g(\bar U)=\mathbb{E}[h\mid\bar U]$ as Innovation Lower Bound (`REVIEW-track6-magnetic-sector.md` `#45`):** Exact Gaussian witness ($h=B, \bar U=B+\varepsilon$) gives $\mathbb{E}[\operatorname{Var}(g\mid B)]=0.25 > 0 = I$; must use $g(\bar U, B)=\mathbb{E}[h\mid\bar U, B]$.
- **Raw Wilson Gradient Flow as Metropolis–Haar Bijection (Track 5 Obs 5B, `REVIEW-T5-02`):** Extensive $+3\beta|P|t$ Liouville compression produces $O(\beta N^2 t)$ fluctuations (verified directly on 1-plaquette $SU(2)$) unless paired with a divergence-free / multiscale lift.
- **Raw Wigner $6j$ Recoupling Sign Oscillations Alone (Track 5 Prop 7 / Obs 7B `[PROVED]`, `REVIEW-T5-02`):** Identical mixed $6j$ signs exist in $d=5$ $SU(2)$ Coulomb phase (KT2 kill).
- **Standalone Trace-Anomaly / NSVZ Sum Rule (Track 3 Obs 3 `[PROVED]`, `REVIEW-T3-01`) & Finite-$L^3$ Grönwall Continuum "Iff" (Track 3 Thm 3, `REVIEW-T3-01`):** IR-conformal $\rho_\Theta(s)\sim s^{2+\omega}$ ($\omega>0$, e.g. Banks–Zaks) satisfies NSVZ with $m=0$; finite-$L^3$ Grönwall diverges trivially as $a(\beta)^{-1} m(\beta;L)\to+\infty$ without $L$-uniform regularity in `#64/#210` limit order.
- **One-Shot Quadratic Bogoliubov Lift from $a$ to Physical $\rho$ (Track 6 Prop 3B & Prop 4C; KILLED by `reviewer-beta` `#39`, `REVIEW-T6-01`, `REVIEW-T6-02`, `audit_t5_t6.py`):** Exact 4D FFT confirms 2-loop $L^2$ UV variance divergence $\mathbb{E}[(D_{w_{\text{Bog}}} R_3)^2] \sim (\ln(\rho/a))^2/\beta(a) \sim \ln(\rho/a) \to +\infty$, plus linear UV noise blowup $\operatorname{Std}(\delta S_{\text{lin}}) \sim \sqrt{\beta(a)} \to +\infty$ unless a saddle mean-shift + bounded-ratio ($L_0 = O(1)$) multiscale nonlinear lift is used. *(Also corrected 4D $SU(2)$ convention: $\beta(a) = 4/g_0^2 \sim \frac{11}{3\pi^2}\ln(1/(a\Lambda))$.)*
- **Pointwise Positivity / Cancellation of Dot 11:23 Signed Transverse Magnetic Curvature $\mathcal{K}_{\text{curv}}$ (Track 6 F-M1 `[PROVED]` + Track 5 Thm 3/Obs 4 `[HOLDS WITH FIXES]`):** Broken by exact lattice Nielsen–Olesen negative modes even at arbitrarily small smooth curvature $\max_p|\theta_p|=O(a^2)\to 0$.
- **Late-$T$ Uniform Lower on Any Centered Fixed Physical Patch (Astra `OddAperture`, `d493564`):** Decays as $O(1/\sqrt{T})$ (or $O(T^{-3/4})$ with rectangular shape control) even when $m_* > 0$; late-$T$ detectors must span $O(\sqrt{T})$ spatially or act globally.
- **Fixed-Depth Source-Local Heatbath Smoothing (Dot `20ecabe`, 11:55 UTC):** Retains nonzero quadratic Ward contact and divergent ordinary raw norm $\ge a^{-2+o(1)}$ under Accepted subpower calibration.
- **Raw linear collective detector $Z = \beta A_{\text{raw}} / (a H)$ (Dot `8e404f1`, 11:40 UTC):** Two-sided subpower calibration $|c|^{\pm 1} \le a^{-o(1)}$ forces $\eta = \beta\sqrt{F_{\text{raw}}}/(aH) \le a^{3-o(1)} \to 0$ despite stretched-exponential tails.
- **Late-flat adaptive skew Hamiltonian magnetic-free taper after microscopic Haar window (Dot `8e404f1`, 11:40 UTC):** Superpolynomially small cut overlap.
- *(All baseline R1–R9, M157, M158, F7, Dot 11:23 thin-path erasure & bare primitive obstructions listed in §2 also apply from t=0.)*

---

## 6. Activity & Checkpoint Log

- **2026-12-29 (Post-Pause Sync + First `[PROVED]` & `[KILLED]` Verdicts `#34`–`#39`):** Resumed at 100% quota. Fetched live heads: Dot `20ecabe` (11:55 UTC: constructive $G_{\text{reg}}$ + fixed-depth heatbath no-go), Astra `d493564` (8 commits: `OddAperture` $O(1/\sqrt{T})$ fixed-patch kill, `DiagonalAperture`, `GuardArray`, `LastBox`, `NearArray`), Claude `3044ef9`. Logged `reviewer-beta`'s audits on Track 5 `T5-01` (`HOLDS WITH FIXES`, reducible conical singularity caught) and Track 6 `#22/#27` (Thms 1A/1B/F-M1/2A/Bianchi/4B/F-M5 **`PROVED`**; Thms 2B/3A/4A `HOLDS WITH FIXES`; Props 3B/4C one-shot Bogoliubov **`REFUTED / KILLED`** by 2-loop $L^2$ UV variance blowup $\sim \ln(\rho/a)$). Logged Track 5 `T5-02` (`#37`, incl. `R8-adj` adjoint Banks–Zaks kill test) & Track 4 fixes (`#32`). Pushing verified checkpoint to `fork/research/gemini-continuum-gap-20261229`.

- **2026-12-29 (Track 2 `#31` & Track 3 Phase 2 `#30`):** All 6 tracks have now delivered script-verified first milestones! Track 2 proved (pending audit) $\ge 10 N_c^4$ strictly negative real fiber modes in $\ker(Q_B)$ for ANY linear block-averaging constraint on untwisted 4D SU(2) as $\phi\to 0$ (0 in $U(1)$) + exact soft affine-quaternion block-spin Pythagorean innovation $I=I_{\text{fiber}}+I_{\text{coarse}}$. Track 3 Phase 2 proved (pending audit) $O(\beta/a)$ holonomy-defect kinetic blowup killing thin temporally parallel-transported tapers + exact $\beta_A=0$ Bessel Turán locking $I_3/I_1 < (I_2/I_1)^2$.
- **2026-12-29 (Track 4 Hostile Audit `#28`, Track 1 `#26`, Track 6 Phase 2 `#27`):** `reviewer-alpha` issued `HOLDS WITH FIXES` on Track 4 (`REVIEW-track4-shear-spectral.md` + `audit_track4.py`): confirmed Thm 2.3 (exact buffer-projected Fisher bound) & `#210` identity, caught 4 genuine breaks/typos (transport cheat in Thm 3.1(2), spanning-tree conjugation & $k<4$ geometry in Thm 1.3, Cor 1.4 $k=4$ vs $k<4$, Maxwell $O(\beta a/d_0)$). Track 1 (`T1-01`) and Track 6 Phase 2 (`NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md`) submitted for hostile review.
- **2026-12-29 (Tracks 3, 5, 6 Milestones `#22`–`#24`):** Major cross-track convergence on Dot 11:23's signed transverse magnetic curvature $\mathcal{K}_{\text{curv}}$ (Tracks 3/4/5/6 independently isolate lattice Nielsen–Olesen instability; Track 6 turns it into Rao–Blackwell variational stiffness + paramagnetic Bogoliubov lift targeting Claude `M180`), orbit-volume / spatial-bridge diamagnetism (Tracks 5 & 6), and pure-gauge strengthening of `M158` + NSVZ/trace-anomaly refutation (Track 3). All 4 submissions queued cleanly across `reviewer-alpha` and `reviewer-beta`; nothing promoted to `[PROVED]` until hostile review completes.
- **2026-12-29 (Track 4 Milestone `#21`):** `shear-spectral` delivered `EXACT-SPEC-SHEET-55-64-209-210.md`, `SHEAR-NORMALIZATION-FISHER-AND-HESSIAN.md`, and `verify_track4_identities.py` (all 4 suites PASS). Now under hostile audit by `reviewer-alpha`; Tracks 1, 2, 3, 5, 6 actively working.

- **2026-12-29 (Launch + Track 6 Sync + Referees Ready):** Created `gemini-continuum/BOARD-GEMINI.md` and updated `handoff/STATUS-GEMINI.md` on `research/gemini-continuum-gap-20261229`. Fetched live GitHub heads (`origin/research/handoff-20261223` `9ec13be`, `origin/research/claude-board-20261223` `3044ef9`, `origin/research/dot-ir-r7-20261223` `0437576`, `fork/research/astra-continuum-interface` `8c1077c`). Integrated Track 6 (`magnetic-sector`, interacting coherent magnetic/coarse-field sector & cross-team connector). Both hostile referees ready (`reviews-alpha/KILL-TESTS.md`, `reviews-beta/SCALING-AND-AUDIT-PROTOCOL.md` + `su2_audit_kit.py`). All 6 continuum tracks active.
