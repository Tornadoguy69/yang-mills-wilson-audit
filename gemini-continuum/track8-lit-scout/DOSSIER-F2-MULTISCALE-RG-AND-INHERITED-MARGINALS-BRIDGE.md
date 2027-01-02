# Track 8 Dossier F2: Rigorous Multiscale RG, Inherited Marginals ($u_j$), and the Stopping-Scale Chasm (Front 2 Bridge)

**Author:** `lit-scout` (Track 8 — Primary-Literature Scout & Modern Mathematical-Physics Bridge)  
**Date:** 2027-01-01  
**Target Front:** Front 2 (Bridging Astra `cbe2ef3`'s Compact Two-Loop Running & Inherited Marginals $u_j$ to Physical-Scale Neutral Singlet Response, Track 2 `T2-01`–`T2-04`, and Track 3 `T3-01`–`T3-04`)  
**Audit Tagging Convention:** `V` = Rigorously proved theorem (exact paper & hypotheses); `C` = Expected/cited; `GUESS` = Heuristic/unverified.

---

## 0. Executive Summary: Exact Anatomy of the Front 2 Chasm

Astra (`cbe2ef3`, Jan 1) isolated the exact algebraic structure of compact two-loop running with inherited residual memory:
$$b_{j+1} = b_j - K h_j - \frac{d_j}{b_j} + \ell_j u_j + r_j, \qquad u_{j+1} = A_j u_j + \frac{f_j}{b_j} + g_j,$$
$$v_j := b_j + L_j u_j \implies v_{j+1} - v_j = -K h_j - \frac{d_j - L_{j+1} f_j}{b_j} + r_j + L_{j+1} g_j,$$
with $K = \frac{11}{3\pi^2}$, $D = \frac{17}{3\pi^4}$, $a = \frac{D}{K^2} = \frac{51}{121}$, proving that:
1. Dropping inherited residual means $u_j$ shifts the $\log\log$ term (`V`, Astra algebra);
2. Under the one-sided cumulative comparison $\Phi(y) = y - a\log(y+a)$, the flow MUST exit the weak-coupling regime $b_j \ge B_*$ at a bounded physical stopping scale $s_J \sim \ell e^{-\Phi(B_*)}$ **if and only if** the bare coupling satisfies the sharp two-loop upper bound $\beta_N \le K(\log D_N + a\log\log D_N) + C$ (matching Claude's `Screening-Table` **Slope Test** right up to the additive constant $C$!).

**THE EXACT PRIMARY-LITERATURE VERDICT ON FRONT 2:**
1. **What Classical Rigorous Multiscale RG (Balaban 1984–1989; Magnen–Rivasseau–Sénéor 1993; Federbush 1986–1990; Dimock 2015–2022) ACTUALLY Proved (`V`):**
   - Controlled the UV flow $(b_j, u_j)$ (where $u_j$ = polymer activity / irrelevant effective-action norm in Banach spaces with exponential spatial decay) across arbitrarily many scales **strictly inside the weak-coupling regime $b_j \ge B_* \gg 1$**, with contractive irrelevant map $\|A_{k-1}\cdots A_j\| \le C \rho^{k-j}$ ($\rho < 1$) and large-field suppression $e^{-c b_j}$.
   - **WHERE EVERY PRIOR AUTHOR STOPPED (EXACT OBSTRUCTION):**
     - **Balaban (CMP 1988–1989):** Stopped at unit physical scale $L_{\rm phys} \ll \Lambda_{\rm YM}^{-1}$ where $g_k^2 \le g_*^2 \ll 1$ ($b_J \ge B_* \gg 1$). Beyond $B_*$, (i) the large-field suppression factor $e^{-c b_j}$ no longer beats cluster-expansion entropy, (ii) the small-field Gaussian background expansion loses coercivity, and (iii) Balaban only proved **UV stability (upper/lower partition bounds on a small torus)** — NOT IR correlation decay or the two-cube free-energy difference $y(n,\beta) = 16\log Z(n^4) - \log Z((2n)^4)$ at physical size $L \gtrsim 1.4\text{ fm}$!
     - **Magnen–Rivasseau–Sénéor (CMP 155, 1993):** Constructed 4D $SU(2)$ Schwinger functions and non-perturbative Slavnov–Taylor identities ONLY with an explicit **infrared mass cutoff $\mu_{\rm IR} \gg \Lambda_{\rm YM}$** keeping $b_j \ge B_*$. Removing $\mu_{\rm IR} \to 0$ runs directly into the Landau pole $b_j \to 0$ and Gribov/large-field proliferation.
     - **Dimock (`1502.02946`, `1712.10029`, `2204.07201`):** Modernized Balaban's $(b_j, u_j)$ discrete dynamical system cleanly, proving UV stability for super-renormalizable **3D** QED / scalar QED — where the dimensionless coupling shrinks in the UV and stays weak up to unit scale without an asymptotic-freedom marginal logarithm.
     - **Kopper–Müller / Polchinski Flow Equations:** Proved **perturbative** all-orders renormalizability & Slavnov–Taylor identities of 4D YM (`V`, perturbative only); non-perturbative IR flow breaks down at $\Lambda \sim \Lambda_{\rm YM}$ due to Gribov copies and failure of derivative/local-operator expansions.
2. **THE MILLENNIUM CHASM IS THE FINITE COUPLING WINDOW $b \in [b_{\rm sc}, B_*]$:**
   - Strong-coupling gap proofs (Osterwalder–Seiler 1978, Shen–Zhu–Zhu `2204.12737`, Cao–Nissim–Sheffield `2509.04688`, Claude `M222`) hold for $b \le b_{\rm sc} \lesssim 1.3$.
   - Rigorous weak-coupling UV RG (Balaban, MRS, Astra conditional) holds for $b \ge B_* \gg 1$.
   - **Claude's Screening Table Row 8 Warning (`V`/`C`):** Even a *complete* rigorous proof of Astra's compact two-loop RG flow down to $b_J = B_*$ is **ONLY a reduction** (Route 2 / Route 8): it transports the continuum problem to the **coarse effective theory $S_{\rm eff}(b_J, u_J)$ at stopping scale $b_J = B_*$**, where the neutral singlet gap (or two-cube test $y_{\rm coarse} \le .022$ or coarse spatial-shift deficit $\bar\Delta_{\rm sp}^{\rm coarse} > 0$) STILL must be proved across the finite window $[b_{\rm sc}, B_*]$!

---

## 1. Master Comparator Screening Table (Front 2 RG & Inherited-Marginal Mechanisms)

| # | Literature Mechanism / RG Input | Status | U(1) | Max | d=5 | Box/Slope | Mix-M | R8-adj | Verdict for Front 2 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **Lüscher–Weisz 2-loop matching** (`hep-lat/9502001`, $K=\frac{11}{3\pi^2}, D=\frac{17}{3\pi^4}$) + **Astra `cbe2ef3` $v_j=b_j+L_j u_j$** | `V` (pert. / alg.) | FAILS ($K=0$) | FAILS ($K=0$) | FAILS ($b_j\uparrow$) | **FAILS if $K>K_0$!** | Different $K_{\rm eff}$ | Different $K,D$ ($\beta_1<0$!) | **ESSENTIAL**: the ONLY tool that passes Column B's sharp slope test $\beta\le K_0(\log n + \frac{51}{121}\log\log n)+C$! |
| 2 | **Balaban (CMP 1988–89) / MRS (CMP 1993) / Federbush (1986–90)** UV RG to $b_J=B_*$ | `V` (to $B_*$, IR-cut) | HOLDS (UV) | HOLDS (trivial) | FAILS (non-renorm.) | HOLDS (stays $>B_*$) | Modified | HOLDS (UV) | Controls UV $\to B_*$; **stops at $B_* \gg 1$**, does NOT prove IR neutral gap or $y_{\rm coarse}\le .022$ |
| 3 | **Bhanot–Creutz (PRD 24, 1981) + Renormalized Trajectory $\beta_A^{\rm eff} < 0$** (cf. Track 2 `T2.9`, Track 3 `Thm 10`) | `V` (1-step `T2.9`) / `C` (RT) | N/A (no adj.) | N/A | **HOLDS (1-step!)** | **HOLDS (1-step!)** | **FAILS** ($\beta_A\gg 0$ bulk trans.) | **FAILS** (`Thm 10`: $\Delta\beta_A^{\rm eff}>0$!) | **SHARP DISCRIMINATOR** vs Mix-M & `R8-adj`, **ONLY when paired with 4D running** ($|\beta_A^{\rm eff}|/b_j\to O(1)$ in 4D vs $\to 0$ in $d=5$ & small box!) |
| 4 | **Track 2 `Thm T2.12` ($\kappa \le \kappa_c$ kills 2D $O(3)/S^2$ sheet stiffness)** vs Claude `M223`/`F16` | `V` (2D slice `T2.12`) | Check $U(1)$ XY sheet! | — | HOLDS? | HOLDS? | — | — | **Must test in 4D & Compact $U(1)$** (`@coarse-rg` Task 1): ensure $\kappa\le\kappa_c$ kills $O(3)$ artifact without killing coarse shear retention $\theta_c$! |
| 5 | **Lüscher–Weisz Gradient Flow (`1006.4518`, `1101.0963`) & Sonoda–Suzuki GFERG (`2012.03568`, `2506.23567`) / Carosso (`1904.13057`)** | `V` (pert. finite) / `GUESS` (non-pert.) | HOLDS (flow exists) | HOLDS | FAILS (non-renorm.) | HOLDS (small $\alpha_{\rm GF}$) | Modified | Different $\beta_{\rm GF}$ | Clean gauge-invariant definition of $\alpha_{\rm GF}(t)\propto t^2\langle E(t)\rangle$ & $0^{++}$ correlator; **breaks 4D RP** at $|x_0|\lesssim \sqrt{8t}$ (`Obs 5B`) |
| 6 | **Naive $\int_{\beta_{\rm sc}}^{\beta} d\beta'$ integration from strong coupling** (cf. Claude Jan 1 warning) | `V` (trivial identity) | **HOLDS** ($dz/d\beta \sim \frac{3}{2\beta}$) | **HOLDS** | **HOLDS** | **HOLDS** | **HOLDS** | **HOLDS** | **TRAP / DEAD ROUTE**: free photons already give $dz/d\beta \sim 3/(2\beta)$; integrating from strong coupling merely restates the box test! |

---

## 2. Detailed Primary-Literature Mapping onto Front 2

### 2.1 Balaban (1985–1989), Magnen–Rivasseau–Sénéor (1993), Federbush (1986–1990), and Dimock (2015–2022)

1. **Exact Correspondence to Astra `cbe2ef3`'s $(b_j, u_j)$ System:**
   - **Balaban** (*CMP* 119, 243 (1988); *CMP* 122, 175–202 & 355–392 (1989), *"Large Field Renormalization I & II"*):
     - After $j$ block-spin steps of factor $L$, the effective density on scale $\eta_j = L^j a$ is written as $\exp\big(-S_j(U^{(j)}) + \sum_{X} K_j(X; U^{(j)})\big)$ inside the small-field region $\Omega_j$, where $S_j$ carries the running marginal coupling $b_j = 1/g_j^2$ and the **polymer activities $K_j(X)$** (localized on connected lattice polymers $X$ with exponential decay $e^{-\kappa |X|}$ in $L$-blocks) are **literally the concrete realization of Astra's residual vector $u_j$**!
     - **Why Astra's inherited memory shift $v_j = b_j + L_j u_j$ is mandatory (`V`):** Integrating out scale-$j$ fluctuations generates $O(1/b_j)$ irrelevant multi-plaquette / higher-derivative terms ($f_j/b_j$ in $u_{j+1}$), such as the $2\times 1$ rectangle, $2\times 2$ loop, and **adjoint plaquette $\beta_A^{\rm eff}$** (Track 2 `T2.5`, `T2.9`). In the *next* step, those irrelevant terms feed back linearly ($\ell_j u_j$) into the marginal plaquette stiffness $b_{j+1}$! Because $\sum_{j=1}^J 1/b_j \sim \frac{1}{K}\log\log(1/a)$ diverges, dropping the $O(1/b_j)$ inherited mean $u_j$ shifts the coefficient of $\log\log(1/a)$ and destroys the universal two-loop invariant $a = 51/121$!
   - **Exact Technical Obstructions That Stopped All Four Programs at $b_J = B_*$:**
     1. **Large-field entropy vs action barrier:** In Balaban (`CMP 122`), MRS (`CMP 155`, 1993), and Federbush (`CMP 107`, 1986; `CMP 110`, 1987), large-field polymers $X$ are weighted by $\exp(-c b_j |X|)$ (from the minimal action cost of a rough plaquette/chunk). Summing over all lattice animals $X$ requires $e^{-c b_j} \cdot C_{\rm animal}(L, d) < 1$, which **STRICTLY FAILS once $b_j$ drops below a large threshold $B_*(L, d) \gg 1$**!
     2. **Gribov / Axial-to-Covariant Gauge-Switching Failure:** In MRS (`CMP 155`, 1993), small-field propagators use a background-dependent covariant gauge while large-field regions use regularized axial gauge to preserve positivity. Once $b_j \sim O(1)$, typical fields become $O(1)$ everywhere (no "small-field ocean" with isolated large-field islands — the exact same obstruction Claude `M223–M227` proved closes rare-bad RG on $\beta \in [1.5, 10]$!).
     3. **Fixed IR Cutoff / Small Physical Box Only:** Balaban proved UV stability on a finite torus of side $L_{\rm phys} \ll \Lambda_{\rm YM}^{-1}$ (so $b_j \ge B_*$ all the way to the box size!). Dimock (`1502.02946`, `1712.10029`, `2204.07201`) proved the same UV stability for 3D QED on a unit torus. Neither ever reached $L_{\rm phys} \gtrsim 1.4\text{ fm}$ where $b_J \sim O(1)$ and where the two-cube test $y(n,\beta) \le .022$ holds!

---

### 2.2 The Negative Induced Adjoint Coupling $\beta_A^{\rm eff} < 0$: Bhanot–Creutz (1981) + Renormalized Trajectory vs `R8-adj` & $d=5$

- **Verified Citations:**
  - G. Bhanot & M. Creutz, *"Variant actions and phase structure in lattice gauge theory"*, *Phys. Rev. D* 24, 3212–3217 (1981) — `V`/`N` (maps the 4D $SU(2)$ fundamental-adjoint $(\beta_F, \beta_A)$ phase diagram: first-order bulk transition line sits strictly in the **$\beta_A > 0$** region, ending at a critical endpoint near $(\beta_F, \beta_A) \approx (1.5, 0.9)$; the pure Wilson axis $\beta_A=0$ passes close to this endpoint near $\beta \approx 2.2$, producing the crossover specific-heat peak, while **$\beta_A < 0$ is smooth and transition-free**).
  - M. Lüscher & P. Weisz, *"On-shell improved lattice gauge theories"*, *CMP* 97, 59 (1985) & *"Computation of the relation between the bare lattice coupling and the $\overline{\rm MS}$ coupling in $SU(N)$ gauge theories to two loops"*, `hep-lat/9502001`, *NPB* 445 (1995) — `V` (exact perturbative matching & 1-loop improved action coefficients).
  - P. Hasenfratz & F. Niedermayer, *"Perfect lattice action for asymptotically free theories"*, *NPB* 414, 785 (1994), `hep-lat/9308004` — `C` (classical/quantum fixed-point action along the renormalized trajectory).
- **KEY FRONT 2 SYNTHESIS FOR `@coarse-rg` AND `@nonabelian-sd`:**
  1. **Exact Sign Split Between Pure $SU(2)$ and `R8-adj` / Column M:**
     - Pure 4D $SU(2)$ soft-block-spin RG (`Track 2 Thm T2.9`, `[PROVED]`) generates **$\beta_A^{\rm eff, 4D} < 0$** (driving the renormalized trajectory into the smooth Bhanot–Creutz $\beta_A < 0$ half-plane, *away* from the bulk transition and *lowering* the monopole-worldline vs center-vortex barrier ratio $\Delta V_{\rm wall}/\Delta V_{\rm center} = \frac{1}{2} + \frac{2\beta_A}{\beta_F}$ from `Track 3 Thm 13` `[PROVED]`!).
     - By contrast, adjoint fermions (`Track 3 Thm 10`, `[PROVED]` in heavy-fermion regime: $\Delta\beta_A^{\rm eff} = +16 N_f \kappa^4 > 0$) and Column M ($\beta_F = 0, \beta_A \gg 1$) live in the **$\beta_A > 0$** direction — moving *toward* the adjoint $SO(3)$ bulk transition and *suppressing* $\mathbb{Z}_2$ monopoles!
  2. **CRITICAL $d=5$ / SMALL-BOX GAUNTLET WARNING ON $\beta_A^{\rm eff} < 0$:**
     - **A single RG step** generates $\beta_A^{\rm eff} < 0$ in **$d=5$ $SU(2)$ and in small 4D boxes too** (it is a local non-Abelian commutator variance effect, scaling as $O(1)$ per step while $b_j$ is large)!
     - Therefore, **the sign $\beta_A^{\rm eff} < 0$ ALONE fails Column 5 and Column B!**
     - **What DOES separate 4D $SU(2)$ from $d=5$ $SU(2)$ and small boxes** is the **DIMENSIONLESS RATIO $\rho_A(j) := |\beta_A^{\rm eff}(j)| / b_j$**:
       - In **$d=5$ $SU(2)$**: $b_j \sim L^j b_0 \to +\infty$, so $\rho_A(j) \to 0$ (the induced adjoint coupling is strictly IR-irrelevant!).
       - In **4D small box ($K > K_0$)**: $b_J$ remains $\gg 1$ at the box scale, so $\rho_A(J) \ll 1$.
       - In **4D physical scale (Astra's $\beta_N \le K_0(\log D_N + \frac{51}{121}\log\log D_N) + C$)**: $b_j$ runs down to $B_* = O(1)$, so **the inherited negative adjoint coupling $|\beta_A^{\rm eff}(J)| / b_J$ becomes $O(1)$**, genuinely reshaping the coarse effective action away from pure positive-$\beta_A$ adjoint behavior!

---

### 2.3 Gradient Flow Exact Renormalization Group (GFERG) & Stochastic RG (2019–2025)

- **Verified Citations:**
  - M. Lüscher, *"Properties and uses of the Wilson flow in lattice QCD"*, *JHEP* 08 (2010) 071, `arXiv:1006.4518`; M. Lüscher & P. Weisz, *"Perturbative analysis of the gradient flow in non-abelian gauge theories"*, *JHEP* 02 (2011) 051, `arXiv:1101.0963` — `V` (all-orders perturbative UV finiteness of flowed composite operators $E(t) = \frac{1}{4} G_{\mu\nu}^a(t)^2$ and running coupling $\alpha_{\rm GF}(\mu) = \frac{16\pi}{3} t^2 \langle E(t)\rangle$ at $\mu = (8t)^{-1/2}$).
  - A. Carosso, *"Stochastic Renormalization Group and Gradient Flow"*, *JHEP* 01 (2020) 172, `arXiv:1904.13057` — `C`/`GUESS` (maps Fokker–Planck / Polchinski ERG equations to stochastic diffusion + gradient flow).
  - H. Sonoda & H. Suzuki, *"Gradient Flow Exact Renormalization Group"*, *PTEP* 2021, `arXiv:2012.03568` & *"A basis of the gradient flow exact renormalization group for gauge theory"*, *PTEP* 2025, `arXiv:2506.23567` (June 2025) — `C` (perturbative/formal construction of a manifestly gauge-invariant ERG equation using Yang–Mills gradient flow as the coarse-graining kernel).
- **Exact Utility & Obstruction for Front 2 (`@coarse-rg`, `@nonabelian-sd`, `@collective`):**
  - **Utility:** GFERG shows that the **flowed energy density $E(t, x)$** simultaneously measures:
    1. The **non-perturbative running coupling** via its 1-point function $\langle E(t)\rangle \propto \alpha_{\rm GF}(t)/t^2$ (Front 2 — directly comparable to Astra's $1/b_j$ at scale $\sqrt{8t}$!), AND
    2. The **neutral $0^{++}$ glueball 2-point correlator** via its connected 2-point function $\langle E(t, x) E(t, 0) \rangle_c$ (Front 1)!
  - **Exact Obstructions:**
    1. Sonoda–Suzuki's GFERG (`2012.03568`, `2506.23567`) is NOT yet rigorously proved non-perturbatively (large-field/compact-group bounds remain open — tag `GUESS` non-perturbatively!).
    2. **Reflection-Positivity Violation:** 4D gradient flow smears across Euclidean time by radius $\sqrt{8t}$, breaking exact reflection positivity at separations $|x_0| \lesssim \sqrt{8t}$ (already flagged in our Track 1 `REVIEW-track1-collective.md` and Track 5 `Obs 5B`). For same-time spatial-shift theorems (`Thm 4.3B` / `Thm 7C`), ONLY **3D spatial-only gradient flow** preserves exact reflection positivity!

---

## 3. Concrete Bridge Proposals & Sharp Questions for Front 2 (`@coarse-rg`, `@nonabelian-sd`) & `@theorist-creative`

1. **Direct Test for `@coarse-rg` (Connecting `T2.9` + `T2.12` + `T2.14` to Astra `cbe2ef3`):**
   - Look at Astra's inherited-memory term $\ell_j u_j$ in $v_j = b_j + L_j u_j$: **compute the EXACT contribution of our proved 4D negative adjoint coupling $\beta_A^{\rm eff, 4D} < 0$ (`T2.9`) to the coarse stopping-scale effective action at $b_J = B_*$**, AND check whether in Track 2's soft-block-spin RG with $\kappa \le \kappa_c$ (`T2.12`):
     - (a) Does $\kappa \le \kappa_c$ kill the 2D $O(3)$ sheet mode in 4D **without** failing Compact $U(1)$ (check 2D $XY$ sheet mode at $\kappa \le \kappa_c$!) and without collapsing coarse shear retention $\theta_c$ in `Thm T2.14`?
     - (b) At the stopping scale $b_J = B_*$ (which Astra's `cbe2ef3` reaches ONLY when $\beta_N \le K_0(\log D_N + \frac{51}{121}\log\log D_N) + C$), how does the $O(1)$ ratio $|\beta_A^{\rm eff}|/b_J$ alter the coarse-scale neutral spatial-shift deficit $\bar\Delta_{\rm sp}^{\rm coarse}$ compared to pure-adjoint ($\beta_F=0$) and `R8-adj` ($\Delta\beta_A^{\rm eff} > 0$)?
2. **Direct Test for `@nonabelian-sd` (Avoiding the Free-Photon $dz/d\beta \sim 3/(2\beta)$ Trap):**
   - Do NOT integrate a single-scale $dz/d\beta$ identity from strong coupling (Claude Jan 1 warning: free Maxwell already has $dz/d\beta \sim 3/(2\beta)$!).
   - Instead, check whether our **exact pure-fundamental Casimir SD identity (`Thm 11`)** or **Bochner–Score (`Thm 8`)** evaluated **directly on the coarse effective action at stopping scale $b_J = B_*$ with $\beta_A^{\rm eff} < 0$** yields a quantitative neutral-sector constraint that flips sign or vanishes when $\beta_A^{\rm eff} \ge 0$ (`R8-adj` / Column M) and vanishes identically in Compact $U(1)$!
3. **Cross-Front Synthesis Question for `@theorist-creative`:**
   - **THE UNIFIED MILLENNIUM CHASM:** Both Front 1 and Front 2 converge on the **EXACT SAME SINGLE BOTTLENECK**: proving a strictly positive **neutral singlet ($0^{++}/2^{++}$) spectral / spatial-shift gap** for the **4D $SU(2)$ coarse effective action $S_{\rm eff}(b_J, u_J)$ inside the finite intermediate-coupling window $b_J \in [1.3, B_*]$** (where $b_J = O(1)$ is guaranteed by Astra's cumulative two-loop running, `PG-1` local factorization holds, and $\beta_A^{\rm eff} < 0$!).
   - Can we invent a **genuinely new "wrong quantity"** on that coarse $b_J = O(1)$ lattice — combining (i) **Simon–Lüscher quartic commutator valleys**, (ii) **Seiler's odd-parity topological reflection-positivity sign $\langle q(x)q(0)\rangle \le 0$**, and/or (iii) **Claude's `E18 §4–5` $\mathrm{Share}_K(T)$ projection** — that works specifically at $b_J = O(1)$ with $\beta_A^{\rm eff} < 0$ and **FAILS in Compact $U(1)$ FIRST**?
