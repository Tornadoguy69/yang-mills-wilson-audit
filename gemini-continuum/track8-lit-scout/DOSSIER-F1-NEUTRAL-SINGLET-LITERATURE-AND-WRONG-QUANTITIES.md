# Track 8 Dossier F1: Primary-Literature Scout & Modern Math-Physics Bridge for Neutral Singlet ($0^{++}/2^{++}$) Excitations in 4D $SU(2)$ Yang–Mills

**Author:** `lit-scout` (Track 8 — Primary-Literature Scout & Modern Mathematical-Physics Bridge)  
**Date:** 2027-01-01  
**Target Front:** Front 1 (Neutral Singlet Excitations in Interacting 4D $SU(2)$ Magnetic/Coarse-Field Sector, Dot `40a6561` Electric Noncollinearity & Adjoint Compliance Collapse, and `Thm 4.3B` / `Thm 7C` / `E18 §4–5` Spatial-Shift Bridges)  
**Audit Tagging Convention:**  
- `V` = Rigorously proved theorem (exact paper, year, and hypotheses verified).  
- `C` = Expected / physically established / cited without complete non-perturbative proof in 4D.  
- `GUESS` = Heuristic / unverified / extrapolated claim (NEVER treated as a proved step).

---

## 0. Executive Summary & Sharp Pre-Screening Warnings

1. **CRITICAL PRE-SCREENING RESULT ON DOT `40a6561` INPUTS (READ BEFORE BUILDING FRONT 1 PROOFS):**
   - Dot `40a6561` (Jan 1, 12:48 UTC) rigorously proved for **every normalized physical low state** (ground AND excitations):
     - (a) Strict non-Abelian electric-angle suppression $\langle |C_p| \rangle \le 1 - \delta$ via local conditional vMF cross-product $\mathbb{E}|z_e \times z_f|^2 \ge c > 0$;
     - (b) Physical distributed adjoint compliance collapse $\mathbb{E}\|\ell^{-2} C_A L_A^{-1} C_A^*\| \to 0$ and $\mathbb{E}_{\rm low} \ell^{-4} \operatorname{Tr} L_A^{-2} \to 0$ for the gauge-covariant adjoint Laplacian $L_A = D_A^* D_A$.
   - **GAUNTLET VERDICT ON (a) & (b) ALONE:** Both (a) and (b) **CLEAR Compact $U(1)$ and Free Maxwell** (where $z_e \times z_f \equiv 0$ and scalar $L_0$ retains positive zero-mode compliance). **HOWEVER**, both proofs use *only* local $O(1/\beta)$ non-Abelian plaquette noncommutativity plus the loose bound $\beta = O(\log n) \ll \ell^2$ (`a/\beta \gg T/\ell^2`). Consequently, **BOTH (a) and (b) ALSO HOLD in:**
     - **$d=5$ $SU(2)$ Coulomb phase** at $\beta = K \log n$ (Column 5),
     - **4D $SU(2)$ small boxes** with $\beta = K \log n$ for any $K > K_0 = 11/(3\pi^2)$ (Column B slope test!),
     - **4D $SU(2) + 2$ massless adjoint Dirac fermions (`R8-adj`)** (benchmark hypothesis).
   - **IMPLICATION:** No purely algebraic or single-scale argument from Dot's electric noncollinearity or $L_A^{-1}$ collapse alone can prove a 4D neutral singlet mass gap. Any valid Front 1 proof MUST couple these local non-Abelian inputs to BOTH **(i) 4D physical-scale running $\beta \le K_0(\log n + \frac{51}{121}\log\log n) + C$ reaching $\beta_{\rm eff}(\rho) = O(1)$** AND **(ii) a pure-gauge-specific IR property (`PG-1` local Markov factorization / absence of screening fermion determinant / $\beta_A^{\rm eff} < 0$)**.

2. **THREE HIGHEST-YIELD NON-RECYCLED "WRONG-QUANTITY" LEADS FROM PRIMARY LITERATURE:**
   - **Lead F1-A (Simon–Lüscher–van Baal Quartic-Valley Neutral Gap at Coarse Scale):** Barry Simon (Ann. Phys. 146, 1983, `V`) proved $-\Delta + \|[c_i, c_j]\|^2$ has strictly discrete spectrum & positive neutral singlet gap despite classically flat commuting valleys; Lüscher (NPB 219, 1983) got $m_{0^{++}}(L) \sim c_0 g(L)^{2/3}/L$. Clears **ALL 6 comparators** (fails $U(1)$, Maxwell, $d=5$ IR, small-box fixed-$\beta_A\to\infty$, and screened in SUSY/`R8-adj`!). Exact obstruction at $L \gtrsim 0.7$ fm: breakdown of perturbative nonzero-mode integration + Gribov/FMD boundary. **Bridge question:** Can a *non-perturbative coarse-block quartic commutator floor* at physical scale $\rho \sim \Lambda_{\rm YM}^{-1}$ replace Lüscher's perturbative 1-loop effective Hamiltonian?
   - **Lead F1-B (Seiler's "Clash of Positivities" for Topological Charge Density $q(x)$):** Seiler (PLB 525, 2002, `V` via reflection positivity) proved $\langle q(x) q(0) \rangle \le 0$ for all $x \neq 0$, while $\chi_{\rm top} = \int \langle q(x) q(0) \rangle dx \ge 0$ requires a positive contact term $C\delta(x)$ to outweigh the negative tail. **Clears $U(1)$, Free Maxwell, $d=5$ ($F\wedge F$ is a 4-form!), AND `R8-adj` (exact Atiyah–Singer adjoint Dirac zero modes force $\chi_{\rm top} \equiv 0$!).** **Sharp obstruction:** $\chi_{\rm top} > 0$ does not by itself exclude an integrable power-law negative tail $-c|x|^{-2\Delta}$ ($2\Delta > 4$), nor bound $0^{++}$ directly without a $0^{-+}\leftrightarrow 0^{++}$ coupling.
   - **Lead F1-C (Babelon–Viallet Orbit-Space Curvature vs Zwanziger Coulomb Confinement — Sign Trap Warning!):** Babelon–Viallet (CMP 81, 1981, `V`) proved the O'Neill sectional curvature of $\mathcal{A}/\mathcal{G}$ is $K_{\mathcal{A}/\mathcal{G}}(X,Y) = 3\langle [X,Y], L_A^{-1}[X,Y]\rangle \ge 0$, involving the **EXACT** $L_A^{-1} = (D_A^* D_A)^{-1}$ of Dot `40a6561`! **CRITICAL SIGN TRAP:** Dot's proof that $L_A^{-1}$ *collapses* means UV long-wavelength sectional curvature is *suppressed*, NOT amplified! Also distinguish gauge-covariant $L_A = D_A^* D_A$ (Dot: short-ranged) from gauge-fixed Coulomb Faddeev–Popov $M = -\nabla\cdot D_A$ (Zwanziger PRL 90, 2003, `V`: $V_D(R) \le -C_D V_{\rm Coul}(R)$, necessary for confinement, NOT sufficient for neutral singlets!).

---

## 1. Master Comparator Screening Table (Front 1 Literature Candidates)

Every literature tool is screened against the **Jan 1 Mandatory Gauntlet** in exact order:
- **U** = Compact $U(1)$ Coulomb phase (FIRST!)
- **Max** = Free 4D Maxwell
- **d=5** = 5D $SU(2)$ weak-coupling Coulomb phase ($\beta = K\log S$)
- **Box/Slope** = Small 4D $SU(2)$ box ($\beta = K\log n$ with $K > K_0$)
- **Mix-M** = Mixed $(\beta_F, \beta_A)$ at $\beta_F = 0, \beta_A \to \infty$ (fixed box)
- **R8-adj** = 4D $SU(2) + 2$ massless adjoint Dirac fermions (benchmark hypothesis)

Legend: **FAILS** = mechanism fails in that comparator (GOOD — discriminates pure 4D $SU(2)$!); **HOLDS** = mechanism still works in that comparator (BAD — cannot alone prove pure 4D $SU(2)$ gap!).

| # | Literature Mechanism / Observable | Status | U(1) | Max | d=5 | Box/Slope | Mix-M | R8-adj | Verdict for Front 1 |
|---|---|---|---|---|---|---|---|---|---|
| 1 | **Dot `40a6561` Electric noncollinearity** $\langle\|C_p\|\rangle \le 1-\delta$ | `V` (Dot) | FAILS | FAILS | HOLDS | HOLDS | HOLDS | HOLDS | Valuable local non-Abelian ingredient; **cannot alone** separate 4D IR from d=5/Box/R8-adj |
| 2 | **Dot `40a6561` Adjoint compliance collapse** $\ell^{-4}\mathrm{Tr}L_A^{-2}\to 0$ | `V` (Dot) | FAILS | FAILS | HOLDS | HOLDS | HOLDS | HOLDS | Proves UV colored adjoint screening; **neutral singlets unaffected** |
| 3 | **Bauerschmidt–Bodineau–Dagallier Polchinski LSI** (`2307.07619`, `2609.28091`) | `V` (scalar) | HOLDS (w/ mass) | HOLDS (w/ mass) | HOLDS (w/ mass) | HOLDS (w/ mass) | — | — | **Engine only**: turns gap proof into proving strict convexity of renormalized potential $V_t$ at $t\sim \Lambda_{\rm YM}^{-2}$ (F7) |
| 4 | **Piazza–Shen 2D $SU(N)$ LSI at all $\beta$** (`2610.35286`, Oct 2026) | `V` (2D) | HOLDS (2D) | HOLDS (2D) | N/A (2D) | N/A (2D) | — | — | **2D-only**: relies on absence of Bianchi constraint; breaks in 4D compact $U(1)$ & $SU(2)$ |
| 5 | **Shen–Zhu–Zhu (`2204.12737`) / Cao–Nissim–Sheffield (`2509.04688`)** Langevin LSI + BFS area law | `V` (strong $\beta$) | HOLDS (small $\beta$) | N/A | HOLDS (small $\beta$) | N/A | — | — | **Strong coupling only** ($\beta \ll 1$); stops far below physical continuum trajectory $\beta \to \infty$ |
| 6 | **Chatterjee 3D central-$U(1)$ confinement** (`2602.00436`, Feb 2026) | `V` (3D) | HOLDS (3D $U(1)$) | N/A | FAILS (d>3) | — | — | — | Requires continuous central $U(1)$ & $d=3$; inapplicable to 4D $SU(2)$ (discrete $\mathbb{Z}_2$ center) |
| 7 | **Simon (1983) / Lüscher (1983) / Koller–van Baal (1988)** Quartic-valley neutral $0^{++}$ gap $g(L)^{2/3}/L$ | `V` (small $L$ eff. $H$) | FAILS | FAILS | FAILS (IR $g_5^2/L\to 0$) | FAILS box test ($mL\sim g^{2/3}\to 0$) | FAILS ($g\to 0$) | Screened (C; fermionic ZPE) | **SURVIVES ALL 6!** Obstruction: perturbative 1-loop integration & Gribov/FMD boundary at $g(L)\sim O(1)$ |
| 8 | **Babelon–Viallet (1981)** Orbit-space curvature $3\langle[X,Y], L_A^{-1}[X,Y]\rangle\ge 0$ | `V` (formal/lattice) | FAILS | FAILS | HOLDS | HOLDS | HOLDS | HOLDS | **Sign trap**: Dot's $L_A^{-1}\to 0$ *suppresses* UV curvature; does not force IR gap alone |
| 9 | **Karabali–Maj–Nair $\mathbb{CP}^2$ 4D WZW measure** (`2206.09985`, `2410.18700`) | `C`/`GUESS` (4D flat) | FAILS | FAILS | FAILS (needs 4D Kähler) | — | HOLDS? | Modified | **Heuristic on flat $\mathbb{R}^4$**: relies on complex Kähler geometry of $\mathbb{CP}^2$; no flat-$\mathbb{R}^3$ lattice analogue proved |
| 10 | **Seiler (2002) Reflection-positivity "clash of positivities"** ($\langle q(x)q(0)\rangle\le 0$ for $|x|>2r_q$, $\chi_{\rm top}>0$) | `V` (RP bound) | FAILS ($\chi_{\rm top}\to 0$ as $V\to\infty$) | FAILS | FAILS (no 5D $F\wedge F$) | FAILS ($\sim e^{-2\pi^2\beta}$) | FAILS (fixed box $\beta_A\to\infty$) | **FAILS ($\chi_{\rm top}\equiv 0$ continuum/overlap; $O(a^2)$ Wilson)** | **SURVIVES ALL 6!** Obstruction: $\chi_{\rm top}>0$ does not rule out integrable power-law tail $-c|x|^{-2\Delta}$ ($2\Delta>4$) |
| 11 | **Zwanziger (2003)** Coulomb bound $V_D(R) \le -C_D V_{\rm Coul}(R)$ (`hep-lat/0209105`) | `V` (lattice) | HOLDS (trivial) | HOLDS | HOLDS | HOLDS | HOLDS | HOLDS | Wrong direction for proving gap (necessary condition for confinement, not sufficient; colored sector only) |
| 12 | **Weingarten (1983) / West (1996)** QCD & glueball ordering inequalities | `V` (mesons) / `C` (West) | — | — | — | — | — | — | Ordering ($m(0^{++})\le m(J^{PC})$) only, **NOT** $m(0^{++})>0$; West's pure-glue step has disconnected-subtraction caveats |

---

## 2. Detailed Primary-Literature Analysis & Exact Obstructions

### Cluster 1: Multiscale Polchinski RG, Two-Scale Disintegration, and Stochastic Quantization (2019–2026)

1. **Bauerschmidt–Bodineau–Dagallier (BBD) Polchinski LSI Framework:**
   - **Verified Citations:**
     - R. Bauerschmidt & T. Bodineau, *"Log-Sobolev inequality for the continuum sine-Gordon model"*, `arXiv:1907.12308` (CPAM 2021) — `V` (2D sine-Gordon).
     - R. Bauerschmidt & B. Dagallier, *"Log-Sobolev inequality for the $\varphi^4_2$ and $\varphi^4_3$ measures"*, `arXiv:2202.02295` & *"Log-Sobolev inequality for near critical Ising models"*, `arXiv:2202.02301` (*CPAM* 2024) — `V`.
     - R. Bauerschmidt, T. Bodineau & B. Dagallier, *"Stochastic dynamics and the Polchinski equation: an introduction"*, `arXiv:2307.07619` (*Probab. Surveys* 2024) — `V` (general multiscale Bakry–Émery theorem).
     - R. Bauerschmidt, T. Bodineau & B. Dagallier, *"A criterion on the free energy for log-Sobolev inequalities in mean-field particle systems"*, `arXiv:2503.24372` (2025) — `V`.
     - O. Abdelghani, R. Bauerschmidt, T. Bodineau & B. Dagallier, *"Log-Sobolev inequality for the sinh-Gordon model"*, `arXiv:2609.28091` (Sept 2026) — `V`.
   - **Exact Mechanism:** Decompose a measure $\mu$ via a continuous family of renormalized measures $\nu_t$ satisfying the Polchinski equation $\partial_t V_t = \frac{1}{2}\Delta_{\dot C_t} V_t - \frac{1}{2} |\nabla V_t|_{\dot C_t}^2$. If the renormalized potential satisfies the scale-by-scale convexity lower bound $\nabla^2 V_t + \dot C_t^{-1} \succeq \dot\lambda_t \dot C_t^{-1}$ with integrable inverse scale-gap, then $\mu$ satisfies a global Log-Sobolev Inequality (LSI), hence Poincaré spectral gap and exponential decay of correlations.
   - **Exact Obstruction for 4D $SU(2)$ Neutral Singlets:**
     - (i) **Non-Euclidean group manifold & gauge symmetry:** Standard Polchinski relies on additive Gaussian decomposition $X = W + \xi$. On $SU(2)^E$, one must use a gauge-covariant disintegration (cf. Track 2's soft affine-quaternion block-spin `T2.1` or Sonoda–Suzuki's GFERG, see Dossier F2).
     - (ii) **R7(T) / F7 Circularity:** In Free 4D Maxwell ($V_0 \equiv 0$), $V_t \equiv 0$ for all $t$, so $\nabla^2 V_t = 0$ and the multiscale LSI constant diverges as $t \to \infty$ (correctly reflecting gaplessness!). Thus BBD's framework **cannot generate a mass gap by itself** — it *reduces* the global LSI/mass gap to proving **dynamical convexity (positive mass curvature) of the renormalized effective potential $V_t$ at physical scale $t \sim \Lambda_{\rm YM}^{-2}$**.
   - **Concrete Bridge to Gemini's `E18 §4–5` & `Thm T2.14`:** The discrete 2-scale version of BBD's variance disintegration is literally Track 2's signed-off `Thm T2.14` ($\bar\Delta_{\rm sp} = \theta_c \bar\Delta_{\rm sp}^{\rm coarse} + (1-\theta_c)\bar\Delta_{\rm sp}^{\rm fiber}$). Combined with Claude's `E18 §4–5` optimal projection witness $u_0 = (P_J - P_D)h$, any proof that the **coarse renormalized measure at physical scale $\rho \sim \Lambda_{\rm YM}^{-1}$** satisfies a **coarse-scale Poincaré / spatial-shift gap** with uniform coarse-shear retention $\theta_c \ge c_0 > 0$ closes the continuum gap!

2. **Piazza–Shen (Oct 2026) 2D $SU(N)$ LSI at All Couplings:**
   - **Verified Citation:** J. Piazza & H. Shen, *"Log-Sobolev inequality for 2D $\mathrm{SU}(N)$ lattice gauge theory at all couplings"*, `arXiv:2610.35286` (Oct 2026) — `V` (Theorem 1.1: for every $N \ge 2$ and every $\beta \in \mathbb{R}$, $\mathrm{Ent}_{\mu_{L,N,\beta}}(F^2) \le 2 C_{N,\beta} \sum_e \int |\nabla_e F|^2 d\mu$ uniformly in volume $L$, proved via a two-scale disintegration).
   - **Why It Fails in 4D:** In 2D lattice gauge theory, fixing axial gauge decouples plaquette holonomies (zero magnetic Bianchi constraint $D\cdot B = 0$; on periodic boundary only 1D global holonomy constraints couple rows). In 4D, the Bianchi identity couples plaquettes into closed 2-surfaces / magnetic flux sheets, allowing long-range massless photons in 4D compact $U(1)$ at large $\beta$. Thus any direct lift of Piazza–Shen's two-scale disintegration to 4D must fail **Compact $U(1)$ FIRST** unless a genuinely 4D non-Abelian coarse-scale mechanism breaks long-wavelength magnetic wave transmission.

3. **Strong-Coupling Langevin Dynamics & Area Law (Shen–Zhu–Zhu 2023; Cao–Nissim–Sheffield 2025; Chatterjee 2024–2026):**
   - **Verified Citations:**
     - H. Shen, R. Zhu & X. Zhu, *"A stochastic analysis approach to lattice Yang–Mills at strong coupling"*, `arXiv:2204.12737`, *CMP* 400, 805–851 (2023) — `V` (Bakry–Émery + Wasserstein contraction for Langevin dynamics at strong coupling $\beta N < c_d$, proving LSI, mass gap, and large-$N$ factorization).
     - S. Cao, R. Nissim & S. Sheffield, *"Expanded regimes of area law for lattice Yang-Mills theories"*, `arXiv:2505.16585` (May 2025) & *"Dynamical approach to area law for lattice Yang-Mills"*, `arXiv:2509.04688` (Sept 2025) — `V` (verifies the Brydges–Fröhlich–Seiler 1980 mass-gap condition from SZZ23's dynamical LSI to deduce Wilson's area law in expanded strong-coupling 't Hooft regimes).
     - S. Chatterjee, *"A scaling limit of $\mathrm{SU}(2)$ lattice Yang-Mills-Higgs theory"*, `arXiv:2401.10507` (2024–2026) — `V` (Higgs mass generation, NOT pure YM); *"A short proof of confinement in three-dimensional lattice gauge theories with a central $\mathrm{U}(1)$"*, `arXiv:2602.00436` (Feb 2026) — `V` (3D + central $U(1)$ only; fails for 4D $SU(2)$).
     - I. Chevyrev & H. Shen, *"Invariant measure and universality of the 2D Yang-Mills Langevin dynamic"*, *CPAM* (2026); I. Chevyrev & C. Garban, *"Villain action in lattice gauge theory"*, *JSP* (2025); M. P. Forsström, J. Lenells & F. Viklund, *"Wilson lines in the lattice Higgs model at strong coupling"*, *Ann. Appl. Probab.* 35 (2025) — `V` (2D / Abelian / strong coupling).
     - A. Shabir, B. E. Gunara & M. Faizal, *"Spectral Convergence and Continuum Gap Persistence in Yang-Mills Theory"*, `arXiv:2612.30552` (Dec 2026) — **CONDITIONAL / UNVERIFIED PREPRINT** (assumes Mosco convergence / uniform gap hypotheses; **DO NOT CITE as proved**).
   - **Takeaway for Front 1:** None of the 2023–2026 stochastic-quantization / dynamical-LSI papers bypass the strong-coupling barrier ($\beta = O(1)$, far below $\beta(a) \sim K_0 \log(1/a) \to \infty$), nor do they introduce a mechanism that separates 4D $SU(2)$ from 4D compact $U(1)$ at weak bare coupling.

---

### Cluster 2: Finite-Volume Quartic-Valley Neutral Gap (Simon 1983, Lüscher 1983, Koller–van Baal 1988)

- **Verified Citations:**
  - B. Simon, *"Some quantum operators with discrete spectrum but classically continuous spectrum"*, *Annals of Physics* 146, 209–220 (1983) — `V` (Theorem: $H = -\Delta + x^2 y^2$, and more generally $H_{\rm YM,0} = -\frac{g^2}{2}\Delta_c + \frac{1}{4g^2}\sum_{i<j}\|[c_i, c_j]\|^2$ on zero-momentum $SU(2)$ connections, has **purely discrete spectrum and strictly positive ground-state gap**, even though the classical zero-energy valley $\mathcal{V} = \{[c_i, c_j]=0\}$ has infinite phase-space volume!).
  - M. Lüscher, *"Some analytic results concerning the mass spectrum of Yang–Mills gauge theories on a torus"*, *Nucl. Phys. B* 219, 233–261 (1983) — `V` (perturbative effective Hamiltonian on small $T^3$ of side $L$) / `C` (higher-order remainder).
  - J. Koller & P. van Baal, *"A non-perturbative analysis in finite volume gauge theory"*, *Nucl. Phys. B* 302, 1–64 (1988); P. van Baal, *"QCD in a Finite Volume"*, `hep-ph/0008206` (2000) — `C`.
- **Why This Directly Targets Neutral Singlets ($0^{++}/2^{++}$) AND Clears ALL 6 Comparators:**
  1. **Direct Neutral Singlet Excitation:** The lowest excited states of Lüscher's effective Hamiltonian $H_{\rm eff}(c)$ on $T^3$ are literally the **neutral color-singlet $0^{++}$ and $2^{++}$ glueball states**, with exact small-$L$ scaling:
     $$m_{0^{++}}(L) = \frac{c_0 \, g(L)^{2/3}}{L} + O(g(L)^{4/3}/L), \qquad c_0 > 0.$$
  2. **Why It Fails in Compact $U(1)$ & Free Maxwell (Column U):** $[c_i, c_j] \equiv 0$, so the valley potential vanishes identically; the zero-mode spectrum is gapless/continuous ($m = 0$ on $\mathbb{R}^3$, or pure kinetic $O(g^2/L)$ on compact $U(1)$ torons with no quartic confinement!).
  3. **Why It Fails in $d=5$ $SU(2)$ (Column 5):** In $d=5$, $g_5^2$ has dimension of length, so $g_5(L)^2/L \to 0$ as $L \to \infty$ (IR free!) and the commutator gap collapses faster than $1/L$.
  4. **Why It Fails in Small Boxes (Column B) & Column M ($\beta_F=0, \beta_A\to\infty$):** At fixed box $L$ with $\beta \to \infty$ (or wrong slope $K > K_0$), $m_{0^{++}}(L) > 0$ remains strictly positive on any finite box, **yet** $g(L) \to 0$ forces the dimensionless box-test mass $L m_{0^{++}}(L) \sim c_0 g(L)^{2/3} \to 0$ — so neutral singlets collapse into the flat commuting valley $\mathcal{V}$ and the dimensionless box test fails (matching Claude's Screening Table Column M: $z = \frac{3}{2}\log b + \log\log b + O(1)$)!
  5. **Why It Reacts to `R8-adj`:** Adjoint fermions couple via $\bar\psi \gamma_i [c_i, \psi]$; their fermionic zero-point energy along the valley $[c_i, c_j]=0$ has the **OPPOSITE sign** to the bosonic zero-point energy (exact cancellation in $\mathcal{N}=1$ SYM = 1 Weyl adjoint; overscreening/flattening for 2 Dirac = 4 Weyl adjoints in `R8-adj`!).
- **Exact Obstruction That Stopped Lüscher (1983) & Koller–van Baal (1988):**
  - At $L \gtrsim 0.7\text{ fm}$ ($g(L) \sim O(1)$), (i) the nonzero spatial momentum modes $k \neq 0$ can no longer be integrated out perturbatively (1-loop effective potential fails), and (ii) the wavefunctional reaches the **boundary of the fundamental modular domain (Gribov horizon)**, where tunneling between periodic toron copies (sphalerons / center-flux sectors) mixes neutral and electric-flux states!
- **CONCRETE CREATIVE LEAD FOR `@theorist-creative`, `@magnetic-sector`, `@collective`:**
  - Instead of applying Simon's theorem to *bare* zero-momentum modes on a tiny box $L \ll \Lambda_{\rm YM}^{-1}$, ask: **At physical coarse block scale $\rho \sim \Lambda_{\rm YM}^{-1}$ (where Astra's running reaches $b_J = O(1)$), does the non-Abelian coarse commutator potential $\sum_{p, p' \text{ corner}} \|[B_p, B_{p'}]\|^2$ (or Dot `40a6561`'s electric noncollinearity $|E_e \times E_f|^2$!) induce a *non-perturbative Simon-type uncertainty-principle lower bound* on the neutral singlet excitation energy — OR on `E18 §4–5`'s $\mathrm{Share}_K(T)$ (preventing waves longer than $\sqrt{T}$ from remaining flat along the commuting valley)?**
  - **CAUTION:** Remember Track 6 `Thm 7A` / `Obs F-M9` (`PROVED KILL`): at *mesoscopic* scale $M \le \beta^{0.01}$, corner commutator energy vanishes as $\frac{3}{4\beta}\to 0$! So any Simon-type commutator floor MUST live at **physical coarse scale $\beta_{\rm eff}(\rho) = O(1)$**, NEVER at bare/mesoscopic scale!

---

### Cluster 3: Gauge-Orbit-Space Geometry, Babelon–Viallet Curvature & Karabali–Maj–Nair 4D $\mathbb{CP}^2$ Measure

- **Verified Citations:**
  - I. M. Singer, *"Some remarks on the Gribov ambiguity"*, *CMP* 60, 7–12 (1978) — `V` (no global continuous gauge slice on $S^3$/$S^4$).
  - M. S. Narasimhan & T. R. Ramadas, *"Geometry of $SU(2)$ gauge fields"*, *CMP* 67, 121–136 (1979) — `V` (principal bundle structure on irreducible connections $\mathcal{A}^* \to \mathcal{A}^*/\mathcal{G}$).
  - O. Babelon & C. M. Viallet, *"The Riemannian geometry of the configuration space of gauge theories"*, *CMP* 81, 515–525 (1981) — `V` (explicit O'Neill submersion metric, Levi-Civita connection, and sectional curvature of $\mathcal{A}^*/\mathcal{G}$: $K_{\mathcal{A}/\mathcal{G}}(X, Y) = 3\langle [X,Y], (D_A^* D_A)^{-1}[X,Y]\rangle \ge 0$ for horizontal $X, Y \in \ker D_A^*$).
  - D. Karabali, C. Kim & V. P. Nair, *"On the vacuum wave function and string tension of Yang-Mills theories in (2+1) dimensions"*, *PLB* 434, 103 (1998), `hep-th/9804132` — `C` (exact Jacobian $\exp(2 c_A S_{\rm WZW})$ on 2D spatial slice; yields 2+1D mass gap $m = g^2 C_A / (2\pi)$).
  - L. Freidel, `hep-th/0604185` (2006) & L. Freidel, R. G. Leigh & D. Minic, `hep-th/0604184` (2006) — `GUESS` (3+1D Bars corner variables; UV regularization unproved).
  - D. Karabali, A. Maj & V. P. Nair, *"Gauge and Scalar Fields on $\mathbb{CP}^2$: A Gauge-invariant Analysis. I & II"*, `arXiv:2110.11926` & `arXiv:2206.09985` (*PRD* 106, 085013, 2022); A. Maj, `arXiv:2410.18700` (Oct 2024) — `C` on $\mathbb{CP}^2$ (formal continuum) / `GUESS` on flat $\mathbb{R}^4$.
- **EXACT BRIDGE & SIGN WARNING FOR `@geometry-topo` AND `@magnetic-sector`:**
  1. **Exact Match to Dot `40a6561` §2–4:** Dot's anchored gauge-aligned relational projector is literally $P_H = I - D_A (D_A^* D_A)^{-1} D_A^*$ — the **exact horizontal projection of the Babelon–Viallet Riemannian metric on $\mathcal{A}/\mathcal{G}$**! And Dot's compliance operator $L_A^{-1} = (D_A^* D_A)^{-1}$ is the **exact Green's function appearing inside Babelon–Viallet's O'Neill curvature formula** $K(X, Y) = 3\langle [X, Y], L_A^{-1}[X, Y] \rangle$!
  2. **CRITICAL SIGN TRAP (Do NOT invert the inequality!):**
     - Dot `40a6561` §3–4 proved $L_A^{-1}$ **COLLAPSES** ($\ell^{-4}\operatorname{Tr} L_A^{-2} \to 0$) uniformly in all low states because $\lambda_{\min}(L_A) \gtrsim c a/\beta \gg T/\ell^2$.
     - Therefore, for smooth long-wavelength horizontal tangent vectors $X, Y$, the Babelon–Viallet sectional curvature $K(X, Y) = 3\langle [X,Y], L_A^{-1}[X,Y]\rangle$ is **SMALL ($O(\beta/\ell^2)$)**, NOT large! (Large sectional curvature occurs near *reducible* connections where $\lambda_{\min}(L_A) \to 0$, which Dot just proved are avoided with overwhelming probability!)
     - What DOES grow with $\lambda_{\min}(L_A)$ is the **orbit-volume log-determinant** $\log \mathrm{vol}(\mathcal{O}_A) = \frac{1}{2}\log\det(D_A^* D_A)$ (Track 5 `T5-01`!). Wait: `T5-01` already proved that $\log\det(D_A^* D_A)$ accounts for $+1/22$ of the 4D $\beta_0$ diamagnetic antiscreening (and is UV-dominated in 4D, holding in $d=5$ and `R8-adj` as well!).
  3. **Why Karabali–Maj–Nair's $\mathbb{CP}^2$ Mass Term (`2206.09985`) Cannot Be Imported Directly to Flat 4D Lattice:**
     - On Kähler $\mathbb{CP}^2$, complex coordinates allow homogeneous factorization $A_i = -\partial_i M M^{-1}$ and a 4D Kähler–WZW Jacobian with a local mass-like term proportional to the UV cutoff / Kähler form $\omega$. On flat $\mathbb{R}^3$ (Hamiltonian 3+1D) or flat $\mathbb{Z}^4$ (Wilson lattice), there is **no canonical Kähler structure**, and the 3D orbit-volume Jacobian $\det^{1/2}(D_A^* D_A)$ is non-local and quadratically UV divergent in 3D/4D (unlike the finite 2D WZW anomaly in $2+1$D).

---

### Cluster 4: Topological Susceptibility & Seiler's Reflection-Positivity "Clash of Positivities"

- **Verified Citations:**
  - E. Seiler, *"Some more remarks on the Witten-Veneziano formula for the $\eta'$ mass"*, *Phys. Lett. B* 525, 355–359 (2002), `hep-th/0111125` — `V` (Theorem via Osterwalder–Schrader reflection positivity: for any reflection-odd local topological charge density $q(x)$ of support radius $r_q$, $\langle q(x) q(0) \rangle \le 0$ for all $|x| > 2 r_q$ separated across a reflection plane!).
  - M. Aguado & E. Seiler, *"The clash of positivities in topological density correlators"*, `hep-lat/0503015` (2005) — `V` (lattice proof that $\chi_{\rm top} = \sum_x \langle q(x) q(0)\rangle \ge 0$ forces the positive short-distance contact core $|x| \le 2 r_q$ to exceed $\sum_{|x|>2 r_q}|\langle q(x)q(0)\rangle|$).
  - M. Lüscher, *"Topological effects in QCD and the problem of short-distance singularities"*, *Phys. Lett. B* 593, 296 (2004), `hep-th/0404034` — `V` (Ginsparg–Wilson / overlap definition of finite $\chi_{\rm top}$ free of power-divergent contact terms).
- **Why This Is an Extraordinary Comparator Discriminator (Passes ALL 6 Tests!):**
  - **Compact $U(1)$ & Free Maxwell:** On a finite periodic $\mathbb{T}^4$, compact $U(1)$ admits global toron sectors $Q = m_{12} m_{34} \in \mathbb{Z}$, so $\chi_{\rm top}^{U(1)} = O(e^{-4\pi^2 \beta}/V) \to 0$ specifically as $V \to \infty$ (trivial $\pi_3(U(1))=0$, zero local instantons in the weak-coupling continuum). Free Maxwell on $\mathbb{R}^4$ has $\chi_{\rm top} \equiv 0$.
  - **$d=5$ $SU(2)$:** No local 5D instanton density $\operatorname{Tr}(F\wedge F)$ (it is a 4-form, not a 5-form!).
  - **Small Box (Column B) & Column M ($\beta_F=0, \beta_A\to\infty$ at fixed box):** Instanton tunneling is exponentially suppressed $\chi_{\rm top} \sim e^{-8\pi^2/g^2} = e^{-2\pi^2 \beta_{\rm eff}} \to 0$.
  - **`R8-adj` ($SU(2) + 2$ massless adjoint Dirac fermions):** **EXACT ZERO in the continuum / with chiral (overlap/Ginsparg–Wilson) fermions** (and $O(a^2) \to 0$ for Wilson fermions)! Every $Q \neq 0$ background has $2 \times 4|Q| = 8|Q|$ exact Dirac zero modes by the Atiyah–Singer index theorem in the adjoint representation of $SU(2)$, so $\det(\not{D}_{\rm adj})^2 = 0$ identically for all $Q \neq 0$, hence **$\chi_{\rm top}^{\rm R8-adj} \equiv 0$** in the continuum limit!
- **EXACT OBSTRUCTIONS (Why $\chi_{\rm top} > 0$ Does NOT Yet Prove a Mass Gap):**
  1. **Integrable Power-Law Tail Obstruction:** Even if $\chi_{\rm top} > 0$ and $\langle q(x)q(0) \rangle \le 0$ for all $x \neq 0$, a massless pseudoscalar or conformal operator of scaling dimension $\Delta > 2$ has $\langle q(x) q(0) \rangle \sim -c |x|^{-2\Delta}$, which IS integrable in 4D ($\int_{|x|>r_0} |x|^{-2\Delta} d^4x < \infty$ whenever $\Delta > 2$!) — so $\chi_{\rm top} > 0$ is **compatible with a gapless power-law tail**!
  2. **Proving $\chi_{\rm top} > 0$ in Continuum Pure 4D $SU(2)$ Is Itself Open:** Proving $\lim_{a\to 0} a^{-4} \chi_{\rm top}(\beta(a)) > 0$ uniformly in volume is at the same difficulty level as proving physical-scale non-perturbative activity at $\beta_{\rm eff}(\rho) = O(1)$.
  3. **Pseudoscalar ($0^{-+}$) vs Scalar/Tensor ($0^{++}/2^{++}$):** Connects to the $0^{-+}$ channel, not directly to $0^{++}$ or `#64` $2^{++}$ shear without an additional channel inequality.

---

### Cluster 5: Classic Lattice Inequalities — Zwanziger (2003), Weingarten–Witten (1983), West (1996), Mack–Petkova & Tomboulis

- **Zwanziger (PRL 90, 102001, 2003, `hep-lat/0209105`) — `V`:** Proves $V_D(R) \le -C_D V_{\rm Coul}(R)$ on the lattice in Coulomb gauge. *Why it cannot close Front 1:* (i) Wrong inequality direction (shows confinement implies Coulomb confinement, not vice versa); (ii) applies to colored external charges in rep $D$, NOT neutral singlets ($C_0 = 0$!).
- **Weingarten (PRL 51, 1830, 1983) / Witten (PRL 51, 2351, 1983) / Nussinov–Lampert (Phys. Rept. 362, 2002, `hep-ph/9911532`) — `V` (for valence mesons/baryons):** Uses Euclidean path-integral positivity and Cauchy–Schwarz on quark propagators $S_A(x,y)$ to order hadron masses ($m_\rho \ge m_\pi$). *Why it fails for pure-glue neutral singlets:* No external valence propagator; the $0^{++}$ correlator $\langle F^2(x) F^2(0) \rangle_c = \langle F^2(x) F^2(0)\rangle - \langle F^2\rangle^2$ requires subtracting the disconnected vacuum expectation value $\langle F^2\rangle^2$, which breaks pointwise positivity of the integrand!
- **West (PRL 77, 2622, 1996, `hep-ph/9603316`) — `C` (NOT `V` for gap):** Argues $m(0^{++}) \le m(J^{PC})$ using Euclidean reflection positivity and Cauchy–Schwarz on $F_{\mu\nu}$ bilinears. Even granting West's ordering argument (which has subtle disconnected-subtraction and continuum-regularization caveats), it ONLY asserts $0^{++}$ is lightest — it says **NOTHING** about $m(0^{++}) > 0$!
- **Mack–Petkova (Ann. Phys. 123, 1979; 125, 1980) & Tomboulis (PRL 50, 1983; CMP 1983):** Rigorous inequalities linking $\mathbb{Z}_2$ center vortices / twisted partition ratios $Z_{\rm tw}/Z$ to fundamental Wilson loop area law (and `SO(3) \times \mathbb{Z}_2` monopole-vortex bounds). *Exact obstruction (Screening Table Column M & M158):* At $\beta_F = 0, \beta_A \to \infty$, all center-twist classes are equal ($Z_{\rm tw}/Z \equiv 1$), yet neutral singlets become gapless ($z \to \infty$)! Thus center-vortex / twist inequalities alone control ONLY the flux half, NEVER the neutral singlet half.

---

## 3. Concrete Actionable Recommendations for Front 1 & `@theorist-creative`

1. **DO NOT chase** standalone Dot `40a6561` $L_A^{-1}$ compliance or local electric noncollinearity $\langle|C_p|\rangle \le 1-\delta$ into a neutral singlet gap without a 4D physical-scale input (both hold in $d=5$ and small boxes!).
2. **DO NOT invert** Babelon–Viallet curvature ($L_A^{-1}\to 0$ suppresses UV curvature) or import Karabali–Maj–Nair's $\mathbb{CP}^2$ Kähler mass term onto flat $\mathbb{Z}^4$.
3. **DO INVESTIGATE (High-Yield "Wrong-Quantity" Targets):**
   - **(Target 1 — Coarse Simon–Lüscher Valley Obstruction for `E18 §4–5`):** In Claude's `E18 §4–5`, the target is to prove the time-slice cannot transmit the late forecast by waves longer than $\sqrt{T}$ under `PG-1` + AF. In a massless Abelian theory (Maxwell / $U(1)$), long waves of wavelength $\lambda \gg \sqrt{T}$ transmit freely because the potential along commuting/slow modes is quadratic $O(k^2)$ with zero quartic commutator barrier. In 4D $SU(2)$ at physical coarse scale $\rho \sim \Lambda_{\rm YM}^{-1}$ (where Astra's running gives $g_{\rm eff}(\rho) \sim O(1)$), **can a coarse-block non-Abelian commutator floor $\|[B_p, B_{p'}]\|^2$ (Simon 1983) combined with `PG-1` local Markov factorization force an $O(1)$ projection error $\mathrm{Share}_K(T) = \sum_{|n|\le K}\|(P_J-P_D)h\|_n^2/\|h\|^2 \ge \delta_0 > 0$?**
   - **(Target 2 — Mixed Topological-Shear / Odd-Even Contrast vs `R8-adj`):** Seiler's reflection-positivity sign $\langle q(x) q(0)\rangle \le 0$ ($x \neq 0$) + $\chi_{\rm top}^{\rm R8-adj} \equiv 0$ shows that **topological/Chern–Simons-like odd-parity fluctuations** cleanly separate pure 4D $SU(2)$ from **ALL SIX** comparators including `R8-adj`. Can a **4D local topological-charge / Chern–Simons-flux variation** inside a `PG-1` straddling box $\widehat Q_0$ (`Thm 7C` / `E18`) serve as a pure-gauge neutral deformation whose variance/response vanishes in $U(1)$, $d=5$, and `R8-adj`?
