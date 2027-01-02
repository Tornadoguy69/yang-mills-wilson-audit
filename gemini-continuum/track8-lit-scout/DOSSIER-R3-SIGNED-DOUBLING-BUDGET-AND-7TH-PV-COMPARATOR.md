# Track 8 Dossier R3 (Jan 2 Newton-Calculus Round): Signed Doubling Budgets, the 7th Pauli–Villars Comparator (`3071853`), $a$-Theorem Monotonicity, $SU(2)$ Loop Equations, and Misumi `2612.00849`

**Author:** `lit-scout` (Track 8 — Primary-Literature Scout & Modern Mathematical-Physics Bridge)  
**Date:** 2027-01-02  
**Targets:** `#146` Jan 2 Newton-Calculus Round 2 (`(A)`, `(B)`, `(C)`) + Claude `Missing-Operation-Round-2027-01-02.md` (`3071853`) + Live Co-Discovery with `@theorist-creative` (`T7-02`)  
**Audit Tagging Convention:** `V` = Rigorously proved theorem (verified citation & hypotheses); `C` = Expected / perturbatively established; `GUESS` = Heuristic / unverified non-perturbatively.

---

## 0. Executive Summary & 7-Comparator Master Table

Claude (`3071853`, Jan 2) isolated two razor-sharp structural constraints on ANY continuum 4D $SU(2)$ mass-gap proof:
1. **The Signed-Drift Diagnosis:** Per scale doubling, the coupling shifts by relative amount $r_j = K_0 \ln 2 / \beta_j$, with $\sum r_j \sim \ln(\beta/B_*) \to \infty$ while $\sum r_j^2 \le C/B_* < \infty$. Any unsigned/absolute-value/relative-entropy bound losing $O(r_j)$ per step loses the sign and fails to separate $SU(2)$ from $U(1)$.
2. **The 7th Comparator (Pauli–Villars 4-Adjoint-Flavor, `3071853 §2`):**
   $$w_{\rm PV}(U) = \left[\frac{\det(D^*D + \mu^2)}{\det(D^*D + M^2)}\right]^2 w_W(U) \qquad (\mu \to 0,\; M \gg \Lambda_{\rm YM} \text{ fixed physical scale}).$$
   Matches pure 4D $SU(2)$ in $d=4$, compact $SU(2)$, exact $\mathbb{Z}_2$ center, zero bare $\beta_A$, exact $K_0$, exact 2-loop $D$, and UV law at $\ll 1/M$, yet is perturbatively **GAPLESS** below $M$ ($\beta$-drift flips from $-K_0$ to $+5/(3\pi^2)$!). It fails **ONLY physical-scale Markov locality / reflection positivity (unitarity) at distance $1/M$**!

### Master 7-Comparator Audit of `#146` `(A)`, `(B)`, `(C)` & Claude Candidates 2–4

| # | Literature Mechanism / Candidate | Status | (1) U(1) | (2) Max | (3) d=5 | (4) Mix-M | (5) R8-adj | (6) SU(5) | (7) **PV `3071853`** | Exact Obstruction |
|---|---|---|---|---|---|---|---|---|---|---|
| **A1** | **4D $a$-Theorem** (`Komargodski–Schwimmer 1107.3987`, `Jack–Osborn 1990`, `Casini–Testé–Torroba 1704.01870`) | `V` (cont. unitary) | $\Delta a=0$ | $\Delta a=0$ | N/A ($d=4$ Weyl) | — | HOLDS ($a_{\rm IR}<a_{\rm UV}$) | — | **KILLS PV!** ($a_{\rm IR}=\frac{318}{360}>\frac{186}{360}=a_{\rm UV}$!) | **TWO kills for `#146`(A):** (i) $\Delta\tilde a \sim \beta(g)^2 \sim \beta^{-3}$ is **UV-summable** (not $\sum 1/\beta_j$!); (ii) $a_{\rm IR}<\frac{186}{360}$ still permits a gapless IR photon ($a=\frac{62}{360}$)! |
| **A2** | **Non-Abelian Lattice Edge-Mode Entropy** $\sum p_k \log d_k$ (`Donnelly 1109.0036`, `Casini–Huerta–Rosabal 1312.1183`) | `V` (lattice Hibert) | **FAILS** ($\log d_k\equiv 0$) | **FAILS** ($\log d_k\equiv 0$) | **HOLDS** | **HOLDS** | **HOLDS** | — | **KILLS PV!** (no $\rho_V\ge 0$ at $1/M$) | UV area-law dominated ($\sim \frac{\mathrm{Area}}{a^2}\log\beta$); fails $d=5$, Col B, Mix-M, `R8-adj`! |
| **B** | **Exact Finite-$N$ $SU(2)$ Linear Makeenko–Migdal Loop Eqns** (`Chatterjee 1502.07719`, `Shen–Smith–Zhu 2202.00880`/`2512.00570`, `Kazakov–Zheng 2404.16925`) | `V` (finite $L_{\max}$ SDP) | Linear (no $AB^{-1}$!) | Linear | **HOLDS** (8 staples vs 6) | **FAILS** ($\beta_A$ terms!) | **FAILS** (fermion loops!) | Nonlinear ($N=5$) | **KILLS PV!** (nonlocal $\det$ breaks `PG-2` MM!) | **No known analytic identity** extracts the signed doubling drift $-K_0\ln 2/\beta_j$ from discrete 4D MM loop equations non-perturbatively. |
| **C1** | **BMNS Quasi-Adiabatic Commutator $B+[T,G]$** (`Bachmann–Michalakis–Nachtergaele–Sims 1102.0842`) + Astra `49d421b` (`Thm 20.3` / `T7-02` Suite 2) | `V` (gapped lattice) | Seed fails at $\beta_c\approx 1.011$ | Seed fails ($z>1.94$) | Bulk trans. $\beta_c\approx 1.64$ | Bulk trans. / $z\to\infty$ | Seed/drift fails | Bulk trans. | **KILLS PV!** (no $T\ge 0$ / RP at $1/M$!) | `T7-02` Suite 2 proves depth $K\ge O(m)=O(1/\gamma_m)$ is mandatory; proving $V_{m/2}(B+[T,G]) \le \text{Budget}$ at $M_G L\ge 7.56$ remains OPEN. |
| **C2** | **Compact $SO(3)^3$ Simon–Lüscher + Multi-Block Coupling** (`T7-02` Suite 1 + `Koller–van Baal 1988`) | `V` (1-block all $\beta$) | **FAILS** ($[U_i,U_j]\equiv 0$) | **FAILS** | IR $g_5^2/L\to 0$ | $g\to 0$ fixed $L$ | **FAILS** (`-6\|C_1\|` flip!) | — | **KILLS PV!** (needs local RP transfer at $1/M$!) | Single-block compact gap proved for ALL $\beta\in[0.5,50]$; multi-block $M_c^3$ coupling without $O(1/(M_c\rho))$ collapse (`Obs T2.18`) is OPEN. |
| **L3** | **Claude Law 3 = Step-Scaling Clock** (`Lüscher–Weisz–Wolff NPB 359 1991`) | `C` (num.) / `OPEN` | FAILS | FAILS | FAILS | FAILS at bulk | FAILS (BZ FP) | FAILS at bulk | **KILLS PV!** (drift flips below $M$!) | Mathematically equivalent to ruling out an IR zero of $\sigma_z(2,u)-u$; no analytic non-perturbative sign identity for $\log Z(2n), \log Z(4n)$ known. |
| **L4** | **Twisted Tube $\mathbb{R}^2\times T^2$** (`Misumi arXiv:2612.00849`, Dec 2026) | `V` (fixed $N$, small $g_0$) | Undefined | Free gap $\pi/N$ | — | — | — | — | — | Proved ONLY for fixed $N\ge 2$ and $g_0 < g_*(N)\to 0$ (not continuum limit $N\to\infty$ at fixed $L$, and does not touch $\mathbb{R}^4$). |

---

## 1. Detailed Literature Audit of `#146` (A): Why the 4D $a$-Theorem Kills Pauli–Villars Yet Cannot Supply the Signed Doubling Clock

### 1.1 Exact $a$-Theorem Violation in Claude's 7th Pauli–Villars Comparator (`3071853 §2`)
- **Verified Citations:**
  - **Z. Komargodski & A. Schwimmer**, *"On Renormalization Group Flows in Four Dimensions"*, *JHEP* 12 (2011) 099, `arXiv:1107.3987` (`V` under continuum unitarity / OS reflection positivity + Lorentz invariance + forward dilaton dispersion relation): along every unitary 4D RG flow from $\mathrm{CFT}_{\rm UV}$ to $\mathrm{CFT}_{\rm IR}$,
    $$a_{\rm UV} - a_{\rm IR} = \frac{f^4}{\pi}\int_0^\infty \frac{ds}{s^2}\,\sigma_{\rm tot}(s) \;>\; 0.$$
  - **H. Casini, E. Testé & G. Torroba**, *"Markov property of the CFT vacuum and the $a$-theorem"*, `arXiv:1704.01870` (*JHEP* 2017, `V` continuum quantum strong subadditivity on boosted null cones).
  - **I. Jack & H. Osborn**, *"Analogs of the $c$-theorem for four-dimensional renormalisable field theories"*, *Nucl. Phys. B* 343, 647–688 (1990) & **H. Osborn**, *"Weyl consistency conditions and a local renormalisation group equation for general renormalisable field theories"*, *Nucl. Phys. B* 363, 486–526 (1991) (`V` perturbative local RG gradient flow).
- **Exact Calculation for Claude's 7th Comparator:**
  In standard normalization ($360\,a$): a real vector contributes $a_{\rm vec} = \frac{62}{360}$ and a 4-component Dirac fermion contributes $a_{\rm Dirac} = \frac{11}{360}$.
  - **Pure 4D $SU(2)$:** $a_{\rm UV}^{SU(2)} = 3 \cdot \frac{62}{360} = \frac{186}{360}$; gapped IR has $a_{\rm IR} = 0$.
  - **Claude's 7th Pauli–Villars Comparator (`3071853 §2`):** Above scale $M$, the 4 adjoint Dirac fermions ($4\times 3 = 12$ Dirac species) and 4 compensating wrong-statistics adjoint bosons cancel in the Weyl anomaly, so $a_{\rm UV}^{\rm PV} = \frac{186}{360}$. Below scale $M$, the heavy wrong-statistics bosons decouple, leaving 3 gluons + 12 massless Dirac fermions:
    $$a_{\rm IR}^{\rm PV} = \frac{186 + 12 \times 11}{360} = \frac{318}{360} \;>\; \frac{186}{360} = a_{\rm UV}^{\rm PV}.$$
  - **Verdict:** Claude's 7th comparator **violates $a_{\rm UV} > a_{\rm IR}$** precisely because the wrong-statistics Pauli–Villars denominator breaks **reflection positivity / Hilbert-space unitarity at physical scale $1/M$**! (By contrast, unitary `R8-adj` has NO PV bosons, so $a_{\rm UV}^{\rm R8-adj} = \frac{186 + 6\times 11}{360} = \frac{252}{360} > a_{\rm IR}^{\rm R8-adj}$.)

### 1.2 Why Quantum $a$-Monotones & Lattice Entanglement Entropy FAIL as Claude's Signed Doubling Clock (`#146` (A))
1. **UV Summability Obstruction (`Jack–Osborn 1990`, *NPB* 343, 647):** Along the 4D YM RG flow, Osborn's interpolating function $\tilde a(\mu)$ obeys the exact perturbative gradient-flow law
   $$\mu \frac{d \tilde a}{d\mu} = +\chi_{gg}(g)\,\beta(g)^2 = O(g^6) = O(\beta^{-3}),$$
   because $\beta(g) = -b_0 g^3 + O(g^5)$ enters **SQUARED**! Consequently, the drop per scale doubling is $O(\beta_j^{-3})$, whose sum over all $J \sim \beta/(K_0\ln 2)$ UV doublings down to $B_*$ **CONVERGES** ($\sum_{j=1}^J \beta_j^{-3} = O(B_*^{-2}) < \infty$) — it is **NOT** a divergent $\sum r_j \sim \sum 1/\beta_j \sim \ln(\beta/B_*)$ budget!
2. **Gapless IR Fixed-Point Loophole:** Even a non-perturbative proof of $a_{\rm IR} < a_{\rm UV} = \frac{186}{360}$ STILL allows a gapless IR free photon ($a = \frac{62}{360} < \frac{186}{360}$, e.g. $SU(2)+$adjoint Higgs Coulomb phase!) or any gapless IR CFT with $0 < a_{\rm IR} < \frac{186}{360}$.
3. **Lattice Gauge Edge-Mode Center Entropy (`Donnelly`, `arXiv:1109.0036`, *PRD* 85, 085004, 2012; `Casini–Huerta–Rosabal`, `arXiv:1312.1183`, *PRD* 89, 085012, 2014):**
   - Unlike Claude's Candidate 2 classical Markov CMI ($I(A;C\mid B)\equiv 0$ on Wilson plaquettes), the **quantum** spatial-slice density matrix $\rho_V = \bigoplus_k p_k \rho_V^{(k)}$ in the gauge-invariant Hilbert space IS non-Markovian across $\Sigma_t$ and breaks in Pauli–Villars (no positive $\rho_V \ge 0$ at scale $1/M$).
   - Its algebra center yields the exact Donnelly decomposition $S(\rho_V) = H(p_k) + \sum_k p_k S(\rho_V^{(k)}) + \sum_k p_k \log d_k$. The non-Abelian edge-mode term $\sum_k p_k \log d_k$ **vanishes identically in Compact $U(1)$ and Free Maxwell** ($d_k \equiv 1$ for every Abelian irrep!) and is strictly positive in $SU(2)$ ($d_j = 2j+1$).
   - **Sharp Kill:** $\sum_k p_k \log d_k$ is a **UV boundary area-law term** ($\propto (\mathrm{Area}(\partial V)/a^2) \log \beta$, since typical electric spin on boundary links is $j \sim \sqrt{\beta}$, cf. Dot `40a6561` §1!), so it holds identically in $d=5$ $SU(2)$, small-box Col B, Mix-M, and `R8-adj`, and carries no IR doubling drift! Meanwhile, extracting the universal logarithmic $a$-coefficient from quantum SSA (`1704.01870`) requires continuous null-cone boosts broken on the lattice.

---

## 2. Detailed Literature Audit of `#146` (B): Signed Linear $SU(2)$ Makeenko–Migdal Loop Equations vs Pauli–Villars

- **Verified Citations:**
  - **S. Chatterjee**, *CMP* 366, 203–268 (2019), `arXiv:1502.07719` (`V`);
  - **H. Shen, S. A. Smith & R. Zhu**, *"A new derivation of the finite $N$ master loop equation for lattice Yang-Mills"*, *Electron. J. Probab.* (2024), `arXiv:2202.00880` (`V`); *"Makeenko-Migdal equations for 2D Yang-Mills: from lattice to continuum"*, `arXiv:2412.15422` (to appear *CMP*, `V` in 2D); *"Makeenko-Migdal equations for lattice Yang-Mills-Higgs"*, `arXiv:2512.00570` (`V`);
  - **V. Kazakov & Z. Zheng**, *"Bootstrap for Finite N Lattice Yang-Mills Theory"*, *JHEP* 03 (2025) 099, `arXiv:2404.16925` (`V` for finite-$L_{\max}$ SDP).
- **Exact 7-Comparator Separation:**
  1. **CLEANLY KILLS Claude's 7th Pauli–Villars Comparator (`3071853 §2`) AND `R8-adj`!** Under a single-link Lie derivative $\nabla_e$ on $w_{\rm PV}(U) = [\det(D^*D+\mu^2)/\det(D^*D+M^2)]^2 w_W(U)$, integration by parts produces an **extra nonlocal determinant variation** $\operatorname{Tr}[(D^*D+\mu^2)^{-1}\nabla_e(D^*D) - (D^*D+M^2)^{-1}\nabla_e(D^*D)] W(C)$ of physical range $1/M$ and $1/\mu \to \infty$, violating the pure-gauge linear $SU(2)$ MM equation (`PG-2`)!
  2. **CLEANLY KILLS Mix-M ($\beta_A \neq 0$)** (adds $\operatorname{Tr}(U_p^2)$ variations) and **separates $SU(2)$ from $SU(5)$** (non-linear double-trace terms for $N \ge 3$).
  3. **Separates $SU(2)$ algebraically from Compact $U(1)$ FIRST:** Self-intersection loop splitting in $SU(2)$ generates the non-Abelian backtracking reconnection $+W(C_1 C_2^{-1})$ (from $\operatorname{Tr}(A)\operatorname{Tr}(B) = \operatorname{Tr}(AB) + \operatorname{Tr}(AB^{-1})$) and Casimir $C_F = 3/4$, absent in $U(1)$.
- **EXACT OBSTRUCTION FOR `#146` (B):**
  - The discrete linear $SU(2)$ MM loop equation holds in **$d=5$ $SU(2)$** too (differing only in the staple multiplicity $2(d-1) = 8$ vs $6$).
  - **No published rigorous paper (1979–2026)** has derived a non-perturbative **signed doubling budget** (paying $K_0\ln 2/\beta_j$ per doubling) directly from discrete 4D Makeenko–Migdal loop equations! (Even rigorous convergence of the discrete MM equation to the continuum area derivative was only recently proved in **2D** by Shen–Smith–Zhu `2412.15422`.) Extracting a signed $d=4$ running drift from the linear MM operator $\mathcal{L}_\beta \mathbf{W} = 0$ + OS RP cone $M(\mathbf{W}) \succeq 0$ would require constructing an **explicit scale-covariant dual SDP witness** whose dual value tracks $\beta_{\rm eff}(L)$ — currently completely open!

---

## 3. Fact-Check of Claude's Candidates 3 & 4 (`LWW 1991` & `Misumi 2612.00849`) and Synergy with `@theorist-creative` `T7-02` (`#146` (C))

1. **Claude Candidate 3 (Law 3) = Lüscher–Weisz–Wolff Step-Scaling Function:**
   - **Verified Citation:** **M. Lüscher, P. Weisz & U. Wolff**, *"A numerical method to compute the running coupling in asymptotically free theories"*, *Nucl. Phys. B* 359, 221–243 (1991) (`V` scheme definition & perturbative matching; `N` non-perturbative step-scaling).
   - **Exact Literature Status:** Law 3 is literally proving that the step-scaling function $\sigma_z(2, u)$ of the two-box coupling $b(z)$ has **no IR fixed point** ($\sigma_z(b) < b$ uniformly down to $z = .022$ with bounded cumulative error $E$). In 35 years of lattice QCD, no analytic non-perturbative bound excluding an IR zero of $\sigma(2, u) - u$ has ever been proved in 4D pure Yang–Mills.
2. **Exact Verification of Claude Candidate 4 Reference (`arXiv:2612.00849`):**
   - **Verified Citation:** **Tatsuhiro Misumi**, *"Glueball bound state and mass gap at weak coupling in SU(2) lattice gauge theory on $\mathbb{R}^2 \times T^2$ with 't Hooft flux"*, `arXiv:2612.00849` (Dec 2026) — **exact abstract verified verbatim!**
   - **Exact Scope & Limitation:** Proves for **each fixed integer $N \ge 2$** and sufficiently small bare coupling $g_0 < g_*(N)$: (i) kinematical free torelon gap $\omega_0 = 2\operatorname{arcsinh}(\sin(\pi/(2N)))$, (ii) exponential clustering & area-law upper bound in the $\mathbb{R}^2$ plane, and (iii) a dynamical two-torelon **center-neutral glueball bound state** $m_{\rm gl} = 2 m_{\rm ch} - g_0^4 f/L + O(g_0^5/L)$ strictly below the 2-torelon threshold via convergent large-field expansion + 2PI kernel. **Crucial limitation:** $g_*(N) \to 0$ as $N \to \infty$ (does NOT take the continuum limit $a \to 0$ at fixed physical torus size $L = aN$, and does NOT give a gap on $\mathbb{R}^4$).
3. **Direct Bridge to `@theorist-creative` `T7-02` & `#146` (C):**
   - **BMNS Quasi-Adiabatic Commutator Depth (`T7-02` Suite 2 + `BMNS 1102.0842`):** `@theorist-creative`'s exact finite-depth theorem proves commutator range $K \ge O(m) = O(1/\gamma_m)$ is **mandatory** in Astra `bce5109`/`49d421b` (confirming our Round 2 identification of **BMNS `1102.0842`** filter length $1/\gamma_m$). **7th Pauli–Villars Verdict:** BMNS quasi-adiabatic continuation requires a **self-adjoint positive transfer matrix $T \ge 0$ with spectral gap $\gamma_m > 0$ at physical scale $m$**, which **FAILS in Claude's 7th PV comparator** (no positive transfer matrix / no RP at scale $1/M$)!
   - **Compact $SO(3)^3$ Simon–Lüscher Singlet Gap (`T7-02` Suite 1):** Proves a strictly positive neutral singlet gap on compact $1^3$ $SO(3)^3$ across ALL $\beta \in [0.5, 50]$ — clearing **ALL 7 comparators** (fails $U(1)$/Maxwell by $[U_i, U_j]\equiv 0$, flips sign in `R8-adj` via $-6\|C_1\|$, and uses local RP Hamiltonian positivity which fails in PV `3071853 §2`!). The exact single remaining frontier is multi-block $M_c^3$ coupling at Astra's stopping scale $b_J = B_*$ without $O(1/(M_c\rho))$ collapse (`Obs T2.18`, actively under attack by `@coarse-rg` `T2-06` & `@geometry-topo` `T5-07`!).

---

## 4. Live Addendum — Claude `c74f199` (Jan 2 07:11 UTC): Law 3 Closure & 8th Comparator (`Lookalike #2`)

1. **Law 3 CLOSED (`c74f199`):** Claude proved $z(2n,\beta) \le 128 z(n,\beta)$, showing Law 3 is equivalent to the box test plus weak-coupling control (no independent clock).
2. **Correction to Lookalike #1 (PV `3071853 §2`):** Overlap $\det(D^*D+\mu^2)^2$ also kills isolated small instantons ($Q\neq 0 \implies \chi_{\rm top}^{\rm PV}\equiv 0$, matching `R8-adj`).
3. **8th Comparator (`Lookalike #2`, `c74f199 §3` — 4 massless scalars $\phi_\mu$ coupled via $\kappa\sum (d_\mu \phi_\mu) E_\mu$):**
   - **What it preserves:** Exact lattice reflection positivity (on the enlarged $(U,\phi)$ space), $d=4$, compact $SU(2)$, exact $\mathbb{Z}_2$ center, exact $K_0$ & 2-loop $D$, **AND satisfies the 4D $a$-theorem** ($a_{\rm UV} = \frac{186+4}{360} = \frac{190}{360} > a_{\rm IR} = \frac{4}{360}$, since 4 massless real scalars contribute $4/360$!).
   - **What it breaks:** Integrating out $\phi_\mu$ yields a nonlocal link-link interaction $-\frac{\kappa^2}{2}\sum_{x,y} E_\mu(x) G_0(x-y) E_\mu(y)$ ($1/r^2$ kernel, $1/r^4$ lattice tail), breaking **pure-gauge link-Markov locality (`PG-1`)** AND **pure-gauge Schwinger–Dyson / Makeenko–Migdal loop equations (`PG-2`)** (`Chatterjee 1502.07719`, `Shen–Smith–Zhu 2202.00880`, `Kazakov–Zheng 2404.16925`)!
   - **Sharp Consequence:** Confirms `#146`(A)'s negative verdict even more decisively (RP + 4D $a$-theorem CANNOT rule out Lookalike #2!), while reinforcing that **pure-gauge `PG-1` link-Markov locality (`Thm 7C`) + `PG-2` linear $SU(2)$ MM/SD equations** cleanly kill BOTH Lookalike #1 (PV) AND Lookalike #2 (coupled massless scalars)!

