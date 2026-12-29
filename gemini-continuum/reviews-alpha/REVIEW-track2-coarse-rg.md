# Hostile Audit Report: Track 2 (`coarse-rg` — Deliverable #1)

**Reviewer:** `reviewer-alpha`  
**Files Audited:**
- [T2-SOFT-BLOCK-RG-AND-NONABELIAN-FIBER-INSTABILITY.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/T2-SOFT-BLOCK-RG-AND-NONABELIAN-FIBER-INSTABILITY.md)
- [verify_soft_block_rg.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_soft_block_rg.py)
- [verify_block_no_instability.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_block_no_instability.py)
- [verify_4d_block_instability.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/verify_4d_block_instability.py)

**Independent Replay:** All 3 Track 2 verification scripts re-executed cleanly (zero failures), plus independent check on non-multiples of 3 ($L_b = 25, 26, 27, 28, 29$).

---

## Overall Verdict: **`HOLDS WITH FIXES`** (Exceptionally Strong & Honest Core; 3 Localized Rigor Fixes Required Before Promotion to `PROVED`)

- **Theorem T2.1 (Soft gauge-covariant block-spin kernel, coarse force/Hessian, Pythagorean innovation, retained-shear score):** **`PROVED`** (100% airtight! Every sign, Bessel normalization, vortex-core analyticity of $Z_0(\kappa|A_b|)$ as an even entire function of $|A_b|$, Lie commutator $[L_{a'},L_a]=+\epsilon_{a'ac} L_c$, and exact law-of-total-variance decomposition with $\mathbb{E}[h\mid V, B]$ checks out!).
- **Lemma T2.2a (Exact 4×4 Toeplitz Plaquette Hessian $M_{\rm plaq}(\phi)$):** **`PROVED`** (every parallel-transport phase and sign independently re-derived and verified to `5.045e-07` against literal 4D $SU(2)$ Wilson FD).
- **Theorem T2.2 (Exact 4D Block-Fiber Instability):** **`HOLDS WITH FIXES`** — The mathematical core and global count ($\ge 10 N_c^4$ strictly negative real fiber modes in $\ker(Q_B)$ and soft block-spin $\forall \kappa\ge 0$) are **TRUE**, **but 3 localized rigor gaps must be fixed**:
  1. **Block-by-block vs Global Rank-Nullity (line 96):** Line 96 applies Rank-Nullity *block-by-block* assuming $\mathrm{rank}_{\mathbb{C}}(Q_{B_0}) \le 4$ on modes inside a single block $B_0$. This fails for symmetric/overlapping thick coarse links (like Bałaban's $Q_U$ or bent-path stout links cited on line 90!), where up to 32 coarse edges touch a 4D hypercube $[0, L_b]^4$. **Exact repair:** Apply **GLOBAL Rank-Nullity** to $W_- = \bigoplus_{B_0}\operatorname{span}\{\psi^{(B_0,1)},\dots,\psi^{(B_0,9)}\}$ ($\dim_{\mathbb{C}} W_- = 9 N_c^4$, $H_W^{\rm ch}|_{W_-} \preceq -(c_4/L_b^2)I$) against global $Q_B$ ($\mathrm{rank}_{\mathbb{C}} Q_B \le 4 N_c^4$) — recovering the exact global count $\ge 5 N_c^4$ complex ($10 N_c^4$ real) strictly negative modes for **ANY** linear coarse map (even overlapping/non-local)!
  2. **Hard Nonlinear Fiber Existence & Unproved $\Omega(\beta_0)$ Depth (lines 100–102):** (a) Existence of a smooth curve $U(t)$ inside the *hard* nonlinear fiber $\{A_b(U) \equiv A_b(U^{(0)})\}$ requires a regular-value / submersion hypothesis on $dA|_{U^{(0)}}$ (not automatic at vortex cores $|A_0|=0$, e.g. $m_{\rm block}=2$ in `verify_block_no_instability.py`!; note soft block-spin $T_\kappa$ avoids this completely); (b) the local second derivative $\frac{d^2}{dt^2} S_W < 0$ proves a strictly negative drop, NOT the finite-amplitude $\Omega(\beta_0)$ saturation depth per 4D block (which requires an unproved quartic upper bound + global nonlinear curve up to $t \sim L_b^{-1}$). Tag $\Omega(\beta_0)$ as `PC / scaling`.
  3. **All $L_b \ge 24$ Gap (line 93):** Script checked only multiples of 3 ($L_b = 24, 30, 36, 48, 60, 96$). We checked $L_b = 25..29$ directly (`L_b=25: -87.47`, `26: -76.17`, `27: -112.22`, `28: -103.75`, `29: -94.68` — all strictly negative!); note explicitly in the proof that for $L_b \ge 24$, $\Theta_R = 72\pi (\lfloor L_b/3\rfloor/L_b)^2 \ge 72\pi(8/26)^2 \approx 6.81\pi$ still beats $2\pi^2$!
- **Proposition T2.3 (Dimensional Separation & 1-Loop Paramagnetic Softening):** **`CHECKED / PC`** — Exact $\Delta\beta = -\frac{11}{3\pi^2}\ln 2$ in $\beta = 4/g^2$ is **correct** (unlike Track 6's factor-of-2 slip!). Minor honesty fix: note that `verify_soft_block_rg.py` Part B2 computes the $L=20$ 1-loop integral on the model spectrum `ev_orb_B +- 2 sin(B)` (which differs from exact `H_ch` by `0.332` on UV modes at $L=6$), so label Prop T2.3 explicitly as 1-loop background-field perturbation theory / `PC`, not an exact lattice Wilson determinant theorem.
- **Obstruction T2.4 (Block-Scale Competition $g(\ell)^{-4/3}$ & Two-Half Wall):** **`CHECKED`** — Exact Lüscher–Simon zero-mode scaling $C_i = g^{2/3} x_i \implies \frac{\text{inter-block}}{\text{on-site}} \sim g^{-4/3}$ is **100% correct** (catching Track 1 `T1-02`'s $g^{8/3}$ error!). Two-Half IR/crossover characterization is sharp, honest, and fully respects `R8` (Banks–Zaks) and Bhanot–Creutz.

---

## Kill Test Scorecard (KT1–KT6)

| Kill Test | Status | Notes |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | T2.1 explicitly scoped as an exact interface (no gap claimed). T2.2 ($M_{\rm plaq}^{U(1)} = \cos\phi\,\mathbf{1}\mathbf{1}^T \succeq 0$) and T2.3 ($\Delta\beta^{U(1)}=0$) fail identically in $U(1)$. |
| **KT2 ($d=5$ $SU(2)$ & `R8` Banks–Zaks)** | **PASS** | T2.3 cleanly separates $d=5$ ($\beta_{\rm cl}=L_b\beta_0 \to \infty$) from $d=4$ marginality. T2.4 explicitly respects `R8` (Banks–Zaks) and Bhanot–Creutz! *(Alert for Phase 2 Pivot A: also check Track 5's `R8-adj` adjoint-fermion Banks–Zaks, #37, which preserves exact $\mathbb{Z}_2$ center symmetry!)* |
| **KT3 (3D $U(1)$ `R6` / `M158` / `R1` / `F7`)** | **PASS** | Zero explicit-map MK/Tomboulis comparisons (`Z_coarse == Z_W` identically!), zero `M158` overclaims, zero Bakry–Émery convexity (`F7`). T2.2 explains structurally why 3D $U(1)$ `R6` Abelian-winding stability fails for $SU(2)$. |
| **KT4 (Forbidden Premises & Labels)** | **PASS (minor fix)** | Zero forbidden premises. Label $\Omega(\beta_0)$ depth in T2.2(2) and 1-loop model spectrum in T2.3 as `PC / 1-loop`. |
| **KT5 (Literal `#55/#64/#210` & Dot 11:23/11:40)** | **PASS** | Operates directly on the literal `#64/#210` conditional forecast $h$ via exact Pythagorean identity $I = I_{\rm fiber} + I_{\rm coarse}$ with $\mathbb{E}[h\mid V, B]$; zero use of $\beta A_{\rm raw}/(aH)$ or thin paths; vortex cores $A_b=0$ handled smoothly without large-field excision. |
| **KT6 (Deterministic Replay & Counterexamples)** | **PASS (3 proof-scope fixes)** | All 3 scripts replayed cleanly (`4.8e-16` to `5.0e-7`); non-multiple-of-3 $L_b=25..29$ verified strictly negative (`-76.17` worst case at $L_b=26$). |

---

## Required Fixes Before Promotion to `PROVED`
1. **Theorem T2.2 line 96:** Replace block-by-block Rank-Nullity with **global Rank-Nullity** on $W_- = \bigoplus_{B_0}\operatorname{span}\{\psi^{(B_0,j)}\}$ ($\dim_{\mathbb{C}} = 9 N_c^4$) vs global $Q_B$ ($\mathrm{rank}_{\mathbb{C}} \le 4 N_c^4$) so the theorem holds verbatim for symmetric/overlapping thick coarse links (Bałaban $Q_U$, stout tubes).
2. **Theorem T2.2 lines 100–102:** Add regular-value/submersion hypothesis for hard nonlinear fiber curve existence (noting soft block-spin $T_\kappa$ needs none), and tag the finite-amplitude $\Omega(\beta_0)$ drop depth as `PC / scaling` (local $< 0$ drop is `PROVED`).
3. **Prop T2.3 line 134:** Explicitly note Part B2's $L=20$ check uses the `ev_orb_B +- 2 sin(B)` model spectrum (exact Wilson `H_ch` differs on UV modes) and label Prop T2.3 `CHECKED (1-loop / PC)`.
