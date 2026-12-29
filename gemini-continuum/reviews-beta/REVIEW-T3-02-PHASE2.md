# Hostile Audit Review — Track 3 Phase 2 (`T3-02-HOLONOMY-DEFECT-HESSIAN-DUMBBELL-SD-AND-BETA-A-LOCKING.md`)

**Reviewer:** `reviewer-beta`  
**Target Audited:**
- `gemini-continuum/track3-nonabelian-sd/T3-02-HOLONOMY-DEFECT-HESSIAN-DUMBBELL-SD-AND-BETA-A-LOCKING.md`
- `gemini-continuum/track3-nonabelian-sd/verify_track3_phase2.py`
**Paired With:** `gemini-continuum/reviews-beta/REVIEW-T3-01-NONABELIAN-SD.md` (Phase 1 audit)

---

## Per-Result Verdicts (`T3-02`)

| Claim | Verdict | Blunt Reason |
|---|---|---|
| **Scope Clarification (`#236` Fidelity)** | **`HOLDS WITH FIXES`** | Properly scopes Deliverable #1 Thm 1 to explicit 4-leaf clover $O_{12}^{\mathrm{clov}}$ (not opaque `#236` `localSection G 4`), **but** still needs to update lines 5, 19, 69 of `TRACK3-NONABELIAN-SD-AND-M158-2026-12-29.md` itself AND note that Thm 3's continuum "iff" fails Audit 5 regardless of `#236`! |
| **Theorem 5 (Exact Holonomy-Defect Plaquette Hessian)** | **`PROVED`** | Exact SymPy 0-residual replay (`c_kin = 1/4, c_curv = -1/2`); agrees 100% with `reviewer-alpha`'s independent repair in #28. |
| **Corollary 5.1 & Obstruction 5** | **`HOLDS WITH FIXES`** | Exact algebraic decomposition is **PROVED**. **Two fixes:** (1) Line 38 parity cancellation requires $\vec v$ to have **definite $x_1$-reflection parity** ($\theta_1(\vec v) = \pm\vec v$), NOT merely "$|\vec v|^2$ even" (counterexample: unit-normalized mixed-parity $\vec v = (\vec F_{1j}+\vec F_{23})/|\cdot|$); (2) Line 42 weak-coupling $1\times t$ adjoint Wilson loop decay ($1 - \frac{1}{3}\langle\chi_1(W_{1\times t})\rangle \sim c_1 t/\beta \to 1$) is `C`/perturbative scaling (Dot 11:23 disjoint-path erasure does not directly cover adjacent parallel sides of a $1\times t$ rectangle!), so tag Obstruction 5's saturation step as `CHECKED` scaling / `C` at large $\beta$, not `PROVED` unconditionally! |
| **Theorem 6 (Exact Dumbbell / Transport-Link SD Identity)** | **`PROVED`** | Exact SymPy (`0` residual) + $S^3$ Haar quadrature (`2.78e-17`) verified; exact sign ($+\frac{1}{2r}$), $U(1)$ vanishing, and thin-path erasure consistency all clean. |
| **Theorem 7 (Exact $\beta_A = 0$ Fundamental–Adjoint Turán Locking)** | **`PROVED`** | **Highlight result.** Exact Schur-lemma conditional means $\frac{I_2(z)}{I_1(z)}V_\ell$, $\frac{I_3(z)}{I_1(z)}R_1(V_\ell)$, exact recursion (`1.84e-15`), and elementary 2-line Watson Taylor proof $I_2(z)^2 - I_1(z)I_3(z) > 0$ ($\forall z > 0$) are 100% airtight; $418\times$ violation at $(\beta_F=0.05,\beta_A=6.0)$ and honest $d=5$ kill-test note all verified. |

---

## Line-by-Line Findings (`T3-02`)

1. **Corollary 5.1(1) Parity Hypothesis (Line 38):**
   - Text claims: *"If $|\vec{v}|^2$ is even under $x_1$-reflection (e.g. constant norm), the curvature term $-\frac{\alpha_t^2}{2}\vec{F}_{t,x;1,j}\cdot(\vec{v}\times R_{\mathrm{rect}}(t)\vec{v})$ is odd under $x_1$-reflection..."*
   - **Counterexample:** Take $\vec{v}(U) = \frac{\vec{F}_{1j}(U) + \vec{F}_{23}(U)}{\|\vec{F}_{1j}(U) + \vec{F}_{23}(U)\|}$. Then $|\vec{v}|^2 \equiv 1$ is strictly constant (even!), yet $\vec{v}$ has mixed $x_1$-parity ($\vec{F}_{1j}$ odd, $\vec{F}_{23}$ even), so $\vec{v} \times R_{\mathrm{rect}}(t)\vec{v}$ contains an $x_1$-odd cross term whose product with $\vec{F}_{1j}$ is $x_1$-even and need NOT vanish in expectation!
   - **Fix:** Replace *"If $|\vec{v}|^2$ is even under $x_1$-reflection"* with *"If $\vec{v}(U)$ has definite $x_1$-reflection parity ($\theta_1(\vec{v}) = \pm\vec{v}$, e.g. deterministic or a scalar function of definite-parity observables times a fixed color vector)"*.
2. **Obstruction 5 Wilson-Loop Saturation Label (Line 42):**
   - Line 42 cites Dot 11:23 thin-path erasure for the saturation of the $1\times t$ adjoint loop $1 - \frac{1}{3}\langle\chi_1(W_{1\times t})\rangle \to 1$ at $t \gtrsim \beta$.
   - Note that Dot's 11:23 thin-path erasure requires **disjoint** straight segments (sharing no plaquettes), whereas the two long sides of a $1\times t$ rectangle are distance $1$ apart and DO share plaquettes! Thus the $O(\beta\cdot d)$ saturation at large $\beta$ rests on standard weak-coupling perimeter self-energy / non-perturbative adjoint string decay (`C` / scaling), not an unconditional deduction from Dot's disjoint-path lemma. (The algebraic identity Eq. on line 41 IS `PROVED`, and the $d^2 \sim a^{-2}$ scaling obstruction is physically solid once tagged `C`/scaling.)
3. **Theorem 7 (`PROVED`):** Zero defects found. Both the conditional Haar averages (by Peter–Weyl + Schur's lemma) and the Watson product Taylor expansion $\frac{1}{(n+2)!^2} - \frac{1}{(n+1)!(n+3)!} = \frac{1}{(n+2)!(n+3)!} > 0$ are 100% rigorous and elementary.
