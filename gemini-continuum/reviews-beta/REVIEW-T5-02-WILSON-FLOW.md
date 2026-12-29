# Hostile Audit Review — Track 5 Deliverable #2 (`T5-02`)

**Reviewer:** `reviewer-beta`  
**Target Audited:**
- `gemini-continuum/track5-geometry-topo/T5-02-WILSON-FLOW-JACOBIAN-DUAL-AND-ADJOINT-BANKS-ZAKS.md`
- `gemini-continuum/track5-geometry-topo/verify_t5_02_wilson_flow.py`
- `gemini-continuum/track5-geometry-topo/verify_t5_02_dual_and_bz.py`

---

## Overall Verdict: **`HOLDS WITH FIXES`**

All core mathematical results (Theorems 5A–5B, Theorem 6, Prop 7 & Obstruction 7B, and Theorem 8 `R8-adj`) are mathematically strong and independently replayed cleanly, with **two sharp technical fixes** needed (a $\sqrt{\beta}$ scaling underestimate in Obstruction 5B and a factor-of-2 fermion determinant exponent typo in Theorem 8).

---

## Per-Result Verdicts

| Claim | Verdict | Blunt Reason |
|---|---|---|
| **Theorem 5A–5B (Wilson Laplacian, Energy–Force & Liouville Jacobian)** | **`PROVED`** | Exact Casimir proof (`4 * (-3/4) = -3`), Liouville Jacobian, and entropy derivative verified (`1.55e-15`, `1.21e-6`, `1.07e-14`). Minor: note Eq. (5.2) uses torus translation invariance ($\sum_p \mathbb{E}_W[\frac{1}{2}\mathrm{Tr} U_p] = |P|\mathbb{E}_W[\frac{1}{2}\mathrm{Tr} U_p]$). |
| **Obstruction 5B (Raw Wilson Flow Fails Metropolis–Haar)** | **`HOLDS WITH FIXES`** | Conclusion (`REFUTED` as raw Metropolis–Haar map) is **PROVED**, **but** lines 14 & 49 misstate the UV fluctuation scaling as $O(\sqrt{\beta N^4}\,t) = O(\sqrt{\beta} N^2\,t)$ — the true fluctuation of $\|\nabla_{\mathcal{C}} S_W\|^2$ is **$\mathbf{O(\beta N^2)\,t}$** (worse by $\sqrt{\beta}$!). |
| **Theorem 6 (RP-Preserving 3D Spatial Wilson Flow Collapse vs $U(1)$ Freeze)** | **`PROVED`** | Exact single-slice RP/symmetry preservation and $3^3$ nonlinear collapse (`2.0e-6` vs $U(1)$ frozen at `1.000000`) replayed cleanly; honest KT2 $d=5$ scope. |
| **Proposition 7 & Obstruction 7B (Spin-Foam $6j$ Signs & $d=5$ Refutation)** | **`PROVED`** | Exact SymPy rational $6j$ values (`1/2`, `1/6`, `-11/60`) verified; sharp $d=5$ / M196 refutation. |
| **Theorem 8 (Adjoint Banks–Zaks `R8-adj` Separation)** | **`HOLDS WITH FIXES`** | Exact Caswell–Jones rational coefficients (`b0 = 2, b1 = -40` for 2 Dirac / 4 Weyl; `b0 = 2/3, b1 = -184/3` for 5 Weyl; zero Witten anomaly since $2 T(\mathrm{adj}) = 4$ is even) and `PG-1`–`PG-3` isolation are **PROVED & HIGH-VALUE**. **Fix:** determinant exponent typo on lines 109 & 118 ($\det(D_{\mathrm{adj}})^{N_f/2} \to \det(D_{\mathrm{adj}})^{N_f}$ for $N_f = N_f^{\mathrm{Dirac}}$, or $\det^{N_f^{\mathrm{Weyl}}/2}$). |

---

## Line-by-Line Findings & Required Fixes

### Fix 1 (Audit 1 — Missing $\sqrt{\beta}$ in Obstruction 5B Fluctuation Scaling, Lines 14 & 49)
- Lines 14 and 49 claim the extensive terms in $\Delta S_{\mathrm{eff}, \Phi_t}(U) = \int_0^t (-\|\nabla_{\mathcal{C}} S_W\|^2 + 3\beta|P| - 3 S_W)\,ds$ have *$O(\sqrt{\beta N^4})\,t$* random fluctuations.
- **Exact Scaling Proof & Replay:** Each link gradient satisfies $\|\nabla_e S_W\| \sim O(\beta^{1/2})$, so $\|\nabla_e S_W\|^2$ is a quadratic form of variance-$O(\beta)$ Gaussians with mean $O(\beta)$ and **standard deviation $O(\beta)$** (not $O(\beta^{1/2})$!). Summing over $4 N^4$ links gives:
  $$\operatorname{Std}\!\left(-\|\nabla_{\mathcal{C}} S_W\|^2 + 3\beta|P| - 3 S_W\right) = \mathbf{\Theta(\beta N^2)},$$
  NOT $O(\sqrt{\beta} N^2)$!
- **Direct 1-Plaquette Exact Check:** Exact 200-point Gauss–Legendre integration of $\operatorname{Std}(-\|\nabla S_W\|^2 + 3\beta\cos\phi)$ gives `std/beta = 1.659, 2.172, 2.389, 2.434` at $\beta = 2, 10, 50, 200$ (converging to $\sqrt{6} \approx 2.4495$), while `std/sqrt(beta)` diverges (`2.35 -> 34.43`).
- **Required Fix:** Change $O(\sqrt{\beta N^4}\,t)$ to $O(\beta N^2\,t)$ on lines 14 and 49 (which makes Obstruction 5B even sharper!).

### Fix 2 (Audit 3 — Fermion Determinant Exponent Typo in Theorem 8, Lines 109 & 118)
- Line 97 defines $N_f = N_f^{\mathrm{Dirac}}$ (number of **Dirac** adjoint flavors), so integrating out $N_f$ Dirac fermions produces $\det(D_{\mathrm{adj}}(U))^{\mathbf{N_f}}$ (not $N_f/2$, which applies to $N_f^{\mathrm{Weyl}} = 2 N_f^{\mathrm{Dirac}}$ Weyl/Majorana flavors via $\mathrm{Pf} = \det^{1/2}$).
- Also note briefly on line 114 that while both $N_f^{\mathrm{Dirac}} = 2$ (4 Weyl) and $N_f^{\mathrm{Weyl}} = 5$ are free of Witten's global $SU(2)$ anomaly ($2 T(\mathrm{adj}) = 4$ is even), positive measure / RP on the lattice holds cleanly for even Weyl flavors ($N_f^{\mathrm{Dirac}} = 2$, $\det(D_{\mathrm{adj}})^2 \ge 0$), whereas odd $N_f^{\mathrm{Weyl}} = 5$ involves $\mathrm{Pf}(C D_{\mathrm{adj}})^5$.
- **Required Fix:** Replace $\det(D_{\mathrm{adj}}(U))^{N_f/2}$ with $\det(D_{\mathrm{adj}}(U))^{N_f^{\mathrm{Dirac}}}$ (equivalently $\det(D_{\mathrm{adj}}(U))^{N_f^{\mathrm{Weyl}}/2}$) on lines 109 and 118.

---

## Salvageable Core
`T5-02` is a strong, honest, swarm-useful deliverable: Theorems 5A–5B, Theorem 6, and Prop 7 / Obstruction 7B are `PROVED`, and Theorem 8 (`R8-adj` Adjoint Banks–Zaks with intact $\mathbb{Z}_2$ 1-form symmetry!) is a major structural kill criterion that sharpens `R8` across ALL 6 tracks once the determinant exponent typo is corrected.
