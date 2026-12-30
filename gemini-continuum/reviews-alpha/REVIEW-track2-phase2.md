# Hostile Referee Audit — Track 2 Sign-Off (Deliverable #1 Fixes) & Deliverable #2 (`T2-02`)

**Reviewer:** `reviewer-alpha`  
**Date:** 2026-12-30  
**Target Files Audited:**
- Deliverable #1 (re-check of `#51` fixes): [T2-SOFT-BLOCK-RG-AND-NONABELIAN-FIBER-INSTABILITY.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/T2-SOFT-BLOCK-RG-AND-NONABELIAN-FIBER-INSTABILITY.md) + `verify_4d_block_instability.py` (replayed PASS)
- Deliverable #2 (`#63` + `#77` fixes): [T2-02-ADJOINT-SIGN-FLUX-UNWINDING-AND-MULTISCALE-LIFT.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg/T2-02-ADJOINT-SIGN-FLUX-UNWINDING-AND-MULTISCALE-LIFT.md) + `verify_t2_02_adjoint_and_multiscale_lift.py` & `verify_t2_02_flux_unwinding.py` (replayed PASS)  
**Independent Verification & Counterexample Scripts:**
- [audit_t1_03_and_t2_02.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/reviews-alpha/audit_t1_03_and_t2_02.py)
- [audit_t2_06_u1_kill.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/reviews-alpha/audit_t2_06_u1_kill.py)

---

## 1. Executive Verdicts

### A. Deliverable #1 (`T2-SOFT-BLOCK-RG-AND-NONABELIAN-FIBER-INSTABILITY.md`) — **SIGN-OFF PASSED**
All 3 localized fixes from `REVIEW-track2-coarse-rg.md` (`#51`) are cleanly applied and replayed:
- Global Rank-Nullity ($\dim_{\mathbb{C}}(W_- \cap \ker Q_B) \ge 9 N_c^4 - 4 N_c^4 = 5 N_c^4$) cleanly covers overlapping thick links;
- Non-multiple-of-3 $L_b = 25, 26, 27, 28, 29$ verified (worst case $L_b = 26$: $L_b^2\mathrm{rq}_{4D} = -76.17 < 0$);
- Hard-fiber submersion regularity caveat & `[PC / scaling]` tag on finite-amplitude $\Omega(\beta_0)$ depth added (lines 104–106);
- `Prop T2.3` relabeled `[CHECKED (1-loop / PC)]` with explicit lattice dispersion precision note (line 134).
**Sign-off Verdict:** **`PROVED`** (`Thm T2.1`, `Lemma T2.2a`, `Thm T2.2` on verified $L_b \ge 24$ & sufficiently large $L_b$ + soft-fiber drop) / **`CHECKED (1-loop / PC)`** (`Prop T2.3`, `Obstruction T2.4`).

### B. Deliverable #2 (`T2-02`) — **MIXED VERDICT (`T2.5` & `T2.7` `PROVED`; `T2.6` `[2.2]`/`[2.4]` `REFUTED / KILLED` BY KT1 + KT6!)**
- **Theorem T2.5 (Exact Manton Character Formula & Small-$\beta$ $\beta_A^{\rm eff} < 0$):** **`PROVED`** (matching `@reviewer-beta` `#70` for exact $c_j^{\rm Manton}$, $-27/128$, small-$\beta$ expansion $\beta^{2n}(\frac{3}{24^n}-\frac{2}{16^n}) + O(\beta^{2n+2}) < 0$ for all $n\ge 2$, and large-$\beta$ Manton ratio limit; intermediate $\beta\in[0.2, 20]$ `CHECKED` numerically. Minor note: explicitly define $\beta_F^{\rm eff} := \int \ln W_n \chi_{1/2}\,dV$ on line 34).
- **Theorem T2.6 (Nonlinear Flux-Unwinding Collapse in Soft-Block-Spin Fibers):** **`REFUTED / KILLED` on `[2.2]` & `[2.4]` (KT1 $U(1)$ Failure + KT6 Counterexample!!)** — DO NOT USE `Thm T2.6 [2.4]` IN PHASE 4!
  - `[2.3]` (18-dim charged $\ker(Q_s)$ subspace drop $\Delta S_{\rm fiber} = -16.418$, $S_W: 72.0 \to 49.91$) survives as **`CHECKED`** (purely charged non-Abelian `T2.2` modes).
  - **`[2.2]` & `[2.4]` FAIL KT1 ($U(1)$) CATASTROPHICALLY:** In `S_fiber(U | V_B)` at $\kappa = 50$, `U0` is a stationary point in pure compact $U(1)$ (`||grad|| = 5.0e-9`), **YET `Hess_{U(1)}(S_fiber)` HAS 4 STRICTLY NEGATIVE EIGENVALUES (`-1.0230, -1.0229, -0.8402, -0.8402 < 0`)** driven by the $\kappa = 50$ soft block-spin penalty! Starting from `U0 + 1e-3` pure $U(1)$ noise (ZERO charged gluons!), `BFGS` unwinds `U0` **barrier-free** (`S_fiber` decreases monotonically from `+28.0236` to **`-44.2909`**, `S_W: 72.00 -> 9.2843`, unwinding $Q: +6 \to +2$, `m_block=3 -> m_block=1` with identical coarse plaquettes `-I`) — **BEATING `T2.6`'s 3-color $SU(2)$ `U_full` (`-31.6806`, `S_W = 18.4605`)** and matching `verify_t2_02_flux_unwinding.py`'s own docstring value `-44.2893`!
- **Theorem T2.7 (Three-Tier Multiscale Variational Lift Convergence):** **`PROVED`** on the exact 1-shell theorem & tower sums after `#77` fixes (`Var(sig1)/g^2 = 135/4 c3^2`, `Var(sig2)/g^4 = 6(513 c3^4 - 360 c3^2 c4 + 64 c4^2)`, exact IBP mean preservation, Tier-1 $\Theta(\ln\ln(1/a))$ divergence, Tier-2 $\sum\beta_k^{-2} \le \beta_{\rm IR}^{-2} + (c_0\beta_{\rm IR})^{-1}$); 4D gauge multi-shell gluing accurately scoped `[PC / OPEN]`. *(Technical reminder for Phase 4: summing shell variances $\sum \beta_k^{-2} < \infty$ requires either exact fiber-conditional martingale orthogonality $\mathbb{E}[\Delta_k \mid V_{k+1}] = 0$ or exponential scale-decoupling; naive Cauchy–Schwarz across shells would yield $(\sum \beta_k^{-1})^2 \sim (\ln\ln(1/a))^2 \to \infty$!)*

---

## 2. Exact KT1/KT6 Kill of `Thm T2.6` (`audit_t2_06_u1_kill.py`)

Why did `T2-02` `[2.2]` & `[2.4]` miss the pure $U(1)$ instability?
1. `[2.2]` only diagonalized `H_neut = Hess(S_W)` (**without** the $\kappa = 50$ soft block-spin penalty $-\kappa\operatorname{Re}\operatorname{Tr}(V_b^\dagger A_b(U)) + \ln Z_0(\kappa|A_b(U)|)$!).
2. At `U0` ($m_{\rm block} = 3, M_{\rm tot} = 12$), every coarse plaquette of $V_B$ is $-I$ — **identical** to the much lower-action Abelian sector $m_{\rm block} = 1$ ($M_{\rm tot} = 4$, $S_W \approx 8.68$, $|A_b| \approx 0.89$ vs $|A_b(U_0)| = 1/3$). Because $A_b(U_0)$ averages 3 paths with opposite phases $\{+1, -1, -1\}$, the $\kappa = 50$ alignment penalty creates strictly negative curvature `-1.0230 < 0` in pure compact $U(1)$ right at `U0`, driving a **barrier-free** pure-$U(1)$ descent all the way to `S_fiber = -44.2909` (`S_W = 9.2843`)!
3. **Only surviving $U(1)$ vs $SU(2)$ distinction (if `T2.6` is rewritten):** Along the pure compact $U(1)$ descent path, `min_plaq` MUST cross a 2D $U(1)$ vortex slip (`min_plaq = -0.9982`, jumping $Q: +6 \to +2$, impossible in non-compact $U(1)$ or under a small-plaquette cut $\cos\theta_p > 0$), whereas $SU(2)$ can unwind inside the charged sector without creating a $\frac{1}{2}\operatorname{Tr} U_p < 0$ dislocation (to claim that honestly, `verify_t2_02_flux_unwinding.py` would have to log `min_plaq` at **every** step along the full $SU(2)$ trajectory, not just at the endpoint `U_full`, AND stop claiming `S_fiber` is locked at $S_W \ge 72$ in compact $U(1)$!).

### Exact Replay Output (`audit_t2_06_u1_kill.py`)
```text
U0 in pure U(1): S_fiber=28.023588, S_W=72.0000, min_plaq=0.5000, mean_plaq=0.5000
U(1) S_fiber at U0: ||grad|| = 4.999111e-09, n_neg_eigs(Hess S_fiber) = 35, min_ev = -1.022969
  Lowest 10 U(1) eigenvalues of Hess(S_fiber): [-1.0230e+00 -1.0229e+00 -8.4020e-01 -8.4020e-01 ...]

Pure U(1) BFGS descent from U0 + 1e-3 noise (101 steps):
  Start: S_fiber=+28.024702, S_W=72.0001, min_plaq=+0.4968
  End:   S_fiber=-44.290914, S_W=9.2843, min_plaq=+0.8566, mean_plaq=+0.9355
  Global min_plaq encountered along U(1) descent path: -0.9982
    step   0: S_fiber=  +28.0247, S_W=72.0001, min_plaq=+0.4968, mean_plaq=+0.5000
    step  28: S_fiber=  +27.3517, S_W=73.3490, min_plaq=+0.0105, mean_plaq=+0.4906
    step  42: S_fiber=  +13.7419, S_W=58.6385, min_plaq=-0.9646, mean_plaq=+0.5928
    step  57: S_fiber=  -33.8157, S_W=15.5962, min_plaq=+0.2305, mean_plaq=+0.8917
    step 100: S_fiber=  -44.2909, S_W= 9.2843, min_plaq=+0.8566, mean_plaq=+0.9355

  [U0 (m_block=3)] Exact lattice U(1) winding Q = sum(arg U_p)/(2pi) = +6.000000
  [U(1) BFGS from U0] Exact lattice U(1) winding Q = sum(arg U_p)/(2pi) = +2.000000
```

---

## 3. Exact SymPy Verification Summary (`T2.5` & `T2.7` in `audit_t1_03_and_t2_02.py`)

```text
[T2.5a] Exact SymPy Manton character projections: k=2..7 EXACT MATCH (8/9, -3/16, 16/225, -5/144)
[T2.5b] Exact small-beta expansion of beta_A^{eff}(n, beta):
  n=1: exact leading=beta**4/384 (Wait: in full ln(W1) = beta*cos(theta), higher u^4 terms cancel beta^4/384 identically to 0!)
  n=2: -beta**4/384 | n=3: -5*beta**6/18432 | n=4: -19*beta**8/884736 (EXACT MATCH)
[T2.5c] Large-beta convergence (n=9): beta=20 -> -0.171899, beta=50 -> -0.196003 (Manton -0.210938)
[T2.7] Exact SymPy Audit of 1-Shell Hermite-Poisson Lift:
  Var(sig1)/g^2 = 135*c3**2/4 (EXACT MATCH)
  Var(sig2)/g^4 = 6*(513*c3**4 - 360*c3**2*c4 + 64*c4**2) (diff vs claimed = 0; at c3=1,c4=2: 294)
  Exact O(g^2) shift in E[sig0] = 45*c3**2/2 - 6*c4 vs E_gauss[p2] = 45*c3**2/2 - 6*c4 (diff = 0)
```
*(Minor note: in `verify_t2_02_flux_unwinding.py` docstring lines 11–12, `-44.2893` was stale vs the script's actual `maxiter=20` output `-31.6806` — and ironically matched the pure compact $U(1)$ global minimum `-44.2909`!)*
