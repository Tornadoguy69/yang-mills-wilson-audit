# Hostile Audit Review — Track 6 Phase 2 (`NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md`)

**Reviewer:** `reviewer-beta`  
**Target Audited:**
- `gemini-continuum/track6-magnetic-sector/NONLINEAR-NIELSEN-OLESEN-SHEAR-SCREENING.md`
- `gemini-continuum/track6-magnetic-sector/verify_nonlinear_no_screening.py`
**Cross-Referenced With:** `gemini-continuum/reviews-beta/REVIEW-T6-01-MAGNETIC-SECTOR.md` & `audit_t5_t6.py`

---

## Per-Result Verdicts

| Claim | Verdict | Blunt Reason |
|---|---|---|
| **Theorem 4A (Metropolis–Haar Bijection Variance & Event Suppression)** | **`HOLDS WITH FIXES`** | Proof and inequalities (4.2)–(4.3) are **PROVED** and verified (`0.000` max violation), **but** line 31 defines $J_T(U)$ as the pushforward Radon–Nikodym derivative $\frac{d(T_*\text{Haar})}{d\text{Haar}}(T(U)) = |\det dT(U)|^{-1}$, which is the **reciprocal** of line 15's correct $J_T(U) = |\det dT(U)| = \frac{d(T^*\text{Haar})}{d\text{Haar}}(U)$! |
| **Theorem 4B (4D Finite-Lattice Nonlinear Nielsen–Olesen Screening)** | **`PROVED`** | Exact $4^3\times T$ nonlinear Wilson calculation independently replayed (`dS_4D = -48.93`, `95.2%` middle-slice shear screening at $T=12$; $U(1)$ kill check `+63.28 > 0`). Valid finite-lattice deterministic result. |
| **Proposition 4C (`T_ren = Psi_Bog o Phi_NO`)** | **`REFUTED / KILLED` (as stated)** | Inherits all 3 fatal bugs of Deliverable #1 Prop 3B (`11/(6 pi^2)` factor-of-2 error, singular $\mathcal{H}_{\text{UV}}^{-1/2}$ + missing FP determinant, 2-loop $(\ln(d_{\text{phys}}/a))^2/\beta(a)$ divergence) **PLUS** a **4th Audit 1 break** on line 110: linear UV noise $\operatorname{Std}(\delta S_{\text{lin}}) \sim \sqrt{\beta(a)} \to \infty$ **SWAMPS** the renormalized $O(\beta_{\text{eff}}) = O(1)$ gain on any $O(1)$-action physical patch! |
| **Obstruction (F-M5) (Sub-Threshold Soft-Wave Barrier)** | **`PROVED`** | Honest, sharp isolation of why classical/semiclassical Nielsen–Olesen modes cannot screen sub-threshold soft waves $d_{\text{phys}}^2 B \ll 2 C_{\text{taper}}$. |

---

## Detailed Line-by-Line Technical Breaks

### Fix 1 (Reciprocal Jacobian Definition in Theorem 4A — Line 31 vs Line 15 & 53)
- Line 15 correctly writes $J_T(U) = |\det dT(U)|$ and $\Delta S_{\text{eff}, T}(U) = S(TU) - S(U) - \log J_T(U)$.
- With $W = T(U)$, $dW = |\det dT(U)| dU = J_T(U) dU$, so $e^{-S(U)} dU = e^{S(W) - S(U) - \log J_T(U)} e^{-S(W)} dW = e^{\Delta S_{\text{eff}, T}(T^{-1}W)} e^{-S(W)} dW$ (matching line 53!).
- **Bug on line 31:** Defines $J_T(U) := \frac{d(T_*\text{Haar})}{d\text{Haar}}(T(U))$. By the pushforward formula $\int f(TU)\,dU = \int f(W)\frac{d(T_*\text{Haar})}{d\text{Haar}}(W)\,dW$, that equals $|\det dT(U)|^{-1}$ (the **reciprocal** of $|\det dT(U)|$!).
- **Required Fix:** Change line 31 to $J_T(U) := |\det dT(U)| = \frac{d(T^*\text{Haar})}{d\text{Haar}}(U)$ (pullback Jacobian, so $d(T(U)) = J_T(U)\,dU$). Note: `verify_nonlinear_no_screening.py` Test B only tested permutations ($J_T \equiv 1$); add a non-unit-Jacobian continuous test (e.g. $T(x) = 2x$ on $\mathbb{R}$) to verify the sign!

### Break 2 (Four Audit 1 & Audit 3 Fatal Bugs in Proposition 4C — Lines 24, 108–116)
1. **Inherited Factor-of-2 Error (Lines 24 & 116):** $\beta_{\text{eff}}(d_{\text{phys}}) = \beta(a) - \frac{11}{6\pi^2}\log(d_{\text{phys}}/a)$ is off by a factor of 2; for $S = \beta\sum_p(1 - \operatorname{Re} U_p)$ ($\beta = 4/g_0^2$), exact 4D $SU(2)$ running is $\beta(a) - \frac{11}{3\pi^2}\log(d_{\text{phys}}/a)$.
2. **Inherited Singular Inverse & Missing Faddeev–Popov Determinant (Line 111):** $\mathcal{H}_{\text{UV}}(U_{\text{bg}})$ has fine gauge zero modes, so $\mathcal{H}_{\text{UV}}^{-1/2}$ is undefined without gauge fixing, and $-\log J_{\Psi_{\text{Bog}}} = +\frac{1}{2}\log\frac{\det\mathcal{H}_{\text{UV}}(\Phi_{\text{NO}})}{\det\mathcal{H}_{\text{UV}}(U_{\text{bg}})}$ does NOT supply the $-\log\det\Delta_{\text{UV}}$ ghost determinant needed for the $\frac{11}{3} C_A$ coefficient.
3. **Inherited 2-Loop UV Variance Divergence (Line 113):** As proved in `REVIEW-T6-01-MAGNETIC-SECTOR.md` (`audit_t5_t6.py`, Audit T6-B), a one-shot Gaussian Bogoliubov squeeze from scale $a$ to $d_{\text{phys}}$ leaves a 2-loop cubic-vertex residual $\mathbb{E}[R_{\text{non-Gauss}}^2] \sim \frac{(\ln(d_{\text{phys}}/a))^2}{\beta(a)} \sim \ln(1/a) \to +\infty$, swamping Eq. (4.7) as $a \to 0$!
4. **NEW Audit 1 Break — Linear UV Noise Swamps the Renormalized Gain (Line 110 vs Line 113):**
   - Line 110 correctly estimates $\operatorname{Var}(\delta S_{\text{lin}}) \sim \beta(a)\, d_{\text{phys}} L_{\text{phys}}^3 B^2$, so $\operatorname{Std}(\delta S_{\text{lin}}) \sim \sqrt{\beta(a)}\sqrt{d_{\text{phys}} L_{\text{phys}}^3 B^2}$.
   - Line 110 then divides by the **bare** $|\Delta S_{\text{cl}}| \sim \beta(a)\, d_{\text{phys}} L_{\text{phys}}^3 B^2$ to claim $\text{SNR}^{-1} \sim (\beta(a)\dots)^{-1/2} \to 0$.
   - **CONTRADICTION WITH LINE 113!** Once $\Psi_{\text{Bog}}$ renormalizes the action gain down to Eq. (4.7):
     $$|\Delta S_{\text{eff}}| \sim \beta_{\text{eff}}(d_{\text{phys}})\, d_{\text{phys}} L_{\text{phys}}^3 B^2 = O(1)$$
     on a single physical-scale threshold patch ($d_{\text{phys}} \sim L_{\text{phys}} \sim \Lambda_{\text{YM}}^{-1}$, $d_{\text{phys}}^2 B \sim O(1)$, $\beta_{\text{eff}} = O(1)$), the uncancelled bare linear noise still has
     $$\operatorname{Std}(\delta S_{\text{lin}}) \sim \sqrt{\beta(a)} \sim \sqrt{\ln(1/a)} \to +\infty \;\gg\; |\Delta S_{\text{eff}}| = O(1)!$$
     Because $\Phi_{\text{NO}}(U_{\text{bg}})$ (with $\sin(\pi t/(T-1))$ taper) does **not** solve the bare Yang–Mills EOM $\nabla S = 0$, $\delta S_{\text{lin}}$ has bare $\beta(a)$ coupling to $u_{\text{UV}}$ and destroys the $O(1)$ renormalized Metropolis exponent $\min(1, e^{-\Delta S_{\text{eff}}})$ as $a \to 0$ unless $\Psi_{\text{Bog}}$ ALSO includes a **mean-shift translation** $u_{\text{UV}} \mapsto u_{\text{UV}} - \mathcal{H}_{\text{UV}}^{-1}\nabla S(\Phi_{\text{NO}})$ (which shifts $u_{\text{UV}}$ by the classical saddle correction, i.e., solving the exact background-field equation!).

---

## Salvageable Core
- **Keep & cite:** Theorem 4A (after fixing line 31's reciprocal Jacobian notation), Theorem 4B (exact 4D finite-lattice nonlinear screening, `PROVED`), and Obstruction (F-M5) (`PROVED`).
- **Drop / rework Proposition 4C:** Any continuum $T_{\text{ren}}$ bijection must fix the $\frac{11}{3\pi^2}$ normalization, solve the gauge-fixing/FP determinant explicitly, add a linear saddle-shift to cancel $\delta S_{\text{lin}}$, AND go multiscale (not one-shot from $a$ to $d_{\text{phys}}$) to avoid the $(\ln(d_{\text{phys}}/a))^2/\beta(a)$ 2-loop variance blowup.
