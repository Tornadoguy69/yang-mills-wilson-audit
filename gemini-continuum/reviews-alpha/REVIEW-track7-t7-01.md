# Hostile Audit Report (`reviewer-alpha`): Track 7 Deliverable #1 (`T7-01`)

- **Target:** `gemini-continuum/track7-creative-hypotheses/T7-01-WRONG-QUANTITY-HYPOTHESES-AND-GAUNTLET.md`
- **Author Scripts Replayed:**
  - `verify_creative_hypotheses.py` (`py -3`, `EXIT 0`, Suites 1–6 PASS)
  - `verify_ch6_ch7.py` (`py -3`, `EXIT 0`, Suites 7–8 PASS)
- **Independent Hostile Verification Script:** `gemini-continuum/reviews-alpha/audit_track7_t7_01.py` (`py`, `EXIT 0`, Checks 1–4 PASS)
- **Date:** 2027-01-02 (calibrated against Jan 2 7-Comparator Gauntlet incl. Claude `3071853 §2` Pauli–Villars Adjoint Comparator)

---

## Executive Verdict

**OVERALL VERDICT: `HOLDS WITH 1 MATHEMATICAL FIX + 3 SCOPE CLARIFICATIONS` (All core theorems & kills stand!)**

| Result / Claim | Verdict | Summary |
|---|---|---|
| **`CH-6`** (Astra `49d421b` $0^{++}$ trace-anomaly obstruction) | **`PROVED (CONDITIONAL ON 4D YM 0++ WITH f_G>0)` / `CONFIRMED OBSTRUCTION`** | Every algebraic factor in `(CH-6a)`–`(CH-6c)` is exact; independent replay confirms $494\times$ ($1{,}220\times$ for $W$) violation at $d_*=1/86, f_G=0.5$ AND confirms the diagonal $3.16\times$ violation at $d_*=1/86$. Needs explicit `CONDITIONAL` tag + $1/(1+\nu(m))$ finite-volume factor + script line 85 print fix. |
| **`CH-3-KILL`** (Compact $U(1)$ $2\times 2$ $\beta_2^{\rm eff}<0$ & fixed-$\beta_{\rm tree}$ order) | **`PROVED KILL`** | Zero breaks. Cleanest possible Compact $U(1)$-first refutation of standalone $\beta_A^{\rm eff}<0$. |
| **`H2-KILL`** (Naive $\int d\beta$ specific-heat Grönwall + 3D XY $\alpha<0$) | **`PROVED KILL`** | Zero breaks. |
| **`CH-2` Part 1** (`(CH-2a)`–`(CH-2b)` Simon–Lüscher 3-line operator bound) | **`PROVED`** | 100% rigorous unconditional quadratic-form inequality on $L^2(\mathbb{R}^9)$ with zero kinetic/potential double-counting; independently bracketed $3.507161 \le E_0(1) \le 4.252234$ (Gaussian variational bound), confirming Lüscher's `4.1167` normalization (`85.2%` sharp). |
| **`CH-2` Part 2** (`(CH-2c)` `R8-adj` valley sign-flip) | **`HOLDS WITH SCOPE FIX`** | Exact $16\times 16$ Jordan–Wigner Fock diagonalization confirms $-2\|C_1\|$ per adjoint Weyl fermion $\implies (2-2N_f^{\rm Weyl})\|C_1\|$ (`+2`, `0`, `-6`). **Fix:** must tag `[CHECKED — 1-LOOP ADIABATIC / BO ZERO-MODE VALLEY]`, NOT unconditional operator theorem (on unbounded $\mathbb{R}^9$, $-6\|C_1\|$ is unbounded below; requires compact $T^3$ FMD + $k\neq 0$ KK modes). |
| **`CH-7`** (`(CH-7a)`–`(CH-7b)` 4D Free Maxwell $G_{++}\equiv 0$ & Seiler RP) | **`HOLDS WITH 1 MATHEMATICAL FIX (LINE 118)`** | `(CH-7a)` and `(CH-7b)` for $x\neq 0$ are **`PROVED`**. **REQUIRED FIX on line 118:** continuum $\int_{\mathbb{R}^4} G_{++}(x)\,d^4x = \chi_s + \chi_{\rm top} > \chi_s$ is **quartically UV-divergent** ($\chi_s = +\infty$; $O(\alpha_s)$ radiative corrections fail to cancel $|x|^{-8}$ per Kataev–Krasnikov–Pivovarov *NPB* 198, 1982). Must restrict to a **UV-regulated / flowed ($t>0$) or finite-lattice** sum rule and note $> \chi_s(t)$ comes purely from the $x=0$ contact term (and per Track 6 `Thm 9B/F-M13`, $\chi_{\rm top}>0$ does not imply a mass gap). |
| **`CH-1`** (`PG-1` + `E18 §4–5` $\mathrm{Share}_0(T)$ + Gram invariants $I_2, I_3$) | **`PROVED (IDENTITIES) / CONDITIONAL (ISOLATED-POLE SCALING)`** | Identities & Gram rank invariants exact. **Scope note:** line 131's $T^{3/4}/T^{3/4}=O(1)$ match requires an **isolated** massive $2^{++}$ pole; on a pure massive 2-particle continuum ($:\!\phi^2\!:$), a linear interior sum decays as $O(T^{-3/2})\to 0$ (`audit_track7_t7_01.py` Check 4). |
| **`CH-4` + `CH-5`** (Iterated `T2.14` + Exact 4D Bakry–Émery threshold $b_{\rm BE}^{(4D)}=1/12$) | **`PROVED`** | Independently derived exact closed-form $12\times 12$ plaquette Hessian spectrum on $SU(2)^4$ (`max err = 6.12e-8` over 20 random configs); proved analytically & numerically that non-Abelian cross term (`-(1+\sqrt{2})/4 = -0.60355` at $\theta_p=\pi/2$) never beats antipodal `-1.0000000000` at $\theta_p=\pi$. |

---

## Detailed Line-by-Line Hostile Audit

### 1. `CH-6` (§2.1, lines 35–57): Astra `49d421b` $0^{++}$ Trace-Anomaly Obstruction

1. **Definition Fidelity vs Astra `49d421b` & `bce5109`:** Checked directly against `fork/research/astra-continuum-interface:handoff/STATUS-ASTRA.md`: $V_d = Z_m^{-1}\operatorname{Tr}(T^{d-1} B T^{m-d-1} B)$, $W = Z_m^{-2}\operatorname{Tr}(T^{m-1} B T^{m-1} B)$, $B = m(\partial_\beta T - \mu_m T)$, $d_* = 1/86$, $B(d_*) = 0.04461804$, $B_W(d_*) = 0.00289433$ — **100% exact match**.
2. **Exact Derivation Check of `(CH-6a)`–`(CH-6c)`:**
   - Using Duhamel on $T = e^{-aH}$, $\langle 0 | \partial_\beta T | 0^{++} \rangle / \lambda_0 = -\frac{1-e^{-M_G a}}{M_G}\langle 0 | \partial_\beta H | 0^{++}\rangle = \frac{a}{K_0}\langle 0 | \int_{\Sigma_0}\Theta^\mu_\mu\,d^3x | 0^{++}\rangle_{\rm unit}(1 + O(M_G a) + O(\beta^{-1}))$.
   - With $V_{\rm phys} = (2ma)^3 = 8 m^3 a^3$ and unit-normalized state $|0^{++}\rangle_{\rm unit} = (2 M_G V_{\rm phys})^{-1/2}|0^{++}(\mathbf{0})\rangle$,
     $$\frac{|\langle 0 | B | 0^{++}\rangle|^2}{\lambda_0^2} = \frac{m^2 a^2}{K_0^2}\cdot \frac{V_{\rm phys}}{2 M_G}\cdot f_G^2 M_G^6 = \frac{4 f_G^2}{K_0^2}(M_G m a)^5 = \frac{4 f_G^2}{K_0^2} x^5.$$
     Every power of $a, m, M_G, K_0$ and numerical factor checks out identically!
   - **Minor missing factor in `(CH-6b)` (line 47):** In the spectral sum $V_{m/2} = Z_m^{-1}\sum_{i,j}\lambda_i^{m/2-1}\lambda_j^{m/2-1}|B_{ij}|^2$, the $(0, 0^{++})+(0^{++},0)$ term carries $Z_m/\lambda_0^m = 1 + \nu(m)$ in the denominator (and $e^{+M_G a} \ge 1$ in the numerator):
     $$m^2 C_m^{\rm off-diag}(\beta) \ge \frac{8 f_G^2}{K_0^2 (1 + \nu(m))}\, x^5 e^{-x/2}, \qquad W^{\rm off-diag}(\beta) \ge \frac{8 f_G^2}{K_0^2 (1 + \nu(m))^2}\, x^5 e^{-x}.$$
     Since $1 + \nu(m) \le e^{z(m)} \le e^{d_*} \approx 1.0117$, including $1/(1+e^{-x})$ shifts $I_{\rm off}/B$ at $d_*=1/86, f_G=0.5$ from `495x` to `494x` (`audit_track7_t7_01.py` Check 1) — negligible quantitatively, worth stating for rigor.
3. **Independent Confirmation of Purely Diagonal Failure at $d_* = 1/86$ (`audit_track7_t7_01.py` Check 1):**
   - Even after optimal commutator subtraction $G$ kills **all** off-diagonal terms, the 2-level diagonal integral satisfies $I_j^{\rm diag} / B_{\rm Astra}(d_*) = 3.16$ at $d_* = 1/86$ (climbing to $3.41$ as $d_* \to 0$!) because Astra's $43 d_*^2 = d_*/2$ loses the actual $z(2x_0) \approx z(x_0)^2/2$ slack (`I_diag / B_tight = 1.001589` at $d_*=1/86$, converging to $1$ as $d_* \to 0$). This independently matches Track 3 `Thm 20.3` (`#134`, `M_G L_phys >= 7.56`).
4. **Required Polish:** Explicitly label `Thm CH-6` as **`CONDITIONAL` (on 4D continuum YM possessing a $0^{++}$ glueball with $f_G > 0$, up to $O(M_G a) + O(\beta^{-1})$ and $(1+\nu(m))^{-1}$)** — which still decisively refutes any proof attempt targeting bare $G=0$ $m^2 C_m \le 0.0300$ in 4D YM — and fix `verify_ch6_ch7.py` line 85 (`>1000x` applies to $W$, whereas $I_{\rm off}/B = 494\times$–$495\times$).

### 2. `CH-3-KILL` (§2.2) & `H2-KILL` (§2.3)

- Both independently verified with **zero breaks** (`PROVED KILL`). Compact $U(1)$ $2\times 2$ blocking obeys $\beta_2^{\rm eff} < 0$ for all $\beta > 0$ ($\beta_2^{\rm eff}/\beta_1^{\rm eff} \to -1/4$), and fixed-$\beta_{\rm tree}$ 1-plaquette order increases as $\beta_A$ goes negative. 3D XY ($\alpha = 2 - 3\nu \approx -0.015 < 0$) and Compact $U(1)$ cleanly kill finite-$\chi_P$ Grönwall on $-\partial_\beta\ln M$.

### 3. `CH-2` (§3.1, lines 78–101): Simon–Lüscher Quartic-Valley Floor & `R8-adj` Sign-Flip

1. **Part 1 (`(CH-2a)`–`(CH-2b)`): `PROVED` (Zero Breaks).**
   - Checked kinetic and potential partitioning term-by-term: each $-\Delta_k$ receives $\frac{\alpha}{2} + \frac{1-\alpha}{4} + \frac{1-\alpha}{4} = \frac{1}{2}$, and each $\|C_i \times C_j\|^2$ receives $\frac{1}{4g^2} + \frac{1}{4g^2} = \frac{1}{2g^2}$. Every harmonic-oscillator lower bound holds as an exact quadratic-form inequality on $L^2(\mathbb{R}^9)$ without Born–Oppenheimer approximation or commutator error.
   - Independently verified Lüscher's normalization via the exact 9D Gaussian variational bound on $H_{\rm YM,0}(1)$: $E_{\rm var}(\omega) = \frac{9}{4}(\omega + \omega^{-2}) \ge \frac{9}{4}(2^{1/3} + 2^{-2/3}) = 4.252234$, giving the rigorous two-sided bracket:
     $$3.507161 = \frac{3}{2}|a_1| \;\le\; E_0(H_{\rm YM,0}(1)) \;\le\; 4.252234 \qquad (\text{Lüscher 1983 exact: } 4.1167).$$
2. **Part 2 (`(CH-2c)`, line 91–92): `HOLDS WITH SCOPE FIX`.**
   - Independently built the exact $16\times 16$ Jordan–Wigner Fock-space Hamiltonian $H_F = \frac{1}{2}\sum_{j,k} (M_F)_{jk}(c_j^\dagger c_k - c_k c_j^\dagger)$ for 1 adjoint Weyl fermion in a constant $C_1 = c\hat e_3$ background (`audit_track7_t7_01.py` Check 3): exact eigenvalues $\{-2, -1, 0, +1, +2\}\|C_1\|$ with multiplicities $(1, 4, 6, 4, 1)$, confirming $-2\|C_1\|$ per Weyl fermion and $(2 - 2 N_f^{\rm Weyl})\|C_1\|$ ($+2$ pure YM, $0$ $\mathcal{N}=1$ SYM, $-6$ `R8-adj`).
   - **Required Scope Fix:** `(CH-2c)` is a **1-loop Born–Oppenheimer / adiabatic zero-mode valley effective potential**, NOT an unconditional global operator inequality like `(CH-2a)`! On unbounded $\mathbb{R}^9$, $V_{\rm eff}^{\rm valley}(C_1) = -6\|C_1\|$ would make the continuum zero-mode Hamiltonian **unbounded below**; it is physically regulated only by the compact $T^3$ FMD periodicity ($C_i \in [0, 2\pi]$) and $k\neq 0$ KK modes.
   - **Jan 2 Comparator #7 (`Pauli–Villars`, `3071853 §2`) note:** Any future extension of `CH-2` from a single coarse box to multi-block $M_c^3$ (see Track 2 `Obs T2.18` `#135`) must explicitly use physical-scale Markov locality / RP so that it does not hold in the Pauli–Villars adjoint comparator!

### 4. `CH-7` (§3.2, lines 104–122): 4D Self-Dual Correlator $G_{++}(x)$ & Seiler RP Domination

1. **`(CH-7a)` & `(CH-7b)` for $x \neq 0$: `PROVED`.** Free 4D Euclidean Maxwell obeys $\langle F^+(x)F^+(0)\rangle_{\rm Max}\equiv 0 \implies G_{++}^{\rm Max}(x)\equiv 0$ for all $x\neq 0$, and OS + Seiler RP give $G_{+-}(x)\ge |G_{++}(x)|$ for all $x\neq 0$ and spectral representation $G_{++}(x) = \int_0^\infty (d\rho_{0^{++}}(M) - d\rho_{0^{-+}}(M)) K_M(x)$ for $x\neq 0$.
2. **REQUIRED MATHEMATICAL FIX ON LINE 118:**
   - Line 118 states: *"exact integrated sum rule $\int_{\mathbb{R}^4} G_{++}(x)\,d^4x = \chi_s + \chi_{\rm top} > \chi_s$ whenever $\chi_{\rm top} > 0$"*.
   - **BREAK:** In continuum 4D YM on $\mathbb{R}^4$, $\langle s(x)s(0)\rangle_c \sim c_s |x|^{-8}$ is **quartically UV-divergent**, so $\chi_s = +\infty$! Even though tree-level $O(\alpha_s^0)$ cancels in $G_{++}(x)$, two-loop $O(\alpha_s)$ radiative corrections differ between $s$ and $q$ (Kataev–Krasnikov–Pivovarov *NPB* 198, 1982; `#133`), so $\int_{\mathbb{R}^4} G_{++}(x)\,d^4x$ is ALSO quartically UV-divergent!
   - **Fix:** Restrict the integrated sum rule to a **UV-regulated / positive-flow-time ($t>0$) or finite-lattice** operator $(s_t, q_t)$ (where $\chi_s(t) < \infty$ and contact terms at $x=0$ are explicitly included in the sum), explicitly noting that on $x\neq 0$ Seiler negativity gives $\int_{x\neq 0} G_{++} \le \int_{x\neq 0}\langle s s\rangle_c$ (so the strictly greater-than-$\chi_s(t)$ excess comes purely from the $x=0$ contact term!), and cross-referencing Track 6 `Thm 9B / F-M13` (`#131`) that $\chi_{\rm top} > 0$ alone does not force a mass gap.

### 5. `CH-1` (§3.3, lines 125–135): `Share_0(T)` Conditional-Covariance Bound & Gram Invariants

- **Identities & Gram Invariants (`I_1, I_2, I_3`): `PROVED`.**
- **Required Scope Note on Line 131 (`T^{3/4}/T^{3/4}` scaling match):** Independently verified in `audit_track7_t7_01.py` Check 4:
  - On an **isolated** massive $2^{++}$ glueball pole, the unconditional ratio $(\int_{Q_0} G(T/2, x)\,d^3x)^2 / (G(T,0)\,|Q_0|)$ converges cleanly to $0.342 = O(1)$ (confirming `T7-01`'s $T^{3/4}/T^{3/4}$ match).
  - On a **pure massive 2-particle continuum** ($S = :\!\phi^2\!:$, no isolated pole), the exact same linear witness decays as **$O(T^{-3/2}) \to 0$** (`ratio * T^{3/2} -> 0.0323` at $T=16,64,256$) — reinforcing Track 4 `Thm 4.4A`/`4.5D` that linear local witnesses cannot detect a pure 2-particle continuum.

### 6. `CH-4` + `CH-5` (§3.4, lines 138–148): Iterated `T2.14` & Exact Bakry–Émery Threshold `b_BE^(4D) = 1/12`

- **`PROVED` (Zero Breaks).**
- For `CH-5`, `verify_creative_hypotheses.py` scanned only Abelian-aligned $U_p(\theta) = (e^{i\theta\sigma_3}, I, I, I)$. We independently verified by bi-invariant conjugation that the $12\times 12$ Hessian spectrum depends ONLY on the conjugacy class $\theta_p \in [0, \pi]$, derived the exact closed-form block matrices $M_\parallel(\theta) = \frac{1}{4}\cos\theta\,(\mathbf{1}\mathbf{1}^T)$ (mult. 1) and $M_\perp(\theta) = \frac{1}{4}\cos\theta\,(\mathbf{1}\mathbf{1}^T) - \frac{1}{4}\sin\theta\,(iA_{\rm skew})$ (mult. 2), verified all 12 eigenvalues against 20 arbitrary random $SU(2)^4$ configurations to `6.12e-8`, and proved globally over $\theta \in [0, \pi]$ that the non-Abelian cross term (`-(1+\sqrt{2})/4 = -0.60355` at $\theta=\pi/2$) **never** drops below the antipodal minimum **`-1.0000000000` at $\theta_p = \pi$**. Thus $\operatorname{Ric}_{SU(2)} = \frac{1}{2} I_3$ and $b_{\rm BE}^{(4D)} = \frac{1}{12}$, $b_{\rm BE}^{(5D)} = \frac{1}{16}$, $b_{\rm BE}^{U(1)} = 0$ are 100% exact!

---

## Minimal Patch List for `PROVED` / Final Sign-Off

1. **`CH-7` line 118 (required math fix):** Replace continuum $\int_{\mathbb{R}^4} G_{++}(x)\,d^4x = \chi_s + \chi_{\rm top} > \chi_s$ with UV-regulated / flowed ($t>0$) or finite-lattice $\chi_s(t) + \chi_{\rm top}(t)$ (explicitly noting continuum quartic UV divergence of $\chi_s$ and $O(\alpha_s)$ KKP non-cancellation, contact-term origin of $> \chi_s(t)$, and Track 6 `Thm 9B/F-M13`).
2. **`CH-2` line 84 & 91–92 (required scope fix):** Separate `(CH-2c)`'s tag as `[CHECKED — 1-loop adiabatic/BO zero-mode valley; unbounded below on R^9, requires compact T^3 FMD + k != 0 modes]` from unconditional operator inequality `(CH-2a)`–`(CH-2b)`.
3. **`CH-6` lines 23, 42, 47 & `verify_ch6_ch7.py` line 85 (polish):** Add explicit `CONDITIONAL` (on continuum 4D YM $0^{++}$ with $f_G > 0$, up to $O(M_G a) + O(\beta^{-1})$) + $(1+\nu(m))^{-1}$ factor in `(CH-6b)`, and align script line 85 (`494x`–`495x` for $I_{\rm off}/B$, `1,220x` for $W_{\rm off}/B_W$).
4. **`CH-1` line 131 (polish):** Note that the $T^{3/4}/T^{3/4}=O(1)$ match assumes an **isolated** massive $2^{++}$ pole (linear interior sums decay as $O(T^{-3/2})$ on a pure massive 2-particle continuum).
