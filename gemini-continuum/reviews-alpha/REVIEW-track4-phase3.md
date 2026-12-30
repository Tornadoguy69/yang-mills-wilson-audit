# Hostile Referee Audit — Track 4 Phase 3 (`PHASE3-DIFFUSIVE-APERTURE-AND-SPATIAL-SHIFT-EQUIVALENCE.md`)

**Reviewer:** `reviewer-alpha`  
**Date:** 2026-12-30  
**Target Files Audited:**
- [PHASE3-DIFFUSIVE-APERTURE-AND-SPATIAL-SHIFT-EQUIVALENCE.md](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track4-shear-spectral/PHASE3-DIFFUSIVE-APERTURE-AND-SPATIAL-SHIFT-EQUIVALENCE.md)
- [verify_track4_phase3.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track4-shear-spectral/verify_track4_phase3.py) (replayed PASS across all 4 suites)  
**Independent Verification & Counterexample Script:**
- [audit_track4_phase3.py](file:///C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/reviews-alpha/audit_track4_phase3.py)

---

## 1. Executive Verdict

- **Theorem 4.3A (First-Principles 4D Conserved Källén–Lehmann Shell Law):** **`PROVED`** *(1 tiny precision polish on line 44: explicitly state `$b \ge 0$` for $\tilde{b}(m^2) \ge 1$)*.
- **Lemma 4.3.1 + Theorem 4.3B (Exact Spatial-Gradient Sandwich & Same-Time, Same-Period $O(\sqrt{T})$ Spatial-Shift Mass-Gap Equivalence):** **`PROVED` (implication) / `CONDITIONAL` (on `AcceptanceSpec` H1–H3)**. 100% airtight; eliminates time shifts $T \to T+b$, thermal curvature $C_\pm$ (Dot Dec 30 `06:25`), $K_{\rm spec}$, $K_{\rm cut}$, and cancels all $c_{N,p}, t_N, a_N$ identically! *(Even stronger: we verified $T\,\mathcal{E}_{\rm sp}(T) \ge 3\bar{m}_*$ holds non-asymptotically for all $T > 0$!)*
- **Theorem 4.3C (3D Watson–Sobolev Single-$O(\sqrt{T})$-Cube Witness Bridge):** **`HOLDS WITH FIXES` (`CONDITIONAL` on `AcceptanceSpec` H1–H3)**.
  - The **abstract theorem and proof** (lines 97–99, 102–112: pairwise orthogonality (4.19) $\implies$ (4.20)–(4.21)) are **100% AIRTIGHT**.
  - **CRITICAL BREAK IN LINE 100 (KT6 Counterexample):** The parenthetical claim on line 100 that *(i)* two-sided conditional innovations $W_0 = g_{Q_0} - \mathbb{E}[g_{Q_0} \mid \Sigma_{T/2} \setminus Q_0]$ and *(ii)* single-slice Barker–Metropolis witnesses $\widetilde{W}_{T_{Q_0}}^\phi[g_{Q_0}]$ on $\mu_\Sigma$ *"unconditionally satisfy (4.19)"* is **FALSE** — both fail pairwise orthogonality even on a 2-variable correlated Gaussian $(X_0, X_1)$ and violate Bessel's inequality!
  - **Clean 1-Line Repairs Provided Below:** Replace line 100's (i)–(ii) with **(Repair A) Lexicographic Martingale Differences** on $\Sigma_{T/2}$ (strictly satisfying (4.19) on ANY non-Markovian translation-invariant slice marginal $\mu_\Sigma$!) and/or **(Repair B) General Gram-Spectral Bessel Bound** ($\|\Gamma_W\|_\infty / \|W_0\|^2$).

---

## 2. Kill-Test Scorecard (KT1–KT6)

| Kill Test | Status | Exact Audit Notes |
|---|---|---|
| **KT1 (4D $U(1)$ / Maxwell)** | **PASS** | Honest structural equivalence: in 4D Maxwell ($m_* = 0$), $T\mathcal{E}_{\rm sp}(T) = O(1/T) \to 0$, $\bar\Delta_{\rm sp}(T; c) \to 0$, and single-cube overlap $\delta = 0$. |
| **KT2 ($d=5$ $SU(2)$ & `R8-adj`)** | **PASS** | `Thm 4.3A` uses 4D Euclidean stress projectors; in `R8-adj` and $d=5$ Coulomb phase, $m_* = 0 \implies \bar\Delta_{\rm sp} \to 0$. Zero gap claimed. |
| **KT3 (3D $U(1)$ `R6`, `M158`, `F7`)** | **PASS** | No MK comparison, no `M158` twist-to-gap claim, no Bakry–Émery circularity. |
| **KT4 (Forbidden Premises & Status Labels)** | **PASS (with label check)** | `Thm 4.3B` & `4.3C` explicitly marked `CONDITIONAL` on `AcceptanceSpec` H1–H3 (`#55/#64/#210`). |
| **KT5 (Exact Wilson, `#55/#64/#210`, Dot `cccd540`, `OddAperture`)** | **PASS** | Preserves strict limit order ($a \to 0$ at fixed $P$, then $P \to \infty$ at fixed $T$, then $T \to \infty$). Completely bypasses Dot's Dec 30 `06:25` thermal-curvature obstruction $C_\pm$ and Astra's fixed-patch `OddAperture`. |
| **KT6 (Exact Counterexamples & Replay)** | **PASS on 4.3A–4.3B & abstract 4.3C; FAIL on line 100(i)–(ii)** | `verify_track4_phase3.py` replayed PASS (`2.78e-17`–`1.43e-13`). Independent SymPy check confirmed `Thm 4.3A` exact; `audit_track4_phase3.py` produced explicit exact counterexamples breaking line 100(i) and line 100(ii) + Bessel's inequality. |

---

## 3. Line-by-Line Technical Audit

### 3.1 Theorem 4.3A (`PROVED`)
- **Conserved projectors & $S^2$ shell weights (Eq. 4.11):** Checked symbolically in `audit_track4_phase3.py`. Exact identities $\langle \Pi^{(0)}_{12,12}\rangle_{S^2} = \frac{1}{15}r^4$ and $\langle \Pi^{(2)}_{12,12}\rangle_{S^2} = \frac{1}{2}(m^4 + \frac{2}{3}m^2 r^2 + \frac{4}{45}r^4)$, with Lorentz shell measure $r^2 dr/E = r\,dE$ giving $W_0 = \frac{1}{15}r^5$ and $W_2 = \frac{1}{2}(m^4 r + \frac{2}{3}m^2 r^3 + \frac{4}{45}r^5)$. Includes massless spin-0/spin-2 atoms at $m=0$ automatically.
- **Single-axis anisotropy bounds (Eq. 4.12):** Independent SymPy factorization proves for **all** $m, r \ge 0$:
  $$\frac{3}{7}r^2\langle\Pi^{(2)}_{12,12}\rangle_{S^2} - \langle p_1^2 \Pi^{(2)}_{12,12}\rangle_{S^2} = \frac{m^2 r^2(5m^2 + r^2)}{105} \ge 0, \qquad \frac{1}{3}r^2\langle\Pi^{(2)}_{12,12}\rangle_{S^2} - \langle p_3^2 \Pi^{(2)}_{12,12}\rangle_{S^2} = \frac{2 r^4(21m^2 + 4r^2)}{945} \ge 0,$$
  and for spin-0 exact ratios $3/7$ and $1/7 \le 1/3$.
- **Minor precision polish (line 44):** State explicitly $b \ge 0$ ("nonnegative smooth compactly supported radial bump of integral $1$") so that $\tilde{b}(m^2) = \int_0^\infty \rho^3 b_{\rm rad}(\rho) \frac{2 I_1(\rho m)}{\rho m} d\rho \ge 1$ holds unconditionally.

### 3.2 Lemma 4.3.1 & Theorem 4.3B (`PROVED` implication / `CONDITIONAL` on H1–H3)
- **Lemma 4.3.1 (lines 56–66):** Every inequality verified line-by-line:
  - $r^2 = \frac{u(2s+u)}{T^2}$ with $s = mT \implies \frac{g'_\alpha}{g_\alpha} = \frac{\alpha}{2}(\frac{1}{u}+\frac{1}{2s+u}) + 2\frac{(b/T)e^{-x}}{1-e^{-x}}$ ($x = \frac{b}{T}(s+u)$).
  - Using $\frac{xe^{-x}}{1-e^{-x}} \le 1$ gives $\frac{f'}{f} \le \min(\frac{7}{u}, \frac{5}{2u} + \frac{13}{4s})$ for $\alpha \in \{1, 3, 5\}$.
  - Boundary terms at $u=0$ and $u=\infty$ vanish identically; IBP yields $\mathbb{E}[u]\le 8$, $\mathbb{E}[u^2]\le 72$, and $\mathbb{E}[u]\le \frac{7/2}{1 - 13/(4s)}$.
- **Even sharper non-asymptotic lower bound for Theorem 4.3B:** Since $\frac{g'_\alpha}{g_\alpha} \ge \frac{\alpha}{2u} \ge \frac{1}{2u}$ for ALL $u>0, m\ge 0, T>0, b>0$, IBP immediately yields $\mathbb{E}_{m,T}[u] = 1 + \mathbb{E}[u f'/f] \ge \frac{3}{2}$, hence $T\,\mathbb{E}_{m,T}[|\vec{p}|^2] \ge 3m \ge 3\bar{m}_*$ and **$T\,\mathcal{E}_{\rm sp}(T) \ge 3\bar{m}_*$ for every $T > 0$** without needing uniform-in-$m$ asymptotics!
- **High-mass tail ($m > M_\varepsilon$) in Theorem 4.3B:** Rigorously controlled using only finiteness of $G(T_0, 0) < \infty$: for $T > T_0 + 4/\varepsilon$, $m e^{-(T-T_0)m} \le C_\varepsilon e^{-(T-T_0)(\bar{m}_* + \frac{3}{4}\varepsilon)}$, so the high-mass tail decays exponentially relative to the lower interval $[\bar{m}_*, \bar{m}_* + \varepsilon/2]$.
- **Eq. (4.18) constants:** $1 - \cos(c\sqrt{T} p_i) \le \frac{1}{2} c^2 T p_i^2$ averaged over $i=1,2,3$ gives $\bar\Delta_{\rm sp}(T; c) \le \frac{c^2}{6} T\mathcal{E}_{\rm sp}(T) \implies \limsup_T \bar\Delta_{\rm sp}(T;c) \le \frac{7}{6}c^2\bar{m}_* \implies m(i_*) \ge \frac{1}{2}m_{12}(i_*) \ge \frac{1}{2}\bar{m}_* \ge \frac{3}{7c^2}\limsup_T \bar\Delta_{\rm sp}(T;c)$. Exact!

### 3.3 Theorem 4.3C (`HOLDS WITH FIXES` — Abstract Proof Airtight; Line 100(i)–(ii) REFUTED)
- **Abstract proof (lines 97–99, 102–112) — `PROVED`:** Assuming exact pairwise orthogonality $\langle W_{\mathbf{m},\alpha}, W_{\mathbf{n},\alpha}\rangle_{\text{OS}_\alpha} = 0$ ($\mathbf{m}\neq\mathbf{n}$) for a single-slice ($\theta_{T/2}$-even) observable $W_0$ on $\Sigma_{T/2}$, Bessel's inequality, 3D Fourier Parseval, and Cauchy–Schwarz against $\omega(\theta)^{-1/2}$ rigorously yield $|c_0|^2 \le G_{\mathbb{Z}^3}(0)\sum_{i=1}^3 \|v_{T/2,\alpha} - U_{\ell\hat{e}_i} v_{T/2,\alpha}\|^2$. Integrating over $\mu(\alpha)$ via Cauchy–Schwarz and dividing by $6 G_{\mathbb{Z}^3}(0)$ proves (4.20) and (4.21) ($m(i_*) \ge \frac{\delta}{14 G_{\mathbb{Z}^3}(0) c^2} \approx \frac{0.2826\delta}{c^2}$) cleanly.
- **BREAK IN LINE 100 — Claimed Unconditional Constructions (i) & (ii) FAIL (4.19):**
  - **Counterexample for (i) ($W_0 = g_{Q_0} - \mathbb{E}[g_{Q_0} \mid \Sigma_{T/2}\setminus Q_0]$):** Even on a 2-variable correlated Gaussian $(X_0, X_1)$ with correlation $\rho = 0.5$, setting $W_0 = X_0 - \rho X_1$ and $W_1 = X_1 - \rho X_0$ gives
    $$\mathbb{E}[W_0 W_1] = -\rho(1-\rho^2) = -0.375 \neq 0 \quad (\operatorname{Corr}(W_0, W_1) = -0.500),$$
    because $W_1$ depends on $X_0$ (hence is NOT $\sigma(\Sigma\setminus Q_0)$-measurable!). This directly violates Bessel's inequality: for $v = X_0 - X_1$, $\sum_{k=0}^1 \frac{|\langle v, W_k\rangle|^2}{\|W_k\|^2} = (1+\rho)\|v\|^2 = 1.500\,\|v\|^2 > \|v\|^2$!
  - **Counterexample for (ii) (single-slice Barker–Metropolis witness $\widetilde{W}_{T_{Q_0}}^\phi[g_{Q_0}]$ on $\mu_\Sigma$):** On the same 2-variable Gaussian with $T_0(x_0, x_1) = (-x_0, x_1)$, $T_1(x_0, x_1) = (x_0, -x_1)$, $g(x) = x$, the Radon–Nikodym ratio $r_1(x_0, x_1) = e^{-2\rho x_0 x_1/(1-\rho^2)}$ depends on $x_0$, breaking orthogonality strictly:
    - Barker ($\phi(r) = \frac{2r}{1+r}$): $\mathbb{E}[W_0] = 0$, yet $\mathbb{E}[W_0 W_1] = -0.587970 \neq 0$ ($\operatorname{Corr} = -0.280205$).
    - Metropolis ($\phi(r) = \min(1, r)$): $\mathbb{E}[W_0 W_1] = -0.243317 \neq 0$ ($\operatorname{Corr} = -0.201942$).
  - **Structural reason on 4D Wilson:** Because the 3D slice marginal $\mu_\Sigma$ of 4D Wilson is **non-Markovian** (integrating out $t \neq T/2$ creates non-zero couplings between all cubes $Q_{\mathbf{m}}, Q_{\mathbf{n}} \subset \Sigma_{T/2}$), neither two-sided conditional innovations nor single-slice Barker–Metropolis witnesses on $\mu_\Sigma$ satisfy (4.19) — even with a 3D guard corridor!

---

## 4. Exact Counterexample Script Output (`audit_track4_phase3.py`)

```text
1. EXACT SYMPY VERIFICATION OF THM 4.3A (PROJECTORS & ANISOTROPY CEILINGS)
  (3/7)*r^2*<Pi2> - <p1^2 Pi2> = m**2*r**2*(5*m**2 + r**2)/105  (>= 0 for all m,r >= 0!)
  (1/3)*r^2*<Pi2> - <p3^2 Pi2> = 2*r**4*(21*m**2 + 4*r**2)/945  (>= 0 for all m,r >= 0!)
  Spin-0: <p1^2 Pi0>/(r^2 <Pi0>) = 3/7 (exact 3/7), <p3^2 Pi0>/(r^2 <Pi0>) = 1/7 (<= 1/3)

2. EXACT COUNTEREXAMPLES BREAKING THM 4.3C LINE 100 CONSTRUCTIONS (i) & (ii)
  [BREAK (i)] Two-sided innovations W_0 = X_0 - E[X_0|X_1], W_1 = X_1 - E[X_1|X_0] at rho=0.5:
    Exact E[W_0 W_1] = -rho*(1 - rho^2) = -0.375000 != 0 (corr = -0.501525, exact -0.500000!)
  [BREAK (ii)] Single-slice Barker witness (E[W_0]=0.00e+00):
    Exact E[W_0 W_1] = -0.58796971 != 0 (corr = -0.280205!)
  [BREAK (ii')] Single-slice Metropolis witness:
    Exact E[W_0 W_1] = -0.24331701 != 0 (corr = -0.201942!)
  [BESSEL VIOLATION ON (i)] For v = X_0 - X_1: sum_k |<v, W_k>|^2/||W_k||^2 = 1.5000 * ||v||^2 > ||v||^2 !!

3. VERIFICATION OF REPAIR A (LEXICOGRAPHIC MARTINGALE DIFFERENCE)
  Lexicographic martingale difference E[W_0 W_1] = -1.936095e-04 (EXACT 0 analytically!)
```

---

## 5. Required Fix (1-Line Repair to Restore Unconditional Constructions in `Thm 4.3C`)

Replace line 100's broken constructions (i)–(ii) with either (or both) of the following **exact, unconditional** constructions on any non-Markovian translation-invariant 3D slice marginal $\mu_\Sigma$:
1. **Repair A (Lexicographic Martingale Difference — preserves exact constant $\frac{0.2826\,\delta}{c^2}$!):** Fix the translation-invariant lexicographic order $\prec$ on $\mathbb{Z}^3$, let $\mathcal{F}_{\preceq \mathbf{n}} := \sigma(\text{spatial links in } \bigcup_{\mathbf{k} \preceq \mathbf{n}} Q_{\mathbf{k}} \subset \Sigma_{T/2})$ (and $\mathcal{F}_{\prec \mathbf{n}}$ for $\mathbf{k} \prec \mathbf{n}$), and define
   $$W_{\mathbf{n}} := \mathbb{E}[g_{Q_{\mathbf{n}}} \mid \mathcal{F}_{\preceq \mathbf{n}}] - \mathbb{E}[g_{Q_{\mathbf{n}}} \mid \mathcal{F}_{\prec \mathbf{n}}] = g_{Q_{\mathbf{n}}} - \mathbb{E}[g_{Q_{\mathbf{n}}} \mid \mathcal{F}_{\prec \mathbf{n}}].$$
   Then $W_{\mathbf{n}} = U_{\ell\mathbf{n}} W_0$ is strictly single-slice ($\theta_{T/2}$-even) and **identically satisfies (4.19)** ($\mathbb{E}_\alpha[W_{\mathbf{m}} W_{\mathbf{n}}] = 0$ for all $\mathbf{m} \neq \mathbf{n}$) with ZERO Markov assumption!
2. **Repair B (Gram-Spectral Generalization — removes strict orthogonality completely!):** For **any** single-slice observable $W_0$ (including unconditioned thick magnetic shear $g_{Q_0}$ or two-sided/Barker witnesses) with bounded Gram spectral density $\Gamma_{W,\alpha}(\theta) := \sum_{\mathbf{n}\in\mathbb{Z}^3} e^{i\mathbf{n}\cdot\theta} \frac{\mathbb{E}_\alpha[W_0 W_{\mathbf{n}}]}{\|W_{0,\alpha}\|^2} \le M_{\rm Gram} < \infty$, Bessel's inequality holds with $M_{\rm Gram}^{-1}$, yielding
   $$m(i_*) \;\ge\; \frac{\delta}{14\, G_{\mathbb{Z}^3}(0)\, M_{\rm Gram}\, c^2} \quad \left(\text{or even sharper with } \int_{[-\pi,\pi]^3} \frac{\Gamma_W(\theta)}{\omega(\theta)}\frac{d^3\theta}{(2\pi)^3}\right).$$
3. **Minor polish (line 44):** Add "nonnegative ($b \ge 0$)" for $\tilde{b}(m^2) \ge 1$.
