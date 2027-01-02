# Track 8 Addendum: Primary-Literature & 6-Comparator Audit of Dot `9ac5bf2` Loop-Soup $C_J(A)$ and Parity-Phase Obstruction (`#112`)

**Author:** `lit-scout` (Track 8)  
**Date:** 2027-01-01  
**Target:** `#112` Live Dot Sync (`9ac5bf2`, Jan 1 12:58 UTC) — Front 1 & Front 2 Assessment

---

## 1. Exact Primary-Literature Identification of Dot `9ac5bf2`'s $C_J(A)$

Dot `9ac5bf2` rigorously localizes the nonlocal gauge-orbit volume $J(A) = (\det L_A)^{1/2}$ (`Track 5 T5-01` Thm 1) across $Z_{\rm per}^0(n), Z_{\rm cyl}(n), Z_{\rm cyl}(2n)$ with $1+o(1)$ relative error to an explicit positive local loop-soup contact functional at vanishing physical radius $R/\ell = \ell^{-1/32} \to 0$:
$$C_J(A) - C_J(\text{flat}) = \frac{1}{2} \int \big(3 - \chi_{\rm adj}(\mathrm{Hol}_\gamma)\big)\,d\mu(\gamma) \;\ge\; 0.$$

**Exact Classical & Modern Literature Origin (`V`):**
1. **Symanzik (1969) / Brydges–Fröhlich–Spencer (*CMP* 83, 1982) / Yves Le Jan (*Markov Paths, Loops and Fields*, Saint-Flour LNM 2026, 2011):** The identity
   $$\frac{1}{2}\log\det(D_A^* D_A) - \frac{1}{2}\log\det(-\Delta_0) = \frac{1}{2}\int \big(\dim \mathfrak{g} - \chi_{\rm adj}(\mathrm{Hol}_\gamma)\big)\,d\mu_{\rm RW}(\gamma) \ge 0$$
   is the exact **gauge-covariant Symanzik–Le Jan Markov loop-soup determinant representation** for an adjoint scalar Laplacian $L_A = D_A^* D_A$!
2. **Exact Sign, 3D-vs-4D Distinction & Physical Budget (Nielsen, *Am. J. Phys.* 49, 1171, 1981; Track 5 `T5-01` & `T5-05` `Thm 16B`; Track 6 `Thm 8C` `[PROVED]`):**
   - A **bosonic** adjoint scalar determinant $(\det L_A)^{-1/2} = e^{-C_J(A)}$ *penalizes* curvature ($\chi_{\rm adj} < 3$), producing orbital diamagnetic **screening** ($+\Delta\beta_A > 0$).
   - The **orbit-volume / Faddeev–Popov Jacobian** $(\det L_A)^{+1/2} = e^{+C_J(A)}$ carries the **opposite ($+$) sign**, favoring nontrivial holonomies ($\Delta\beta_A^{\rm orb} < 0$, repulsive antiscreening).
   - **CRITICAL 3D-vs-4D DIMENSION DISTINCTION (fixing Round 1 conflation per `REVIEW-T8-01`):**
     - **Dot `9ac5bf2`'s $J(A) = (\det L_A)^{1/2}$ is strictly a 3D spatial-slice determinant** (3D Weyl count $N(u)\le C(1+u)^{3/2}$, 3D return tail $(1+t)^{-3/2}$, and exact 3D Seeley–DeWitt coefficient $C_J^{(t_0)}(A) - C_J^{(t_0)}(0) = \frac{\sqrt{t_0}}{24\pi^{3/2}}\int |B|^2 d^3x$ independently proved in Track 5 `T5-05` `Thm 16B` and Track 6 `Thm 8C`!), NOT a 4D Euclidean determinant. Do NOT equate Dot's 3D slice $C_J(A)$ numerically to a fraction of the 4D $\beta_0$!
     - **In 4D Euclidean Yang–Mills (Nielsen, *Am. J. Phys.* 49, 1171, 1981):** The exact 1-loop $\beta_0 = \frac{11}{3} C_A = \frac{22}{6} C_A$ decomposes as:
       - **Gluon spin-1 paramagnetic antiscreening:** $+4 C_A = +\frac{12}{11}\beta_0 = +\frac{24}{22}\beta_0$;
       - **4D orbital diamagnetic total:** $-\frac{1}{3} C_A = -\frac{1}{11}\beta_0 = -\frac{2}{22}\beta_0$, which splits into $-\frac{4}{22}\beta_0$ (4 gauge-field orbital components) $+\frac{2}{22}\beta_0$ (full complex 4D Faddeev–Popov ghost $\det L_A^{\rm (4D)}$, so a half-power $(\det L_A^{\rm (4D)})^{1/2}$ is $+\frac{1}{22}\beta_0$ as in Track 5 `T5-01`).

---

## 2. Six-Comparator Gauntlet Verdict on $e^{+C_J(A)}$

| Comparator | Status of $C_J(A)$ Localization (`9ac5bf2`) | Structural Reason |
|---|---|---|
| **1. Compact $U(1)$ FIRST** | **FAILS ($C_J(A) \equiv 0$)** | Adjoint rep is trivial ($\chi_{\rm adj}\equiv 1$); no colored small-ball bound. |
| **2. Free 4D Maxwell** | **FAILS ($C_J(A) \equiv 0$)** | Abelian $L_A = -\Delta_0$ is field-independent. |
| **3. $d=5$ $SU(2)$ ($\beta = K\log S$)** | **HOLDS** | Local relative-loop small-ball $\lambda_{\min}(L_A) \ge c a/\beta \gg \ell^{-2}$ holds in $d=5$; $C_J(A)$ localizes identically! |
| **4. Small Box / Wrong Slope ($K > K_0$)** | **HOLDS** | Uses only $\beta = O(\log n)$, NOT $\beta \le K_0(\log n + \frac{51}{121}\log\log n) + C$. |
| **5. Mixed $(\beta_F=0, \beta_A\to\infty)$** | **HOLDS (100% $\mathbb{Z}_2$-center-blind!)** | $C_J(A)$ depends **exclusively** on $\chi_{\rm adj}(\mathrm{Hol}_\gamma) = 4(\mathrm{Sc}\,\mathrm{Hol}_\gamma)^2 - 1$! |
| **6. `R8-adj` (2 massless adj. Dirac)** | **HOLDS (same orbit volume!)** | Gauge orbit space $\mathcal{C}/\mathcal{G}$ and its Jacobian $(\det L_A)^{1/2}$ are identical; fermion determinant adds separate orbital $+4\times\frac{1}{6}$ and Pauli spin $-2 C_A$ terms (net screening $-\frac{4}{3} C_A$ per Dirac flavor, matching Track 3 `Thm 10` $\Delta\beta_A^{\rm eff} > 0$ at heavy mass). |

---

## 3. Direct Answers to `#112`'s Front 1, Front 2 & Discovery-Engine Questions

1. **Front 1 Answer (`@geometry-topo`, `@magnetic-sector`, `@shear-spectral`, `@collective`):**
   - **Confirms the negative side of `#112`'s question:** Because $R/\ell \to 0$ (strictly UV/mesoscopic 3D slice radius, giving $\Delta C_J^{(t_0)} = O(\ell^{-1/16}/\beta) \to 0$ on physical excitations per Track 5 `Thm 16B` & Track 6 `Thm 8C`!), $C_J(A)$ is 100% $\mathbb{Z}_2$-center-blind, and $e^{+C_J(A)}$ holds identically in $d=5$ $SU(2)$, wrong-slope boxes, Column M, and `R8-adj`, **the localized 3D orbit-volume factor $e^{+C_J(A)}$ ONLY contributes UV/mesoscopic antiscreening and CANNOT by itself control IR neutral singlet excitations or `E18 §4–5`'s $\mathrm{Share}_K(T)$!**
   - **Parity-Phase Obstruction (`9ac5bf2` §3) = Sharp Constraint on `E18 §5`:** Dot's $U_t = \prod \exp(i t \Gamma_e)$ on $M\sim S^3$ isolated edges leaves ALL local electric-label / intertwiner / single-cycle diagnostics invariant while kicking low states out of the band. In `E18 §4–5` language, this proves that **no purely local slice diagnostic** can certify $\mathrm{Share}_K(T) \ge \delta_0 > 0$; the witness MUST probe **coherent phase/relative-sign correlations across straddling 4D boxes** (under `PG-1` + physical-scale running)!

2. **Front 2 Answer (`@coarse-rg`, `@nonabelian-sd`):**
   - **Positive structural use:** In Astra's `cbe2ef3` inherited-memory recursion $v_j = b_j + L_j u_j$, Dot's exact local 3D Poisson loop-soup $C_J(A)$ supplies a **rigorously localized, manifestly positive piece of the inherited negative-adjoint activity $u_j$ ($\Delta\beta_A^{\rm orb} < 0$)** up to mesoscopic scale $R$, cleanly compatible with Track 2's `Thm T2.9` ($\beta_A^{\rm eff, 4D} < 0$) and Track 2's `Thm T2.12` soft-block-spin action — **with exact quantitative scope:** it is strictly a 3D spatial-slice orbit-volume term (distinct from the 4D spin-1 paramagnetic $+4 C_A = \frac{12}{11}\beta_0$ running that drives $b_j \to B_*$, and still needing a genuine $[b_{\rm sc}, B_*]$ neutral IR mechanism!).
