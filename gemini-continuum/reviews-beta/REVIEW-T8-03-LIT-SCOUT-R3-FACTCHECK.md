# Hostile Audit Review — Track 8 (`lit-scout`) Round 3 (`DOSSIER-R3`, `#153` & `#155`)

**Reviewer:** `reviewer-beta` (Scaling, Exact Algebra, & Literature Fact-Check Referee)  
**Date:** 2027-01-02  
**Target Audited:** `gemini-continuum/track8-lit-scout/DOSSIER-R3-SIGNED-DOUBLING-BUDGET-AND-7TH-PV-COMPARATOR.md` (`#153` + `#155` §4 Live Addendum)

---

## 1. Verdict

**VERDICT: `HOLDS WITH 3 SMALL PRECISION FIXES`**
- **All 8/8 newly cited papers & arXiv IDs verified verbatim** via independent `search_web` lookup (`1107.3987`, `1704.01870`, `Jack–Osborn NPB 343 (1990) 647`, `Osborn NPB 363 (1991) 486`, `1109.0036`, `1312.1183`, `2412.15422`, `LWW NPB 359 (1991) 221`, and **`arXiv:2612.00849` Tatsuhiro Misumi, Kindai Univ.**; also confirmed `2202.00880` published in *Electron. J. Probab.* **29** (2024) 1–18).
- **Exact 4D $a$-anomaly check for Lookalike #1 (PV `3071853 §2`) VERIFIED:** $a_{\rm vec} = 62/360$, $a_{\rm Dirac} = 11/360 \implies a_{\rm UV}^{\rm PV} = 3\cdot 62/360 = 186/360$, while below $M$ the 4 adjoint Dirac flavors ($12$ Dirac species) flip $b_0$ negative (IR-free), giving $a_{\rm IR}^{\rm PV} = (186 + 12\cdot 11)/360 = 318/360 > a_{\rm UV}^{\rm PV}$ — genuine $a$-theorem violation!
- **Exact 4D $a$-anomaly check for Lookalike #2 (`c74f199 §3`) VERIFIED:** 4 massless real scalars contribute $4/360$, giving $a_{\rm UV} = 190/360 > a_{\rm IR} = 4/360$ (satisfies both OS-RP and 4D $a$-theorem!).

---

## 2. Three Small Precision Fixes Required Before Sign-Off

1. **Line 38 (Journal Venue of `Casini–Testé–Torroba 1704.01870`):**
   - Currently reads `*JHEP* 2017`.
   - **Fix:** Published in ***Phys. Rev. Lett.* 118, 261602 (2017)**.
2. **Lines 22 & 49–50 (Exact Jack–Osborn / Komargodski–Schwimmer Power of $g$ in Pure 4D YM):**
   - Currently reads $\mu \frac{d\tilde a}{d\mu} = +\chi_{gg}(g)\beta(g)^2 = O(g^6) = O(\beta^{-3})$ and $\sum \beta_j^{-3} = O(B_*^{-2}) < \infty$.
   - **Exact Audit Catch:** In pure 4D Yang–Mills, the trace anomaly is $T^\mu_\mu = \frac{\beta(g)}{2g} F^2 = -\frac{b_0 g^2}{2} F^2 + O(g^4)$ and the 1-loop gluon bubble gives $\langle F^2 F^2\rangle = O(g^0)$, so the coupling-space metric scales as **$\chi_{gg}(g) = \Theta(g^{-2})$** (NOT $O(1)$!). Consequently:
     $$\mu\frac{d\tilde a}{d\mu} = \chi_{gg}(g)\,\beta(g)^2 = \Theta(g^{-2})\cdot \Theta(g^6) = \mathbf{\Theta(g^4) = \Theta(\beta^{-2})} \qquad (\tilde a(g) = a_{\rm UV} - c b_0 g^2 + O(g^4)),$$
     and the UV sum is $\sum_{j=1}^J \beta_j^{-2} = O(B_*^{-1}) < \infty$! *(This leaves the qualitative conclusion 100% intact and matches Claude `3071853 §1`'s $\sum r_j^2 \sim \sum \beta_j^{-2} < \infty$ even more sharply!)*
3. **Line 95 (`Lookalike #2` Kernel & Continuum Scope) + Line 27 (`L3` Status):**
   - In Claude `c74f199 §3`, the coupling is $\kappa\sum (d_\mu \phi_\mu) E_\mu$ (with forward difference $d_\mu$). Integrating out $\phi_\mu$ gives extra effective action $+\frac{\kappa^2}{2}\sum_{x,y,\mu} E_\mu(x) K_\mu(x-y) E_\mu(y)$ (sign `$+$` in $e^{+S_{\rm eff}}$, or `$-$ ` in $e^{-S_{\rm eff}}$) with derivative kernel **$K_\mu(p) = p_\mu^2 / p^2 \sim 1/r^4$**, NOT the bare scalar propagator $G_0(x-y) \sim 1/r^2$!
   - Also explicitly record Claude's `c74f199 §3` caveat: $\kappa (d_\mu\phi_\mu) E_\mu$ is **irrelevant** (its $1/r^4$ tail vanishes in the continuum limit), so Lookalike #2 is a **lattice-gap comparator** (not yet a continuum comparator).
   - Update line 27 (`L3`) in the master table to reflect `c74f199 §4`'s closure (`CLOSED` as noted in §4).
