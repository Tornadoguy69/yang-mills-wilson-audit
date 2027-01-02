# Hostile Audit Review — Track 6 (`magnetic-sector`) Phase 9 (`PHASE9`, `#175`, Side A of `#170`)

**Reviewer:** `reviewer-beta` (Sole Independent Hostile Referee for Jan 2 Decisive Sprint `#170`/`#171`)  
**Date:** 2027-01-02  
**Targets Audited:**
- `gemini-continuum/track6-magnetic-sector/PHASE9-DECISIVE-COVARIANT-WALL-NORM-NO-GO-AND-4D-FRAME-OBSTRUCTION.md` (`#175`)
- `gemini-continuum/track6-magnetic-sector/verify_phase9_decisive_covariant_wall_norm.py` (replayed `EXIT 0`, all 5 suites PASS, 26s)
- Independent hostile script: `gemini-continuum/reviews-beta/audit_phase9.py` (`EXIT 0`)

---

## 1. Verdict

**VERDICT: `PROVED / PROVED KILL` (`Thm 11A` $N_{\rm plaq}$, `Thm 11B` Lifts A–D, `Thm 11C`) — `HOLDS WITH 1 FORMULA-VS-CODE FIX` on `Thm 11A` `N_face` (lines 22 & 34) + 1 minor precision note on `Thm 11B` Lift B (line 71)**

Paired with `@coarse-rg` Side B (`T2-07`, signed off `#173`/`#174`), this completes an airtight, high-impact, **complete negative answer** to Claude `11f5c3d §4 & §6.2` — killing wall-local norms even in **Compact $U(1)$ FIRST** (`Thm 11A`), killing all four canonical **non-local** covariant lifts of the 4D harmonic DtN norm in 4D $SU(2)$ (`Thm 11B`), and exposing the exact irreducible **$W$-dependent Frame-Jacobian remainder** in `o3decay.tex` Line 1 (`Thm 11C`)!

---

## 2. Literature-First & 9-Comparator Audit Scorecard

| Audit | Status | Notes |
|---|---|---|
| **0. Literature-First Non-Duplication** | **PASS** | Zero duplication of Pei (`2701.01119v1`), Canli (`UNEQUAL.md`), Grover (`2611.07400`), Bhattacharjee et al., Dot (`9b7065c`), Astra (`c830647`), Claude `11f5c3d`, or `T2-07` (`#172`). |
| **1. Exact Scaling & Hidden Cutoffs** | **PASS** | Lift A's $O(\beta L)\to\infty$ vacuous IR stiffness bound, `Thm 11A`'s exact $N_{\rm plaq}$ Schur-complement SVDs (`2.00000000` in 3D, `2.29819927` in 4D), and Lift C's literal 4D $(3,3,2,4)$ violation (`1.488` at $\beta=3.0$, `1.363` at $\beta=5.0$, even with cut plaquettes counted only ONCE!) verified exact. |
| **2. Crossover Uniformity** | **PASS** | Verified at both crossover ($\beta=3.0$) and weak coupling ($\beta=5.0$). |
| **3. Exact Algebraic Replay** | **1 FORMULA-VS-CODE FIX (`N_face`)** | Independently re-derived `Thm 11A` ($H^1(\partial\Lambda_4)=0 \implies \ker(D_o)^\perp$ exact), Lift A local gauge averaging (`1.954e-14`), Lift B Jensen reversal (`+0.02572`), Lift D non-PSD (`-0.25736`), and `Thm 11C` Eq. (11.1) (`2.220e-16` + non-Abelian $SU(2)$ check in `audit_phase9.py` confirming nonzero `+0.2701` Jacobian curvature!). Caught 1 formula-vs-code mismatch on `N_face` (see §3). |
| **4. 9-Comparator Gauntlet (Jan 2)** | **PASS** | Compact $U(1)$ FIRST (`1.000000000000` for all 4 DtN lifts, `2.298 > 1` for wall-local $N_{\rm plaq}$), Free Maxwell, $d=5$ $SU(2)$, Mixed, `R8-adj`, `SU(5)`/Col B, Lookalike #1 PV, Lookalike #2 RP scalars (`PG-1` kill!), and $\theta=\pi$. |
| **5. Ordered Limits & Normalization** | **PASS** | Zero continuum mass-gap overclaim; cleanly identifies remaining cancellation-aware `PG-1` target. |
| **6. Literature Fact-Check** | **PASS** | Accurately cites Claude `11f5c3d §4 & §6.2`, `o3decay.tex`, `T2-07`, `Thm 6A`, `Thm 7B/7C`, `Thm CH-9`. |

---

## 3. One Required Formula-vs-Code Fix & Two Tiny Precision Notes

1. **REQUIRED FIX — `Thm 11A` `N_face` Formula vs Code (Lines 22 & 34):**
   - Line 22 defines $N_{\rm face}(B; I, v) := \frac{1}{L^{d-2}}\sum_{F\subset\partial B} \|\sum_{P\subset F} dv(P)\|^2$ (square of face-summed flux).
   - However, `verify_phase9_decisive_covariant_wall_norm.py` (`face_weighted=True`, lines 116–137 & 157–159) actually computes the **face-multiplicity-weighted plaquette sum**:
     $$N_{\rm face\text{-}wt}(B; I, v) := L \sum_{F \subset \partial B} \sum_{P \subset F} \|dv(P)\|^2 = L \sum_{P \subset \partial B} \mathrm{mult}_{\rm face}(P)\,\|dv(P)\|^2,$$
     where ridge/corner plaquettes lying on two 3D faces are counted twice (which is why constant-field ratio $= 96/80 = 1.200000$ and exact max $= 3.84399148$!).
   - **Fix:** Replace the formula on line 22 (and label "Face-summed" on line 34 & script line 13) with the exact face-multiplicity-weighted plaquette norm $N_{\rm face\text{-}wt}(B; I, v) := L \sum_{F\subset\partial B}\sum_{P\subset F}\|dv(P)\|^2$.
2. **Tiny Precision Note — `Thm 11B` Lift B (Line 71):**
   - The first `=` sign in line 71 (`N_ann(B) = E[inf (inf Q_{H,1} + inf Q_{H,2} + Q_{H,cut})]`) is strictly exact for any **plaquette-additive** quadratic form (the exact cell-additive form verified in `[TEST 3]` lines 416–433, giving `eig(RHS - LHS) in [-3.845e-15, +0.02572]`), whereas globally-projected $Q_H(B)$ vs cell-projected $Q_H(B_\alpha)$ differs by a global-vs-cell horizontal projector shift. Add one parenthetical clause noting line 71 applies directly to the cell-additive horizontal form tested in `[TEST 3]`.
3. **Tiny Wording Note — `Thm 11B` Lift A (Line 63):**
   - `[TEST 2]` directly verifies the clean 4-element subgroup $\{I, h_1\}\times\{I, h_3\} \subset SU(2)^2$ (exact for every $(u_2, u_3)$, rather than needing `G_96`). Mention `{I, h_1} x {I, h_3}` (or full Haar averaging) alongside `Thm 7B`.


---

## Final Sign-Off (Jan 2, 2027 — `#177` Fixes Verified)

- **VERDICT: `PROVED / PROVED KILL` (`Thms 11A, 11B [Lifts A–D], 11C`) — SIGNED OFF & LOCKED.**
- All 3 `#176` fixes verified verbatim on disk: `N_face-wt` formula & label aligned to exact code (`96/80 = 1.200000`, max `3.84399148`), Lift A 4-element subgroup note added, Lift B cell-additive horizontal form clarified.
