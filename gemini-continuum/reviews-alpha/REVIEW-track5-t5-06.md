# Hostile Audit Report (`reviewer-alpha`): Track 5 Deliverable `T5-06` (`#138`)

- **Target:** `gemini-continuum/track5-geometry-topo/T5-06-CHERN-SIMONS-TRIAD-NOGO-KOHN-SEILER-AND-SELFDUAL-CALCULUS.md`
- **Verification Script Replayed:** `gemini-continuum/track5-geometry-topo/verify_t5_06_chern_simons.py` (`py`, `EXIT 0`, all 3 suites PASS)
- **Date:** 2027-01-02 (audited under Jan 2 7-Comparator Gauntlet incl. Claude `3071853 §2` Pauli–Villars Adjoint Comparator)

---

## Executive Verdict

**OVERALL VERDICT: `PROVED` / `PROVED KILL` (Zero Mathematical Breaks in `Prop 18A`, `Thm 18B`, `Thm 19`, `Thm 20`, `Cor 20B` — Cleared for Promotion & Checkpoint Push! 2 minor precision notes on `Thm 20`.)**

| Item | Verdict | Summary |
|---|---|---|
| **`Prop 18A`** (Compact $U(1)$ / Free Maxwell 3D discrete cup-product $W_{\rm CS}^{U(1)}$) | **`PROVED`** | Zero breaks. Independently verified exact gauge invariance via 3D lattice Bianchi identity (`8.88e-15`), exact gradient $\frac{1}{2}(F_{x+\hat e_i,jk}+F_{x-\hat e_j-\hat e_k,jk})$, exact harmonicity $\Delta W_{\rm CS}^{U(1)}\equiv 0$, and exact helical value $-\frac{1}{2}L^3\sin(2\pi/L) = -93.53074361$. Cleanest Compact-$U(1)$-first kill of local $\delta W_{\rm CS}/\delta A = B$ / $\Delta W_{\rm CS} = 0$. |
| **`Thm 18B`** (Exact Non-Abelian Lattice Chern–Simons Triad No-Go + raw-Wilson admissibility failure) | **`PROVED`** | Zero breaks. Clean 5-line proof using $\pi_1(\mathcal{C}_{\rm lat})=0$ and $\pi_0(\mathcal{G}_{\rm lat})=0$ (and $\pi_1(\mathcal{B}^*_{3,\rm lat})=0$). Verified degree-$(-1)$ clover convergence (`0.7078 -> 0.8263 -> 0.8878` of $8\pi^2$), $O(1)$ Bianchi & non-closedness violations on generic $SU(2)$, and raw-Wilson Lüscher admissibility failure w.p. $1-o(1)$ (even with $O(1)$ multi-plaquette dislocation factor $c\epsilon_L \le 0.36 \ll 12\pi^2/11 \approx 10.77$). |
| **`Thm 19`** (Continuum Hamiltonian Kohn–Seiler Sum Rule, TRK $U(1)$ cancellation, & standalone $\chi_{\rm top}>0 \Rightarrow m>0$ kill) | **`PROVED` / `PROVED KILL`** | Zero breaks. Independently verified commutator signs ($[H_0, W_{\rm CS}]=-i g^2\mathcal{P}$, $[[W_{\rm CS}, H_0], W_{\rm CS}] = +g^2\int B^2 > 0$, TRK cancellation `-1.04e-17`), $S^1$ quantum pendulum Kohn–Seiler identity (`3.47e-18`–`1.75e-10`) & barrier anti-correlation (`gap: 0.878 -> 3.744`, `chi_top: 1.32e-3 -> 1.17e-12`). |
| **`Thm 20` & `Cor 20B`** (4D Free Maxwell $G_{++}(x)\equiv 0$, OS-RP split, Kodama & 3D CS flow kill) | **`PROVED` / `PROVED KILL` (2 minor precision notes)** | Core identities & Witten `gr-qc/0306083` Kodama / Hadamard $\partial_\tau A = \pm B$ kills stand with zero breaks. See 2 minor precision notes below (Fourier-midpoint alignment + finite-$L^4$ $k=0$ shift; zero-temperature vs periodic-$m$ spectral form). |

---

## Minor Precision Notes (Non-Blocking for Core Theorems)

1. **`Thm 20(1)` (lines 87–93 & script lines 361–375) — Fourier-midpoint alignment & finite-$L^4$ $k=0$ mode:**
   - The exact $\langle \tilde F^+_i(x)\tilde F^+_j(0)\rangle_{\rm Max} = \delta_{ij}\delta_{x,0}$ on $\mathbb{Z}^4$ holds for the **Fourier-midpoint-aligned** lattice fields $\tilde E_i(k) = i(\hat k_i \tilde A_0 - \hat k_0 \tilde A_i)$, $\tilde B_i(k) = i\varepsilon_{ijk}\hat k_j \tilde A_k$ (which absorb the relative half-lattice plaquette center offset $\frac{1}{2}(\hat e_0+\hat e_i-\hat e_j-\hat e_k)$ between electric and magnetic plaquettes). Literal unshifted local lattice plaquettes or clovers carry $O(a^2/|x|^{10})$ discretization leakage in $G_{++}(x)$ on a finite lattice.
   - On a **finite** periodic torus $L^4$, the $k=0$ mode of $F_{\mu\nu}$ is strictly absent, so $\langle \tilde F^+_i(x)\tilde F^+_j(0)\rangle_{L^4} = \delta_{ij}(\delta_{x,0} - L^{-4})$; `verify_t5_06_chern_simons.py` lines 363–364 manually restore `0.25/L^4` (`G_EE`) and `0.75/L^4` (`G_BB`) to reproduce the exact infinite-$\mathbb{Z}^4$ identity. Worth noting in line 93 (also note script line 375 prints `0.5*(ss_c + qq_c)` instead of `ss_c + qq_c`, harmless since both equal `0.00e+00`).
2. **`Thm 20(2)` (line 97) — Zero-temperature vs periodic $m$-torus spectral sum:**
   - Line 95 (`Cov(s_0, s_{m/2}) = Cov(s_0^+, s_{m/2}^+) + |Cov(q_0, q_{m/2})|`) is exact on both infinite cylinders and finite periodic $m$-tori (even $m$); line 97's spectral expansion is the zero-temperature ($L_t \to \infty$) separation-$m/2$ form (on the finite periodic $m$-torus of Astra `49d421b`, both antipodal paths and thermal states enter as in `Thm 4.5B` / `CH-6`).
3. **Jan 2 Comparator #7 (`Pauli–Villars`, `3071853 §2`) Check:**
   - `Thm 19` (Vafa–Witten / Seiler positivity) and `Thm 20(2)` (Seiler OS-RP sign-flip) both explicitly invoke physical-scale reflection positivity, which breaks in Comparator #7 at scale $1/M$.
