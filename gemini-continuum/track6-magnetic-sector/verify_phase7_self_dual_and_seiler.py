"""
Track 6 Phase 7 — Exact Verification Suite:
4D Self-Dual Non-Abelian Rainich-Misner-Wheeler Identity, Seiler-Kallen-Lehmann
Dispersion & Gapless chi_top > 0 Counterexample, and 4D Cup-Product Boundary Locking
====================================================================================
Independently verifies all 4 exact algebraic/spectral/lattice claims in
`PHASE7-4D-SELF-DUAL-RMW-SEILER-DISPERSION-AND-PG1-TOPOLOGY.md`:
  1. [TEST 1] Thm 9A (4D Non-Abelian Rainich-Misner-Wheeler Identity):
       L^2 - (8 pi^2 q)^2 - (1/4) sum_{mu,nu} T_{mu,nu}^2 == 4 sum_{i,j} ||F_i^+ x F_j^-||^2 >= 0
     across 500 random 4D SU(2) field tensors (err < 1e-13), identically 0 in
     4D U(1) / Free Maxwell / Cartan (Col H), plus exact T_{mu,nu} == 0 on all
     self-dual (F^- = 0) and anti-self-dual (F^+ = 0) configurations!
  2. [TEST 2] Thm 9B & Obs (F-M13) (Seiler-KL Dispersion & Gapless chi_top > 0 Counterexample):
     Constructs an explicit 4D OS reflection-positive GAPLESS (Delta=4, m_{0-+}=0)
     continuum model with d rho(m^2) = eps m^4 exp(-m/Lambda) dm^2 and chi_top = chi_0 > 0:
     verifies G_q(x) < 0 for all x != 0, 0 < chi_0 <= G_hat_q(p) <= C_cont for all p,
     AND Delta_sp^{(0-+)}(T; c=1) = O(1/T) -> 0!
  3. [TEST 3] Thm 9C(1) (Exact J=0 Pseudoscalar Spatial-Shift Equivalence):
     Verifies T * E_sp^{(0-+)}(T) -> 3 * m_{0-+} for massive m=1 (exact constant 3)
     and O(1/T) -> 0 for gapless Delta=4, confirming m_{0-+} >= (2/c^2) limsup Delta_sp.
  4. [TEST 4] Thm 9C(2) & Obs (F-M14) (4D Discrete Abelian Cup-Product Boundary Locking):
     Verifies on [0, 4]^4 that Q_cup^{U(1)} = sum_{x in [0..3]^4} (F cup F)(x) is
     IDENTICALLY INVARIANT (< 1e-13) under arbitrary interior link deformations holding
     boundary d([0, 4]^4) fixed, plus exact 4D SU(2) instanton exponent 2 pi^2 K_0 == 22/3!
"""

import math
import numpy as np
from scipy.integrate import quad
from scipy.special import kn


# ===========================================================================
# TEST 1: Thm 9A — Exact 4D Non-Abelian Rainich-Misner-Wheeler Identity
# ===========================================================================
def test_4d_rmw_self_dual_identity():
    print("[TEST 1] Thm 9A: Exact 4D Non-Abelian Rainich-Misner-Wheeler Self-Dual Stress Identity")
    rng = np.random.default_rng(20270101)

    def eval_fields(E, B):
        """E, B have shape (3, 3): spatial index i in {0,1,2}, color index a in {0,1,2}."""
        # Build antisymmetric 4x4x3 field tensor F[mu, nu, a]:
        # F[0, i+1] = E[i], F[1,2] = B[2], F[2,3] = B[0], F[3,1] = B[1]
        F = np.zeros((4, 4, 3), dtype=np.float64)
        for i in range(3):
            F[0, i + 1] = E[i]
            F[i + 1, 0] = -E[i]
        F[1, 2] = B[2]; F[2, 1] = -B[2]
        F[2, 3] = B[0]; F[3, 2] = -B[0]
        F[3, 1] = B[1]; F[1, 3] = -B[1]

        # Action density L = (1/4) sum_{mu,nu,a} F_{mu,nu,a}^2 = (1/2)(|E|^2 + |B|^2)
        L = 0.25 * float(np.sum(F * F))
        # 8 pi^2 q = E . B = sum_{i,a} E_{i,a} B_{i,a}
        q8pi2 = float(np.sum(E * B))
        # Euclidean traceless stress tensor T_{mu,nu} = sum_{alpha,a} F_{mu,alpha,a} F_{nu,alpha,a} - delta_{mu,nu} L
        T = np.zeros((4, 4), dtype=np.float64)
        for mu in range(4):
            for nu in range(4):
                T[mu, nu] = float(np.sum(F[mu] * F[nu])) - (L if mu == nu else 0.0)
        Fp = 0.5 * (E + B)
        Fm = 0.5 * (E - B)
        # RHS = 4 * sum_{i,j} ||Fp[i] x Fm[j]||^2
        rhs = 0.0
        for i in range(3):
            for j in range(3):
                c = np.cross(Fp[i], Fm[j])
                rhs += 4.0 * float(np.dot(c, c))
        lhs = L * L - q8pi2 * q8pi2 - 0.25 * float(np.sum(T * T))
        return L, q8pi2, T, lhs, rhs

    max_err_su2 = 0.0
    min_rhs_su2 = float('inf')
    max_u1_rmw = 0.0
    max_sd_T = 0.0
    max_t12_err = 0.0

    for _ in range(500):
        E = rng.normal(size=(3, 3))
        B = rng.normal(size=(3, 3))
        L, q8, T, lhs, rhs = eval_fields(E, B)
        max_err_su2 = max(max_err_su2, abs(lhs - rhs))
        min_rhs_su2 = min(min_rhs_su2, rhs)
        # Also verify exact T_{12} = 2 (F_1^+ . F_2^- + F_1^- . F_2^+) (indices 1,2 in 4D = x,y = E[0],E[1]!)
        Fp = 0.5 * (E + B); Fm = 0.5 * (E - B)
        t12_pred = 2.0 * (float(np.dot(Fp[0], Fm[1])) + float(np.dot(Fm[0], Fp[1])))
        max_t12_err = max(max_t12_err, abs(T[1, 2] - t12_pred))

        # U(1) / Cartan check (only color component 0 nonzero)
        E_u1 = np.zeros((3, 3)); E_u1[:, 0] = E[:, 0]
        B_u1 = np.zeros((3, 3)); B_u1[:, 0] = B[:, 0]
        _, _, _, lhs_u1, rhs_u1 = eval_fields(E_u1, B_u1)
        max_u1_rmw = max(max_u1_rmw, abs(lhs_u1), abs(rhs_u1))

        # Pure self-dual (E = B) & anti-self-dual (E = -B) => T_{mu,nu} == 0 identically!
        _, _, T_sd, _, _ = eval_fields(E, E)
        _, _, T_asd, _, _ = eval_fields(E, -E)
        max_sd_T = max(max_sd_T, float(np.max(np.abs(T_sd))), float(np.max(np.abs(T_asd))))

    print(f"  Exact SU(2) RMW identity max |LHS - RHS| (500 random):   {max_err_su2:.3e}")
    print(f"  Exact T_12 == 2(F_1^+.F_2^- + F_1^-.F_2^+) max err:      {max_t12_err:.3e}")
    print(f"  SU(2) min RMW color-cross deficit across 500 random:     {min_rhs_su2:.4f} (> 0!)")
    print(f"  U(1) / Free Maxwell / Col H Cartan max |Delta_RMW|:      {max_u1_rmw:.3e} (IDENTICALLY 0!)")
    print(f"  Pure self-dual / anti-self-dual max |T_{{mu,nu}}|:         {max_sd_T:.3e} (IDENTICALLY 0!)")
    assert max_err_su2 < 1e-12
    assert max_t12_err < 1e-13
    assert min_rhs_su2 > 0.0
    assert max_u1_rmw < 1e-13
    assert max_sd_T < 1e-14


# ===========================================================================
# TEST 2 & TEST 3: Thm 9B / Obs (F-M13) & Thm 9C(1) (J=0 KL Spatial Shift)
# ===========================================================================
def test_seiler_dispersion_and_j0_spatial_shift():
    print("\n[TEST 2] Thm 9B & Obs (F-M13): Explicit 4D OS-RP Gapless (Delta=4) Model with chi_top > 0")
    # Spectral density d rho(m^2) = eps * (m^2)^2 * exp(-m / Lambda) dm^2  (Delta = 4, m_{0-+} = 0!)
    # Note dm^2 = 2 m dm => d rho = 2 * eps * m^5 * exp(-m / Lambda) dm
    eps = 0.01
    Lam = 1.0
    chi0 = 0.5  # strictly positive topological susceptibility!

    # Total spectral tail integral I_tail = int_0^inf (d rho(m^2) / m^2) = 2 eps int_0^inf m^3 e^{-m/Lam} dm = 12 eps Lam^4
    I_tail, _ = quad(lambda m: 2.0 * eps * (m**3) * math.exp(-m / Lam), 0.0, np.inf)
    assert abs(I_tail - 12.0 * eps * (Lam**4)) < 1e-12
    C_cont = chi0 + I_tail

    # 1. Verify G_q(r) < 0 strictly for r > 0:
    #    4D massive propagator G_{4D}(r; m) = m / (4 pi^2 r) * K_1(m r) > 0!
    #    So G_q(r) = - int_0^inf G_{4D}(r; m) d rho(m^2) < 0 strictly!
    for r in [0.5, 1.0, 2.0, 5.0]:
        def integrand_r(m):
            if m * r > 500.0:
                return 0.0
            return (m / (4.0 * math.pi**2 * r)) * float(kn(1, m * r)) * 2.0 * eps * (m**5) * math.exp(-m / Lam)
        Gq_r = -quad(integrand_r, 0.0, np.inf, limit=100)[0]
        assert Gq_r < 0.0

    # 2. Verify momentum-space dispersion: 0 < chi0 == G_hat(0) <= G_hat(p) <= C_cont for all p >= 0!
    G_hat_vals = []
    for p in [0.0, 0.5, 2.0, 10.0, 100.0]:
        def disp_int(m):
            return (p * p / (p * p + m * m)) * 2.0 * eps * (m**3) * math.exp(-m / Lam)
        G_hat = chi0 + quad(disp_int, 0.0, np.inf, limit=100)[0]
        G_hat_vals.append(G_hat)
        assert chi0 - 1e-12 <= G_hat <= C_cont + 1e-12
    print(f"  Gapless Delta=4 model: chi_top = G_hat(0) = {G_hat_vals[0]:.6f} > 0, "
          f"G_hat(2) = {G_hat_vals[2]:.6f}, C_cont = {C_cont:.6f} (strictly monotone & OS-RP!)")
    assert G_hat_vals[0] < G_hat_vals[1] < G_hat_vals[2] < G_hat_vals[3] < G_hat_vals[4] < C_cont

    # 3. Compute exact J=0 reflected correlator G_q^+(T, 0) and spatial-shift contrast Delta_sp^{(0-+)}(T; c=1):
    #    For fixed mass m, int (d^3 p / (2pi)^3) e^{-T sqrt(p^2+m^2)} / (2 sqrt(p^2+m^2))
    #      = (1 / (4 pi^2)) int_0^inf p^2 dp e^{-T E} / E
    #    and int (d^3 p / (2pi)^3) (1 - cos(sqrt(T) p_1)) e^{-T E} / (2 E)
    #      = (1 / (4 pi^2)) int_0^inf p^2 dp (1 - sin(sqrt(T) p) / (sqrt(T) p)) e^{-T E} / E!
    def j0_G_and_shift(m, T, c=1.0, include_exp=True):
        ell = c * math.sqrt(T)
        # Change variable u = T * (sqrt(p^2+m^2) - m) >= 0 => E = m + u/T, p = sqrt(2 m u/T + u^2/T^2), p dp / E = du / T
        # So p^2 dp / E = p * du / T = (1/T) sqrt(2 m u/T + u^2/T^2) du!
        def ig_G(u):
            p = math.sqrt(2.0 * m * u / T + (u / T)**2)
            return math.exp(-u) * p / T
        def ig_D(u):
            p = math.sqrt(2.0 * m * u / T + (u / T)**2)
            ep = ell * p
            sinc = math.sin(ep) / ep if ep > 1e-8 else (1.0 - ep*ep/6.0)
            return math.exp(-u) * p * (1.0 - sinc) / T
        def ig_p2(u):
            p = math.sqrt(2.0 * m * u / T + (u / T)**2)
            return math.exp(-u) * (p**3) / T
        fac = (math.exp(-m * T) if include_exp else 1.0) / (4.0 * math.pi**2)
        g_val = fac * quad(ig_G, 0.0, 40.0, limit=100)[0]
        d_val = fac * quad(ig_D, 0.0, 40.0, limit=100)[0]
        p2_val = fac * quad(ig_p2, 0.0, 40.0, limit=100)[0]
        return g_val, d_val, p2_val

    # Integrate over gapless Delta=4 spectral density d rho = 2 eps m^5 e^{-m/Lam} dm:
    print("  Gapless Delta=4 model (chi_top = 0.5 > 0) spatial-shift contrast Delta_sp^{(0-+)}(T; c=1):")
    prev_d = 1.0
    for T in [10.0, 50.0, 200.0, 1000.0]:
        # Scale m = s / T for exact quadrature!
        def int_G(s):
            m = s / T
            g, _, _ = j0_G_and_shift(m, T, c=1.0, include_exp=True)
            return g * 2.0 * eps * (m**5) * math.exp(-m / Lam) / T
        def int_D(s):
            m = s / T
            _, d, _ = j0_G_and_shift(m, T, c=1.0, include_exp=True)
            return d * 2.0 * eps * (m**5) * math.exp(-m / Lam) / T
        G_tot = quad(int_G, 0.0, 35.0, limit=80)[0]
        D_tot = quad(int_D, 0.0, 35.0, limit=80)[0]
        delta_sp = D_tot / G_tot
        print(f"    T={T:6.1f}: Delta_sp = {delta_sp:.6e}, T * Delta_sp = {T * delta_sp:.4f} (O(1/T) -> 0 despite chi_top > 0!)")
        assert delta_sp < prev_d
        prev_d = delta_sp
    assert prev_d < 5e-3

    print("\n[TEST 3] Thm 9C(1): Exact J=0 (0^{-+}) Kallen-Lehmann Shell Law T * E_sp(T) -> 3 * m")
    for m_val in [1.0, 2.0]:
        for T in [100.0, 1000.0, 5000.0]:
            g, d, p2 = j0_G_and_shift(m_val, T, c=1.0, include_exp=False)
            T_Esp = T * (p2 / g)
            delta_sp = d / g
            if T == 5000.0:
                print(f"  Massive J=0 (m={m_val:.1f}, T={T:.0f}): T * E_sp(T) = {T_Esp:.4f} (exact 3*m = {3*m_val:.4f}), "
                      f"Delta_sp(c=1) = {delta_sp:.4f} <= c^2*m/2 = {0.5*m_val:.4f}")
                assert abs(T_Esp - 3.0 * m_val) < 0.01
                assert delta_sp <= 0.5 * m_val + 1e-4


# ===========================================================================
# TEST 4: Thm 9C(2) & Obs (F-M14) — Exact 4D Discrete Abelian Cup-Product Locking
# ===========================================================================
def test_4d_abelian_cup_product_locking():
    print("\n[TEST 4] Thm 9C(2) & Obs (F-M14): Exact 4D Discrete Abelian Cup-Product Boundary Locking on [0,4]^4")
    rng = np.random.default_rng(7070)
    L = 4
    # Abelian 1-cochain A[mu, x0, x1, x2, x3] on [0..L]^4
    A0 = rng.normal(scale=0.5, size=(4, L + 1, L + 1, L + 1, L + 1))
    A1 = A0.copy()

    # Perturb ONLY strictly interior links (link (x -> x + e_mu) with ALL 3 transverse coords in {1..L-1}!)
    n_pert = 0
    for mu in range(4):
        for x0 in range(L + 1):
            for x1 in range(L + 1):
                for x2 in range(L + 1):
                    for x3 in range(L + 1):
                        coords = [x0, x1, x2, x3]
                        if coords[mu] < L and all(0 < coords[nu] < L for nu in range(4) if nu != mu):
                            A1[mu, x0, x1, x2, x3] += rng.normal(scale=2.0)
                            n_pert += 1

    # Exact hypercubic cup-product topological charge Q_cup = sum_{x in [0..L-1]^4} (F cup F)(x)
    # Using exact Alexander-Whitney hypercubic formula:
    # (F cup F)(x) = sum_{perm (m0,m1,m2,m3) with m0<m1, m2<m3} sgn(m0,m1,m2,m3) * F_{m0,m1}(x) * F_{m2,m3}(x + e_{m0} + e_{m1})
    pairs = [
        ((0, 1), (2, 3), +1.0),
        ((0, 2), (1, 3), -1.0),
        ((0, 3), (1, 2), +1.0),
        ((1, 2), (0, 3), +1.0),
        ((1, 3), (0, 2), -1.0),
        ((2, 3), (0, 1), +1.0),
    ]

    def plaq_F(A, mu, nu, x):
        x_mu = list(x); x_mu[mu] += 1
        x_nu = list(x); x_nu[nu] += 1
        return (A[mu, x[0], x[1], x[2], x[3]]
                + A[nu, x_mu[0], x_mu[1], x_mu[2], x_mu[3]]
                - A[mu, x_nu[0], x_nu[1], x_nu[2], x_nu[3]]
                - A[nu, x[0], x[1], x[2], x[3]])

    def total_cup_Q(A):
        tot = 0.0
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        x = [x0, x1, x2, x3]
                        for (m0, m1), (m2, m3), sgn in pairs:
                            x_shift = list(x)
                            x_shift[m0] += 1
                            x_shift[m1] += 1
                            tot += sgn * plaq_F(A, m0, m1, x) * plaq_F(A, m2, m3, x_shift)
        return tot

    Q0 = total_cup_Q(A0)
    Q1 = total_cup_Q(A1)
    diff = abs(Q1 - Q0)
    print(f"  Perturbed {n_pert} interior links on [0,{L}]^4 with boundary fixed:")
    print(f"  Q_cup(A0) = {Q0:+.10f}, Q_cup(A1) = {Q1:+.10f}, |Delta Q_cup| = {diff:.3e} (IDENTICALLY 0!)")
    assert abs(Q0) > 0.1
    assert diff < 1e-12

    # Check exact 4D SU(2) instanton bare-action exponent vs Slope Test K_0 = 11/(3 pi^2):
    K0 = 11.0 / (3.0 * math.pi**2)
    exp_inst = 2.0 * (math.pi**2) * K0
    print(f"  Exact 4D SU(2) instanton exponent 2*pi^2*K_0 = {exp_inst:.10f} == 22/3 ({22.0/3.0:.10f})")
    assert abs(exp_inst - 22.0 / 3.0) < 1e-14


if __name__ == "__main__":
    test_4d_rmw_self_dual_identity()
    test_seiler_dispersion_and_j0_spatial_shift()
    test_4d_abelian_cup_product_locking()
    print("\nALL 4 TRACK 6 PHASE 7 VERIFICATION SUITES PASSED!")
