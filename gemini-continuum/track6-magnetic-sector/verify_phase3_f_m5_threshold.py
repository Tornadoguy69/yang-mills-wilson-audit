"""
Track 6 Phase 3 — Exact Verification of:
  1. Orthogonal ANOVA lower bound vs Efron-Stein upper bound (for disjoint cells).
  2. Compactly-supported 3D SU(2) non-Abelian magnetic dipole M_3 != 0 vs U(1)
     Stokes exact vanishing (sum (dA)_p == 0), and exact bulk 4D scaling of F-M6.
  3. Exact Coarse Fisher Volume-vs-Area/Screened Scaling Dichotomy (Theorem 5B):
     comparing massless (U(1)/Banks-Zaks) vs magnetically screened (m > 0)
     optimal fiber-lifted collar Fisher cost as spatial mode scale R -> inf
     at fixed temporal collar thickness d!
"""

import math
import numpy as np


def q_mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return np.array([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], dtype=np.float64)


def q_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]], dtype=np.float64)


def q_exp(u_vec):
    n = np.linalg.norm(u_vec)
    if n < 1e-14:
        return np.array([1.0 - 0.5*n*n, u_vec[0], u_vec[1], u_vec[2]])
    return np.array([math.cos(n), *(math.sin(n) * u_vec / n)])


def q_ad_vec(q, v):
    return q_mul(q_mul(q, np.array([0.0, v[0], v[1], v[2]])), q_conj(q))[1:]


# ===========================================================================
# TEST 1: Exact Orthogonal ANOVA Lower Bound (vs Efron-Stein Upper Bound)
# ===========================================================================
def test_orthogonal_anova_lower():
    rng = np.random.default_rng(2026)
    max_lower_viol = 0.0
    max_upper_viol = 0.0
    # 4 independent discrete variables X_0..X_3 each taking 3 values -> 81 joint states
    M = 4
    K = 3
    for _ in range(100):
        probs = [rng.dirichlet(np.ones(K)) for _ in range(M)]
        # Joint probability tensor of shape (3, 3, 3, 3)
        P = probs[0][:, None, None, None] * probs[1][None, :, None, None] \
            * probs[2][None, None, :, None] * probs[3][None, None, None, :]
        h = rng.normal(size=(K, K, K, K))
        mean_h = np.sum(P * h)
        var_h = np.sum(P * (h - mean_h)**2)

        # Orthogonal ANOVA lower bound: sum_j Var(E[h | X_j])
        anova_sum = 0.0
        efron_stein_sum = 0.0
        for j in range(M):
            other_axes = tuple(i for i in range(M) if i != j)
            # E[h | X_j]: sum over other axes weighted by marginal of other axes
            P_other = np.sum(P, axis=j, keepdims=True)
            # Actually P = p_j * P_other -> E[h | X_j] = sum_{other} (P / p_j) h
            pj = probs[j].reshape([K if i == j else 1 for i in range(M)])
            g_j = np.sum((P / pj) * h, axis=other_axes)
            anova_sum += np.sum(probs[j] * (g_j - mean_h)**2)

            # Efron-Stein upper bound: sum_j E[Var(h | X_{-j})]
            cond_mean_j = np.sum(pj * h, axis=j, keepdims=True)
            cond_var_j = np.sum(pj * (h - cond_mean_j)**2, axis=j, keepdims=True)
            efron_stein_sum += np.sum((P / pj) * cond_var_j) / K  # wait: sum over X_{-j} weighted by P_{-j}!
            # Fix: P_{-j} = sum_{x_j} P = P / pj? No, sum over x_j of P is P_{-j}!
            P_minus_j = np.sum(P, axis=j)
            efron_stein_sum = efron_stein_sum  # recompute cleanly below
        # Recompute Efron-Stein cleanly:
        efron_stein_sum = 0.0
        for j in range(M):
            pj = probs[j].reshape([K if i == j else 1 for i in range(M)])
            cond_mean_j = np.sum(pj * h, axis=j, keepdims=True)
            cond_var_j = np.sum(pj * (h - cond_mean_j)**2, axis=j)
            P_minus_j = np.sum(P, axis=j)
            efron_stein_sum += np.sum(P_minus_j * cond_var_j)

        max_lower_viol = max(max_lower_viol, anova_sum - var_h)
        max_upper_viol = max(max_upper_viol, var_h - efron_stein_sum)

    print(f"[TEST 1] Orthogonal ANOVA lower bound max violation (100 random): {max_lower_viol:+.3e} (<= 0!)")
    print(f"[TEST 1] Efron-Stein upper bound max violation      (100 random): {max_upper_viol:+.3e} (<= 0!)")
    assert max_lower_viol <= 1e-14
    assert max_upper_viol <= 1e-14


# ===========================================================================
# TEST 2: Compactly-Supported 3D SU(2) Magnetic Dipole vs U(1) Stokes Zero
# ===========================================================================
def test_compact_nonabelian_magnetic_dipole():
    print("\n[TEST 2] Compactly-Supported 3D SU(2) Magnetic Dipole vs U(1) Exact Stokes Zero")
    L = 6
    # Cube [0..L-1]^3; ALL links on boundary (x in {0,L-1} or y in {0,L-1} or z in {0,L-1}) fixed to I!
    # Interior perturbation A_1 = s*psi(x)*e_1, A_2 = s*psi(x)*e_2 (strictly inside [1..L-2]^3)
    # Wait: even links starting at interior site (x,y,z) with 1 <= x,y,z <= L-3 have BOTH endpoints interior!
    def build_dipole(s, nonabelian=True):
        links = np.zeros((L, L, L, 3, 4), dtype=np.float64)
        links[..., 0] = 1.0
        for x in range(1, L - 2):
            for y in range(1, L - 2):
                for z in range(1, L - 2):
                    # Smooth interior bump
                    psi = math.sin(math.pi * (x) / (L - 2)) * math.sin(math.pi * (y) / (L - 2)) * math.sin(math.pi * (z) / (L - 2))
                    if nonabelian:
                        links[x, y, z, 0] = q_exp(np.array([s * psi, 0.0, 0.0]))
                        links[x, y, z, 1] = q_exp(np.array([0.0, s * psi, 0.0]))
                    else:
                        # Pure U(1) along color i
                        links[x, y, z, 0] = q_exp(np.array([s * psi, 0.0, 0.0]))
                        links[x, y, z, 1] = q_exp(np.array([s * psi * 0.7, 0.0, 0.0]))
        return links

    def integrated_magnetic_dipole_z(links):
        # Compute sum_{x,y,z} Ad(W_{(0,0,0) -> (x,y,z)}) Im(U_{12}(x,y,z))
        # Using canonical axial-tree path (0,0,0) -> (x,0,0) -> (x,y,0) -> (x,y,z)
        M3 = np.zeros(3)
        lin_sum = 0.0
        for x in range(L - 1):
            for y in range(L - 1):
                for z in range(L - 1):
                    # Build parallel transporter W from (0,0,0) to (x,y,z)
                    W = np.array([1.0, 0.0, 0.0, 0.0])
                    for ix in range(x):
                        W = q_mul(W, links[ix, 0, 0, 0])
                    for iy in range(y):
                        W = q_mul(W, links[x, iy, 0, 1])
                    for iz in range(z):
                        W = q_mul(W, links[x, y, iz, 2])
                    U12 = q_mul(q_mul(links[x, y, z, 0], links[x+1, y, z, 1]),
                                q_mul(q_conj(links[x, y+1, z, 0]), q_conj(links[x, y, z, 1])))
                    M3 += q_ad_vec(W, U12[1:])
                    # Also check exact Abelian angle sum (sum theta_{12})
                    lin_sum += math.atan2(U12[1], U12[0])
        return M3, lin_sum

    for s in [0.05, 0.10, 0.20]:
        M_su2, _ = integrated_magnetic_dipole_z(build_dipole(s, nonabelian=True))
        M_u1, ang_u1 = integrated_magnetic_dipole_z(build_dipole(s, nonabelian=False))
        print(f"  s={s:.2f}: SU(2) M3_z={M_su2[2]:+.6f} (M3_z/s^2={M_su2[2]/s**2:+.4f}, O(s^2) NONZERO!) "
              f"| U(1) exact angle sum={ang_u1:+.2e} (ZERO by Stokes!)")
        assert abs(ang_u1) < 1e-14
        assert abs(M_su2[2]) > 0.1 * s**2


# ===========================================================================
# TEST 3: Exact Coarse Fisher Volume-vs-Area / Screened Scaling Dichotomy
# ===========================================================================
def test_volume_vs_screened_fisher_scaling():
    """
    Exact 4D (1+3D) Gaussian/Proca collar Fisher cost test (Theorem 5B):
    Consider a 1+3D periodic lattice of spatial size L^3 and fixed temporal collar
    t = 0..d with action S(phi) = (1/2) sum (|d_t phi|^2 + |nabla_x phi|^2 + m^2 phi^2).
    We hold the far cut t = d fixed, and ask for the MINIMUM Fisher cost I_coarse(v_R)
    over ALL interior fiber lifts w (keeping the near-cut t=0 spatial profile v_R(x) fixed!)
    of shifting the near-cut coherent spatial mode phi(0, x) -> phi(0, x) + eps * v_R(x)
    where v_R(x) is a smooth spatial mode of wavenumber k = 2*pi / R (normalized so
    sum_x |v_R(x)|^2 = R^3, i.e. unit amplitude on spatial volume R^3).

    Exact analytical + numerical solution of the fiber minimization over phi(1..d-1):
    For a spatial Fourier mode of momentum k (with omega_k = arccosh(1 + (k_hat^2 + m^2)/2)):
      Exact minimum collar Dirichlet energy per unit |v_hat(k)|^2 is:
        E_collar(k; d, m) = (sinh(omega_k) * cosh(omega_k * d)) / sinh(omega_k * d)
                          = sinh(omega_k) * coth(omega_k * d)
      (Exact discrete harmonic minimizer phi_t = sinh(omega_k*(d-t))/sinh(omega_k*d)!)
    And the exact near-cut variance of the mode phi(0, k) given far-cut phi(d, k) is:
      Var(phi(0, k) | phi(d, k)) = 1 / (2 * sinh(omega_k) * coth(omega_k * d))?
      Wait: on an infinite-past half-space t <= 0 joined to collar [0, d] with t=d fixed:
        Full precision at t=0 given t=d is:
          P_cond(k) = P_past(k) + P_collar(k) = sinh(omega_k) + sinh(omega_k)*coth(omega_k*d)
        while unconditional precision at t=0 is P_uncond(k) = 2*sinh(omega_k)!
        Therefore the EXACT conditional innovation fraction is:
          I(k) / D_near(k) = 1 - P_uncond(k) / P_cond(k) ... wait:
          Var_cond = 1/P_cond, Var_uncond = 1/P_uncond, so:
          I(k) / D_near(k) = Var_cond / Var_uncond = P_uncond / P_cond
            = 2 / (1 + coth(omega_k * d)) = 1 - exp(-2 * omega_k * d)!!
      EXACT!! Look at how the optimal collar Fisher cost P_collar(k) controls I/D_near:
        - Massless (m = 0, k = 2*pi/R -> 0): omega_k ~ 2*pi/R, so:
            P_collar(k) = sinh(omega_k)*coth(omega_k*d) -> 1/d  (CONSTANT -> VOLUME SCALING R^3/d!)
            while P_uncond(k) = 2*sinh(omega_k) ~ 4*pi/R -> 0!
            So I(k)/D_near(k) = P_uncond / (P_past + P_collar) ~ (4*pi/R) / (1/d) = 4*pi*d/R -> 0!!
        - Screened / Gapped (m > 0, k = 2*pi/R -> 0): omega_k -> arccosh(1 + m^2/2) ~ m > 0, so:
            P_collar(k) -> sinh(m)*coth(m*d), P_uncond(k) -> 2*sinh(m),
            and I(k)/D_near(k) -> 1 - exp(-2*m*d) > 0 UNIFORMLY as R -> infinity!!
    Let's verify this exact discrete harmonic-lift minimization numerically via matrix solve!
    """
    print("\n[TEST 3] Exact Discrete Collar Fisher Cost & Innovation Ratio: Massless (m=0) vs Screened (m>0)")
    d = 4  # fixed temporal collar width
    for label, m in [("Massless (U(1)/Banks-Zaks, m=0.0)", 0.0), ("Screened / Gapped (m=0.35)", 0.35)]:
        print(f"  --- {label}, fixed collar d={d} ---")
        for R in [8, 16, 32, 64, 128]:
            k = 2.0 * math.pi / R
            k2 = 4.0 * math.sin(k / 2.0)**2  # 1D spatial momentum along axis 1
            M2 = k2 + m**2
            # Exact (d-1)x(d-1) interior temporal Laplacian matrix A_int for t = 1..d-1
            # S_collar = (1/2) sum_{t=0}^{d-1} (phi_{t+1}-phi_t)^2 + (M2/2) sum_{t=1}^{d-1} phi_t^2 + (M2/4)(phi_0^2 + phi_d^2)
            # With phi_0 = 1, phi_d = 0, minimize over phi_1..phi_{d-1}:
            A_int = np.zeros((d - 1, d - 1))
            for i in range(d - 1):
                A_int[i, i] = 2.0 + M2
                if i > 0:
                    A_int[i, i - 1] = -1.0
                if i < d - 2:
                    A_int[i, i + 1] = -1.0
            rhs = np.zeros(d - 1)
            rhs[0] = 1.0  # coupling to phi_0 = 1
            phi_opt = np.linalg.solve(A_int, rhs)
            # Exact minimized collar energy P_collar = (1 + M2/2) - phi_opt[0] (Schur complement!)
            P_collar = (1.0 + 0.5 * M2) - phi_opt[0]
            # Exact analytical formula check: omega = arccosh(1 + M2/2)
            omega = math.acosh(1.0 + 0.5 * M2)
            P_collar_exact = math.sinh(omega) / math.tanh(omega * d)
            assert abs(P_collar - P_collar_exact) < 1e-13

            # Exact total Fisher cost on spatial volume R^3 (unit amplitude mode):
            I_fisher_vol = (R**3) * P_collar
            # Exact innovation ratio I / D_near = 1 - exp(-2 * omega * d)
            P_uncond = 2.0 * math.sinh(omega)
            innov_ratio = P_uncond / (math.sinh(omega) + P_collar)
            innov_exact = 1.0 - math.exp(-2.0 * omega * d)
            assert abs(innov_ratio - innov_exact) < 1e-13
            print(f"    R={R:3d}: P_collar={P_collar:.6f}, Fisher_vol/R^3={I_fisher_vol/R**3:.6f}, "
                  f"I/D_near={innov_ratio:.6f} (ratio*(R/d)={innov_ratio*R/d:.4f})")


if __name__ == "__main__":
    test_orthogonal_anova_lower()
    test_compact_nonabelian_magnetic_dipole()
    test_volume_vs_screened_fisher_scaling()
    print("\nALL PHASE 3 VERIFICATION TESTS PASSED!")
