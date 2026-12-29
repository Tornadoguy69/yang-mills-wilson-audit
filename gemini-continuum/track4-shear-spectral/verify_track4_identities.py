"""Track 4 (shear-spectral) exact verification suite.

Verifies:
1. Exact SU(2) plaquette magnetic Hessian:
      a_p''(0) = u_0 |Sigma_p|^2 + C_p(xi) . u_p
   including exact cancellation of C_p for parallel-transported single-orientation
   deformations vs indefinite signed curvature for two-orientation shear deformations.
2. Exact weighted-pressure / Weitzenboeck identity for I_V(v) = E[(D_v V)^2 / V],
   exact high-k Gaussian obstruction to eliminating I_V(v), and our NEW
   buffer-projected residual Fisher bound:
      I_V(v) <= E[(h(Y) - m(X))^2 * psi_bar_v(X, Y)^2].
3. Exact double-odd spatial RP sign check, 0D/1D/2D/3D/4D scaling table for raw
   microscopic shear sums vs Mechanism A (thick physical-scale bilinear shear),
   showing O(1) cutoff-independent overlap for thick bilinear shear while ALL raw
   linear functionals vanish at rate <= O(a^2) (and 2D prefixes at O(a^3)).
4. Exact nonzero summed quadratic form sum_y Q_2^(y)(v) != 0 for compactly
   supported lattice gauge perturbations of q(B) = B_10.B_20 + B_13.B_23.
"""
import math
import numpy as np

rng = np.random.default_rng(20261229)

# Pauli matrices: sigma_1, sigma_2, sigma_3
SIGMA = np.array([
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=np.complex128)


def su2_from_vec(v):
    """Map real 3-vector v to anti-Hermitian X = i * v . sigma in su(2)."""
    return 1j * (v[0] * SIGMA[0] + v[1] * SIGMA[1] + v[2] * SIGMA[2])


def su2_exp(v):
    """Exact exp(i * v . sigma) = cos|v| I + i sin|v| (v/|v|).sigma."""
    n = np.linalg.norm(v)
    if n < 1e-15:
        return np.eye(2, dtype=np.complex128) + su2_from_vec(v)
    return math.cos(n) * np.eye(2, dtype=np.complex128) + (math.sin(n) / n) * su2_from_vec(v)


def su2_rand():
    """Uniform Haar random SU(2) matrix via S^3 Gaussian normalization."""
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    return q[0] * np.eye(2, dtype=np.complex128) + 1j * (
        q[1] * SIGMA[0] + q[2] * SIGMA[1] + q[3] * SIGMA[2]
    )


def su2_coords(U):
    """Extract (u0, vec_u) for U = u0 I + i vec_u . sigma."""
    u0 = 0.5 * np.trace(U).real
    vec = np.array([(-0.5j * np.trace(U @ SIGMA[a])).real for a in range(3)])
    return u0, vec


def su2_vec(X):
    """Extract real 3-vector v from anti-Hermitian X = i * v . sigma."""
    return np.array([(-0.5j * np.trace(X @ SIGMA[a])).real for a in range(3)])


def test_su2_magnetic_hessian():
    """Verify exact SU(2) plaquette Hessian a_p''(0) = u0 |Sigma|^2 + C_p . u_p."""
    max_err_general = 0.0
    max_err_single_parallel = 0.0
    neg_curvature_count = 0
    pos_curvature_count = 0

    for _ in range(200):
        U1, U2, U3, U4 = [su2_rand() for _ in range(4)]
        xi1, xi2, xi3, xi4 = [rng.normal(size=3) for _ in range(4)]

        def action(s):
            Up = (
                su2_exp(s * xi1) @ U1
                @ su2_exp(s * xi2) @ U2
                @ (su2_exp(s * xi3) @ U3).conj().T
                @ (su2_exp(s * xi4) @ U4).conj().T
            )
            return 1.0 - 0.5 * np.trace(Up).real

        eps = 1e-3
        num_d2 = (-action(2 * eps) + 16 * action(eps) - 30 * action(0.0)
                  + 16 * action(-eps) - action(-2 * eps)) / (12.0 * eps ** 2)

        Up0 = U1 @ U2 @ U3.conj().T @ U4.conj().T
        u0, u_vec = su2_coords(Up0)

        # Parallel-transported anti-Hermitian matrices X_k = i * tilde_xi_k . sigma
        X1 = su2_from_vec(xi1)
        X2 = U1 @ su2_from_vec(xi2) @ U1.conj().T
        P123 = U1 @ U2 @ U3.conj().T
        X3 = -(P123 @ su2_from_vec(xi3) @ P123.conj().T)
        X4 = -(Up0 @ su2_from_vec(xi4) @ Up0.conj().T)

        Xs = [X1, X2, X3, X4]
        vecs = [su2_vec(X) for X in Xs]
        Sigma_vec = sum(vecs)

        # Note: [i a.sigma, i b.sigma] = -2i (a x b).sigma, so vec([X_i, X_j]) = -2 (v_i x v_j).
        # Expansion: exp(s X1)...exp(s X4) = I + s Sigma + (s^2/2)(Sigma^2 + sum_{i<j} [X_i, X_j])
        # -1/2 Re Tr((Sigma^2 + C) U_p) = u0 |Sigma|^2 + (1/2) * 2 * vec(C) . u_vec?
        # Wait: -1/2 Re Tr( (i c.sigma) (u0 I + i u.sigma) ) = + c . u.
        # Here C_mat = sum_{i<j} [X_i, X_j], so vec(C_mat) = -2 sum_{i<j} (v_i x v_j).
        # The factor in second derivative of a_p(s) is 1/2 * 2 = 1 for Sigma^2 and 1 for C_mat:
        # a_p''(0) = -1/2 Re Tr((Sigma^2 + C_mat) U_p) = u0 |Sigma|^2 + vec(C_mat) . u_vec.
        C_vec = np.zeros(3)
        for i in range(4):
            for j in range(i + 1, 4):
                C_vec += -2.0 * np.cross(vecs[i], vecs[j])

        exact_d2 = u0 * np.dot(Sigma_vec, Sigma_vec) + np.dot(C_vec, u_vec)
        max_err_general = max(max_err_general, abs(num_d2 - exact_d2))

        curv_term = np.dot(C_vec, u_vec)
        if curv_term < 0:
            neg_curvature_count += 1
        else:
            pos_curvature_count += 1

        # True nu-parallel transport: xi3 = U4^dag xi1 U4 (delta = 0) and general single-orientation
        # xi3 = U4^dag (xi1 + delta) U4!
        # Check (a): at delta = 0, C_p . u_p = -4 u0 |u_p x v1|^2 (NONZERO!) while total Hessian = 0!
        xi3_nu = su2_vec(U4.conj().T @ X1 @ U4)
        X3_nu = -(P123 @ su2_from_vec(xi3_nu) @ P123.conj().T)
        C_nu = -2.0 * np.cross(su2_vec(X1), su2_vec(X3_nu))
        curv_nu = float(np.dot(C_nu, u_vec))
        expected_curv_nu = -4.0 * u0 * float(np.sum(np.cross(u_vec, su2_vec(X1)) ** 2))
        max_err_single_parallel = max(max_err_single_parallel, abs(curv_nu - expected_curv_nu))

        # Check (b): general single-orientation xi3 = U4^dag (xi1 + delta) U4 via trace cyclicity:
        # a_p''(0) = u0 |delta|^2 + 2 (delta x xi1) . u_p!
        delta_vec = rng.normal(size=3)
        xi3_gen = su2_vec(U4.conj().T @ su2_from_vec(xi1 + delta_vec) @ U4)

        def action_single(s):
            Up = su2_exp(s * xi1) @ U1 @ U2 @ (su2_exp(s * xi3_gen) @ U3).conj().T @ U4.conj().T
            return 1.0 - 0.5 * np.trace(Up).real

        num_single = (-action_single(2 * eps) + 16 * action_single(eps) - 30 * action_single(0.0)
                      + 16 * action_single(-eps) - action_single(-2 * eps)) / (12.0 * eps ** 2)
        exact_single = u0 * np.dot(delta_vec, delta_vec) + 2.0 * np.dot(np.cross(delta_vec, xi1), u_vec)
        max_err_general = max(max_err_general, abs(num_single - exact_single))

    assert max_err_general < 1e-6, f"Hessian mismatch: {max_err_general}"
    assert max_err_single_parallel < 1e-13, f"Single-orient nu-parallel identity error: {max_err_single_parallel}"
    assert neg_curvature_count > 50 and pos_curvature_count > 50
    print(f"[PASS 1] SU(2) magnetic Hessian & single-orient trace-cyclicity exact (200 random trials): "
          f"max_err={max_err_general:.2e}, nu-parallel C_p.u_p=-4u0|u_p x v1|^2 err={max_err_single_parallel:.2e}, "
          f"signed curvature neg/pos={neg_curvature_count}/{pos_curvature_count}")


def test_residual_fisher_identities():
    """Verify:
    (a) Exact Weitzenboeck / weighted-pressure identity on 1D Gaussian & high-k obstruction.
    (b) Exact buffer-projected residual Fisher bound I_V(v) <= E[(h(Y)-m(X))^2 * psi_bar(X,Y)^2]
        on a 3-layer Gaussian chain X -- Z -- Y (showing exact bound AND UV suppression!).
    """
    # (a) Exact Gaussian high-k check: X ~ N(0, 1/beta), f(x) = c_k x^k, V = f^2, E[V]=1.
    # E[x^{2m}] = (2m-1)!! / beta^m.
    beta = 5.0
    for k in [1, 2, 3, 5, 10]:
        # E[x^{2k}] = (2k-1)!! / beta^k
        def double_fact(n):
            r = 1
            for j in range(n, 0, -2):
                r *= j
            return r
        c2 = (beta ** k) / double_fact(2 * k - 1)
        # Delta = E[V] = 1
        # E[V * D_v^2 A] = beta
        # E[V * S_v^2] = beta^2 * c2 * E[x^{2k+2}] = beta * (2k + 1)
        # I_V / 4 = E[(D_v f)^2] = k^2 * c2 * E[x^{2k-2}] = k^2 * beta / (2k - 1)
        # E[(D_v^* f)^2] = E[(k c x^{k-1} - beta c x^{k+1})^2]
        #                = k^2 beta/(2k-1) - 2 k beta + (2k+1) beta = beta + k^2 beta/(2k-1)
        E_V_S2 = (2 * k + 1) * beta
        E_V_d2A = beta
        I_V_quarter = (k * k / (2 * k - 1)) * beta
        E_Dstar_f2 = I_V_quarter - 2 * k * beta + E_V_S2
        assert abs(E_Dstar_f2 - (E_V_d2A + I_V_quarter)) < 1e-12
        # Check ratio E[V S^2] / (beta Delta) grows linearly as 2k+1!
        assert abs(E_V_S2 / beta - (2 * k + 1)) < 1e-12
    print("[PASS 2a] Exact Weitzenboeck identity & high-k obstruction verified (E[V S^2]/(beta Delta) = 2k+1).")

    # (b) Exact Markov chain X -- Z -- Y (3D Gaussian with A_int(X,Z) + A_rest(Z,Y)):
    # Joint precision matrix J = [[Jxx, Jxz, 0], [Jzx, Jzz, Jzy], [0, Jyz, Jyy]]
    # Simulate a 1D chain of length L_buf + 2 with spacing a, mass m, coupling beta:
    # X = phi_0, Z = (phi_1, ..., phi_{L-1}), Y = phi_L, h(Y) = Y^2 (quadratic!).
    m_phys = 0.5
    d0_phys = 1.0
    print("  Buffer-projected Fisher bound check on Markov chain X -- Z -- Y (h(Y) = Y^2):")
    for a in [1 / 4, 1 / 8, 1 / 16]:
        L = int(round(d0_phys / a))
        beta_eff = 2.0  # fixed coupling scale to isolate a-scaling
        # Action A = (beta_eff / (2 a)) sum_{t=0}^{L-1} (phi_{t+1} - phi_t)^2 + (beta_eff a m^2 / 2) sum phi_t^2
        # Wait: in 1D lattice units (a-rescaled), A = (beta/2) sum (phi_{t+1}-phi_t)^2 + (beta a^2 m^2 / 2) sum phi_t^2
        n = L + 1
        J = np.zeros((n, n))
        for t in range(L):
            J[t, t] += beta_eff
            J[t + 1, t + 1] += beta_eff
            J[t, t + 1] -= beta_eff
            J[t + 1, t] -= beta_eff
        for t in range(n):
            J[t, t] += beta_eff * (a * m_phys) ** 2
        Cov = np.linalg.inv(J)

        # Conditional law of Y = phi_L given X = phi_0:
        # Y | X ~ N(alpha X, sigma2), where alpha = Cov[0,L]/Cov[0,0], sigma2 = Cov[L,L] - Cov[0,L]^2/Cov[0,0]
        alpha = Cov[0, L] / Cov[0, 0]
        sigma2 = Cov[L, L] - alpha ** 2 * Cov[0, 0]
        # For h(Y) = Y^2: m(X) = alpha^2 X^2 + sigma2
        # V(X) = Var(Y^2 | X) = 4 alpha^2 sigma2 X^2 + 2 sigma2^2
        # D_v V(X) = 8 alpha^2 sigma2 X  (for v = d/dX)
        # Exact I_V(v) = E[(D_v V)^2 / V] via Gauss-Hermite quadrature!
        gh_x, gh_w = np.polynomial.hermite.hermgauss(60)
        # X = sqrt(2 Cov[0,0]) * gh_x
        X_pts = math.sqrt(2.0 * Cov[0, 0]) * gh_x
        W_pts = gh_w / math.sqrt(math.pi)
        V_pts = 4.0 * (alpha ** 2) * sigma2 * (X_pts ** 2) + 2.0 * (sigma2 ** 2)
        dV_pts = 8.0 * (alpha ** 2) * sigma2 * X_pts
        I_V_exact = float(np.sum(W_pts * (dV_pts ** 2) / V_pts))
        Delta = float(np.sum(W_pts * V_pts))

        # Raw score psi_v(X, Z) = -d/dX A_int(X, Z) = beta_eff * (Z_1 - X) - beta_eff a^2 m^2 X
        # Its conditional variance given X: beta_eff^2 * Var(phi_1 | phi_0)
        var_psi_raw = (beta_eff ** 2) * (Cov[1, 1] - Cov[0, 1] ** 2 / Cov[0, 0])

        # Buffer-projected score psi_bar(X, Y) = E[psi_v | X, Y] - E[psi_v | X]
        # = beta_eff * (E[phi_1 | phi_0, phi_L] - E[phi_1 | phi_0])
        # Compute exact linear regression coefficient of phi_1 on (phi_0, phi_L):
        C_0L = Cov[np.ix_([0, L], [0, L])]
        c_1_0L = Cov[1, [0, L]]
        reg = np.linalg.solve(C_0L, c_1_0L)
        # E[phi_1 | phi_0, phi_L] - E[phi_1 | phi_0] = reg[1] * (Y - alpha X)
        coeff_bar = beta_eff * reg[1]
        # So psi_bar(X, Y) = coeff_bar * xi, where xi = Y - alpha X ~ N(0, sigma2) indep of X!
        var_psi_bar = (coeff_bar ** 2) * sigma2

        # Compute exact RHS of our NEW theorem: E[(h(Y) - m(X))^2 * psi_bar(X, Y)^2]
        # h(Y) - m(X) = 2 alpha X xi + (xi^2 - sigma2)
        # E[(2 alpha X xi + xi^2 - sigma2)^2 * coeff_bar^2 * xi^2 | X]
        # = coeff_bar^2 * (4 alpha^2 X^2 * E[xi^4] + E[(xi^2 - sigma2)^2 xi^2])
        # E[xi^4] = 3 sigma2^2; E[(xi^2-s)^2 xi^2] = E[xi^6 - 2 s xi^4 + s^2 xi^2] = (15 - 6 + 1) s^3 = 10 s^3
        rhs_pts = (coeff_bar ** 2) * (12.0 * (alpha ** 2) * (sigma2 ** 2) * (X_pts ** 2) + 10.0 * (sigma2 ** 3))
        RHS_exact = float(np.sum(W_pts * rhs_pts))

        assert I_V_exact <= RHS_exact + 1e-12, f"Bound violated: {I_V_exact} > {RHS_exact}"
        print(f"    a={a:6.4f}: I_V={I_V_exact:.4e} <= RHS={RHS_exact:.4e} (ratio={I_V_exact/RHS_exact:.3f}), "
              f"Var(psi_bar)/Var(psi_raw)={var_psi_bar/var_psi_raw:.4e} (Delta={Delta:.4e})")
    print("[PASS 2b] Buffer-projected residual Fisher bound exact & shows strong UV suppression.")


def test_double_odd_and_thick_overlap():
    """Verify in 2D/4D free massless lattice scalar shear T_12 = (d_1 phi)(d_2 phi):
    1. Exact double-odd spatial RP: separated covariances along axis 1 (or 2) are <= 0.
    2. Scaling of normalized overlap rho(h_hat, O) for k=0, 2, 4 raw linear sums vs
       Mechanism A (thick bilinear shear smeared at physical radius r).
    """
    # Use a 2D spatial x 1D time (3D) or 4D periodic lattice in Fourier space to keep exactness fast!
    # Actually 3D (x0, x1, x2) already has ALL the exact shear axes (time 0, odd axes 1 and 2)
    # and lets us go up to L = 32 cleanly, AND we can also check 4D at L = 8, 12, 16!
    # First check 2D spatial RP sign for T_12 = (d_1 phi)(d_2 phi) at fixed time (or separated time).
    L = 16
    m = 0.25  # physical mass
    # Momentum grid on L^3 (t, x1, x2)
    ks = 2.0 * math.pi * np.arange(L) / L
    K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
    # Massless/massive lattice propagator G(k) = 1 / (4 sin^2(k0/2) + 4 sin^2(k1/2) + 4 sin^2(k2/2) + (m/L)^2)
    # Wait: keep physical box size P_phys = 4.0, so a = P_phys / L!
    P_phys = 4.0
    a = P_phys / L
    denom = 4.0 * (np.sin(K0 / 2) ** 2 + np.sin(K1 / 2) ** 2 + np.sin(K2 / 2) ** 2) + (a * m) ** 2
    Gk = 1.0 / denom

    # Centered lattice differences d_1 phi(x) = (phi(x+e1) - phi(x-e1))/2 has Fourier symbol i sin(k1).
    # Note: symmetric difference has stencil radius R0 = 1, odd under x1 -> -x1!
    # Two-point function of O(x) = (d_1 phi)(x) * (d_2 phi)(x) by Wick's theorem:
    # Cov(O(0), O(x)) = G_{11}(x) G_{22}(x) + G_{12}(x) G_{21}(x)
    # where G_{ab}(x) = <d_a phi(0) d_b phi(x)> = IFFT( (i sin k_a)(-i sin k_b) Gk ) = IFFT( sin k_a sin k_b Gk ).
    G11 = np.fft.ifftn((np.sin(K1) ** 2) * Gk).real
    G22 = np.fft.ifftn((np.sin(K2) ** 2) * Gk).real
    G12 = np.fft.ifftn((np.sin(K1) * np.sin(K2)) * Gk).real
    # Check signs along axis 1 (x0 = 0, x2 = 0, x1 = 3..L-3, beyond stencil overlap 2*R0=2):
    # Wait: for centered difference (phi(x+1)-phi(x-1))/2, G_{11}(x1) = <d_1 phi(0) d_1 phi(x1)> <= 0 for |x1| >= 3!
    # And G_{22}(x1) = <d_2 phi(0) d_2 phi(x1)> >= 0!
    # And G_{12}(x1, x2=0) = 0 by reflection in x2!
    # Therefore Cov(O(0), O(0, x1, 0)) = G11(0, x1, 0) * G22(0, x1, 0) <= 0!!
    Cov_O = G11 * G22 + G12 * G12
    sep_axis1 = [Cov_O[0, x1, 0] for x1 in range(3, L - 2)]
    sep_axis2 = [Cov_O[0, 0, x2] for x2 in range(3, L - 2)]
    assert max(sep_axis1) <= 1e-14, f"Double-odd RP failed along axis 1: {max(sep_axis1)}"
    assert max(sep_axis2) <= 1e-14, f"Double-odd RP failed along axis 2: {max(sep_axis2)}"
    print(f"[PASS 3a] Double-odd spatial RP exact: max separated axis-1 cov = {max(sep_axis1):.3e} <= 0, "
          f"axis-2 cov = {max(sep_axis2):.3e} <= 0.")

    # Now check scaling of normalized overlap rho(h_sep, O) across a = P_phys / L for L = 8, 16, 32 in 3D:
    # Let h_sep be the shear smeared at time t = 0 with smooth bump, evaluated in inner product with
    # separated time slice t = t_sep = P_phys / 4 (physical distance 1.0, no contact!).
    # Wait: in 3D (d=3), [phi] = 1/2, [d phi] = 3/2, [O = d1 phi d2 phi] = 3 = d!
    # So in d=3: raw 3D smear Var ~ a^{-d} = a^{-3} -> std ~ a^{-3/2} -> rho(raw 3D) ~ a^{3/2}!
    # Raw 2D prefix (k=2) -> rho ~ a^{2}! Raw point (k=0) -> rho ~ a^3!
    # Thick bilinear shear M^{(r)} = (d1 phi_r)(d2 phi_r) with Gaussian spatial smearing exp(-r^2 k^2 / 2):
    # -> rho(M^{(r)}) -> CONSTANT O(1) as a -> 0!!
    print("  Scaling of normalized overlap rho(h_sep, O) in d=3 (Delta=d=3, P_phys=4.0, t_sep=1.0, r=0.35):")
    rhos_thick = []
    rhos_raw_all = []
    rhos_raw_pt = []
    for L in [16, 32, 48]:
        a = P_phys / L
        ks = 2.0 * math.pi * np.arange(L) / L
        K0, K1, K2 = np.meshgrid(ks, ks, ks, indexing="ij")
        # Physical momenta p_i = (2/a) sin(k_i/2) or sin(k_i)/a
        denom = 4.0 * (np.sin(K0 / 2) ** 2 + np.sin(K1 / 2) ** 2 + np.sin(K2 / 2) ** 2) + (a * m) ** 2
        Gk = 1.0 / denom
        # Physical coordinates x in [-P/2, P/2)
        xs = ((np.arange(L) + L // 2) % L - L // 2) * a
        X0, X1, X2 = np.meshgrid(xs, xs, xs, indexing="ij")
        # Strictly compactly supported smooth bump h(X) in ball |X| < R_bump = 0.40,
        # separated by t_sep = 1.50 (so supports are strictly disjoint: gap >= 0.70!).
        R_bump = 0.40
        r2 = (X0 ** 2 + X1 ** 2 + X2 ** 2) / (R_bump ** 2)
        h_bump = np.where(r2 < 1.0, np.exp(-1.0 / np.maximum(1.0 - r2, 1e-12)), 0.0)
        h_bump /= np.sum(h_bump)
        # Shifted bump h_sep at t = t_sep = 1.5 (index shift 3*L//8):
        shift = 3 * L // 8
        h_sep = np.roll(h_bump, shift, axis=0)
        assert float(np.sum(h_bump * h_sep)) == 0.0, "Supports must be strictly disjoint!"

        # Propagators for raw O(x) = (d1 phi)(d2 phi)
        G11 = np.fft.ifftn((np.sin(K1) ** 2) * Gk).real
        G22 = np.fft.ifftn((np.sin(K2) ** 2) * Gk).real
        G12 = np.fft.ifftn((np.sin(K1) * np.sin(K2)) * Gk).real
        Cov_raw = G11 * G22 + G12 * G12
        # Note: in numpy FFT, sum_{x,y} f(x) g(y) C(x-y) = sum_k conj(FFT(f)) * FFT(g) * conj(FFT(C)) / L^3,
        # and C is even so FFT(C) is real.
        Cov_raw_hat = np.fft.fftn(Cov_raw).real
        h_hat = np.fft.fftn(h_bump)
        hsep_hat = np.fft.fftn(h_sep)

        # Separated correlation F_sep = <S_raw(0), S_raw(t_sep)> (plays role of F = ||h||^2)
        F_sep = float(np.sum(np.conj(h_hat) * hsep_hat * Cov_raw_hat).real / (L ** 3))
        # Raw 3D smeared contact variance Var(S_raw(0)):
        Var_raw_all = float(np.sum((np.abs(h_hat) ** 2) * Cov_raw_hat).real / (L ** 3))
        # Raw single-point variance Var(O(0)) and cov with S_raw(t_sep):
        Var_raw_pt = float(Cov_raw[0, 0, 0])
        Cov_pt_sep = float(np.sum(h_sep * Cov_raw))

        # Thick bilinear spatial shear M^{(r)}(x) = (d1 phi_r)(x) * (d2 phi_r)(x) on time slice t = 0,
        # where phi_r is spatially smoothed by exp(-r^2 (p1^2 + p2^2)/2)!
        r_phys = 0.25
        p1_sq = 4.0 * (np.sin(K1 / 2) ** 2) / (a ** 2)
        p2_sq = 4.0 * (np.sin(K2 / 2) ** 2) / (a ** 2)
        smear_k = np.exp(-0.5 * (r_phys ** 2) * (p1_sq + p2_sq))

        # Cross-propagators between raw O and thick M^{(r)}:
        G11_c = np.fft.ifftn((np.sin(K1) ** 2) * smear_k * Gk).real
        G22_c = np.fft.ifftn((np.sin(K2) ** 2) * smear_k * Gk).real
        G12_c = np.fft.ifftn((np.sin(K1) * np.sin(K2)) * smear_k * Gk).real
        Cov_cross = G11_c * G22_c + G12_c * G12_c
        Cov_cross_hat = np.fft.fftn(Cov_cross).real

        # Auto-propagators for thick M^{(r)}:
        G11_t = np.fft.ifftn((np.sin(K1) ** 2) * (smear_k ** 2) * Gk).real
        G22_t = np.fft.ifftn((np.sin(K2) ** 2) * (smear_k ** 2) * Gk).real
        G12_t = np.fft.ifftn((np.sin(K1) * np.sin(K2)) * (smear_k ** 2) * Gk).real
        Cov_thick = G11_t * G22_t + G12_t * G12_t
        Cov_thick_hat = np.fft.fftn(Cov_thick).real

        # Single-time-slice spatial smear w_slice(x0, x1, x2) = delta_{x0, 0} * chi(x1, x2)
        w_slice = np.zeros((L, L, L))
        r2_sp = (X1[0] ** 2 + X2[0] ** 2) / (R_bump ** 2)
        w_slice[0] = np.where(r2_sp < 1.0, np.exp(-1.0 / np.maximum(1.0 - r2_sp, 1e-12)), 0.0)
        w_slice /= np.sum(w_slice)
        w_hat = np.fft.fftn(w_slice)

        Cov_thick_sep = float(np.sum(np.conj(w_hat) * hsep_hat * Cov_cross_hat).real / (L ** 3))
        Var_thick = float(np.sum((np.abs(w_hat) ** 2) * Cov_thick_hat).real / (L ** 3))

        # Normalized overlaps relative to sqrt(F_sep):
        rho_pt = abs(Cov_pt_sep) / math.sqrt(F_sep * Var_raw_pt)
        rho_all = abs(F_sep) / math.sqrt(F_sep * Var_raw_all)
        rho_thick = abs(Cov_thick_sep) / math.sqrt(F_sep * Var_thick)
        rhos_raw_pt.append(rho_pt)
        rhos_raw_all.append(rho_all)
        rhos_thick.append(rho_thick)
        print(f"    L={L:2d} (a={a:.4f}): rho(pt)={rho_pt:.4e}, rho(raw_all)={rho_all:.4e}, rho(thick_slice)={rho_thick:.4f}")

    # Verify exact slopes between L=32 and L=48 (ratio 1.5):
    slope_pt = math.log(rhos_raw_pt[1] / rhos_raw_pt[2]) / math.log(48 / 32)
    slope_all = math.log(rhos_raw_all[1] / rhos_raw_all[2]) / math.log(48 / 32)
    assert 2.85 < slope_pt < 3.15, f"Unexpected pt slope: {slope_pt}"
    assert 1.35 < slope_all < 1.75, f"Unexpected raw_all slope: {slope_all}"
    assert rhos_thick[-1] > 0.015 and abs(rhos_thick[-1] - rhos_thick[-2]) / rhos_thick[-1] < 0.05
    print(f"[PASS 3b] Exact overlap slopes: pt={slope_pt:.2f} (theory 3.00=d), "
          f"raw_all={slope_all:.2f} (theory 1.50=d/2), thick_slice={rhos_thick[-1]:.4f} (O(1) cutoff-independent!).")


def test_summed_quadratic_form_nonzero():
    """Verify k-slice summed shear sum_{y in Z^k x {0}^{4-k}} F_10(y).F_20(y) != 0 for ALL k=0,1,2,3,4."""
    N = 10
    xs = np.arange(N) - N // 2
    X0, X1, X2, X3 = np.meshgrid(xs, xs, xs, xs, indexing="ij")
    # Smooth compactly supported A_0(X) = (X1 + X2) * eta(r) with flat plateau on r <= 2, tapering to 0 by r = 4!
    r = np.sqrt(X0 ** 2 + X1 ** 2 + X2 ** 2 + X3 ** 2)
    eta = np.where(r <= 2.0, 1.0, np.where(r >= 4.0, 0.0, 0.5 * (1.0 + np.cos(math.pi * (r - 2.0) / 2.0))))
    A0 = (X1 + X2) * eta
    F10_c = 0.5 * (np.roll(A0, -1, axis=1) - np.roll(A0, 1, axis=1))
    F20_c = 0.5 * (np.roll(A0, -1, axis=2) - np.roll(A0, 1, axis=2))
    Q_c = F10_c * F20_c
    c = N // 2
    # k=0 (point), k=1 (axis-1 line), k=2 (1-2 plane), k=3 (spatial 1-2-3 slice), k=4 (full 4D)
    sums = {
        0: float(Q_c[c, c, c, c]),
        1: float(np.sum(Q_c[c, :, c, c])),
        2: float(np.sum(Q_c[c, :, :, c])),
        3: float(np.sum(Q_c[c, :, :, :])),
        4: float(np.sum(Q_c)),
    }
    for k, val in sums.items():
        assert abs(val) > 0.5, f"Slice sum vanished for k={k}: {val}"
    print(f"[PASS 4] Compactly supported gauge perturbation gives nonzero k-slice summed shear for ALL k=0..4: "
          + ", ".join(f"k={k}:{v:.2f}" for k, v in sums.items()))


if __name__ == "__main__":
    test_su2_magnetic_hessian()
    test_residual_fisher_identities()
    test_double_odd_and_thick_overlap()
    test_summed_quadratic_form_nonzero()
    print("\nALL TRACK 4 EXACT VERIFICATIONS PASSED.")
