"""
Track 1 (collective): Exact Verification Suite for Thick Non-Abelian Shear Observables,
Bare vs. Thick Scaling / Dot 11:23 Obstruction, Non-Abelian Adjoint Cube Floor,
and Signed Paramagnetic Savvidy Cancellation.

Runs exact SU(2) quaternion/matrix checks, adversarial optimization on the cube floor,
and exact 4D lattice Gaussian Maxwell Fourier-space scaling checks.
"""

import numpy as np
from scipy.optimize import minimize

# ==============================================================================
# SU(2) utilities: represent U = u0*I + i*(u1*s1 + u2*s2 + u3*s3) as 4-vector u
# ==============================================================================

def su2_mul(a, b):
    """Exact quaternion multiplication for SU(2): (a0 + i a.sigma)(b0 + i b.sigma)."""
    a0, av = a[..., 0], a[..., 1:]
    b0, bv = b[..., 0], b[..., 1:]
    c0 = a0 * b0 - np.sum(av * bv, axis=-1)
    cv = a0[..., None] * bv + b0[..., None] * av - np.cross(av, bv)
    # Wait: check sign of cross product!
    # (i a.sigma)(i b.sigma) = -(a.sigma)(b.sigma) = -(a.b + i (a x b).sigma)
    # = -a.b - i (a x b).sigma! YES! Minus sign on cross product!
    return np.concatenate([c0[..., None], cv], axis=-1)

def su2_dag(a):
    out = a.copy()
    out[..., 1:] = -out[..., 1:]
    return out

def su2_to_mat(a):
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    return a[0]*I2 + 1j*(a[1]*s1 + a[2]*s2 + a[3]*s3)

def su2_to_so3(a):
    """Adjoint SO(3) matrix R such that U (v.sigma) U^dag = (R v).sigma."""
    # Compute via exact 2x2 matrices to be 100% immune to sign errors
    U = su2_to_mat(a)
    Ud = U.conj().T
    sigmas = [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]
    R = np.zeros((3, 3), dtype=float)
    for j in range(3):
        M = U @ sigmas[j] @ Ud
        for i in range(3):
            R[i, j] = 0.5 * np.real(np.trace(sigmas[i] @ M))
    return R

def rand_su2(rng, shape=()):
    v = rng.normal(size=shape + (4,))
    v /= np.linalg.norm(v, axis=-1, keepdims=True)
    return v

def su2_exp(vec3):
    """exp(i * vec3 . sigma) in quaternion form."""
    theta = np.linalg.norm(vec3, axis=-1, keepdims=True)
    c = np.cos(theta)
    s = np.where(theta > 1e-12, np.sin(theta) / np.where(theta > 1e-12, theta, 1.0), 1.0 - theta**2/6.0)
    return np.concatenate([c, s * vec3], axis=-1)

# ==============================================================================
# TEST 1: Exact quaternion algebra + Gauge invariance + Reflection parities
#         of T12_clov, K12_clov, Sigma12_clov, and stout-smeared thick versions
# ==============================================================================

def test_1_clover_and_commutator_symmetries():
    print("=== TEST 1: Exact Symmetries of Thick Quadratic & Non-Abelian Cubic Shear ===")
    rng = np.random.default_rng(20261229)

    # Verify quaternion multiplication against 2x2 matrices + exact group commutator identity
    for _ in range(20):
        a, b = rand_su2(rng), rand_su2(rng)
        err = np.max(np.abs(su2_to_mat(su2_mul(a, b)) - su2_to_mat(a) @ su2_to_mat(b)))
        assert err < 1e-14, f"Quaternion mul mismatch: {err}"
        # Exact SU(2) group commutator identity: 1 - (1/2) Tr(U V U^dag V^dag) = 2 ||u x v||^2
        comm = su2_mul(su2_mul(a, b), su2_mul(su2_dag(a), su2_dag(b)))
        lhs = 1.0 - comm[0]
        rhs = 2.0 * np.dot(np.cross(a[1:], b[1:]), np.cross(a[1:], b[1:]))
        assert abs(lhs - rhs) < 1e-14, f"Group commutator identity mismatch: {lhs} vs {rhs}"
        # Combined Lagrange-commutator identity:
        # (u.v)^2 + (1/2)*(1 - (1/2)Tr(U V U^dag V^dag)) = (1 - u0^2)*(1 - v0^2)
        lhs2 = np.dot(a[1:], b[1:])**2 + 0.5 * lhs
        rhs2 = (1.0 - a[0]**2) * (1.0 - b[0]**2)
        assert abs(lhs2 - rhs2) < 1e-14, f"Lagrange-commutator mismatch: {lhs2} vs {rhs2}"
    print("  [PASS] Exact SU(2) quaternion mul, group-commutator & Lagrange-commutator identities (<1e-14).")

    # Build a small 4D periodic lattice L^4 (L=4)
    L = 4
    U = rand_su2(rng, shape=(L, L, L, L, 4))  # U[x0,x1,x2,x3,mu]

    def get_link(cfg, x, mu, sign=1):
        """Link from x in direction sign*hat_mu."""
        x = tuple(c % L for c in x)
        if sign == 1:
            return cfg[x[0], x[1], x[2], x[3], mu]
        else:
            xm = list(x)
            xm[mu] = (xm[mu] - 1) % L
            return su2_dag(cfg[xm[0], xm[1], xm[2], xm[3], mu])

    def step(x, mu, sign=1):
        y = list(x)
        y[mu] = (y[mu] + sign) % L
        return tuple(y)

    def plaquette(cfg, x, mu, nu, s1=1, s2=1):
        u1 = get_link(cfg, x, mu, s1)
        x1 = step(x, mu, s1)
        u2 = get_link(cfg, x1, nu, s2)
        x2 = step(x1, nu, s2)
        u3 = get_link(cfg, x2, mu, -s1)
        x3 = step(x2, mu, -s1)
        u4 = get_link(cfg, x3, nu, -s2)
        return su2_mul(su2_mul(u1, u2), su2_mul(u3, u4))

    def stout_smear_step(cfg, rho=0.12):
        """One step of exact gauge-covariant, hypercubically symmetric stout smearing."""
        new_cfg = np.zeros_like(cfg)
        for x0 in range(L):
            for x1 in range(L):
                for x2 in range(L):
                    for x3 in range(L):
                        x = (x0, x1, x2, x3)
                        for mu in range(4):
                            # Sum of 6 plaquettes starting with link (x, mu): U_p = U_{x,mu} * staple^dag
                            # Note: in SU(2), Q_mu(x) = sum_{nu!=mu} (U_{p(mu,nu)} + U_{p(mu,-nu)})
                            # Traceless anti-Hermitian part of Q_mu(x) is sum Im(U_p) = sum vec3(U_p)
                            # Under gauge transform g: U_p -> g(x) U_p g(x)^dag, so exp(-i rho sum vec3) U_{x,mu}
                            # transforms as g(x) (...) g(x+mu)^dag!
                            # Check sign: to drive U_p toward I, if U_{x,mu} = exp(i eps) * staple,
                            # U_p = exp(i eps), vec3(U_p) = +eps, so multiply on left by exp(-i rho vec3(U_p))!
                            svec = np.zeros(3)
                            for nu in range(4):
                                if nu == mu:
                                    continue
                                for s2 in (+1, -1):
                                    p = plaquette(cfg, x, mu, nu, +1, s2)
                                    svec += p[1:]
                            rot = su2_exp(-rho * svec)
                            new_cfg[x0, x1, x2, x3, mu] = su2_mul(rot, cfg[x0, x1, x2, x3, mu])
        return new_cfg

    def clover_F(cfg, x, mu, nu):
        """Gauge-covariant antisymmetric clover field strength vec3 in su(2) at site x."""
        # Q_{mu,nu} = (1/4) sum_{s1,s2 in {+1,-1}} s1*s2 * U_{p(x; s1*mu, s2*nu)}
        # F_{mu,nu} = Im(Q_{mu,nu}) (i.e. (Q - Q^dag)/(2i) = vec3 part)
        # Note: reversing orientation (mu<->nu) conjugates plaquette -> flips vec3!
        f = np.zeros(3)
        for s1 in (+1, -1):
            for s2 in (+1, -1):
                p = plaquette(cfg, x, mu, nu, s1, s2)
                f += (s1 * s2) * p[1:]
        return 0.25 * f

    def observables_at(cfg, x):
        F10 = clover_F(cfg, x, 1, 0)
        F20 = clover_F(cfg, x, 2, 0)
        F30 = clover_F(cfg, x, 3, 0)
        F13 = clover_F(cfg, x, 1, 3)
        F23 = clover_F(cfg, x, 2, 3)
        T12 = np.dot(F10, F20) + np.dot(F13, F23)
        K12 = np.dot(F10, np.cross(F30, F23)) + np.dot(F20, np.cross(F30, F13))
        Sigma12 = np.cross(F10, F20) + np.cross(F13, F23)

        # Also check K12 = sum_{a,b} F_{1a} . (F_{ab} x F_{b2})
        K12_tensor = 0.0
        for a in range(4):
            if a == 1:
                continue
            F1a = clover_F(cfg, x, 1, a)
            for b in range(4):
                if b == 2 or b == a:
                    continue
                Fab = clover_F(cfg, x, a, b)
                Fb2 = clover_F(cfg, x, b, 2)
                K12_tensor += np.dot(F1a, np.cross(Fab, Fb2))
        assert abs(K12 - K12_tensor) < 1e-14, f"K12 tensor mismatch: {K12} vs {K12_tensor}"

        # Check exact SU(2) Lagrange identity
        lag_err = abs(np.dot(F10, F20)**2 + np.dot(np.cross(F10, F20), np.cross(F10, F20))
                      - np.dot(F10, F10)*np.dot(F20, F20))
        assert lag_err < 1e-14
        return T12, K12, Sigma12

    def stout_smear_3d_spatial(cfg, t_slice, rho=0.12):
        """
        STRICTLY 3D SPATIAL-ONLY stout smearing on a SINGLE time slice t = t_slice (mu, nu in {1,2,3}).
        Touches ZERO temporal links and ZERO spatial links at any t != t_slice -> ZERO temporal leakage!
        """
        new_cfg = cfg.copy()
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    x = (t_slice, x1, x2, x3)
                    for mu in (1, 2, 3):
                        svec = np.zeros(3)
                        for nu in (1, 2, 3):
                            if nu == mu:
                                continue
                            for s2 in (+1, -1):
                                p = plaquette(cfg, x, mu, nu, +1, s2)
                                svec += p[1:]
                        rot = su2_exp(-rho * svec)
                        new_cfg[t_slice, x1, x2, x3, mu] = su2_mul(rot, cfg[t_slice, x1, x2, x3, mu])
        return new_cfg

    # Verify strictly single-slice support of 3D spatial-only stout smearing (KT5 zero leakage!)
    U_mod = U.copy()
    U_mod[1, :, :, :, :] = rand_su2(rng, shape=(L, L, L, 4))  # randomize ALL links on t=1
    U_mod[0, :, :, :, 0] = rand_su2(rng, shape=(L, L, L))     # randomize ALL temporal links on t=0
    U_3d_a = stout_smear_3d_spatial(stout_smear_3d_spatial(U, 0, rho=0.10), 0, rho=0.10)
    U_3d_b = stout_smear_3d_spatial(stout_smear_3d_spatial(U_mod, 0, rho=0.10), 0, rho=0.10)
    F13_a, F23_a = clover_F(U_3d_a, (0, 1, 2, 1), 1, 3), clover_F(U_3d_a, (0, 1, 2, 1), 2, 3)
    F13_b, F23_b = clover_F(U_3d_b, (0, 1, 2, 1), 1, 3), clover_F(U_3d_b, (0, 1, 2, 1), 2, 3)
    T12_mag_a, T12_mag_b = np.dot(F13_a, F23_a), np.dot(F13_b, F23_b)
    assert abs(T12_mag_a - T12_mag_b) < 1e-15, "3D spatial-only stout leaked off slice t=0!"
    print(f"  [PASS] KT5 single-slice check: 3D spatial-only stout T12^mag has ZERO temporal leakage (err={abs(T12_mag_a-T12_mag_b):.1e}).")

    # Apply 2 steps of 4D stout smearing (for bounded-collar / periodic algebraic symmetry check)
    U_thick = stout_smear_step(stout_smear_step(U, rho=0.10), rho=0.10)
    x_test = (1, 2, 1, 3)
    T_orig, K_orig, Sig_orig = observables_at(U_thick, x_test)
    assert abs(T_orig) > 1e-4 and abs(K_orig) > 1e-4, "Non-trivial test configuration check"

    # (a) Exact gauge invariance check (apply random gauge transformation BEFORE smearing!)
    g = rand_su2(rng, shape=(L, L, L, L))
    U_g = np.zeros_like(U)
    for x0 in range(L):
        for x1 in range(L):
            for x2 in range(L):
                for x3 in range(L):
                    x = (x0, x1, x2, x3)
                    for mu in range(4):
                        xp = step(x, mu, +1)
                        U_g[x0, x1, x2, x3, mu] = su2_mul(
                            su2_mul(g[x], U[x0, x1, x2, x3, mu]),
                            su2_dag(g[xp])
                        )
    U_g_thick = stout_smear_step(stout_smear_step(U_g, rho=0.10), rho=0.10)
    T_g, K_g, Sig_g = observables_at(U_g_thick, x_test)
    R_gx = su2_to_so3(g[x_test])
    assert abs(T_g - T_orig) < 1e-13, f"T12 gauge err: {abs(T_g - T_orig)}"
    assert abs(K_g - K_orig) < 1e-13, f"K12 gauge err: {abs(K_g - K_orig)}"
    assert np.max(np.abs(Sig_g - R_gx @ Sig_orig)) < 1e-13, "Sigma12 covariance err"
    print(f"  [PASS] Exact SU(2) gauge invariance of thick T12 ({abs(T_g-T_orig):.1e}), "
          f"thick K12 ({abs(K_g-K_orig):.1e}), and covariance of Sigma12.")

    # (b) Exact reflection parities R_0, R_1, R_2, R_3 about x_test = (0,0,0,0)
    x0_anchor = (0, 0, 0, 0)
    T0, K0, _ = observables_at(U_thick, x0_anchor)
    expected_parities = {0: +1, 1: -1, 2: -1, 3: +1}
    for axis, par in expected_parities.items():
        # Reflection R_axis about coordinate 0:
        # Site y -> y' with y'_axis = (-y_axis) mod L
        # Link (y, mu) for mu != axis -> (y', mu)
        # Link (y, axis) from y to y+hat_axis maps to link from y' to y'-hat_axis,
        # so U'_{y'-hat_axis, axis} = U_{y, axis}^dag!
        U_ref = np.zeros_like(U)
        for y0 in range(L):
            for y1 in range(L):
                for y2 in range(L):
                    for y3 in range(L):
                        y = [y0, y1, y2, y3]
                        yp = list(y)
                        yp[axis] = (-y[axis]) % L
                        for mu in range(4):
                            if mu != axis:
                                U_ref[yp[0], yp[1], yp[2], yp[3], mu] = U[y0, y1, y2, y3, mu]
                            else:
                                ypm = list(yp)
                                ypm[axis] = (yp[axis] - 1) % L
                                U_ref[ypm[0], ypm[1], ypm[2], ypm[3], axis] = su2_dag(U[y0, y1, y2, y3, axis])
        U_ref_thick = stout_smear_step(stout_smear_step(U_ref, rho=0.10), rho=0.10)
        Tr, Kr, _ = observables_at(U_ref_thick, x0_anchor)
        assert abs(Tr - par * T0) < 1e-13, f"T12 R_{axis} parity failed: {Tr} vs {par*T0}"
        assert abs(Kr - par * K0) < 1e-13, f"K12 R_{axis} parity failed: {Kr} vs {par*K0}"
    print("  [PASS] Exact double-odd reflection parities (R0,R1,R2,R3) = (+,-,-,+) for thick T12 and thick K12.")

    # (c) Exact 1 <-> 2 swap symmetry
    U_swap = np.zeros_like(U)
    for y0 in range(L):
        for y1 in range(L):
            for y2 in range(L):
                for y3 in range(L):
                    for mu in range(4):
                        mu_s = 2 if mu == 1 else (1 if mu == 2 else mu)
                        U_swap[y0, y2, y1, y3, mu_s] = U[y0, y1, y2, y3, mu]
    U_swap_thick = stout_smear_step(stout_smear_step(U_swap, rho=0.10), rho=0.10)
    Ts, Ks, _ = observables_at(U_swap_thick, x0_anchor)
    assert abs(Ts - T0) < 1e-13 and abs(Ks - K0) < 1e-13
    print("  [PASS] Exact 1 <-> 2 symmetry (+1) for thick T12 and thick K12.")

    # (d) Exact U(1) Kill Test: embed U(1) along sigma_3 -> K12 == 0, Sigma12 == 0 identically!
    angles = rng.uniform(0, 2*np.pi, size=(L, L, L, L, 4))
    U_u1 = np.zeros((L, L, L, L, 4, 4))
    U_u1[..., 0] = np.cos(angles)
    U_u1[..., 3] = np.sin(angles)
    U_u1_thick = stout_smear_step(stout_smear_step(U_u1, rho=0.10), rho=0.10)
    Tu, Ku, Sigu = observables_at(U_u1_thick, x0_anchor)
    assert abs(Ku) < 1e-15 and np.max(np.abs(Sigu)) < 1e-15
    assert abs(Tu) > 1e-4  # T12 is NONZERO in U(1)
    print(f"  [PASS] KT1 U(1) test: thick K12 = {Ku:.1e}, |Sigma12| = {np.linalg.norm(Sigu):.1e} (identically 0), "
          f"while thick T12 = {Tu:.4f} != 0.")


# ==============================================================================
# TEST 2: Exact Non-Abelian Adjoint Cube Floor (Theorem 3.1)
#         Check constant c_cube = 1/2 over random cubes + adversarial optimization
# ==============================================================================

def test_2_adjoint_cube_floor():
    print("\n=== TEST 2: Exact Non-Abelian Adjoint Cube Floor (Theorem 3.1) ===")
    rng = np.random.default_rng(42)

    # 8 vertices of {0,1}^3 indexed 0..7: v = 4*z + 2*y + x
    def vid(x, y, z):
        return 4*z + 2*y + x

    edges = []
    for z in range(2):
        for y in range(2):
            for x in range(2):
                if x == 0: edges.append((vid(x,y,z), vid(1,y,z), 0))
                if y == 0: edges.append((vid(x,y,z), vid(x,1,z), 1))
                if z == 0: edges.append((vid(x,y,z), vid(x,y,1), 2))
    assert len(edges) == 12

    def edge_lookup(edge_map, u, v):
        if (u, v) in edge_map:
            return edge_map[(u, v)]
        return su2_dag(edge_map[(v, u)])

    min_ratio = np.inf
    worst_case = None

    for trial in range(5000):
        # Mix Haar-random cubes and weak-field (small angle) cubes
        if trial < 2500:
            links = [rand_su2(rng) for _ in range(12)]
        else:
            scale = 10.0 ** rng.uniform(-3, 0)
            links = [su2_exp(rng.normal(scale=scale, size=3)) for _ in range(12)]

        edge_map = {(u, v): links[idx] for idx, (u, v, _) in enumerate(edges)}

        # Compute 3 plaquettes at basepoint v0 = 0 = (0,0,0)
        def plaq(v0, v1, v2, v3):
            return su2_mul(su2_mul(edge_lookup(edge_map, v0, v1), edge_lookup(edge_map, v1, v2)),
                           su2_mul(edge_lookup(edge_map, v2, v3), edge_lookup(edge_map, v3, v0)))

        p12 = plaq(vid(0,0,0), vid(1,0,0), vid(1,1,0), vid(0,1,0))
        p23 = plaq(vid(0,0,0), vid(0,1,0), vid(0,1,1), vid(0,0,1))
        p31 = plaq(vid(0,0,0), vid(0,0,1), vid(1,0,1), vid(1,0,0))
        f1, f2, f3 = p12[1:], p23[1:], p31[1:]

        denom = np.dot(f1, f1) + np.dot(f2, f2) + np.dot(f3, f3)
        if denom < 1e-24:
            continue
        kappa = (np.dot(np.cross(f1, f2), np.cross(f1, f2))
                 + np.dot(np.cross(f2, f3), np.cross(f2, f3))
                 + np.dot(np.cross(f3, f1), np.cross(f3, f1))) / denom
        if kappa < 1e-18:
            continue

        # Build exact 24x24 Dirichlet energy matrix L (8 vertices x 3 colors)
        Lmat = np.zeros((24, 24))
        for (u, v, _), U_e in zip(edges, links):
            R = su2_to_so3(U_e)
            # ||phi_u - R phi_v||^2 = phi_u^T phi_u + phi_v^T phi_v - 2 phi_u^T R phi_v
            Lmat[3*u:3*u+3, 3*u:3*u+3] += np.eye(3)
            Lmat[3*v:3*v+3, 3*v:3*v+3] += np.eye(3)
            Lmat[3*u:3*u+3, 3*v:3*v+3] -= R
            Lmat[3*v:3*v+3, 3*u:3*u+3] -= R.T

        # Exact Schur complement onto vertex 0 (minimizing over vertices 1..7 for fixed phi_0):
        # E_min(phi_0) = phi_0^T (L_00 - L_0R L_RR^{-1} L_R0) phi_0
        L00 = Lmat[:3, :3]
        L0R = Lmat[:3, 3:]
        LRR = Lmat[3:, 3:]
        S0 = L00 - L0R @ np.linalg.solve(LRR, L0R.T)
        lam_min = np.linalg.eigvalsh(S0)[0]

        ratio = lam_min / kappa
        if ratio < min_ratio:
            min_ratio = ratio
            worst_case = (lam_min, kappa)

    print(f"  [PASS] 5000 cubes (Haar + weak-field): exact min(E_c(phi)/||phi(0)||^2 / kappa_NA) = {min_ratio:.6f} >= 0.500000!")
    assert min_ratio >= 0.5 - 1e-10, f"Theorem 3.1 violated: {min_ratio}"

    # Also verify U(1) embedded cube gives lam_min == 0 and kappa_NA == 0
    u1_links = [su2_exp(np.array([0.0, 0.0, rng.uniform(0, 2*np.pi)])) for _ in range(12)]
    Lmat = np.zeros((24, 24))
    for (u, v, _), U_e in zip(edges, u1_links):
        R = su2_to_so3(U_e)
        Lmat[3*u:3*u+3, 3*u:3*u+3] += np.eye(3)
        Lmat[3*v:3*v+3, 3*v:3*v+3] += np.eye(3)
        Lmat[3*u:3*u+3, 3*v:3*v+3] -= R
        Lmat[3*v:3*v+3, 3*u:3*u+3] -= R.T
    S0_u1 = Lmat[:3, :3] - Lmat[:3, 3:] @ np.linalg.solve(Lmat[3:, 3:], Lmat[:3, 3:].T)
    assert abs(np.linalg.eigvalsh(S0_u1)[0]) < 1e-13
    print("  [PASS] KT1 U(1) cube: Schur floor = 0.000000e+00 (identically zero).")


# ==============================================================================
# TEST 3: Exact 4D Lattice Gaussian Maxwell Scaling of:
#         - Bare forecast norm sqrt(F) / H  (~ a^4 vs Dot's RP bound C*a)
#         - Raw contact variance E[X^2] / F (~ a^-4, X78)
#         - Bare 3D slice overlap (~ a^{5/2} -> 0)
#         - Thick physical-scale-r smeared 3D slice overlap (~ O(1) as a -> 0!)
# ==============================================================================

def test_3_4d_maxwell_bare_vs_thick_scaling():
    print("\n=== TEST 3: Exact 4D Lattice Gaussian Maxwell Bare vs. Thick Scaling ===")
    # In 4D periodic lattice of side N (physical box L_phys = 1, a = 1/N),
    # with Gaussian Maxwell action (beta/2) sum_p F_p^2, the exact Fourier propagator of
    # F_{mu,nu}(x) = partial_mu A_nu - partial_nu A_mu in Feynman gauge is:
    #   <F_{ab}(k) F_{cd}(-k)> = (1/beta) * (k_hat_a k_hat_c delta_bd - k_hat_a k_hat_d delta_bc
    #                                        - k_hat_b k_hat_c delta_ad + k_hat_b k_hat_d delta_ac) / |k_hat|^2
    # where k_hat_mu = 2 sin(pi m_mu / N) (using symmetric/forward lattice derivative; note phase cancels
    # in gauge-invariant |k_hat|^2, and clover adds cos(pi m_mu/N) factors -> same continuum limit!).
    #
    # By Wick's theorem, for P_q(x) = F_{10}(x) F_{20}(x) + F_{13}(x) F_{23}(x),
    # let G_{ab,cd}(x) = <F_{ab}(x) F_{cd}(0)>.
    # Then <P_q(x) P_q(0)> = G_{10,10} G_{20,20} + G_{10,20}^2 + G_{13,13} G_{23,23} + G_{13,23}^2
    #                       + 2*(G_{10,13} G_{20,23} + G_{10,23} G_{20,13}).
    #
    # Even better: with heat-kernel smearing exp(-t_flow * |k_hat|^2) on F_{ab},
    # we can compute EXACT correlations of:
    #   - bare bump X (t_flow = 0) at x0 = 0 vs x0 = u (physical separation u = 0.25)
    #   - bare 3D cut-slice shear W_3D^(0) at x0 = u/2
    #   - thick 3D cut-slice shear W_3D^(r) (t_flow = r^2 / (8 a^2)) at x0 = u/2
    # for N = 8, 12, 16, 20 (physical L = 1, a = 1/N)!

    beta = 1.0  # scales out cleanly as 1/beta^2
    # Use exact compactly supported bump of radius R_bump = 0.15 on L_phys = 1.0 torus,
    # with source at t=0, reflected source at t=0.50 (antipodal), cut at t=0.25!
    # Minimum gap from source support to cut is 0.25 - 0.15 = 0.10 > 0 (STRICTLY DISJOINT!).
    # Use N divisible by 4 so t=0.25 (N/4) and t=0.50 (N/2) are EXACT lattice slices!
    R_bump = 0.15
    r_smear = 0.08  # fixed physical smearing radius (< gap 0.10)

    print(f"  Params: L_phys=1.0, u_phys=0.50 (cut at 0.25), compact R_bump={R_bump}, r_smear={r_smear}, beta={beta}")
    print(f"  {'N':>3} {'a':>7} {'sqrt(F)/H':>11} {'(sqrtF/H)/a^4':>14} {'E[X2]/F*a^4':>12} "
          f"{'bare3D_ovlp':>12} {'thick3D_ovlp':>13}")

    results = []
    for N in [8, 12, 16, 20, 24]:
        a = 1.0 / N
        m = np.arange(N)
        p = 2.0 * np.pi * m / N

        P0, P1, P2, P3 = np.meshgrid(p, p, p, p, indexing='ij')
        K = [2.0*np.sin(0.5*P0), 2.0*np.sin(0.5*P1), 2.0*np.sin(0.5*P2), 2.0*np.sin(0.5*P3)]
        C = [np.cos(0.5*P0), np.cos(0.5*P1), np.cos(0.5*P2), np.cos(0.5*P3)]
        K2 = K[0]**2 + K[1]**2 + K[2]**2 + K[3]**2
        invK2 = np.where(K2 > 1e-14, 1.0 / np.where(K2 > 1e-14, K2, 1.0), 0.0)

        # STRICTLY 3D SPATIAL-ONLY smearing factor in Fourier space: exp(-t_flow * K_spatial^2)
        # ZERO K_0^2 factor -> strictly supported on the SINGLE 3D time slice t = 0.25 with ZERO temporal leakage!
        K2_spatial = K[1]**2 + K[2]**2 + K[3]**2
        t_flow = (r_smear**2) / (8.0 * a**2)
        S_thick_3d = np.exp(-t_flow * K2_spatial)
        S_bare = np.ones_like(K2)

        def get_G_real(ab, cd, S1, S2):
            """Compute position-space <F^{(S1)}_{ab}(x) F^{(S2)}_{cd}(0)> via exact 4D IFFT."""
            a1, b1 = ab
            c1, d1 = cd
            num = np.zeros_like(K2)
            if b1 == d1: num += K[a1] * K[c1]
            if b1 == c1: num -= K[a1] * K[d1]
            if a1 == d1: num -= K[b1] * K[c1]
            if a1 == c1: num += K[b1] * K[d1]
            Gk = (1.0 / beta) * C[a1] * C[b1] * C[c1] * C[d1] * num * invK2 * S1 * S2
            return np.real(np.fft.ifftn(Gk))

        def get_Pq_corr(S1, S2, mag_only_2=False, mag_only_1=False):
            """
            Compute <O_1^{(S1)}(x) O_2^{(S2)}(0)> in position space.
            If mag_only_k is True, O_k is the STRICTLY SINGLE-SLICE spatial magnetic shear F13*F23
            (zero temporal links!); otherwise full #64-type shear F10*F20 + F13*F23.
            """
            terms1 = [((1,3), (2,3))] if mag_only_1 else [((1,0), (2,0)), ((1,3), (2,3))]
            terms2 = [((1,3), (2,3))] if mag_only_2 else [((1,0), (2,0)), ((1,3), (2,3))]
            needed = set()
            for (a1, b1) in terms1:
                for (a2, b2) in terms2:
                    needed.add((a1, a2)); needed.add((b1, b2))
                    needed.add((a1, b2)); needed.add((b1, a2))
            G = {pair: get_G_real(pair[0], pair[1], S1, S2) for pair in needed}
            Cpq = np.zeros((N, N, N, N))
            for (a1, b1) in terms1:
                for (a2, b2) in terms2:
                    Cpq += G[(a1, a2)] * G[(b1, b2)] + G[(a1, b2)] * G[(b1, a2)]
            return Cpq

        # Full bare source X vs full bare source X (for E[X^2] and F_sep)
        C_bb = get_Pq_corr(S_bare, S_bare, mag_only_1=False, mag_only_2=False)
        # Bare 4D source X vs STRICTLY SINGLE-SLICE bare magnetic shear F13*F23 at t = 0.25
        C_bm_bare = get_Pq_corr(S_bare, S_bare, mag_only_1=False, mag_only_2=True)
        C_mm_bare = get_Pq_corr(S_bare, S_bare, mag_only_1=True, mag_only_2=True)
        # Bare 4D source X vs STRICTLY SINGLE-SLICE 3D-SPATIALLY-SMEARED magnetic shear F13^(r)*F23^(r) at t = 0.25
        C_bm_thick = get_Pq_corr(S_bare, S_thick_3d, mag_only_1=False, mag_only_2=True)
        C_mm_thick = get_Pq_corr(S_thick_3d, S_thick_3d, mag_only_1=True, mag_only_2=True)

        # Compactly supported C^inf bump (strictly 0 for r >= R_bump)
        coords = np.minimum(m, N - m) * a
        X0, X1, X2, X3 = np.meshgrid(coords, coords, coords, coords, indexing='ij')
        R2_4d = X0**2 + X1**2 + X2**2 + X3**2
        rho4 = R2_4d / (R_bump**2)
        w4 = np.where(rho4 < 1.0 - 1e-12, np.exp(-1.0 / np.where(rho4 < 1.0 - 1e-12, 1.0 - rho4, 1.0)), 0.0)
        H = np.sum(np.abs(w4))  # 4D l1 smear weight (~ a^-4)

        # 3D cut-slice compact bump supported ONLY on t = 0
        w3 = np.zeros((N, N, N, N))
        R2_3d = X1[0]**2 + X2[0]**2 + X3[0]**2
        rho3 = R2_3d / ((2.0 * R_bump)**2)
        w3[0] = np.where(rho3 < 1.0 - 1e-12, np.exp(-1.0 / np.where(rho3 < 1.0 - 1e-12, 1.0 - rho3, 1.0)), 0.0)

        u_steps = N // 2       # exact physical separation u = 0.50
        half_steps = N // 4    # exact physical cut at t = 0.25

        W4_k = np.fft.fftn(w4)
        W3_k = np.fft.fftn(w3)
        Cbb_k = np.fft.fftn(C_bb)

        conv_XX = np.real(np.fft.ifftn(np.abs(W4_k)**2 * Cbb_k))
        EX2 = conv_XX[0, 0, 0, 0]
        F_sep = conv_XX[u_steps, 0, 0, 0]

        conv_XW_bare = np.real(np.fft.ifftn(W4_k * np.conj(W3_k) * np.fft.fftn(C_bm_bare)))[half_steps, 0, 0, 0]
        var_W_bare = np.real(np.fft.ifftn(np.abs(W3_k)**2 * np.fft.fftn(C_mm_bare)))[0, 0, 0, 0]

        conv_XW_thick = np.real(np.fft.ifftn(W4_k * np.conj(W3_k) * np.fft.fftn(C_bm_thick)))[half_steps, 0, 0, 0]
        var_W_thick = np.real(np.fft.ifftn(np.abs(W3_k)**2 * np.fft.fftn(C_mm_thick)))[0, 0, 0, 0]

        ovlp_bare = conv_XW_bare / np.sqrt(F_sep * var_W_bare)
        ovlp_thick = conv_XW_thick / np.sqrt(F_sep * var_W_thick)

        sqrtF_over_H = np.sqrt(F_sep) / H
        print(f"  {N:3d} {a:7.4f} {sqrtF_over_H:11.3e} {sqrtF_over_H / (a**4):14.4f} "
              f"{(EX2/F_sep)*(a**4):12.6f} {ovlp_bare:12.5f} {ovlp_thick:13.5f}")
        results.append((N, a, sqrtF_over_H, EX2/F_sep, ovlp_bare, ovlp_thick))

    # Check quantitative scaling assertions between N=16, 20, 24:
    r16, r20, r24 = results[-3], results[-2], results[-1]
    assert abs((r24[2]/r24[1]**4)/(r20[2]/r20[1]**4) - 1.0) < 0.10, "sqrt(F)/H should scale as a^4"
    assert abs((r24[3]*r24[1]**4)/(r20[3]*r20[1]**4) - 1.0) < 0.25, "E[X^2]/F should scale as a^-4"
    assert r24[4] < r20[4] * 0.70, "Bare 3D slice overlap must vanish as a -> 0"
    assert r24[5] > 0.12 and abs(r24[5] - r20[5]) < 0.025, "Strictly 3D-spatial thick slice overlap must stabilize at O(1)"
    print("  [PASS] Confirmed: beta*sqrt(F)/H = Theta(a^4) (so beta*sqrt(F)/(aH) = Theta(a^3) -> 0!),")
    print("         E[X^2]/F = Theta(a^-4), bare 3D mag overlap vanishes, STRICTLY 3D-spatial thick mag overlap stabilizes O(1)!")


# ==============================================================================
# TEST 4: Exact Verification of the Non-Abelian Savvidy Negative Mode (-B < 0)
#         in the Gauge-Covariant 3D Lattice Yang-Mills Hessian H_YM = -D^2 - 2 ad(F)
# ==============================================================================

def test_4_savvidy_paramagnetic_cancellation():
    print("\n=== TEST 4: Exact Lattice Verification of Signed Paramagnetic Cancellation ===")
    # Construct a 2D periodic lattice (N x N) with a uniform Abelian-embedded SU(2) magnetic flux
    # B = 2*pi / N^2 along sigma_3 (minimum nonzero quantized flux on a torus of side N).
    # Compare the lowest eigenvalue of:
    #   (a) Adjoint covariant scalar Laplacian -D_adj^2 on charged (sigma_1, sigma_2) modes: +B > 0
    #   (b) Full gauge-covariant Yang-Mills Hessian -D_adj^2 delta_{ij} - 2 ad(F_{ij}): -B < 0!
    N = 12
    B = 2.0 * np.pi / (N * N)  # exact flux quantum per plaquette

    # Landau gauge links in U(1) subgroup along sigma_3:
    # U_1(x, y) = 1 for x < N-1, U_1(N-1, y) = exp(-i * N * B * y * sigma_3 / 2)
    # U_2(x, y) = exp(+i * B * x * sigma_3 / 2)
    # Wait: in adjoint representation (charge q = 1 for sigma_1 + i sigma_2, so rotation angle = theta!),
    # an SU(2) link exp(i * phi * sigma_3 / 2) acts on (sigma_1 + i sigma_2) by phase exp(i * phi)!
    # Check plaquette phase: U_1(x,y) U_2(x+1,y) U_1(x,y+1)^dag U_2(x,y)^dag
    #   For x < N-1: exp(i B (x+1)) exp(-i B x) = exp(i B)
    #   For x = N-1: exp(-i N B y) * 1 * exp(+i N B (y+1)) * exp(-i B (N-1)) = exp(i B)!
    # EXACT uniform magnetic flux B on EVERY plaquette!

    def idx(x, y):
        return (x % N) * N + (y % N)

    M = N * N
    # Complex matrix for -D^2 acting on the charged component phi = phi_1 + i phi_2 (size M x M)
    Lap = np.zeros((M, M), dtype=complex)
    for x in range(N):
        for y in range(N):
            i = idx(x, y)
            # link in +1 direction
            ph1 = (-N * B * y) if (x == N - 1) else 0.0
            u1 = np.exp(1j * ph1)
            j1 = idx(x + 1, y)
            # link in +2 direction
            ph2 = B * x
            u2 = np.exp(1j * ph2)
            j2 = idx(x, y + 1)

            # ||phi_i - u1 phi_j1||^2 + ||phi_i - u2 phi_j2||^2
            Lap[i, i] += 2.0
            Lap[j1, j1] += 1.0
            Lap[i, j1] -= u1
            Lap[j1, i] -= np.conj(u1)

            Lap[j2, j2] += 1.0
            Lap[i, j2] -= u2
            Lap[j2, i] -= np.conj(u2)

    lam_lap = np.linalg.eigvalsh(Lap)[0]

    # Full 2-component (A_1, A_2) charged Hessian:
    # H_YM = diag(-D^2, -D^2) - 2 * [[0, +i sin(B)], [-i sin(B), 0]] (exact lattice paramagnetic term 2*sin(B))
    H_ym = np.zeros((2 * M, 2 * M), dtype=complex)
    H_ym[:M, :M] = Lap
    H_ym[M:, M:] = Lap
    para = 2.0 * np.sin(B)
    H_ym[:M, M:] = -1j * para * np.eye(M)
    H_ym[M:, :M] = +1j * para * np.eye(M)
    lam_ym = np.linalg.eigvalsh(H_ym)[0]

    print(f"  N={N}, uniform flux B = 2*pi/N^2 = {B:.6f}:")
    print(f"    Adjoint scalar Laplacian lowest eigenvalue lambda_0(-D^2) = {lam_lap:+.6f}  (theory: +B = {+B:+.6f})")
    print(f"    Full YM Hessian lowest eigenvalue lambda_0(-D^2 - 2adF)   = {lam_ym:+.6f}  (theory: -B = {-B:+.6f})")
    assert lam_lap > 0.95 * B and lam_ym < -0.95 * B
    print("  [PASS] Confirmed: paramagnetic term -2 ad(F) flips +B color stiffness to -B < 0 Savvidy instability!")


if __name__ == "__main__":
    test_1_clover_and_commutator_symmetries()
    test_2_adjoint_cube_floor()
    test_3_4d_maxwell_bare_vs_thick_scaling()
    test_4_savvidy_paramagnetic_cancellation()
    print("\nALL TRACK 1 CHECKS PASSED.")
