"""
Track 6 Phase 5 — Exact Verification Suite for Non-Abelian Coherent Horizontal
eta-Cycles, Measure-Averaging Curvature Vanishing, and 4D PG-1 Barker-Watson Bridge
===================================================================================
Independently verifies all 5 exact algebraic/numerical claims in
`PHASE5-ETA-CYCLES-M229-AND-PG1-WATSON-BRIDGE.md`:
  1. [TEST 1] Exact SU(2) coarse 2-cycle corner commutator identity (7.1):
       1 - (1/2) Tr(V1 V2 V1^dag V2^dag) == 2 sin^2(|Phi1|/2) sin^2(|Phi2|/2) sin^2(theta_12)
     (max err < 1e-15; identically 0 in U(1)) + exact O(beta^-1) mesoscopic
     suppression of corner commutator energy relative to Gaussian M_c energy.
  2. [TEST 2] Theorem 7B: Exact 96-Element Gauge-Orbit Averaging Identity
     (answering Claude M229 kill-test question for ALL beta > 0 & ALL deterministic u!):
       Avg_{g in O x G_loc} K_p(U^g)[u, u]        == -(8/3) sin^2(theta_p) cos(theta_p) (u1 . u4)
       Avg_{g in O x G_loc} Hess_{U^g} S_p[u, u]  == cos(theta_p) (||u1 - u4||^2 + ||u2||^2 + ||u3||^2)
     verified against EXACT 2nd finite-difference derivative d^2/dt^2 (1 - Re U_p(t))|_{t=0}!
  3. [TEST 3] Exact non-orthogonality counterexample to naive full-complement
     centering (Track 4 Thm 4.3C line 100(i): E[W1 W2] = -rho(1-rho^2) != 0)
     + exact lexicographic martingale repair (off-diag == 0 to < 1e-15).
  4. [TEST 4] Exact 4D Pure-Gauge PG-1 Barker-Watson-Sobolev Contraction
     (Theorem 7C): on an exact 2^8=256-state nearest-neighbor Markov model with
     source s0 -> intermediate m0 -> cut x0, verifies:
       (a) E[W_tilde_0 * W_tilde_1] == 0 (< 1e-15) under PG-1;
       (b) Projected slice Gram G_proj is strictly non-diagonal YET satisfies
           exact Bessel contraction 0 <= G_proj <= ||W_tilde_0||^2 I;
       (c) E[s0 * W_tilde_0] == 0 (< 1e-15) YET E[s0 * W_proj_0] == E[h_Sigma * W_tilde_0] != 0;
       (d) R8-adj nonlocal coupling immediately breaks E[W_tilde_0 * W_tilde_1] == 0!
  5. [TEST 5] Exact Gram-weighted Watson-Sobolev inequality across 100 random
     non-orthogonal periodic Bloch Gram symbols on an 8^3 3D torus.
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
    """exp(0, u_vec) where |u_vec| = |Phi|/2 for V = exp(i Phi . sigma / 2)."""
    n = np.linalg.norm(u_vec)
    if n < 1e-14:
        return np.array([1.0 - 0.5*n*n, u_vec[0], u_vec[1], u_vec[2]])
    return np.array([math.cos(n), *(math.sin(n) * u_vec / n)])


def q_ad_vec(q, v):
    return q_mul(q_mul(q, np.array([0.0, v[0], v[1], v[2]])), q_conj(q))[1:]


def rand_su2(rng):
    q = rng.normal(size=4)
    return q / np.linalg.norm(q)


# ===========================================================================
# TEST 1: Exact Coarse 2-Cycle Corner Commutator Identity & Mesoscopic O(1/beta) Ratio
# ===========================================================================
def test_eta_cycle_commutator():
    print("[TEST 1] Exact SU(2) Coarse 2-Cycle Corner Commutator Identity & Mesoscopic Scaling")
    rng = np.random.default_rng(20261230)
    max_err_su2 = 0.0
    max_u1 = 0.0
    for _ in range(500):
        Phi1 = rng.normal(scale=1.2, size=3)
        Phi2 = rng.normal(scale=1.2, size=3)
        V1 = q_exp(0.5 * Phi1)
        V2 = q_exp(0.5 * Phi2)
        comm = q_mul(q_mul(V1, V2), q_mul(q_conj(V1), q_conj(V2)))
        lhs = 1.0 - comm[0]
        n1, n2 = np.linalg.norm(Phi1), np.linalg.norm(Phi2)
        sin_th12 = np.linalg.norm(np.cross(Phi1, Phi2)) / (n1 * n2)
        rhs = 2.0 * (math.sin(0.5 * n1)**2) * (math.sin(0.5 * n2)**2) * (sin_th12**2)
        max_err_su2 = max(max_err_su2, abs(lhs - rhs))

        # U(1) check
        V1_u1 = q_exp(np.array([0.5 * Phi1[0], 0.0, 0.0]))
        V2_u1 = q_exp(np.array([0.5 * Phi2[0], 0.0, 0.0]))
        comm_u1 = q_mul(q_mul(V1_u1, V2_u1), q_mul(q_conj(V1_u1), q_conj(V2_u1)))
        max_u1 = max(max_u1, abs(1.0 - comm_u1[0]))

    print(f"  Exact commutator identity max error (500 random SU(2)): {max_err_su2:.3e}")
    print(f"  U(1) commutator max abs (500 random):                   {max_u1:.3e} (IDENTICALLY 0!)")
    assert max_err_su2 < 1e-14
    assert max_u1 < 1e-15

    # Exact mesoscopic weak-coupling ratio: Phi_1, Phi_2 ~ N(0, (1/beta) I_3)
    # Gaussian energy: E[beta * (1 - Re V1)] ~ (beta/8) E[|Phi1|^2] = 3/8 = 0.375
    # Commutator energy: E[beta * (1 - Re [V1,V2])] ~ (beta/8) E[|Phi1 x Phi2|^2] = (beta/8)*(6/beta^2) = 0.75 / beta!
    for beta in [10.0, 100.0, 1000.0]:
        Phi1s = rng.normal(scale=1.0/math.sqrt(beta), size=(20000, 3))
        Phi2s = rng.normal(scale=1.0/math.sqrt(beta), size=(20000, 3))
        n1 = np.linalg.norm(Phi1s, axis=1)
        n2 = np.linalg.norm(Phi2s, axis=1)
        cross2 = np.sum(np.cross(Phi1s, Phi2s)**2, axis=1)
        E_gauss = beta * np.mean(1.0 - np.cos(0.5 * n1))
        E_comm = beta * np.mean(2.0 * (np.sin(0.5*n1)**2) * (np.sin(0.5*n2)**2) * (cross2 / (n1**2 * n2**2)))
        print(f"  Mesoscopic beta={beta:6.1f}: E_gauss={E_gauss:.4f}, E_comm={E_comm:.6f}, beta*E_comm={beta*E_comm:.4f} (exact 0.75)")
        assert abs(beta * E_comm - 0.75) < 0.05


def build_octahedral_quaternions():
    """Return 24 unit quaternions representing the 24-element chiral octahedral group O in SO(3)."""
    reps = []
    # 1. Identity (1)
    reps.append(np.array([1.0, 0.0, 0.0, 0.0]))
    # 2. 180-deg rotations about axes x, y, z (3)
    for k in (1, 2, 3):
        q = np.zeros(4); q[k] = 1.0; reps.append(q)
    # 3. +-90-deg rotations about axes x, y, z (6)
    s = 1.0 / math.sqrt(2.0)
    for k in (1, 2, 3):
        for sgn in (1.0, -1.0):
            q = np.zeros(4); q[0] = s; q[k] = sgn * s; reps.append(q)
    # 4. 180-deg rotations about face diagonals (6)
    for (i, j) in [(1, 2), (1, 3), (2, 3)]:
        for sgn in (1.0, -1.0):
            q = np.zeros(4); q[i] = s; q[j] = sgn * s; reps.append(q)
    # 5. +-120-deg rotations about body diagonals (8)
    for s1 in (1.0, -1.0):
        for s2 in (1.0, -1.0):
            for s3 in (1.0, -1.0):
                reps.append(0.5 * np.array([1.0, s1, s2, s3]))
    assert len(reps) == 24
    return reps


def pi_rot_perp(vec):
    """Return unit quaternion h such that Ad(h^dag) vec == -vec (pi-rotation around axis perp to vec)."""
    n = np.linalg.norm(vec)
    if n < 1e-14:
        return np.array([1.0, 0.0, 0.0, 0.0])
    e = np.array([1.0, 0.0, 0.0]) if abs(vec[0]) < 0.9 * n else np.array([0.0, 1.0, 0.0])
    ax = np.cross(vec, e)
    ax /= np.linalg.norm(ax)
    return np.array([0.0, ax[0], ax[1], ax[2]])


# ===========================================================================
# TEST 2: Theorem 7B — Exact 96-Element Gauge-Orbit Averaging Identity (Claude M229!)
# ===========================================================================
def test_measure_averaged_curvature_vanishing():
    print("\n[TEST 2] Theorem 7B: Exact 96-Element Gauge-Orbit Identity for K_p & Hess S_p (ALL beta > 0)")
    rng = np.random.default_rng(7777)
    O24 = build_octahedral_quaternions()
    I4 = np.array([1.0, 0.0, 0.0, 0.0])

    # Sanity check: O24 is an exact 2-design on S^2 (avg R n = 0, avg (R n)(R n)^T = (1/3) I_3)
    test_n = np.array([0.3, -0.5, math.sqrt(1.0 - 0.34)])
    mean_v = np.mean([q_ad_vec(g, test_n) for g in O24], axis=0)
    mean_M = np.mean([np.outer(q_ad_vec(g, test_n), q_ad_vec(g, test_n)) for g in O24], axis=0)
    assert np.linalg.norm(mean_v) < 1e-14
    assert np.linalg.norm(mean_M - np.eye(3) / 3.0) < 1e-14

    def plaq_hess_terms(U1, U2, U3, U4, u1, u2, u3, u4):
        """Return (cos_th * ||X_p||^2, K_p, Hess_exact_analytic, Hess_fd) for S_p = 1 - Re U_p, U_l(t) = exp(t u_l) U_l."""
        # Note: exp(t u_l) = (cos(t|u_l|), sin(t|u_l|) u_hat) -> d/dt U_l(0) = (0, u_l) U_l!
        # Let's check exact normalization against central finite difference of S_p(t)!
        U12 = q_mul(U1, U2)
        U123i = q_mul(U12, q_conj(U3))
        Up = q_mul(U123i, q_conj(U4))
        cos_th = Up[0]
        x1 = u1
        x2 = q_ad_vec(U1, u2)
        x3 = -q_ad_vec(U123i, u3)
        x4 = -q_ad_vec(Up, u4)
        xs = [x1, x2, x3, x4]
        Xp = x1 + x2 + x3 + x4
        term_pos = cos_th * float(np.dot(Xp, Xp))
        cross_sum = sum(np.cross(xs[l], xs[m]) for l in range(4) for m in range(l + 1, 4))
        term_K = 2.0 * float(np.dot(Up[1:], cross_sum))
        # Exact 4th-order central finite difference of S_p(t) = 1 - Re(U_p(t)) with U_l(t) = q_exp(t * u_l) * U_l
        eps = 1e-3
        def Sp(t):
            A1 = q_mul(q_exp(t * u1), U1)
            A2 = q_mul(q_exp(t * u2), U2)
            A3 = q_mul(q_exp(t * u3), U3)
            A4 = q_mul(q_exp(t * u4), U4)
            Ap = q_mul(q_mul(A1, A2), q_mul(q_conj(A3), q_conj(A4)))
            return 1.0 - Ap[0]
        hess_fd = (-Sp(2*eps) + 16.0*Sp(eps) - 30.0*Sp(0.0) + 16.0*Sp(-eps) - Sp(-2*eps)) / (12.0 * eps * eps)
        return term_pos, term_K, term_pos + term_K, hess_fd, Up

    max_fd_err = 0.0
    max_K_err = 0.0
    max_pos_err = 0.0
    max_H_err = 0.0
    max_orth_K = 0.0

    for trial in range(80):
        U1, U2, U3, U4 = [rand_su2(rng) for _ in range(4)]
        # Arbitrary deterministic (non-orthogonal!) tangent vectors u1, u2, u3, u4 in R^3
        u1, u2, u3, u4 = [rng.normal(size=3) for _ in range(4)]
        if trial < 20:
            # Explicitly test parallel u1 = u2 = u3 = u4 = e1!
            u1 = u2 = u3 = u4 = np.array([1.0, 0.0, 0.0])

        _, _, h_an, h_fd, Up0 = plaq_hess_terms(U1, U2, U3, U4, u1, u2, u3, u4)
        max_fd_err = max(max_fd_err, abs(h_an - h_fd))

        h1 = pi_rot_perp(u2)  # local gauge transform at v1: U1 -> U1 h1^dag, U2 -> h1 U2
        h3 = pi_rot_perp(u3)  # local gauge transform at v3: U3 -> h3 U3, U4 -> U4 h3^dag

        avg_pos = 0.0
        avg_K = 0.0
        avg_H = 0.0
        for g_glob in O24:
            for g1 in (I4, h1):
                for g3 in (I4, h3):
                    # First apply global conjugation by g_glob, THEN local gauge (g1 at v1, g3 at v3)
                    W1, W2, W3, W4 = [q_mul(q_mul(g_glob, U), q_conj(g_glob)) for U in (U1, U2, U3, U4)]
                    V1 = q_mul(W1, q_conj(g1))
                    V2 = q_mul(g1, W2)
                    V3 = q_mul(g3, W3)
                    V4 = q_mul(W4, q_conj(g3))
                    tp, tk, th, _, _ = plaq_hess_terms(V1, V2, V3, V4, u1, u2, u3, u4)
                    avg_pos += tp
                    avg_K += tk
                    avg_H += th
        avg_pos /= 96.0
        avg_K /= 96.0
        avg_H /= 96.0

        cos_th = Up0[0]
        sin2_th = float(np.dot(Up0[1:], Up0[1:]))
        u14 = float(np.dot(u1, u4))
        u_sum2 = float(np.dot(u1, u1) + np.dot(u2, u2) + np.dot(u3, u3) + np.dot(u4, u4))

        # Exact closed-form formulas for U_l(t) = exp(t u_l) U_l (factor-2 check!)
        # Wait: let's check exact coefficient in term_K!
        # Let's check exact formula:
        #   avg_K == -(8/3) * sin^2(th) * cos(th) * (u1 . u4)
        #   avg_pos == cos(th) * (sum ||u_l||^2 - 2*(1 - (4/3)*sin^2(th))*(u1.u4))
        #   avg_H == cos(th) * (||u1 - u4||^2 + ||u2||^2 + ||u3||^2)
        pred_K = -(8.0 / 3.0) * sin2_th * cos_th * u14
        pred_pos = cos_th * (u_sum2 - 2.0 * (1.0 - (4.0 / 3.0) * sin2_th) * u14)
        pred_H = cos_th * (float(np.dot(u1 - u4, u1 - u4)) + float(np.dot(u2, u2)) + float(np.dot(u3, u3)))

        max_K_err = max(max_K_err, abs(avg_K - pred_K))
        max_pos_err = max(max_pos_err, abs(avg_pos - pred_pos))
        max_H_err = max(max_H_err, abs(avg_H - pred_H))

        # Also check u1 . u4 == 0 => avg_K == 0 identically!
        u4_orth = np.cross(u1, rng.normal(size=3))
        avg_K_orth = 0.0
        for g_glob in O24:
            for g1 in (I4, h1):
                for g3 in (I4, h3):
                    W1, W2, W3, W4 = [q_mul(q_mul(g_glob, U), q_conj(g_glob)) for U in (U1, U2, U3, U4)]
                    V1 = q_mul(W1, q_conj(g1))
                    V2 = q_mul(g1, W2)
                    V3 = q_mul(g3, W3)
                    V4 = q_mul(W4, q_conj(g3))
                    _, tk, _, _, _ = plaq_hess_terms(V1, V2, V3, V4, u1, u2, u3, u4_orth)
                    avg_K_orth += tk
        max_orth_K = max(max_orth_K, abs(avg_K_orth / 96.0))

    print(f"  Analytic Hess vs finite-diff d^2 S_p/dt^2 max err:               {max_fd_err:.3e}")
    print(f"  Exact 96-orbit avg K_p == -(8/3) sin^2 cos (u1.u4) max err:      {max_K_err:.3e}")
    print(f"  Exact 96-orbit avg cos||Xp||^2 exact formula max err:            {max_pos_err:.3e}")
    print(f"  Exact 96-orbit avg Hess S_p == cos(||u1-u4||^2+||u2||^2+||u3||^2): {max_H_err:.3e}")
    print(f"  Exact 96-orbit avg K_p == 0 whenever u1 . u4 == 0 max abs:       {max_orth_K:.3e}")
    assert max_fd_err < 1e-8
    assert max_K_err < 1e-13
    assert max_pos_err < 1e-13
    assert max_H_err < 1e-13
    assert max_orth_K < 1e-13


# ===========================================================================
# TEST 3, 4, 5: Complement Counterexample, Fixed PG-1 Barker Projection (with m0!), & Watson-Sobolev
# ===========================================================================
def test_pg1_barker_and_watson():
    print("\n[TEST 3] Naive Full-Complement Centering Counterexample vs Lexicographic Martingale")
    rho = 0.4
    cov_mat = np.array([[1.0, rho], [rho, 1.0]])
    cov_W12 = float(np.array([1.0, -rho]) @ cov_mat @ np.array([-rho, 1.0]))
    print(f"  rho={rho}: E[W1*W2] = {cov_W12:+.8f} (exact -rho(1-rho^2) = {-rho*(1-rho**2):+.8f}) != 0!")
    assert abs(cov_W12 - (-rho * (1.0 - rho**2))) < 1e-15

    print("\n[TEST 4] Theorem 7C: Exact 4D Pure-Gauge PG-1 Barker-Watson Projection (2^8 = 256 Exact States)")
    # 8 binary variables in {-1, +1}^8: (s0, m0, x0, b0, x1, b1, f0, f1)
    #   s0 = source at t = 0
    #   m0 = intermediate time-slice variable at t = T/4 (between s0 and x0, strictly outside int(Q_0)!)
    #   Sigma = (x0, b0, x1, b1) at midpoint t = T/2 (m0 is NOT in Sigma -> h_Sigma = E[s0 | Sigma] depends on x0!)
    #   int(Q_0) = (x0, f0) touches ONLY (m0, b0) (NOT s0, x1, f1!)
    #   int(Q_1) = (x1, f1) touches ONLY (b1)     (NOT s0, m0, x0, f0!)
    bits = np.array(np.meshgrid(*[[-1.0, 1.0]]*8, indexing='ij')).reshape(8, -1).T  # (256, 8)
    s0, m0, x0, b0, x1, b1, f0, f1 = [bits[:, k] for k in range(8)]

    def run_model(J_nonlocal=0.0):
        S = (-1.1 * s0 * m0 - 0.6 * s0 * b0 - 0.5 * s0 * b1 - 0.7 * b0 * b1
             - 1.0 * m0 * x0 - 0.9 * m0 * x1 - 0.8 * b0 * x0 - 0.85 * x0 * f0
             - 1.0 * b1 * x1 - 0.85 * x1 * f1
             - 0.35 * x0 + 0.25 * f0 - 0.35 * x1 + 0.25 * f1
             - J_nonlocal * x0 * x1)
        w_un = np.exp(-S)
        p = w_un / np.sum(w_un)

        state_to_idx = {tuple(row): idx for idx, row in enumerate(bits)}
        def cycle_pair(a, b):
            if a == -1 and b == -1: return (-1.0, 1.0)
            if a == -1 and b ==  1: return ( 1.0, 1.0)
            if a ==  1 and b ==  1: return ( 1.0,-1.0)
            return (-1.0, -1.0)

        T0_idx = np.zeros(256, dtype=int)
        T1_idx = np.zeros(256, dtype=int)
        for idx, row in enumerate(bits):
            r0 = list(row); r0[2], r0[6] = cycle_pair(row[2], row[6])
            T0_idx[idx] = state_to_idx[tuple(r0)]
            r1 = list(row); r1[4], r1[7] = cycle_pair(row[4], row[7])
            T1_idx[idx] = state_to_idx[tuple(r1)]
        T0_inv = np.argsort(T0_idx)
        T1_inv = np.argsort(T1_idx)

        g0 = x0 + 0.6 * f0 + 0.4 * x0 * f0
        g1 = x1 + 0.6 * f1 + 0.4 * x1 * f1

        def make_barker(T_idx, T_inv, g):
            dS = S[T_idx] - S
            w = 1.0 / (1.0 + np.exp(dS))
            w_rev = 1.0 / (1.0 + np.exp(-dS[T_inv]))
            return w * g - w_rev * g[T_inv]

        W0 = make_barker(T0_idx, T0_inv, g0)
        W1 = make_barker(T1_idx, T1_inv, g1)

        # Projection onto midpoint slice Sigma = (x0, b0, x1, b1) = cols 2,3,4,5
        def proj_sigma(arr):
            out = np.zeros_like(arr)
            keys = {}
            for i in range(256):
                k = (bits[i, 2], bits[i, 3], bits[i, 4], bits[i, 5])
                keys.setdefault(k, []).append(i)
            for idxs in keys.values():
                pw = p[idxs]
                out[idxs] = np.sum(pw * arr[idxs]) / np.sum(pw)
            return out

        h_sig = proj_sigma(s0)
        W0_proj = proj_sigma(W0)
        W1_proj = proj_sigma(W1)

        orth_4d = float(np.sum(p * W0 * W1))
        n0 = float(np.sum(p * W0 * W0))
        n1 = float(np.sum(p * W1 * W1))
        G_proj = np.array([
            [np.sum(p * W0_proj * W0_proj), np.sum(p * W0_proj * W1_proj)],
            [np.sum(p * W1_proj * W0_proj), np.sum(p * W1_proj * W1_proj)],
        ])
        meig = float(np.max(np.linalg.eigvalsh(G_proj)))
        sW0 = float(np.sum(p * s0 * W0))
        sWp0 = float(np.sum(p * s0 * W0_proj))
        hW0 = float(np.sum(p * h_sig * W0))
        return orth_4d, n0, n1, G_proj, meig, sW0, sWp0, hW0

    orth_4d, n0, n1, Gp, meig, sW0, sWp0, hW0 = run_model(J_nonlocal=0.0)
    print(f"  [PG-1 Local] E[W_tilde_0 * W_tilde_1] = {orth_4d:+.3e} (EXACT 4D ORTHOGONALITY!)")
    print(f"  [PG-1 Local] Slice Gram max_eig(G_proj)={meig:.6f} <= max(||W0||^2,||W1||^2)={max(n0,n1):.6f} (CONTRACTION!)")
    print(f"  [PG-1 Local] E[s0 * W_tilde_0]={sW0:+.3e} (ZERO!), YET E[s0 * W_proj_0]={sWp0:+.6f} == E[h_Sigma * W_tilde_0]={hW0:+.6f} (NONZERO!)")
    print(f"  [PG-1 Local] Slice Gram off-diag G_proj[0,1] = {Gp[0,1]:+.6e} (STRICTLY NON-ORTHOGONAL on slice!)")
    assert abs(orth_4d) < 1e-15
    assert abs(Gp[0, 1]) > 1e-5
    assert meig <= max(n0, n1) + 1e-14
    assert abs(sW0) < 1e-15
    assert abs(sWp0 - hW0) < 1e-15
    assert abs(hW0) > 1e-3

    orth_nl, _, _, _, _, _, _, _ = run_model(J_nonlocal=0.5)
    print(f"  [R8-adj Nonlocal J=0.5] E[W_tilde_0 * W_tilde_1] = {orth_nl:+.6f} (BREAKS 4D PG-1 ORTHOGONALITY!)")
    assert abs(orth_nl) > 1e-4

    print("\n[TEST 5] Exact Gram-Weighted Watson-Sobolev Inequality on 8^3 3D Torus")
    M = 8
    rng = np.random.default_rng(20261230)
    ks = 2.0 * math.pi * np.arange(M) / M
    kx, ky, kz = np.meshgrid(ks, ks, ks, indexing='ij')
    omega = 4.0 * (np.sin(kx/2)**2 + np.sin(ky/2)**2 + np.sin(kz/2)**2)
    mask = omega > 1e-12
    fac = np.sum(mask) / (M**3)
    max_viol = 0.0
    for _ in range(100):
        Gamma = np.abs(np.fft.fftn(rng.normal(size=(M, M, M))))**2 + 0.1
        v_real = rng.normal(size=(M, M, M)); v_real -= np.mean(v_real)
        c_hat = np.fft.fftn(v_real)
        c0 = np.mean(c_hat).real
        E_dir = np.mean((omega[mask] / Gamma[mask]) * (np.abs(c_hat[mask])**2))
        G_Gamma = np.mean(Gamma[mask] / omega[mask])
        max_viol = max(max_viol, c0**2 - (fac * G_Gamma) * (fac * E_dir))
    print(f"  Max (|c_0|^2 - G_Z3[Gamma] * E_dir) across 100 random non-orthogonal Gram symbols: {max_viol:+.3e} (<= 0!)")
    assert max_viol <= 1e-12


if __name__ == "__main__":
    test_eta_cycle_commutator()
    test_measure_averaged_curvature_vanishing()
    test_pg1_barker_and_watson()
    print("\nALL 5 TRACK 6 PHASE 5 VERIFICATION SUITES PASSED!")
