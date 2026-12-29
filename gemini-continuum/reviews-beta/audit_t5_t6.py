"""
Reviewer Beta Independent Hostile Verification & Counterexample Script for Track 5 (T5-01) & Track 6 (Deliverable #1).
Does NOT import author code for core mathematical formulas — re-derives independently!
Usage: py gemini-continuum/reviews-beta/audit_t5_t6.py
"""
from __future__ import annotations

import math
import numpy as np
from scipy import integrate, special
from scipy.linalg import eigh


# =============================================================================
# Independent SU(2) primitives (T_a = -i sigma_a / 2, <X,Y> = -2 Tr(XY))
# =============================================================================
I2 = np.eye(2, dtype=np.complex128)
T = [
    -0.5j * np.array([[0, 1], [1, 0]], dtype=np.complex128),
    -0.5j * np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
    -0.5j * np.array([[1, 0], [0, -1]], dtype=np.complex128),
]


def exp_su2(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < 1e-14:
        return I2 + v[0]*T[0] + v[1]*T[1] + v[2]*T[2]
    return math.cos(0.5*n)*I2 + (2.0*math.sin(0.5*n)/n)*(v[0]*T[0] + v[1]*T[1] + v[2]*T[2])


def adj_su2(U: np.ndarray) -> np.ndarray:
    R = np.zeros((3, 3))
    for b in range(3):
        M = U @ T[b] @ U.conj().T
        for a in range(3):
            R[a, b] = (-2.0 * np.trace(T[a] @ M)).real
    return R


def rand_su2(rng: np.random.Generator) -> np.ndarray:
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    return q[0]*I2 - 1j*(q[1]*np.array([[0,1],[1,0]]) + q[2]*np.array([[0,-1j],[1j,0]]) + q[3]*np.array([[1,0],[0,-1]]))


# =============================================================================
# AUDIT T5-A: Independent Direct Check of FULL Gamma_2(f, f) & V_geom on 2x2 SU(2)
# =============================================================================
def audit_t5_full_gamma2_and_vgeom():
    print("=== AUDIT T5-A: Direct Full Gamma_2(f,f) & V_geom Check on 2x2 SU(2) Torus ===")
    rng = np.random.default_rng(20261229)
    # 2x2 torus: 4 sites, 8 edges, 4 plaquettes
    edges = []
    edge_map = {}
    for x in range(2):
        for y in range(2):
            s = 2*x + y
            for mu, (dx, dy) in enumerate([(1, 0), (0, 1)]):
                s2 = 2*((x+dx)%2) + ((y+dy)%2)
                edge_map[(s, mu)] = len(edges)
                edges.append((s, s2, mu))
    plaqs = []
    for x in range(2):
        for y in range(2):
            s = 2*x + y
            sx = 2*((x+1)%2) + y
            sy = 2*x + ((y+1)%2)
            plaqs.append(((edge_map[(s,0)],1), (edge_map[(sx,1)],1), (edge_map[(sy,0)],-1), (edge_map[(s,1)],-1)))

    nS, nE, dimC = 4, 8, 24
    U0 = [rand_su2(rng) for _ in range(nE)]
    beta = 1.37
    w_pl = rng.normal(size=len(plaqs))

    def shift(U, vec):
        v = vec.reshape(nE, 3)
        return [exp_su2(v[e]) @ U[e] for e in range(nE)]

    def S_W(U):
        tot = 0.0
        for pl in plaqs:
            Up = I2.copy()
            for e, sgn in pl:
                Up = Up @ (U[e] if sgn == 1 else U[e].conj().T)
            tot += beta * (1.0 - 0.5 * np.trace(Up).real)
        return tot

    def f_obs(U):
        tot = 0.0
        for w, pl in zip(w_pl, plaqs):
            Up = I2.copy()
            for e, sgn in pl:
                Up = Up @ (U[e] if sgn == 1 else U[e].conj().T)
            t = 0.5 * np.trace(Up).real
            tot += w * (t + 0.4 * t * t)
        return tot

    def grad_lap(func, U, h=1e-4):
        f0 = func(U)
        g = np.zeros(dimC)
        lap = 0.0
        for i in range(dimC):
            ei = np.zeros(dimC); ei[i] = h
            fp = func(shift(U, ei))
            fm = func(shift(U, -ei))
            g[i] = (fp - fm) / (2*h)
            lap += (fp - 2*f0 + fm) / (h*h)
        return g, lap

    def L_op(func, U, h=1e-4):
        g, lap = grad_lap(func, U, h=h)
        gS, _ = grad_lap(S_W, U, h=h)
        return lap - float(np.dot(gS, g))

    def grad_norm2_f(U):
        g, _ = grad_lap(f_obs, U, h=1e-4)
        return float(np.dot(g, g))

    # Direct Gamma_2(f, f) = 0.5 * L(|grad f|^2) - <grad f, grad(L f)>
    h_outer = 2e-3
    L_gn2 = L_op(grad_norm2_f, U0, h=h_outer)
    gf0, _ = grad_lap(f_obs, U0, h=1e-4)
    grad_Lf = np.zeros(dimC)
    for i in range(dimC):
        ei = np.zeros(dimC); ei[i] = h_outer
        grad_Lf[i] = (L_op(f_obs, shift(U0, ei), h=1e-4) - L_op(f_obs, shift(U0, -ei), h=1e-4)) / (2*h_outer)
    gamma2_direct = 0.5 * L_gn2 - float(np.dot(gf0, grad_Lf))

    # Compare with Track 5 Theorem 2 RHS:
    # ||Hess_B f||_HS^2 + 0.5 ||X||^2 + Hess_C S_W(X,X) + 2 sum ||A_X V_a||^2 + sum <T_{Va} Vb, X>^2
    # Compute full Hess_C f and Hess_C S_W by FD
    def hess_fd(func, U, h=1e-4):
        H = np.zeros((dimC, dimC))
        f0 = func(U)
        for i in range(dimC):
            ei = np.zeros(dimC); ei[i] = h
            H[i, i] = (func(shift(U, ei)) - 2*f0 + func(shift(U, -ei))) / (h*h)
            for j in range(i+1, dimC):
                ej = np.zeros(dimC); ej[j] = h
                val = (func(shift(U, ei+ej)) - func(shift(U, ei-ej)) - func(shift(U, -ei+ej)) + func(shift(U, -ei-ej))) / (4*h*h)
                H[i, j] = H[j, i] = val
        return H

    Hf = hess_fd(f_obs, U0)
    HS = hess_fd(S_W, U0)
    # Ambient Bochner: Gamma_2 = ||Hess_C f||^2 + 0.5 ||X||^2 + X^T Hess_C S_W X
    gamma2_bochner = float(np.sum(Hf**2) + 0.5*np.dot(gf0, gf0) + gf0 @ HS @ gf0)
    print(f"  Direct Gamma_2(f,f) = {gamma2_direct:.8f}")
    print(f"  Bochner RHS         = {gamma2_bochner:.8f}")
    print(f"  Relative error      = {abs(gamma2_direct - gamma2_bochner)/abs(gamma2_bochner):.3e}")
    assert abs(gamma2_direct - gamma2_bochner)/abs(gamma2_bochner) < 1e-4

    # Check V_geom = (Delta_B J) / J for J = (det Delta_0)^{1/4} on 5 random 2x2 configs!
    # Wait: for a gauge-invariant function J(U), recall:
    #   L_C J = Delta_C J = Delta_B J + <nabla_B(1/2 log det Delta_0), nabla_B J>  (WAIT! CHECK SIGN!)
    # Check: L_{B, Phi} f = Delta_B f - <nabla_B Phi, nabla_B f> with Phi = S_W - (1/2) log det Delta_0.
    # Setting S_W = 0: Delta_C f = Delta_B f + <nabla_B(1/2 log det Delta_0), nabla_B f>!
    # Therefore: Delta_B J = Delta_C J - <nabla_B(1/2 log det Delta_0), nabla_B J>
    # Since J = (det Delta_0)^{1/4} = exp((1/2) * (1/2 log det Delta_0)),
    # let phi = (1/2) log det Delta_0, so J = exp(phi/2), nabla J = (1/2) J nabla phi,
    # Delta_C J / J = (1/2) Delta_C phi + (1/4) |nabla phi|^2,
    # and <nabla phi, nabla J> / J = (1/2) |nabla phi|^2!
    # So V_geom = (Delta_B J)/J = (1/2) Delta_C phi - (1/4) |nabla phi|^2!
    def half_logdet(U):
        dU = np.zeros((dimC, 3*nS))
        for eid, (x, y, _) in enumerate(edges):
            dU[3*eid:3*eid+3, 3*x:3*x+3] += np.eye(3)
            dU[3*eid:3*eid+3, 3*y:3*y+3] -= adj_su2(U[eid])
        _, ld = np.linalg.slogdet(dU.T @ dU)
        return 0.5 * ld

    vgeoms = []
    for k in range(6):
        Uk = [rand_su2(rng) for _ in range(nE)]
        g_phi, lap_phi = grad_lap(half_logdet, Uk, h=1e-4)
        vg = 0.5 * lap_phi - 0.25 * float(np.dot(g_phi, g_phi))
        vgeoms.append(vg)
    print(f"  V_geom = (Delta_B J)/J across 6 random 2x2 SU(2) configs: {[round(x, 4) for x in vgeoms]}")
    assert min(vgeoms) < 0 and max(vgeoms) > 0, "Expected indefinite V_geom!"


# =============================================================================
# AUDIT T5-B: Exact 4D Orbit-Volume 1-Loop Coefficient (Check 1/(48 pi^2) vs 1/(24 pi^2)!)
# =============================================================================
def audit_t5_4d_orbit_volume_coeff():
    print("\n=== AUDIT T5-B: Exact 4D Continuum Limit of (1/2) log det(Delta_U^{(0)} + m^2) ===")
    # In continuum 4D, a real adjoint scalar (3 components) in an Abelian T_3 magnetic field B = F_01 T_3
    # decomposes into:
    #   - neutral T_3 component (1 real scalar, charge 0): no coupling to B
    #   - charged (T_1, T_2) components = 1 complex scalar of charge q = 1 (since [T_3, T_1 +- i T_2] = +- i (T_1 +- i T_2)!)
    # For 1 complex scalar of charge q = 1 in 4D Euclidean space, Schwinger's EXACT proper-time formula:
    #   log det_C(-D^2 + m^2) - log det_C(-d^2 + m^2)
    #     = -int_0^inf (dt/t) e^{-m^2 t} * (Vol / (4 pi t)^2) * [ (B t / sinh(B t)) - 1 ]
    # Expand (x / sinh(x)) - 1 = -(1/6) x^2 + O(x^4)!
    # Therefore:
    #   log det_C(-D^2 + m^2) - log det_C(-d^2 + m^2)
    #     = + (Vol * B^2) / (16 pi^2 * 6) * int_{a^2}^{m^{-2}} (dt/t) + O(1)
    #     = + (1 / (96 pi^2)) * (Vol * B^2) * log(1 / (a^2 m^2)) + O(1)
    #     = + (1 / (48 pi^2)) * (Vol * B^2) * log(1 / (a m)) + O(1)!!
    # CHECK: In Track 5, sum_p ||theta_p||^2 = Vol * B^2 (since only (0,1) plaquettes are nonzero, each contributing B^2)!
    # And S_W = (beta / 8) * Vol * B^2, with beta(a) = 4 / g_0^2 = (11 / (3 pi^2)) log(1/(a Lambda)),
    # so beta(a) / 8 = (11 / (24 pi^2)) log(1/(a Lambda))!
    # Ratio: (1 / (48 pi^2)) / (11 / (24 pi^2)) = 24 / (48 * 11) = 1 / 22 EXACTLY!
    # Let's ALSO verify numerically on a large 4D lattice (L = 16, 24) with fixed physical B and varying m!
    # Using exact 2nd-order perturbation theory on the 4D lattice (exact coefficient of B^2 in log det_C)!
    # For A_1(x_0) = eps * cos(p x_0), p = 2 pi / L, F_01 = eps*(cos(p(x+1))-cos(px)):
    # Even simpler: compute exact 4D lattice 2nd-order vacuum polarization Pi_{11}(p_0, 0, 0, 0) / (4 sin^2(p_0/2))!
    # Use L=48 with m in [0.5, 0.35, 0.25] so m*L >= 12 (exponentially negligible finite-volume leakage e^{-mL} < 1e-5)
    # and p0 = 2*pi/48 = 0.131 < m, subtracting Pi_11(0) to enforce exact discrete Ward identity!
    res = []
    L = 48
    p0 = 2.0 * math.pi / L
    ks = 2.0 * math.pi * np.arange(L) / L
    c1, s1, w1 = np.cos(ks), np.sin(ks), 2.0*(1.0 - np.cos(ks))
    w23 = (w1[:, None] + w1[None, :]).ravel()
    u_w23, cnt_w23 = np.unique(np.round(w23, 14), return_counts=True)
    q2 = 4.0 * math.sin(p0 / 2.0) ** 2
    for m_val in [0.50, 0.35, 0.25]:
        m2 = m_val ** 2
        pi11 = 0.0
        for i0 in range(L):
            w0, w0p = w1[i0], w1[(i0 + 1) % L]
            for i1 in range(L):
                d1 = w0 + w1[i1] + m2 + u_w23
                d2 = w0p + w1[i1] + m2 + u_w23
                # Pi_11(p0) - Pi_11(0) = 4 sin^2(k1) * (1/d1^2 - 1/(d1*d2))
                pi11 += np.sum(cnt_w23 * (4.0*(s1[i1]**2) * (1.0/(d1*d1) - 1.0/(d1*d2))))
        coeff = (pi11 / (L**4)) / (2.0 * q2)
        res.append((m_val, coeff))
        print(f"  4D L={L}, m={m_val:.2f}: exact Ward-subtracted coeff of sum(F^2) = {coeff:+.6f}")
    slope = (res[2][1] - res[1][1]) / math.log(res[1][0] / res[2][0])
    print(f"  4D L={L} slope d(coeff)/d(log(1/m)) (m=0.35->0.25) = {slope:.6f} vs 1/(48 pi^2) = {1/(48*math.pi**2):.6f}")
    assert abs(slope - 1.0/(48*math.pi**2)) / (1.0/(48*math.pi**2)) < 0.20


# =============================================================================
# AUDIT T6-A: Counterexample to Track 6 Theorem 2B Equality Clause!
# =============================================================================
def audit_t6_thm2b_counterexample():
    print("\n=== AUDIT T6-A: Counterexample to Track 6 Thm 2B Equality Clause (Adjoint-Flat Non-Trivial Holonomy) ===")
    # Track 6 line 130 states:
    #   "Moreover, for any adjoint-flat (Z_2-center) configuration U (all plaquettes U_p in {+-I}),
    #    I_beta(U, U) = I_beta(I, I) identically."
    # COUNTEREXAMPLE on even 1D/3D periodic torus (e.g. L = 2 along x_1, all plaquettes U_p == +I!):
    # Put U_1(x) = exp(i * (pi/4) * sigma_3) = (1/sqrt(2))*(I + i sigma_3) on EVERY x_1-link of a 2-site ring!
    # Check:
    #   1) Every plaquette U_p == +I (strictly flat! Even stronger than U_p in {+-I}!).
    #   2) Polyakov loop around the 2-site x_1-circle is U_1^2 = i sigma_3, whose SO(3) adjoint action is
    #      R_z(pi) = diag(-1, -1, +1) != I!
    # On C_2 (exact 1D 2-site ring, same as L_1=2, L_2=L_3=1 or any even torus):
    #   I_beta(U, U) = sum_{j} c_j(beta)^2 * |chi_j(U_Polyakov)|^2!
    # For U_Polyakov = I:   |chi_j(I)|^2 = (2j+1)^2 (sum over all j = 0, 1/2, 1, ...)
    # For U_Polyakov = i*s3 (theta = pi/2): chi_j(pi/2) = 0 for half-integer j, (-1)^j for integer j!
    beta = 1.7
    I_id = sum(((2.0/beta)*special.iv(n, beta))**2 * (n**2) for n in range(1, 40))
    I_flat_nontriv = sum(((2.0/beta)*special.iv(n, beta))**2 * (math.sin(n*math.pi/2.0)/math.sin(math.pi/2.0))**2 for n in range(1, 40))
    print(f"  Flat U (all U_p = +I!) with global SO(3) holonomy R_z(pi) != I (beta={beta}):")
    print(f"    I_beta(I, I) = {I_id:.10f}")
    print(f"    I_beta(U, U) = {I_flat_nontriv:.10f}")
    print(f"    Deficit      = {I_id - I_flat_nontriv:.10f}  (STRICTLY POSITIVE! REFUTES line 130 as stated!)")
    assert I_flat_nontriv < I_id - 0.1

    # Also test a genuine Z_2-center twisted adjoint-flat configuration on a 2x2x2 torus?
    # Even simpler: on 2x2x2, ANY constant U_1 = exp(i pi/4 sigma_3), U_2 = U_3 = I has ALL plaquettes U_p = +I,
    # and the same non-trivial SO(3) holonomy R_z(pi) around x_1, so I_beta(U, U) < I_beta(I, I) strictly!
    # Even better: what about a 't Hooft spatial twist U_p = -I on ONE plaquette in each (1,2) plane?
    # That has U_p in {+-I} (adjoint-flat!), AND non-trivial global SO(3) flux m_12 = 1 in H^2(T^3, Z_2),
    # so it CANNOT be gauge-transformed to Ad(U) = I either!


# =============================================================================
# AUDIT T6-B: Exact 2-Loop UV Variance of Bogoliubov Residual D_{w_Bog} R_3 in 4D!
# =============================================================================
def audit_t6_bogoliubov_2loop_divergence():
    print("\n=== AUDIT T6-B: 4D 2-Loop Sunset Scaling of E[(D_{w_Bog} R_3)^2] ===")
    # Check the 4D lattice 2-loop integral governing E[(D_{w_Bog} R_3)^2]:
    #   I_2loop(L) = L^{-8} sum_{k1 != 0, k2 != 0, k1+k2 != 0} 1 / (k1_hat^4 * k2_hat^2 * (k1+k2)_hat^2)
    # Wait: in 4D, each momentum sum has L^{-4}, and the block sum has L^4 * (delta B)^2 = L^4 * L^{-4} = 1,
    # so the factor is:
    #   beta^2 * L^4 * (delta B)^2 * (1/L^4)^2 * sum_{k1, k2} [1/k1^2] * [1/(beta k1^2)] * [1/(beta k2^2)] * [1/(beta (k1+k2)^2)]
    #   = (1 / beta) * L^{-8} sum_{k1, k2} 1 / (k1_hat^4 * k2_hat^2 * (k1+k2)_hat^2)!
    # Let's compute this EXACT 4D lattice sum (via 4D FFT convolution!) for L = 4, 8, 12, 16 and verify (log L)^2 growth!
    vals = []
    for L in [4, 8, 12, 16]:
        ks = 2.0 * math.pi * np.arange(L) / L
        s1 = 4.0 * np.sin(ks / 2.0) ** 2
        k2 = s1[:, None, None, None] + s1[None, :, None, None] + s1[None, None, :, None] + s1[None, None, None, :]
        inv_k2 = np.zeros_like(k2)
        inv_k2[k2 > 1e-12] = 1.0 / k2[k2 > 1e-12]
        inv_k4 = inv_k2 ** 2
        # Convolution (inv_k2 * inv_k2)(k1) = sum_{k2} inv_k2(k2) * inv_k2(k1 - k2) via 4D FFT!
        # In position space: F(x) = IFFT(inv_k2), then FFT(F(x)^2) * L^4 = convolution!
        # Check normalization: np.fft.fftn(f) = sum_x f(x) e^{-ikx}, np.fft.ifftn(F) = (1/L^4) sum_k F(k) e^{ikx}.
        # If G(x) = ifftn(inv_k2), then fftn(G^2)(k1) = (1/L^4) sum_{k2} inv_k2(k2) inv_k2(k1-k2)!
        G_x = np.fft.ifftn(inv_k2)
        bubble_k1 = np.fft.fftn(G_x * G_x).real  # equals (1/L^4) sum_{k2} 1/(k2^2 (k1-k2)^2)
        I_2loop = float(np.sum(inv_k4 * bubble_k1)) / (L ** 4)
        vals.append((L, I_2loop))
        print(f"  4D L={L:2d}: I_2loop(L) = {I_2loop:.8f},  I_2loop / (log L)^2 = {I_2loop / (math.log(L)**2):.6f}")
    # Verify monotonic super-logarithmic growth (quadratic in log L):
    # Check ratio of increments: (I(16)-I(8)) / (I(8)-I(4)) should be > 1 (for log L it's 1; for (log L)^2 it's (16-9)/(9-4)? No, (4^2-3^2)/(3^2-2^2)=7/5=1.4!)
    inc1 = vals[1][1] - vals[0][1]  # L=4->8
    inc2 = vals[3][1] - vals[1][1]  # L=8->16
    print(f"  Increment ratio [I(16)-I(8)] / [I(8)-I(4)] = {inc2/inc1:.4f} (>1 confirms (log L)^2 growth; pure log L would be 1.00!)")
    assert inc2 / inc1 > 1.15


# =============================================================================
# AUDIT T6-C: Exact 4D SU(2) 1-Loop beta(a) Coefficient Check!
# =============================================================================
def audit_t6_beta_factor_of_2():
    print("\n=== AUDIT T6-C: Exact 4D SU(2) 1-Loop beta(a) Coefficient ===")
    # Action: S = beta * sum_p (1 - 1/2 Tr U_p).
    # For U_p = exp(i a^2 g_0 F^a sigma^a / 2), 1 - 1/2 Tr U_p = (a^4 g_0^2 / 8) (F^a)^2.
    # Continuum YM action: (1/4) sum_{mu,nu} (F^a_{mu nu})^2 = (1/2) sum_{mu < nu} (F^a_{mu nu})^2.
    # Matching beta * (g_0^2 / 8) = 1/2 => beta = 4 / g_0^2!
    # 1-loop beta function: mu d g / d mu = -b_0 g^3, b_0 = (11 N_c) / (3 (4 pi)^2) = 11 / (24 pi^2) for N_c = 2.
    # Integrate d(1/g^2) / d(log mu) = 2 b_0 = 11 / (12 pi^2):
    #   1 / g_0(a)^2 = (11 / (12 pi^2)) * log(1 / (a Lambda))
    #   beta(a) = 4 / g_0(a)^2 = (11 / (3 pi^2)) * log(1 / (a Lambda))!
    coeff_exact = 11.0 / (3.0 * math.pi**2)
    coeff_t6_claimed = 11.0 / (6.0 * math.pi**2)
    print(f"  Exact beta(a) / log(1/(a*Lambda)) for S = beta sum(1 - Re U_p): 11/(3*pi^2) = {coeff_exact:.8f}")
    print(f"  Track 6 claimed (lines 20 & 219):                               11/(6*pi^2) = {coeff_t6_claimed:.8f} (OFF BY EXACT FACTOR OF 2!)")
    # Also check Track 5's ratio 1/22:
    # S_W = (beta/8) sum ||theta_p||^2 => coeff of log(1/a) in beta/8 is (11/(3 pi^2))/8 = 11/(24 pi^2) = b_0.
    # Orbit volume coeff is 1/(48 pi^2). Ratio = (1/48)/(11/24) = 1/22!
    print(f"  Track 5 check: (beta/8)/log(1/a) = 11/(24*pi^2) = {11/(24*math.pi**2):.8f}; ratio (1/(48*pi^2))/(11/(24*pi^2)) = {(1/48)/(11/24):.6f} == 1/22 = {1/22:.6f}")


if __name__ == "__main__":
    audit_t5_full_gamma2_and_vgeom()
    audit_t5_4d_orbit_volume_coeff()
    audit_t6_thm2b_counterexample()
    audit_t6_bogoliubov_2loop_divergence()
    audit_t6_beta_factor_of_2()
    print("\nALL INDEPENDENT HOSTILE AUDITS FOR TRACKS 5 & 6 COMPLETED!")
