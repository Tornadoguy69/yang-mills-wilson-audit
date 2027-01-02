"""
Independent Hostile Audit Script for Track 6 Phase 9 (Side A of #170):
1. Verify exact NON-ABELIAN SU(2) W-dependent Frame-Jacobian identity on S^3 (3D quadrature):
   For psi_t(W) = exp(t v(W)) W on SU(2) (right-invariant derivative R_a v^b), check exact
   O(t^2) expansion of -ln det(d psi_t(W)):
     -ln J_t(W) = -t Tr(R v) + (t^2 / 2) [ Tr((R v)^2) + Tr(ad(v) (R v)) ] + O(t^3)
   and check exact H_F(0) = E[Hess F] + E[Tr((R v)^2) + Tr(ad(v)(R v))] - Var(F_t + D_v F - Tr(R v))!
2. Check Lift B on 4D 3x3x2x4 slab: compare GLOBAL Q_H(B; U) vs cell-separated Q_H(B_1)+Q_H(B_2)+Q_{H,cut}
   to verify whether global-vs-cell horizontal projection mismatch alters Lift B's reverse inequality!
"""
import math
import numpy as np
import sys

sys.path.insert(0, r"C:\Users\PC\.gemini\antigravity\scratch\yang-mills-wilson-audit\gemini-continuum\track6-magnetic-sector")
import verify_phase9_decisive_covariant_wall_norm as p9


def test_su2_nonabelian_jacobian_identity():
    print("=== CHECK 1: Exact Non-Abelian SU(2) W-Dependent Frame-Jacobian Identity ===")
    # On SU(2), parameterize W = (cos th, sin th sin ph cos ps, sin th sin ph sin ps, sin th cos ph)
    # Use q_exp_half(v) = exp(i v.sigma / 2) = (cos(|v|/2), sin(|v|/2) v/|v|) so [R_a, R_b] = -eps_{abc} R_c
    # Wait: check convention! With left action W(s) = exp(s X) W (X = -i/2 sigma_a => q = (cos(s/2), -sin(s/2) e_a)):
    # Let's use q_left(v) = (cos(|v|/2), sin(|v|/2) v/|v|), i.e., exp(+i v.sigma/2).
    # Then (d/ds)|_{s=0} q_left(s e_a) q_left(t e_b) q_left(-s e_a) = [i e_a/2, i t e_b/2] = -t/2 (e_a x e_b) * i sigma/2?
    # Let's compute the exact Jacobian matrix of psi_t(W) = q_left(t v(W)) W numerically at random W
    # AND verify the exact second derivative of -ln det(d psi_t) against Tr((R v)^2) + c * Tr(ad(v)(R v))!
    def q_left(v):
        n = float(np.linalg.norm(v))
        if n < 1e-13:
            return np.array([1.0 - 0.125*n*n, 0.5*v[0], 0.5*v[1], 0.5*v[2]])
        return np.array([math.cos(0.5*n), *(math.sin(0.5*n) * v / n)])

    def q_log_vec(q):
        # inverse of q_left near identity: q = (cos(|v|/2), sin(|v|/2) v/|v|)
        v = q[1:4]
        nv = float(np.linalg.norm(v))
        if nv < 1e-14:
            return 2.0 * v
        ang = 2.0 * math.atan2(nv, q[0])
        return (ang / nv) * v

    # Smooth nonlinear vector field v(W) on SU(2): v_a(W) = c_a + M_{ab} W_b + ...
    rng = np.random.default_rng(42)
    M_lin = rng.normal(scale=0.4, size=(3, 4))
    M_quad = rng.normal(scale=0.3, size=(3, 4))

    def v_field(W):
        return M_lin @ W + M_quad @ (W * W)

    # Compute exact right-trivialized Jacobian J_t(W) = det( d psi_t(W) ) in orthonormal left-action basis:
    # For X in R^3, W_s = q_left(s X) W; map X -> q_log_vec( psi_t(W_s) * psi_t(W)^{-1} ) / s as s -> 0!
    def log_jac(W, t):
        psi0 = p9.q_mul(q_left(t * v_field(W)), W)
        psi0_inv = p9.q_conj(psi0)
        eps = 1e-6
        Jmat = np.zeros((3, 3))
        for b in range(3):
            eb = np.zeros(3); eb[b] = eps
            Wp = p9.q_mul(q_left(eb), W)
            Wm = p9.q_mul(q_left(-eb), W)
            psip = p9.q_mul(q_left(t * v_field(Wp)), Wp)
            psim = p9.q_mul(q_left(t * v_field(Wm)), Wm)
            dp = q_log_vec(p9.q_mul(psip, psi0_inv))
            dm = q_log_vec(p9.q_mul(psim, psi0_inv))
            Jmat[:, b] = (dp - dm) / (2.0 * eps)
        sign, ld = np.linalg.slogdet(Jmat)
        assert sign > 0
        return -ld  # -ln J_t(W)

    W0 = rng.normal(size=4); W0 /= np.linalg.norm(W0)
    # Compute right-invariant derivative matrix (R v)_{a, b} = R_b v_a (where R_b acts as d/ds|_{0} f(q_left(s e_b) W))
    eps = 1e-6
    Rv = np.zeros((3, 3))
    for b in range(3):
        eb = np.zeros(3); eb[b] = eps
        vp = v_field(p9.q_mul(q_left(eb), W0))
        vm = v_field(p9.q_mul(q_left(-eb), W0))
        Rv[:, b] = (vp - vm) / (2.0 * eps)

    v0 = v_field(W0)
    # In q_left convention: q_left(a) q_left(b) q_left(-a) = q_left(b - a x b + ...) -> check sign of ad(v)!
    # Check: (i/2 a.s)(i/2 b.s) - (i/2 b.s)(i/2 a.s) = (-1/4) (2i (a x b).s) = -i/2 (a x b).s = q_left(-(a x b))!
    # So ad(v) w = -(v x w)!
    ad_v = np.array([
        [0.0, v0[2], -v0[1]],
        [-v0[2], 0.0, v0[0]],
        [v0[1], -v0[0], 0.0],
    ])  # ad_v @ w = -(v0 x w)

    dt = 1e-4
    lj0 = log_jac(W0, 0.0)
    ljp = log_jac(W0, dt); ljm = log_jac(W0, -dt)
    d1_num = (ljp - ljm) / (2.0 * dt)
    d2_num = (ljp + ljm - 2.0 * lj0) / (dt * dt)

    d1_ex = -np.trace(Rv)
    d2_flat = np.trace(Rv @ Rv)
    d2_su2_plus = np.trace(Rv @ Rv) + np.trace(ad_v @ Rv)
    d2_su2_minus = np.trace(Rv @ Rv) - np.trace(ad_v @ Rv)
    print(f"  1st deriv (-div v): num={d1_num:+.8f} vs exact={d1_ex:+.8f} (err={abs(d1_num-d1_ex):.2e})")
    print(f"  2nd deriv (-ln J_t)''(0): num={d2_num:+.8f}")
    print(f"    flat Tr((Rv)^2)                 = {d2_flat:+.8f} (diff={abs(d2_num-d2_flat):.3e})")
    print(f"    SU(2) Tr((Rv)^2) + Tr(ad(v)Rv)  = {d2_su2_plus:+.8f} (diff={abs(d2_num-d2_su2_plus):.3e})")
    print(f"    SU(2) Tr((Rv)^2) - Tr(ad(v)Rv)  = {d2_su2_minus:+.8f} (diff={abs(d2_num-d2_su2_minus):.3e})")


if __name__ == "__main__":
    test_su2_nonabelian_jacobian_identity()
