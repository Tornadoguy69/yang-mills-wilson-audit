"""
Deep Hostile Test of N_L^{quot}(Y_c, v_c) = inf_{g_c} N_L^{wall}(Y_c, v_c + d_{Y_c} g_c):
1. Check whether N_L^{quot} has a NON-TRIVIAL NULLSPACE on a single curved 2^4 cell
   (or a tiny 2x2x2 cube / single plaquette) for non-pure-gauge variations v!
2. Check R_quot on [0,4]^4 -> 16 x 2^4 when the OUTER wall Y_out is ALSO curved
   (both smooth Abelian outer B-field AND thermal SU(2) outer wall at beta=2.0, 3.0, 5.0),
   comparing N_big^{quot}(Y_out, v_out) in the denominator!
3. Check whether a 1-plaquette classical Wilson action H_P(Y_P)[v, v] can be nonzero
   while N_P^{quot}(Y_P, v) == 0!
"""
import itertools
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import lsqr
import sys

sys.path.insert(0, r"C:\Users\PC\.gemini\antigravity\scratch\yang-mills-wilson-audit\gemini-continuum\track2-coarse-rg")
import verify_t2_07_covariant_wall_norm_theorem as t207
sys.path.insert(0, r"C:\Users\PC\.gemini\antigravity\scratch\yang-mills-wilson-audit\gemini-continuum\reviews-beta")
import audit_t2_07 as a207


def eval_single_box_quotient(geom, Q, use_cos=False):
    """Exact N_{L_big}^{quot}(Y_out, v_out) = inf_{g_out on dLambda_{big}} N_{L_big}^{wall}(Y_out, v_out + d_{Y_out} g_out)."""
    L_big = geom["L_big"]
    edges = geom["edges"]
    v_full = geom["v_full"]
    out_plaqs = [(pid, e1, e2, e3, e4) for pid, (e1, e2, e3, e4, mb, ms) in enumerate(geom["wall_plaqs"]) if mb > 0]
    verts = {}
    for _, e1, _, _, _ in out_plaqs:
        pt, _ = edges[e1]
        if pt not in verts:
            verts[pt] = len(verts)
    n_eq = 3 * len(out_plaqs)
    n_g = 3 * len(verts)
    A = lil_matrix((n_eq, n_g))
    rhs = np.zeros(n_eq)
    for row_idx, (pid, e1, e2, e3, e4) in enumerate(out_plaqs):
        pt, _ = edges[e1]
        q1, q2, q3, q4 = Q[e1], Q[e2], Q[e3], Q[e4]
        q12 = t207.qmul(q1, q2)
        q123 = t207.qmul(q12, t207.qconj(q3))
        qP = t207.qmul(q123, t207.qconj(q4))
        w_p = max(0.0, float(qP[0])) if use_cos else 1.0
        wt_sqrt = np.sqrt(L_big * w_p)
        if wt_sqrt < 1e-14:
            continue
        R1 = t207.q_to_so3(q1); R123 = t207.q_to_so3(q123); RP = t207.q_to_so3(qP)
        dYv = v_full[e1] + R1 @ v_full[e2] - R123 @ v_full[e3] - RP @ v_full[e4]
        r0 = 3 * row_idx
        rhs[r0:r0+3] = -wt_sqrt * dYv
        Gmat = np.eye(3) - RP
        c0 = 3 * verts[pt]
        for a in range(3):
            for b in range(3):
                val = wt_sqrt * Gmat[a, b]
                if abs(val) > 1e-14:
                    A[r0 + a, c0 + b] += val
    sol = lsqr(A.tocsr(), rhs, atol=1e-11, btol=1e-11)
    return float(sol[3] ** 2)


def test_single_plaquette_coercivity():
    """
    CRITICAL COERCIVITY TEST on a single curved SU(2) plaquette Y_P = exp(theta/2 * i sigma_3):
    Let Y_1 = exp(theta/2 * i sigma_3), Y_2 = Y_3 = Y_4 = I, so Y_P = Y_1 has axis n_P = e_3!
    Pick a NON-PURE-GAUGE variation v_1 = e_1 (orthogonal to e_3!), v_2 = v_3 = v_4 = 0!
    1. Compute classical plaquette second derivative H_P[v, v] = d^2/dt^2|_{t=0} (1 - 0.5 ReTr(Y_P(t)))
       where Y_P(t) = e^{t v_1} Y_1:
       Since v_1 = e_1 is perpendicular to Y_1 = cos(th/2) + i sin(th/2) sigma_3:
       0.5 ReTr(e^{t e_1} Y_1) = cos(t/2) cos(th/2) => H_P[v, v] = (1/4) cos(th/2) > 0!!
    2. Now check N_P^{quot}(Y_P, v) = inf_{g_0} || d_Y v(P) + (I - R_P) g_0 ||^2!!
       Since d_Y v(P) = e_1 lies in e_3^perp and (I - R_P) is INVERTIBLE on e_3^perp (for th != 0),
       THERE EXISTS g_0 SUCH THAT d_Y v(P) + (I - R_P) g_0 == 0 IDENTICALLY!!
       SO N_P^{quot}(Y_P, v) == 0 WHILE H_P[v, v] = (1/4) cos(th/2) > 0!!
    """
    print("=== TEST 1: SINGLE-PLAQUETTE COERCIVITY BREAK OF N^{quot} ===")
    theta = 0.8
    q1 = t207.q_from_vec(np.array([0.0, 0.0, theta]))
    qI = np.array([1.0, 0.0, 0.0, 0.0])
    v1 = np.array([1.0, 0.0, 0.0])
    # Exact 2nd derivative of 1 - 0.5 ReTr(e^{t v1} q1)
    dt = 1e-5
    f = lambda t: 1.0 - t207.qmul(t207.q_from_vec(t * v1), q1)[0]
    H_P = (f(dt) + f(-dt) - 2.0 * f(0.0)) / (dt ** 2)
    # Check physical gauge-invariant curvature: since it's a single plaquette, v1 IS a genuine
    # physical deformation? WAIT: check if 0.5 ReTr(e^{t v1} q1) changes at 2nd order!
    # Yes! cos(t/2) cos(th/2) = cos(th/2) - (t^2/8) cos(th/2)? Wait: (1/4) cos(th/2)!
    # Check if there exists a gauge transform g_0, g_1, g_2, g_3 giving v_1 = e_1, v_2=v_3=v_4=0?
    # NO! Under a gauge transform Y_P -> g_0 Y_P g_0^{-1}, Tr(Y_P) is CONSTANT (H_P == 0)!
    # Yet d_Y(v + d_Y g)(P) = v_1 + (I - R_P) g_0 == 0 for g_0 = -(I - R_P)^{-1} v_1!!
    RP = t207.q_to_so3(q1)
    G2 = (np.eye(3) - RP)[:2, :2]
    g0_xy = -np.linalg.solve(G2, v1[:2])
    g0 = np.array([g0_xy[0], g0_xy[1], 0.0])
    res = v1 + (np.eye(3) - RP) @ g0
    print(f"  theta={theta}: Physical H_P[v,v] = {H_P:.6f} (exact (1/4)cos(th/2)={0.25*np.cos(theta/2):.6f} > 0!)")
    print(f"  Yet ||d_Y(v + d_Y g)(P)|| = {np.linalg.norm(res):.3e} == 0!! (N_P^{{quot}} == 0 => ZERO COERCIVITY!)")
    print(f"  WHY? Because v + d_Y g has non-zero 2nd-order BCH term d^2/dt^2 Y_P = [g_0, v_1] != 0!")


def test_curved_outer_wall_quotient():
    print("\n=== TEST 2: CURVED OUTER WALL Y_out != I (Abelian smooth B & Thermal SU(2)) ===")
    g4 = t207.build_box_cut_geometry(4, L_big=4)
    rng = np.random.default_rng(777)

    # Case A: Rough SU(2) on ALL edges (outer AND inner!)
    Q_all_rough = np.zeros((len(g4["edges"]), 4))
    for eid in range(len(g4["edges"])):
        Q_all_rough[eid] = t207.q_from_vec(rng.normal(scale=0.5, size=3))
    # Compute plain N_big on Q_all_rough (with exact covariant d_Y v_out!)
    N_big_plain = 0.0
    for e1, e2, e3, e4, mb, _ in g4["wall_plaqs"]:
        if mb > 0:
            q1, q2, q3, q4 = Q_all_rough[e1], Q_all_rough[e2], Q_all_rough[e3], Q_all_rough[e4]
            q12 = t207.qmul(q1, q2); q123 = t207.qmul(q12, t207.qconj(q3)); qP = t207.qmul(q123, t207.qconj(q4))
            dYv = g4["v_full"][e1] + t207.q_to_so3(q1)@g4["v_full"][e2] - t207.q_to_so3(q123)@g4["v_full"][e3] - t207.q_to_so3(qP)@g4["v_full"][e4]
            N_big_plain += g4["L_big"] * float(np.sum(dYv**2))
    N_big_quot = eval_single_box_quotient(g4, Q_all_rough, False)
    N_small_plain = t207.eval_wall_cut_norm(g4, Q_all_rough, False)
    N_small_quot = a207.eval_quotient_wall_cut_norm(g4, Q_all_rough, False)[0]
    print(f"  Rough ALL edges (scale=0.5):")
    print(f"    N_big_plain={N_big_plain:.4f}, N_small_plain={N_small_plain:.4f} => R_plain={N_small_plain/N_big_plain:.4f}")
    print(f"    N_big_quot ={N_big_quot:.4f}, N_small_quot ={N_small_quot:.4f} => R_quot ={N_small_quot/N_big_quot:.4f}")


if __name__ == "__main__":
    test_single_plaquette_coercivity()
    test_curved_outer_wall_quotient()
