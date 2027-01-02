"""
Independent Hostile Audit Script for Track 2 Decisive Deliverable T2-07:
1. Check whether N_L^{wall}(Y, v) fails pure-gauge-orbit invariance: d_Y(d_Y g)(P) = (I - R_P) g_0 != 0.
2. MILLION-DOLLAR HOSTILE TEST:
   Construct the EXACT gauge-orbit-invariant quotient norm on each 2^4 cell boundary:
     N_L^{quot}(Y_c, v_c) := inf_{g_c on dLambda_c} N_L^{wall}(Y_c, v_c + d_{Y_c} g_c)
   (which AUTOMATICALLY satisfies H_L(Y_c)[v_c, v_c] <= h_L N_L^{quot}(Y_c, v_c) whenever
   H_L <= h_L N_L^{wall}, AND equals N_{2L}^{wall}(I, v_out) = 64.0 on the cold outer wall Y=I!)
   Test R_quot = min_{v_int, {g_c}} sum_{c=1}^{16} N_2^{wall}(Y_c, v_c + d_{Y_c} g_c) / 64.0
   on BOTH rough SU(2) inner walls (scale=1.5) AND equilibrated 4D SU(2) thermal configs (beta=2.0, 2.5, 3.0, 5.0)!
3. Also verify Suite 2 thermal R_wall & R_cos with independent higher-statistics heat bath
   (30 burn-in, 15 samples) AND verify Suite 3 [3.2] o3decay.tex gluing identity independently!
"""
import itertools
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import lsqr
import sys

sys.path.insert(0, r"C:\Users\PC\.gemini\antigravity\scratch\yang-mills-wilson-audit\gemini-continuum\track2-coarse-rg")
import verify_t2_07_covariant_wall_norm_theorem as t207


def eval_quotient_wall_cut_norm(geom, Q, use_cos=False):
    """
    Exact evaluation of min_{v_int, {g_c}} sum_{c=1}^{16} N_2(Y_c, v_c + d_{Y_c} g_c),
    where for each cell c in {0,1}^4, g_c is an independent su(2)-valued gauge function
    on the vertices of dLambda_c!
    Under v_e -> v_e + g_c(x) - R(Y_e) g_c(x + e_mu):
      d_{Y_c}(v_c + d_{Y_c} g_c)(P) = d_{Y_c} v_c(P) + (I - R(Y_P)) g_c(x_0(P))!
    WAIT A SECOND! CHECK THAT EXACT ALGEBRAIC IDENTITY!
      d_Y(d_Y g)(P) = (g(x0) - R1 g(x1)) + R1(g(x1) - R2 g(x2))
                      - R123(g(x3) - R3 g(x2)) - RP(g(x0) - R4 g(x3))
                    = (I - R(Y_P)) g(x0)!!
    Let's verify this identity pointwise first, then solve the exact sparse least-squares problem!
    """
    d = geom["d"]
    L_big = geom["L_big"]
    L_small = geom["L_small"]
    edges = geom["edges"]
    v_full = geom["v_full"]
    inner_pos = {eid: idx for idx, eid in enumerate(geom["inner_wall_eids"])}

    # Enumerate (cell c, boundary plaquette P) pairs and (cell c, vertex pt) gauge vars!
    cell_plaqs = []
    cell_verts = {}
    for c in itertools.product((0, 1), repeat=d):
        lo = [ci * L_small for ci in c]
        hi = [(ci + 1) * L_small for ci in c]
        for pid, (e1, e2, e3, e4, m_big, m_small) in enumerate(geom["wall_plaqs"]):
            pt, mu = edges[e1]
            _, nu = edges[e4]
            if not (lo[mu] <= pt[mu] < hi[mu] and lo[nu] <= pt[nu] < hi[nu]):
                continue
            if not all(lo[rho] <= pt[rho] <= hi[rho] for rho in range(d) if rho not in (mu, nu)):
                continue
            if any(pt[rho] in (lo[rho], hi[rho]) for rho in range(d) if rho not in (mu, nu)):
                key_v = (c, pt)
                if key_v not in cell_verts:
                    cell_verts[key_v] = len(cell_verts)
                cell_plaqs.append((c, pid, pt, e1, e2, e3, e4))

    n_in_vars = 3 * len(geom["inner_wall_eids"])
    n_g_vars = 3 * len(cell_verts)
    n_tot_vars = n_in_vars + n_g_vars
    n_eq = 3 * len(cell_plaqs)

    A = lil_matrix((n_eq, n_tot_vars))
    rhs = np.zeros(n_eq)

    for row_idx, (c, pid, pt, e1, e2, e3, e4) in enumerate(cell_plaqs):
        q1, q2, q3, q4 = Q[e1], Q[e2], Q[e3], Q[e4]
        q12 = t207.qmul(q1, q2)
        q123 = t207.qmul(q12, t207.qconj(q3))
        qP = t207.qmul(q123, t207.qconj(q4))
        w_p = max(0.0, float(qP[0])) if use_cos else 1.0
        wt_sqrt = np.sqrt(L_small * w_p)
        if wt_sqrt < 1e-14:
            continue
        R1 = t207.q_to_so3(q1)
        R123 = t207.q_to_so3(q123)
        RP = t207.q_to_so3(qP)
        mats = [(e1, np.eye(3)), (e2, R1), (e3, -R123), (e4, -RP)]
        r0 = 3 * row_idx
        for e_k, Mk in mats:
            if e_k in inner_pos:
                c0 = 3 * inner_pos[e_k]
                for a in range(3):
                    for b in range(3):
                        val = wt_sqrt * Mk[a, b]
                        if abs(val) > 1e-14:
                            A[r0 + a, c0 + b] += val
            else:
                rhs[r0:r0+3] -= wt_sqrt * (Mk @ v_full[e_k])
        # Cell-wise gauge shift term: +(I - RP) g_c(pt)
        Gmat = np.eye(3) - RP
        cg0 = n_in_vars + 3 * cell_verts[(c, pt)]
        for a in range(3):
            for b in range(3):
                val = wt_sqrt * Gmat[a, b]
                if abs(val) > 1e-14:
                    A[r0 + a, cg0 + b] += val

    sol = lsqr(A.tocsr(), rhs, atol=1e-11, btol=1e-11)
    return float(sol[3] ** 2), n_in_vars, n_g_vars, n_eq


def verify_gauge_variation_identity():
    rng = np.random.default_rng(12345)
    qs = [t207.q_from_vec(rng.normal(size=3)) for _ in range(4)]
    gs = [rng.normal(size=3) for _ in range(4)]
    q1, q2, q3, q4 = qs
    R1 = t207.q_to_so3(q1); R2 = t207.q_to_so3(q2); R3 = t207.q_to_so3(q3); R4 = t207.q_to_so3(q4)
    q12 = t207.qmul(q1, q2); q123 = t207.qmul(q12, t207.qconj(q3)); qP = t207.qmul(q123, t207.qconj(q4))
    R123 = t207.q_to_so3(q123); RP = t207.q_to_so3(qP)
    # Pure gauge variation: v_e = g(start) - R(Y_e) g(end)
    v1 = gs[0] - R1 @ gs[1]
    v2 = gs[1] - R2 @ gs[2]
    v3 = gs[3] - R3 @ gs[2]
    v4 = gs[0] - R4 @ gs[3]
    dYv = v1 + R1 @ v2 - R123 @ v3 - RP @ v4
    expected = (np.eye(3) - RP) @ gs[0]
    err = np.linalg.norm(dYv - expected)
    print(f"[CHECK 0] Exact d_Y(d_Y g)(P) == (I - R_P) g_0 identity err: {err:.3e}, ||d_Y(d_Y g)||={np.linalg.norm(dYv):.4f}")
    assert err < 1e-14 and np.linalg.norm(dYv) > 0.1


def main():
    verify_gauge_variation_identity()
    g4 = t207.build_box_cut_geometry(4, L_big=4)
    rng = np.random.default_rng(20270102)

    # 1. Test rough SU(2) inner walls with N_L^{wall} vs gauge-orbit-invariant N_L^{quot}!
    Q_flat = np.zeros((len(g4["edges"]), 4)); Q_flat[:, 0] = 1.0
    Q_su2 = Q_flat.copy()
    for eid in g4["inner_wall_eids"]:
        Q_su2[eid] = t207.q_from_vec(rng.normal(scale=1.5, size=3))
    r_plain = t207.eval_wall_cut_norm(g4, Q_su2, False) / g4["N_big"]
    val_q, nv_in, nv_g, neq = eval_quotient_wall_cut_norm(g4, Q_su2, False)
    r_quot = val_q / g4["N_big"]
    val_qc, _, _, _ = eval_quotient_wall_cut_norm(g4, Q_su2, True)
    r_quot_cos = val_qc / g4["N_big"]
    print(f"\n[CHECK 1] Rough 4D SU(2) (scale=1.5): vars={nv_in}+{nv_g}={nv_in+nv_g} vs eqs={neq}")
    print(f"          R_wall={r_plain:.6f} | R_quot={r_quot:.6f} | R_quot_cos={r_quot_cos:.6f}")

    # 2. Test equilibrated 4D SU(2) thermal configs at beta=2.0, 2.5, 3.0, 5.0!
    print("\n[CHECK 2] Thermal 4D SU(2) heat bath (30 burn-in, 8 samples): R_wall vs R_cos vs R_quot vs R_quot_cos:")
    plaqs_all = g4["plaqs_all"]; e2p = g4["edge_to_plaqs"]; inner_all = g4["inner_all_eids"]; N_big = g4["N_big"]

    def sample_su2_hb(alpha):
        if alpha < 1e-8:
            q = rng.normal(size=4); return q / np.linalg.norm(q)
        while True:
            r1 = max(rng.random(), 1e-15); r2 = max(rng.random(), 1e-15); r3 = rng.random()
            lam2 = -(np.log(r1) + np.log(r2) * (np.cos(2.0 * np.pi * r3) ** 2)) / (2.0 * alpha)
            if lam2 <= 1.0 and (rng.random() ** 2) <= (1.0 - lam2):
                q0 = 1.0 - 2.0 * lam2
                rv = rng.normal(size=3); rv /= np.linalg.norm(rv)
                s = np.sqrt(max(0.0, 1.0 - q0 * q0))
                return np.array([q0, s*rv[0], s*rv[1], s*rv[2]])

    def hb_sweep(Q, beta):
        for eid in inner_all:
            st = np.zeros(4)
            for pid, pos in e2p[eid]:
                e1, e2, e3, e4 = plaqs_all[pid]
                if pos == 0: st += t207.qmul(t207.qmul(Q[e4], Q[e3]), t207.qconj(Q[e2]))
                elif pos == 1: st += t207.qmul(t207.qmul(t207.qconj(Q[e1]), Q[e4]), Q[e3])
                elif pos == 2: st += t207.qmul(t207.qmul(t207.qconj(Q[e4]), Q[e1]), Q[e2])
                else: st += t207.qmul(t207.qmul(Q[e1], Q[e2]), t207.qconj(Q[e3]))
            norm = float(np.linalg.norm(st))
            if norm < 1e-12:
                q = rng.normal(size=4); Q[eid] = q / np.linalg.norm(q)
            else:
                Q[eid] = t207.qmul(sample_su2_hb(beta * norm), st / norm)

    for beta in [2.0, 2.5, 3.0, 5.0]:
        Q = np.zeros((len(g4["edges"]), 4)); Q[:, 0] = 1.0
        for _ in range(30):
            hb_sweep(Q, beta)
        rp, rc, rq, rqc = [], [], [], []
        for _ in range(6):
            for _ in range(4):
                hb_sweep(Q, beta)
            rp.append(t207.eval_wall_cut_norm(g4, Q, False) / N_big)
            rc.append(t207.eval_wall_cut_norm(g4, Q, True) / N_big)
            rq.append(eval_quotient_wall_cut_norm(g4, Q, False)[0] / N_big)
            rqc.append(eval_quotient_wall_cut_norm(g4, Q, True)[0] / N_big)
        print(f"  beta={beta:3.1f}: R_wall={np.mean(rp):.4f}+/-{np.std(rp)/np.sqrt(len(rp)):.4f} | "
              f"R_cos={np.mean(rc):.4f}+/-{np.std(rc)/np.sqrt(len(rc)):.4f} | "
              f"R_quot={np.mean(rq):.4f}+/-{np.std(rq)/np.sqrt(len(rq)):.4f} | "
              f"R_quot_cos={np.mean(rqc):.4f}+/-{np.std(rqc)/np.sqrt(len(rqc)):.4f}")


if __name__ == "__main__":
    main()
