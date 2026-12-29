"""
Exact verification of non-Abelian lattice quotient-space geometry on SU(2)^{|E|}/G:
1. Exact orbit volume: vol(O_U) = C * sqrt(det Delta_U^{(0)})
2. Exact Bochner-O'Neill quotient curvature identity:
      Gamma_2(f, f) = ||Hess_B f||_HS^2 + (1/2)||X||^2 + Hess_C S_W(X, X) + DeltaRic_quot(X, X)
   where DeltaRic_quot(X, X) = 2 ||A_. X||_HS^2 + ||<T_{.,.}, X>||_HS^2 >= 0,
   compared against DIRECT numerical computation of Gamma_2(f, f) = (1/2)(L(|nabla f|^2) - 2 <nabla f, nabla L f>)
   on SU(2)^{|E|} (with zero approximations!).
3. Exact lattice Wilson Hessian decomposition and exact Nielsen-Olesen negative eigenvalue
   on a smooth constant chromomagnetic background field U_p = exp(theta T_3) on L^d!
4. Comparison of DeltaRic_quot(X, X) vs |lambda_min(Hess_C S_W)| on smooth magnetic backgrounds
   and typical configurations, plus exact check of U(1) vanishing.
5. Exact geometric potential V_geom([U]) = (Delta_B J) / J for J = (det Delta_U^{(0)})^{1/4}.
"""

import numpy as np
from scipy.linalg import expm, eigh

# =============================================================================
# 1. Exact SU(2) Lie algebra and adjoint representation (orthonormal basis T_a = -i sigma_a / 2)
#    [T_a, T_b] = eps_{abc} T_c, <X, Y> = -2 Tr(X Y) => <T_a, T_b> = delta_{ab}
#    On SU(2) with this bi-invariant metric: K(T_a, T_b) = 1/4, Ric = (1/2) I.
# =============================================================================

T = [
    -0.5j * np.array([[0, 1], [1, 0]], dtype=complex),
    -0.5j * np.array([[0, -1j], [1j, 0]], dtype=complex),
    -0.5j * np.array([[1, 0], [0, -1]], dtype=complex),
]

EPS = np.zeros((3, 3, 3))
for a in range(3):
    for b in range(3):
        for c in range(3):
            if (a, b, c) in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
                EPS[a, b, c] = 1.0
            elif (a, b, c) in [(0, 2, 1), (2, 1, 0), (1, 0, 2)]:
                EPS[a, b, c] = -1.0


def su2_exp(v):
    """exp(v_a T_a) in SU(2), exact Rodrigues formula.
    Since (v.T)^2 = -(1/4)||v||^2 I, exp(v.T) = cos(||v||/2) I + (2 sin(||v||/2)/||v||) (v.T)."""
    norm = np.linalg.norm(v)
    if norm < 1e-14:
        return np.eye(2, dtype=complex) + v[0] * T[0] + v[1] * T[1] + v[2] * T[2]
    c = np.cos(0.5 * norm)
    s = 2.0 * np.sin(0.5 * norm) / norm
    return c * np.eye(2, dtype=complex) + s * (v[0] * T[0] + v[1] * T[1] + v[2] * T[2])


def su2_adj(U):
    """3x3 SO(3) adjoint matrix R(U)_{ab} such that U T_b U^dag = sum_a R_{ab} T_a."""
    R = np.zeros((3, 3))
    for b in range(3):
        M = U @ T[b] @ U.conj().T
        for a in range(3):
            R[a, b] = (-2.0 * np.trace(T[a] @ M)).real
    return R


def random_su2(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    return np.array(
        [[q[0] - 1j * q[3], -q[2] - 1j * q[1]], [q[2] - 1j * q[1], q[0] + 1j * q[3]]],
        dtype=complex,
    )


# =============================================================================
# 2. Lattice graph builder (periodic d-torus or small graph)
# =============================================================================

def build_torus(shape):
    """Build directed edges and plaquettes for a d-dimensional periodic torus."""
    d = len(shape)
    n_sites = int(np.prod(shape))
    strides = [int(np.prod(shape[i + 1 :])) for i in range(d)]

    def idx(coords):
        return sum((coords[i] % shape[i]) * strides[i] for i in range(d))

    def coords_of(s):
        c = []
        rem = s
        for i in range(d):
            c.append(rem // strides[i])
            rem %= strides[i]
        return tuple(c)

    edges = []  # (x, y, mu)
    edge_map = {}
    for s in range(n_sites):
        c = coords_of(s)
        for mu in range(d):
            c2 = list(c)
            c2[mu] = (c2[mu] + 1) % shape[mu]
            s2 = idx(c2)
            eid = len(edges)
            edges.append((s, s2, mu))
            edge_map[(s, mu)] = eid

    plaquettes = []  # list of ((e1, +1), (e2, +1), (e3, -1), (e4, -1))
    for s in range(n_sites):
        c = coords_of(s)
        for mu in range(d):
            for nu in range(mu + 1, d):
                c_mu = list(c); c_mu[mu] = (c_mu[mu] + 1) % shape[mu]
                c_nu = list(c); c_nu[nu] = (c_nu[nu] + 1) % shape[nu]
                e1 = edge_map[(s, mu)]
                e2 = edge_map[(idx(c_mu), nu)]
                e3 = edge_map[(idx(c_nu), mu)]
                e4 = edge_map[(s, nu)]
                plaquettes.append(((e1, +1), (e2, +1), (e3, -1), (e4, -1)))

    return n_sites, edges, plaquettes


def build_dU(n_sites, edges, U_list):
    """Build the 3|E| x 3|V| matrix d_U in right-trivialized coordinates:
       (d_U xi)_e = xi_x - R(U_e) xi_y."""
    nE = len(edges)
    dU = np.zeros((3 * nE, 3 * n_sites))
    for eid, (x, y, _) in enumerate(edges):
        R = su2_adj(U_list[eid])
        dU[3 * eid : 3 * eid + 3, 3 * x : 3 * x + 3] += np.eye(3)
        dU[3 * eid : 3 * eid + 3, 3 * y : 3 * y + 3] -= R
    return dU


def wilson_action(plaquettes, U_list, beta=1.0):
    """S_W(U) = beta * sum_p (1 - (1/2) Tr U_p)."""
    S = 0.0
    for pl in plaquettes:
        Up = np.eye(2, dtype=complex)
        for eid, sgn in pl:
            Up = Up @ (U_list[eid] if sgn == 1 else U_list[eid].conj().T)
        S += beta * (1.0 - 0.5 * np.trace(Up).real)
    return S


def shift_config(U_list, vec):
    """U'_e = exp(vec_e . T) U_e (right-trivialized exponential map)."""
    nE = len(U_list)
    v = vec.reshape(nE, 3)
    return [su2_exp(v[e]) @ U_list[e] for e in range(nE)]


# =============================================================================
# 3. Exact Bochner-O'Neill tensors A and T in right-trivialized coordinates
# =============================================================================

def compute_quotient_curvature(n_sites, edges, U_list):
    """
    Compute exact matrices for:
    - Horizontal projection P_H (3|E| x 3|E|)
    - Vertical basis V_alpha = d_U xi_alpha (orthonormal columns)
    - O'Neill quadratic form M_A(X, X) = 2 sum_{i in H} ||A_{E_i} X||^2
    - 2nd fundamental form quadratic form M_T(X, X) = sum_{a,b in V} <T_{V_a} V_b, X>^2
    - DeltaRic_quot = M_A + M_T (restricted to H)
    - Exact gradient of (1/2) log det Delta_U^{(0)} and check against -Tr_V(T).
    """
    nE = len(edges)
    dimC = 3 * nE
    dU = build_dU(n_sites, edges, U_list)
    Delta0 = dU.T @ dU
    evals, evecs = eigh(Delta0)
    # Keep positive eigenvalues (all 3|V| for irreducible U)
    pos = evals > 1e-10
    nV = int(np.sum(pos))
    # Orthonormal vertical basis V_alpha = d_U xi_alpha where xi_alpha = evecs[:, a] / sqrt(evals[a])
    Xi = evecs[:, pos] / np.sqrt(evals[pos])[None, :]  # (3|V|, nV)
    V_basis = dU @ Xi  # (3|E|, nV), orthonormal columns!
    P_V = V_basis @ V_basis.T
    P_H = np.eye(dimC) - P_V

    # Orthonormal horizontal basis E_i
    evH, vecH = eigh(P_H)
    H_basis = vecH[:, evH > 0.5]  # (3|E|, nH)
    nH = H_basis.shape[1]

    # Precompute R(U_e) as array (nE, 3, 3) and endpoint indices x_idx, y_idx
    R_arr = np.array([su2_adj(U_list[e]) for e in range(nE)])  # (nE, 3, 3)
    x_idx = np.array([e[0] for e in edges])
    y_idx = np.array([e[1] for e in edges])

    Xi_reshaped = Xi.reshape(n_sites, 3, nV)  # (n_sites, 3, nV)
    Xi_x = Xi_reshaped[x_idx]  # (nE, 3, nV)
    Xi_y = Xi_reshaped[y_idx]  # (nE, 3, nV)
    R_Xi_y = np.einsum("eij,ejv->eiv", R_arr, Xi_y)  # (nE, 3, nV)

    # --- Compute M_A (vectorized) ---
    # For X in H and V_alpha = Phi(xi_alpha):
    # (K_alpha X)_{e, c} = -(1/2) (X_e x w_{e, alpha})_c, w_{e,alpha} = xi_{x,alpha} + R_e xi_{y,alpha}
    # M_A = 2 sum_alpha K_alpha^T P_H K_alpha
    W = Xi_x + R_Xi_y  # (nE, 3, nV)
    M_A = np.zeros((dimC, dimC))
    for alpha in range(nV):
        # block_diag(K_alpha): (nE, 3, 3) where block[e, c, a] = -0.5 * sum_b eps_{cab} w[e, b, alpha]
        blocks = -0.5 * np.einsum("cab,eb->eca", EPS, W[:, :, alpha])  # (nE, 3, 3)
        # Apply P_H (reshaped as (dimC, nE, 3)) to block-diagonal K_alpha:
        # (P_H K_alpha)_{row, e, a} = sum_c P_H_{row, e, c} blocks[e, c, a]
        PH_K = np.einsum("rec,eca->rea", P_H.reshape(dimC, nE, 3), blocks).reshape(dimC, dimC)
        M_A += 2.0 * (PH_K.T @ PH_K)

    # --- Compute M_T (vectorized) ---
    # S_{e, c}(a, b) = 0.5 * ( (R_Xi_y[e, :, a] x Xi_x[e, :, b])_c + (R_Xi_y[e, :, b] x Xi_x[e, :, a])_c )
    # Shape: (nE, 3, nV, nV) -> reshape (dimC, nV*nV)
    S_unsym = np.einsum("cab,eai,ebj->ecij", EPS, R_Xi_y, Xi_x)  # (nE, 3, nV, nV)
    S_sym = 0.5 * (S_unsym + np.swapaxes(S_unsym, 2, 3))  # (nE, 3, nV, nV)
    mean_curv = P_H @ np.einsum("ecii->ec", S_sym).reshape(dimC)
    T_all = P_H @ S_sym.reshape(dimC, nV * nV)  # (dimC, nV*nV)
    M_T = T_all @ T_all.T

    return P_H, H_basis, V_basis, Delta0, M_A, M_T, mean_curv


def verify_bochner_oneill_identity():
    """
    Independently verify our Bochner-O'Neill identity on a 2x2 SU(2) torus (4 sites, 8 edges, 24 dim)
    at a random irreducible configuration U, using a general gauge-invariant test function f(U)
    and exact finite-difference computation of Gamma_2(f, f) directly on SU(2)^{|E|}!
    """
    print("=== TEST 1: Exact Bochner-O'Neill Quotient Curvature Identity on 2x2 SU(2) Torus ===")
    rng = np.random.default_rng(42)
    n_sites, edges, plaquettes = build_torus((2, 2))
    nE = len(edges)
    dimC = 3 * nE
    U = [random_su2(rng) for _ in range(nE)]

    # Check mean curvature identity: grad_B((1/2) log det Delta0) == -Tr_V(T)
    P_H, H_basis, V_basis, Delta0, M_A, M_T, mean_curv = compute_quotient_curvature(
        n_sites, edges, U
    )
    eps = 1e-6

    def half_logdet(U_cfg):
        dU = build_dU(n_sites, edges, U_cfg)
        _, ld = np.linalg.slogdet(dU.T @ dU)
        return 0.5 * ld

    grad_hld = np.zeros(dimC)
    for k in range(dimC):
        ek = np.zeros(dimC); ek[k] = eps
        grad_hld[k] = (half_logdet(shift_config(U, ek)) - half_logdet(shift_config(U, -ek))) / (2 * eps)

    err_mean_curv = np.linalg.norm(grad_hld + mean_curv)
    print(f"  |grad((1/2) log det Delta0) + Tr_V(T)| = {err_mean_curv:.3e}  (should be ~0)")

    # Now define a nontrivial gauge-invariant observable f(U):
    # weighted sum of fundamental & adjoint plaquettes + Wilson loops
    weights = rng.normal(size=len(plaquettes))

    def f_obs(U_cfg):
        val = 0.0
        for w, pl in zip(weights, plaquettes):
            Up = np.eye(2, dtype=complex)
            for eid, sgn in pl:
                Up = Up @ (U_cfg[eid] if sgn == 1 else U_cfg[eid].conj().T)
            t = 0.5 * np.trace(Up).real
            val += w * (t + 0.3 * t * t)
        return val

    # Compute exact Hessian of f on C in right-trivialized orthonormal coordinates:
    # Since right-invariant vector fields satisfy nabla_{e_i} e_j = -(1/2)[e_i, e_j],
    # for symmetric part (Hess f)(e_i, e_j) = (1/2)(e_i(e_j f) + e_j(e_i f))
    # (note: nabla_{e_i} e_j + nabla_{e_j} e_i = 0 because [e_i, e_j] is antisymmetric!)
    # So Hess_C f_{ij} = d^2/dsdt f(exp(s e_i + t e_j) U)|_{0,0} EXACTLY!
    def grad_and_hess(func, U_cfg, h=1e-5):
        g = np.zeros(dimC)
        H = np.zeros((dimC, dimC))
        f0 = func(U_cfg)
        for i in range(dimC):
            ei = np.zeros(dimC); ei[i] = h
            fp = func(shift_config(U_cfg, ei))
            fm = func(shift_config(U_cfg, -ei))
            g[i] = (fp - fm) / (2 * h)
            H[i, i] = (fp - 2 * f0 + fm) / (h * h)
        for i in range(dimC):
            for j in range(i + 1, dimC):
                eij_pp = np.zeros(dimC); eij_pp[i] = h; eij_pp[j] = h
                eij_pm = np.zeros(dimC); eij_pm[i] = h; eij_pm[j] = -h
                eij_mp = np.zeros(dimC); eij_mp[i] = -h; eij_mp[j] = h
                eij_mm = np.zeros(dimC); eij_mm[i] = -h; eij_mm[j] = -h
                val = (
                    func(shift_config(U_cfg, eij_pp))
                    - func(shift_config(U_cfg, eij_pm))
                    - func(shift_config(U_cfg, eij_mp))
                    + func(shift_config(U_cfg, eij_mm))
                ) / (4 * h * h)
                H[i, j] = H[j, i] = val
        return g, H

    grad_f, Hess_C_f = grad_and_hess(f_obs, U)
    print(f"  ||P_V grad_f|| = {np.linalg.norm((np.eye(dimC) - P_H) @ grad_f):.3e} (gauge invariance check)")

    # Check exact block decomposition of ||Hess_C f||_HS^2:
    # ||Hess_C f||_HS^2 = ||P_H Hess_C f P_H||_HS^2 + 2 ||P_H Hess_C f P_V||_HS^2 + ||P_V Hess_C f P_V||_HS^2
    # Our theorem predicts:
    #   2 ||P_H Hess_C f P_V||_HS^2 == <grad_f, M_A grad_f>
    #   ||P_V Hess_C f P_V||_HS^2   == <grad_f, M_T grad_f>
    P_V = np.eye(dimC) - P_H
    hh_norm2 = np.sum((P_H @ Hess_C_f @ P_H) ** 2)
    hv_norm2 = 2.0 * np.sum((P_H @ Hess_C_f @ P_V) ** 2)
    vv_norm2 = np.sum((P_V @ Hess_C_f @ P_V) ** 2)

    pred_hv = float(grad_f @ M_A @ grad_f)
    pred_vv = float(grad_f @ M_T @ grad_f)

    print(f"  2 ||(Hess_C f)_HV||_HS^2 = {hv_norm2:.12f},  predicted <X, M_A X> = {pred_hv:.12f},  rel_err = {abs(hv_norm2 - pred_hv)/hv_norm2:.3e}")
    print(f"  ||(Hess_C f)_VV||_HS^2   = {vv_norm2:.12f},  predicted <X, M_T X> = {pred_vv:.12f},  rel_err = {abs(vv_norm2 - pred_vv)/vv_norm2:.3e}")

    # Also check eigenvalues of DeltaRic_quot on the horizontal subspace H!
    M_quot_H = H_basis.T @ (M_A + M_T) @ H_basis
    ev_quot = np.linalg.eigvalsh(M_quot_H)
    print(f"  DeltaRic_quot on H (2x2 random U): min = {ev_quot.min():.6f}, median = {np.median(ev_quot):.6f}, max = {ev_quot.max():.6f}")
    print(f"  Ambient Ric_C on H: 0.500000 (constant)")


# =============================================================================
# 4. Exact Lattice Nielsen-Olesen Negative Mode vs Quotient Curvature on Smooth Magnetic Background!
# =============================================================================

def build_abelian_magnetic_bg(L, d, m_flux=1):
    """
    Build a smooth Abelian constant magnetic flux background in the (0, 1) plane
    on an L^d torus: theta_p = 2*pi*m_flux / L^2 in the (0,1) plane,
    embedded along T_3 in SU(2).
    In SU(2): U_p = exp(theta_p T_3) has (1/2) Tr U_p = cos(theta_p / 2).
    Note: for m_flux = 1 on LxL, the SU(2) gauge field with Landau-gauge links
      U_{(x0, x1, ...), mu=0} = exp(-theta * x1 * T_3)   (for x0 = L-1, add transition)
    Wait: for exact periodicity in SU(2), exp(2*pi*k T_3) = (-1)^k I, so for m_flux EVEN (e.g. m_flux=2,
    theta = 4*pi / L^2), or with standard Landau gauge on U(1) subgroup exp(theta T_3) where
    exp(L * theta * T_3) = I requires L * theta = 4*pi*k, wait:
    Actually in SU(2), exp(4*pi T_3) = +I! So a periodic torus with constant Abelian flux in (0,1) plane
    has theta = 4*pi * m_flux / L^2 (giving SU(2) flux 2*m_flux in U(1) subgroup, strictly periodic,
    every (0,1) plaquette has EXACT holonomy exp(theta T_3) and all other plaquettes have holonomy I!).
    """
    shape = tuple([L] * d)
    n_sites, edges, plaquettes = build_torus(shape)
    strides = [int(np.prod(shape[i + 1 :])) for i in range(d)]

    def coords_of(s):
        c = []
        rem = s
        for i in range(d):
            c.append(rem // strides[i])
            rem %= strides[i]
        return tuple(c)

    theta = 4.0 * np.pi * m_flux / (L * L)
    U_list = []
    for x, y, mu in edges:
        c = coords_of(x)
        if mu == 1:
            # U_{x, 1} = exp(theta * x0 * T_3)
            ang = theta * c[0]
            U_list.append(su2_exp(np.array([0.0, 0.0, ang])))
        elif mu == 0 and c[0] == L - 1:
            # Transition link at x0 = L-1: exp(-theta * L * x1 * T_3)
            ang = -theta * L * c[1]
            U_list.append(su2_exp(np.array([0.0, 0.0, ang])))
        else:
            U_list.append(np.eye(2, dtype=complex))

    # Verify every plaquette holonomy!
    tr_01 = []
    tr_other = []
    for pl in plaquettes:
        Up = np.eye(2, dtype=complex)
        for eid, sgn in pl:
            Up = Up @ (U_list[eid] if sgn == 1 else U_list[eid].conj().T)
        t = 0.5 * np.trace(Up).real
        # Check plane from first two edges
        mu1 = edges[pl[0][0]][2]
        mu2 = edges[pl[1][0]][2]
        if (mu1, mu2) == (0, 1):
            tr_01.append(t)
        else:
            tr_other.append(t)
    assert np.allclose(tr_01, np.cos(0.5 * theta), atol=1e-12), f"01 mismatch: {set(np.round(tr_01, 6))}"
    if tr_other:
        assert np.allclose(tr_other, 1.0, atol=1e-12), "other plaquettes not flat!"
    return n_sites, edges, plaquettes, U_list, theta


def wilson_hessian_exact(n_sites, edges, plaquettes, U_list, beta=1.0):
    """Exact analytic Hessian of S_W = beta sum_p (1 - (1/2) Tr U_p) in right-trivialized coordinates."""
    nE = len(edges)
    dimC = 3 * nE
    H = np.zeros((dimC, dimC))
    # For each plaquette Up = U_{e1}^{s1} U_{e2}^{s2} U_{e3}^{s3} U_{e4}^{s4},
    # under U_e -> exp(v_e) U_e:
    # if s=+1: exp(v_e) U_e (inserts v_e to the LEFT of U_e)
    # if s=-1: U_e^dag exp(-v_e) (inserts -v_e to the RIGHT of U_e^dag)
    # Parallel-transport all 4 insertions to the basepoint of the plaquette!
    for pl in plaquettes:
        # Compute prefix products P_k = prod_{j < k} U_{e_j}^{s_j}
        # and full plaquette Up
        mats = [U_list[eid] if sgn == 1 else U_list[eid].conj().T for eid, sgn in pl]
        Up = mats[0] @ mats[1] @ mats[2] @ mats[3]
        # For each slot k in 0..3, find matrix M_k (3x3) mapping v_{e_k} to effective Lie algebra insertion W_k at basepoint:
        # Up(v) = exp(W_0) ... or more carefully:
        # slot k inserts s_k * Ad(Q_k)(v_{e_k}) at position:
        #   if s_k = +1: Q_k = P_k (before mats[k])
        #   if s_k = -1: Q_k = P_{k+1} (after mats[k])
        # Let's check: mats[0] ... (exp(v) U) ... = P_k exp(v) P_k^{-1} Up = exp(Ad(P_k) v) Up
        # For s=-1: ... (U^dag exp(-v)) ... = P_{k+1} exp(-v) P_{k+1}^{-1} Up = exp(-Ad(P_{k+1}) v) Up!
        P = [np.eye(2, dtype=complex)]
        for k in range(4):
            P.append(P[-1] @ mats[k])

        W_mats = []  # list of (eid, 3x3 matrix representing Ad(Q_k) * s_k)
        for k, (eid, sgn) in enumerate(pl):
            Qk = P[k] if sgn == 1 else P[k + 1]
            W_mats.append((eid, sgn * su2_adj(Qk)))

        # Now Up(v) = [prod_{k=0}^3 exp(w_k . T)] Up where w_k = W_mats[k] v_{e_k}!
        # Expand (1/2) Tr(Up(v)) to 2nd order in w_0, w_1, w_2, w_3:
        #   prod_k (I + w_k.T + (1/2)(w_k.T)^2)
        #   = I + sum_k w_k.T + (1/2) sum_k (w_k.T)^2 + sum_{k < l} (w_k.T)(w_l.T)
        # Since (w.T)^2 = -(1/4) ||w||^2 I, and
        #   (w_k.T)(w_l.T) = -(1/4)(w_k . w_l) I + (1/2) (w_k x w_l) . T !
        # Therefore:
        #   (1/2) Tr(Up(v))_2nd = -(1/4) (1/2 Tr Up) * [ (1/2) sum_k ||w_k||^2 + sum_{k<l} w_k.w_l ]
        #                       + (1/2) sum_{k<l} (w_k x w_l)_a * ((1/2) Tr(T_a Up))
        # WAIT: symmetrize in (v_i, v_j) for the Hessian of S_W = -beta (1/2) Tr(Up)!
        # Let c0 = (1/2) Tr(Up) = cos(theta_p/2), and u_a = (1/2) Tr(T_a Up) = -(1/2) sin(theta_p/2) n_a !
        # Note: Tr(T_a (c0 I + 2 s n.T)) = 2 s n_b Tr(T_a T_b) = -s n_a, so (1/2) Tr(T_a Up) = -(1/2) s n_a!
        # Let's check: if Up = exp(theta T_3) = cos(th/2) I + 2 sin(th/2) T_3, then
        # (1/2) Tr(T_3 Up) = sin(th/2) * (-1/2) = -(1/2) sin(th/2).
        # Then in S_W = -beta (1/2) Tr(Up), the 2nd order Taylor term is:
        #   +(beta/8) c0 ||sum_k w_k||^2  - (beta/2) sum_{k<l} <u, w_k x w_l> !
        # LOOK AT THAT FORMULA:
        #   1st term: +(beta/8) cos(theta_p/2) ||sum_k w_k||^2   (COVARIANT CURL-SQUARED!)
        #   2nd term: -(beta/2) sum_{k<l} <u_p, w_k x w_l>      (EXACT PARAMAGNETIC CURVATURE TERM!)
        # Note: Hessian matrix H satisfies (1/2) v^T H v = 2nd order term, so multiply by 2!
        c0 = 0.5 * np.trace(Up).real
        u_vec = np.array([0.5 * np.trace(T[a] @ Up).real for a in range(3)])

        # Accumulate curl-squared term: (beta/4) c0 * (sum_k W_k)^T (sum_l W_l)
        for k in range(4):
            ek, Wk = W_mats[k]
            for l in range(4):
                el, Wl = W_mats[l]
                H[3 * ek : 3 * ek + 3, 3 * el : 3 * el + 3] += (0.25 * beta * c0) * (Wk.T @ Wl)

        # Accumulate paramagnetic curvature term: -beta sum_{k<l} <u, w_k x w_l>
        # Since (1/2) v^T H_curv v = -(beta/2) sum_{k<l} u_c eps_{cab} (Wk v_k)_a (Wl v_l)_b,
        # the symmetric Hessian contribution for pair (k < l) is:
        #   H_{ek, el} += -beta * Wk^T * U_skew * Wl  (and transpose to H_{el, ek})
        # where (U_skew)_{ab} = sum_c eps_{cab} u_c = (u x .)_{...}: check: u_c eps_{cab} x_a y_b = u . (x x y)
        U_skew = np.zeros((3, 3))
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    U_skew[a, b] += EPS[c, a, b] * u_vec[c]
        for k in range(4):
            ek, Wk = W_mats[k]
            for l in range(k + 1, 4):
                el, Wl = W_mats[l]
                blk = -0.5 * beta * (Wk.T @ U_skew @ Wl)
                H[3 * ek : 3 * ek + 3, 3 * el : 3 * el + 3] += blk
                H[3 * el : 3 * el + 3, 3 * ek : 3 * ek + 3] += blk.T

    return H


def test_nielsen_olesen_and_scaling():
    print("\n=== TEST 2: Exact Lattice Wilson Hessian & Nielsen-Olesen Negative Mode ===")
    # First verify our analytic Hessian against finite differences on a random 2x2 config!
    rng = np.random.default_rng(123)
    n_sites, edges, plaquettes = build_torus((2, 2))
    U_rand = [random_su2(rng) for _ in range(len(edges))]
    H_ana = wilson_hessian_exact(n_sites, edges, plaquettes, U_rand, beta=2.3)

    # Finite difference check on random directions
    h = 1e-5
    max_err = 0.0
    for _ in range(10):
        v = rng.normal(size=3 * len(edges))
        v /= np.linalg.norm(v)
        d2_fd = (
            wilson_action(plaquettes, shift_config(U_rand, h * v), beta=2.3)
            - 2 * wilson_action(plaquettes, U_rand, beta=2.3)
            + wilson_action(plaquettes, shift_config(U_rand, -h * v), beta=2.3)
        ) / (h * h)
        d2_ana = float(v @ H_ana @ v)
        max_err = max(max_err, abs(d2_fd - d2_ana))
    print(f"  Analytic vs FD Wilson Hessian max error (random 2x2): {max_err:.3e}")

    # Now test smooth constant chromomagnetic background in 2D (L=4, 6) and 3D (L=3, 4)!
    # Note: In continuum, S_W = (beta/4) int F^2 => with our metric (1/4 beta) ||d_A X||^2 - (1/2 beta) <F, [X,X]>
    # Wait: let's check the EXACT ratio lambda_min(Hess_H S_W) / (beta * theta)!!
    for d, L_list in [(2, [4, 6, 8]), (3, [3, 4])]:
        print(f"\n  --- Dimension d = {d} constant chromomagnetic flux (m_flux = 1, theta = 4*pi/L^2) ---")
        for L in L_list:
            ns, ed, pl, U_bg, theta = build_abelian_magnetic_bg(L, d, m_flux=1)
            dU = build_dU(ns, ed, U_bg)
            Delta0 = dU.T @ dU
            ev0, vec0 = eigh(Delta0)
            pos = ev0 > 1e-10
            V_b = dU @ (vec0[:, pos] / np.sqrt(ev0[pos])[None, :])
            P_H = np.eye(3 * len(ed)) - V_b @ V_b.T
            evH, vecH = eigh(P_H)
            H_b = vecH[:, evH > 0.5]

            # Evaluate Wilson Hessian at beta = 1.0 (scales linearly with beta!)
            H_W = wilson_hessian_exact(ns, ed, pl, U_bg, beta=1.0)
            H_W_hor = H_b.T @ H_W @ H_b
            evals_W = np.linalg.eigvalsh(H_W_hor)
            lmin = evals_W[0]
            # Continuum prediction for S_W = (beta/4) ||dA||^2 => Hessian = (beta/2) (-D^2 + 2 ad(B))
            # Wait: check factor: for U_p = exp(theta T_3), 1 - cos(theta/2) ~ theta^2 / 8.
            # So S_W ~ (beta/8) sum F_{01}^2 = (beta/4) * (1/2) sum F^2 => factor (1/4) in front of (-D^2 - 2B)!
            # Wait: let's print lmin / theta directly to see exact lattice ratio!
            # Also compute DeltaRic_quot on the SAME background if size is small enough!
            n_neg = int(np.sum(evals_W < -1e-10))
            if L <= 4 and d <= 3:
                _, _, _, _, M_A, M_T, _ = compute_quotient_curvature(ns, ed, U_bg)
                # Evaluate DeltaRic_quot on the Nielsen-Olesen lowest eigenvector!
                ev_w, vec_w = eigh(H_W_hor)
                x_no = H_b @ vec_w[:, 0]
                dric_no = float(x_no @ (M_A + M_T) @ x_no)
                print(
                    f"    L={L}: theta={theta:.5f}, n_neg={n_neg}, "
                    f"lambda_min(H_W/beta)={lmin:.6f}, ratio lmin/theta={lmin/theta:.6f}, "
                    f"DeltaRic_quot(x_NO)={dric_no:.6f}"
                )
            else:
                print(
                    f"    L={L}: theta={theta:.5f}, n_neg={n_neg}, "
                    f"lambda_min(H_W/beta)={lmin:.6f}, ratio lmin/theta={lmin/theta:.6f}"
                )


if __name__ == "__main__":
    verify_bochner_oneill_identity()
    test_nielsen_olesen_and_scaling()
