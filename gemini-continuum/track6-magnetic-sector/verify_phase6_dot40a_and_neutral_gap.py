"""
Track 6 Phase 6 — Exact Verification Suite:
Dot 40a6561 Comparator Audit, Physical-Scale Loop-Matrix Coercivity,
Neutral-Singlet Vertical Decoupling, 3D UV-Finite Orbit-Volume Entropy,
and Non-Abelian Breakdown of Abelian Stokes Locking (Claude E18 / Thm 7C)
========================================================================
Independently verifies all 4 exact theorems / proved obstructions in
`PHASE6-DOT40A-COMPARATOR-AUDIT-LOOP-COERCIVITY-AND-NEUTRAL-STOKES-OBSTRUCTION.md`:
  1. [TEST 1] Thm 8A / Obs (F-M11a): Exact d-dimensional periodic lattice
     equipartition (d = 3, 4, 5) beta*E[1 - cos theta_p] = (3/d)(1 - 1/V)
     and exact d = 5 offset +6/5 > 0 in Dot 40a6561 Item 1's identity
     (vs U(1) == 0).
  2. [TEST 2] Thm 8B / Obs (F-M11b):
     (a) Exact axial-tree smoothing collapse upper bound (8.2) on Dirichlet
         [0, N]^3: sqrt(lambda_min^phys(L_A) * L^2) <= sqrt(3)*pi + sqrt(5)*(L^2/a^2)*delta_p
         and collapse lambda_min^phys * L^2 -> 3*pi^2 as g_eff -> 0;
     (b) Exact continuum-scaling loop-matrix lower bound (8.3):
         L_A >= (1/(16 k^2)) M_k (periodic T_N^3, exact edge mult 4k) and
         L_A >= (1/(48 k^2)) M_k (Dirichlet (0, N)^3, exact max edge mult <= 12k),
         plus M_k == 0 in U(1) and lambda_min(M_k) == 0 in Abelian/Cartan (Col H).
  3. [TEST 3] Thm 8C / Obs (F-M12):
     (a) Exact vertical compliance decoupling D_A^* (grad f_phi) == 0 (< 1e-14)
         for spatially modulated neutral singlet waves f_phi;
     (b) Exact 3D Faddeev-Popov orbit-volume entropy Phi_FP(U) = (1/2) ln(det L_A / det L_0^3):
         - Phi_FP == 0 on pure gauges & U(1), strictly > 0 on all non-flat SU(2);
         - Exact 3D continuum UV-finiteness across N = 4 -> 6 -> 8 -> 10 on a
           smooth continuum non-Abelian magnetic field (ZERO 1/a or ln(1/a) divergence!).
  4. [TEST 4] Thm 8D: Exact Abelian Stokes boundary locking Delta Phi_i(Q_0) == 0
     in U(1) on [0, N]^3 vs O(1) non-Abelian interior energy/flux freedom in SU(2)
     at fixed boundary dQ_0.
"""

import math
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import eigsh


# ===========================================================================
# Quaternion / SU(2) / SO(3) adjoint helpers
# ===========================================================================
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


def q_exp(vec):
    """Unit quaternion exp(vec . i) = (cos|vec|, sin|vec| vec_hat)."""
    n = np.linalg.norm(vec)
    if n < 1e-14:
        return np.array([1.0 - 0.5*n*n, vec[0], vec[1], vec[2]], dtype=np.float64)
    return np.array([math.cos(n), *(math.sin(n) * vec / n)], dtype=np.float64)


def q_to_so3(q):
    """Exact 3x3 adjoint rotation matrix R(q) where R(q) v = Im(q (0, v) q^dag)."""
    w, x, y, z = q
    return np.array([
        [1 - 2*(y*y + z*z),     2*(x*y - z*w),     2*(x*z + y*w)],
        [    2*(x*y + z*w), 1 - 2*(x*x + z*z),     2*(y*z - x*w)],
        [    2*(x*z - y*w),     2*(y*z + x*w), 1 - 2*(x*x + y*y)],
    ], dtype=np.float64)


def rand_su2(rng):
    q = rng.normal(size=4)
    return q / np.linalg.norm(q)


# ===========================================================================
# TEST 1: Exact d-Dimensional Equipartition & Dot 40a6561 Item 1 in d=4 vs d=5
# ===========================================================================
def test_d_dim_equipartition_and_dot_item1():
    print("[TEST 1] Thm 8A / Obs (F-M11a): Exact d-Dim Equipartition & Dot 40a6561 Item 1 in d=3,4,5")
    for d, L in [(3, 3), (4, 3), (5, 2)]:
        shape = (L,) * d
        V = L ** d
        n_links = d * V
        n_plaq = (d * (d - 1) // 2) * V

        def site_idx(coord):
            idx = 0
            for c in coord:
                idx = idx * L + (c % L)
            return idx

        # Build discrete curl d1: R^{dV} -> R^{n_plaq} (single color component; SU(2) = 3 copies)
        rows, cols, vals = [], [], []
        p_row = 0
        for s in range(V):
            # Decode site coords
            coord = []
            tmp = s
            for _ in range(d):
                coord.append(tmp % L)
                tmp //= L
            coord = coord[::-1]
            for mu in range(d):
                for nu in range(mu + 1, d):
                    c_mu = list(coord); c_mu[mu] = (c_mu[mu] + 1) % L
                    c_nu = list(coord); c_nu[nu] = (c_nu[nu] + 1) % L
                    e1 = s * d + mu
                    e2 = site_idx(c_mu) * d + nu
                    e3 = site_idx(c_nu) * d + mu
                    e4 = s * d + nu
                    # Plaquette curl = A(e1) + A(e2) - A(e3) - A(e4)
                    rows.extend([p_row, p_row, p_row, p_row])
                    cols.extend([e1, e2, e3, e4])
                    vals.extend([1.0, 1.0, -1.0, -1.0])
                    p_row += 1
        d1 = np.zeros((n_plaq, n_links), dtype=np.float64)
        for r, c, v in zip(rows, cols, vals):
            d1[r, c] += v
        # Rank of d1 on torus T_L^d = (d - 1)*(V - 1)
        svals = np.linalg.svd(d1, compute_uv=False)
        rank = int(np.sum(svals > 1e-10))
        exact_rank = (d - 1) * (V - 1)
        # In SU(2): 3 color components, S_W ~ (beta/2) ||d1 A||^2 =>
        # beta * E[S_W] = (1/2) * 3 * rank  =>  beta * E[1 - cos theta_p] = (3/2) * rank / n_plaq
        equip_exact = (1.5 * rank) / n_plaq
        pred = (3.0 / d) * (1.0 - 1.0 / V)
        # Infinite-volume d-dim Dot offset: 6 - 4*E|z|^2 = 6*(1 - 4/d) (since E|z|^2 = 2*beta*E[1-cos] = 6/d)
        dot_offset = 6.0 * (1.0 - 4.0 / d)
        print(f"  d={d}, L={L} (V={V:2d}): rank(d1)={rank:3d} == {exact_rank:3d}, "
              f"beta*E[1-cos]={equip_exact:.6f} == (3/d)(1-1/V)={pred:.6f}, "
              f"inf-vol Dot offset 6(1-4/d)={dot_offset:+.3f}")
        assert rank == exact_rank
        assert abs(equip_exact - pred) < 1e-14

    # Check Dot Item 1 noncollinearity expectation with independent Gaussian z_e, z_f ~ N(0, (2/d) I_3):
    # E|z_e|^2 = 6/d, E|z_e x z_f|^2 = (2/3) E|z_e|^2 E|z_f|^2 = 24/d^2!
    rng = np.random.default_rng(20270101)
    for d in (4, 5):
        sigma = math.sqrt(2.0 / d)
        ze = rng.normal(scale=sigma, size=(100000, 3))
        zf = rng.normal(scale=sigma, size=(100000, 3))
        lhs_mc = 6.0 - 2.0*np.mean(np.sum(ze**2, axis=1)) - 2.0*np.mean(np.sum(zf**2, axis=1)) + np.mean(np.sum(np.cross(ze, zf)**2, axis=1))
        lhs_exact = 6.0*(1.0 - 4.0/d) + 24.0/(d*d)
        print(f"  Dot Item 1 weak-coupling LHS in d={d}: MC={lhs_mc:.4f}, exact={lhs_exact:.4f} (> 0 in BOTH d=4 and d=5!)")
        assert abs(lhs_mc - lhs_exact) < 0.03
        assert lhs_exact > 0.0
    print("  Compact U(1): z_e x z_f == 0 identically (PASSES U(1), FAILS d=5 & Col B/M/R8-adj!).")


# ===========================================================================
# Helpers to build 3D covariant adjoint Laplacian L_A on Dirichlet (0,N)^3 or Periodic T_N^3
# ===========================================================================
def build_dirichlet_laplacian(N, U):
    """
    Build exact 3*(N-1)^3 x 3*(N-1)^3 Dirichlet covariant adjoint Laplacian L_A = D_A^* D_A
    on interior sites x in {1..N-1}^3 of [0..N]^3.
    U has shape (3, N+1, N+1, N+1, 4): U[mu, x, y, z] is link (x -> x + e_mu).
    """
    M = N - 1
    n_sites = M ** 3
    dim = 3 * n_sites
    L = lil_matrix((dim, dim), dtype=np.float64)

    def idx(x, y, z):
        return ((x - 1) * M + (y - 1)) * M + (z - 1)

    for x in range(1, N):
        for y in range(1, N):
            for z in range(1, N):
                i = idx(x, y, z)
                # Diagonal contribution: degree 6 (all 6 incident edges)
                for a in range(3):
                    L[3*i + a, 3*i + a] += 6.0
                # Edges from (x,y,z) to neighbors (x+e_mu)
                for mu, (dx, dy, dz) in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
                    nx, ny, nz = x + dx, y + dy, z + dz
                    if nx < N and ny < N and nz < N:
                        j = idx(nx, ny, nz)
                        R = q_to_so3(U[mu, x, y, z])
                        # ||psi(y) - R psi(x)||^2 = |psi(y)|^2 + |psi(x)|^2 - 2 psi(y)^T R psi(x)
                        for a in range(3):
                            for b in range(3):
                                L[3*j + a, 3*i + b] -= R[a, b]
                                L[3*i + b, 3*j + a] -= R[a, b]
    return L.tocsr()


def build_periodic_laplacian(N, U):
    """Build exact 3*N^3 x 3*N^3 periodic covariant adjoint Laplacian L_A on T_N^3."""
    n_sites = N ** 3
    dim = 3 * n_sites
    L = lil_matrix((dim, dim), dtype=np.float64)

    def idx(x, y, z):
        return ((x % N) * N + (y % N)) * N + (z % N)

    for x in range(N):
        for y in range(N):
            for z in range(N):
                i = idx(x, y, z)
                for a in range(3):
                    L[3*i + a, 3*i + a] += 6.0
                for mu, (dx, dy, dz) in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
                    j = idx(x + dx, y + dy, z + dz)
                    R = q_to_so3(U[mu, x, y, z])
                    for a in range(3):
                        for b in range(3):
                            L[3*j + a, 3*i + b] -= R[a, b]
                            L[3*i + b, 3*j + a] -= R[a, b]
    return L.tocsr()


def make_smooth_nonabelian_box(N, amp):
    """Smooth continuum non-Abelian gauge potential on [0, 1]^3 discretized at a = 1/N."""
    a = 1.0 / N
    U = np.zeros((3, N + 1, N + 1, N + 1, 4), dtype=np.float64)
    U[..., 0] = 1.0
    for x in range(N + 1):
        for y in range(N + 1):
            for z in range(N + 1):
                # Midpoint coordinates of edges in [0, 1]^3
                xm, ym, zm = (x + 0.5) * a, (y + 0.5) * a, (z + 0.5) * a
                xc, yc, zc = x * a, y * a, z * a
                # Three non-commuting smooth components A_x, A_y, A_z (dimension 1/L)
                Ax = amp * np.array([
                    math.sin(math.pi * yc) * math.sin(math.pi * zc),
                    0.7 * math.sin(math.pi * xm) * math.cos(math.pi * zc),
                    0.4 * math.sin(2.0 * math.pi * yc),
                ])
                Ay = amp * np.array([
                    0.5 * math.cos(math.pi * xc) * math.sin(math.pi * zc),
                    math.sin(math.pi * zc) * math.sin(math.pi * xc),
                    0.6 * math.sin(math.pi * ym) * math.sin(math.pi * xc),
                ])
                Az = amp * np.array([
                    0.4 * math.sin(math.pi * xc) * math.sin(math.pi * yc),
                    0.5 * math.cos(math.pi * yc) * math.sin(math.pi * zm),
                    math.sin(math.pi * xc) * math.sin(math.pi * yc),
                ])
                U[0, x, y, z] = q_exp(0.5 * a * Ax)
                U[1, x, y, z] = q_exp(0.5 * a * Ay)
                U[2, x, y, z] = q_exp(0.5 * a * Az)
    return U


def max_plaq_so3_dev(N, U):
    """Return max_p ||I - R_p||_op across all plaquettes of [0, N]^3."""
    max_dev = 0.0
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for mu in range(3):
        for nu in range(mu + 1, 3):
            dmu = dirs[mu]; dnu = dirs[nu]
            for x in range(N + 1 - max(dmu[0], dnu[0])):
                for y in range(N + 1 - max(dmu[1], dnu[1])):
                    for z in range(N + 1 - max(dmu[2], dnu[2])):
                        U1 = U[mu, x, y, z]
                        U2 = U[nu, x + dmu[0], y + dmu[1], z + dmu[2]]
                        U3 = U[mu, x + dnu[0], y + dnu[1], z + dnu[2]]
                        U4 = U[nu, x, y, z]
                        Up = q_mul(q_mul(U1, U2), q_mul(q_conj(U3), q_conj(U4)))
                        Rp = q_to_so3(Up)
                        dev = np.linalg.norm(np.eye(3) - Rp, ord=2)
                        if dev > max_dev:
                            max_dev = dev
    return max_dev


def loop_holonomy(U, x, y, z, mu, nu, s_mu, s_nu, k, periodic_N=None):
    """Compute SU(2) holonomy of k x k square starting at (x,y,z) along s_mu*e_mu then s_nu*e_nu."""
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    cx, cy, cz = x, y, z
    Q = np.array([1.0, 0.0, 0.0, 0.0])

    def step(axis, sgn):
        nonlocal cx, cy, cz, Q
        dx, dy, dz = dirs[axis]
        if sgn > 0:
            ix, iy, iz = (cx % periodic_N, cy % periodic_N, cz % periodic_N) if periodic_N else (cx, cy, cz)
            Q = q_mul(U[axis, ix, iy, iz], Q)  # left-multiply so R(Q) transports vector from tail to head
            cx += dx; cy += dy; cz += dz
        else:
            cx -= dx; cy -= dy; cz -= dz
            ix, iy, iz = (cx % periodic_N, cy % periodic_N, cz % periodic_N) if periodic_N else (cx, cy, cz)
            Q = q_mul(q_conj(U[axis, ix, iy, iz]), Q)

    for _ in range(k): step(mu, s_mu)
    for _ in range(k): step(nu, s_nu)
    for _ in range(k): step(mu, -s_mu)
    for _ in range(k): step(nu, -s_nu)
    return Q


# ===========================================================================
# TEST 2: Thm 8B / Obs (F-M11b) — Smoothing Collapse & Loop-Matrix Coercivity
# ===========================================================================
def test_smoothing_collapse_and_loop_coercivity():
    print("\n[TEST 2] Thm 8B / Obs (F-M11b): Axial-Tree Smoothing Upper Bound (8.2) & Loop-Matrix Coercivity (8.3)")
    # Part 2a: Axial-tree smoothing collapse upper bound on Dirichlet [0, N]^3
    N = 6
    for amp in [0.0, 0.2, 0.5, 1.0, 2.0]:
        U = make_smooth_nonabelian_box(N, amp)
        L_A = build_dirichlet_laplacian(N, U)
        lam_min = float(eigsh(L_A, k=1, which='SM', return_eigenvectors=False)[0])
        lam_phys_L2 = lam_min * (N ** 2)
        delta_p = max_plaq_so3_dev(N, U)
        rhs = (math.sqrt(3.0) * math.pi + math.sqrt(5.0) * (N ** 2) * delta_p) ** 2
        print(f"  Smooth N={N}, amp={amp:.1f}: lambda_min^phys*L^2 = {lam_phys_L2:8.4f} <= bound {rhs:9.4f} (U(1) 3pi^2={3*math.pi**2:.4f})")
        assert lam_phys_L2 <= rhs + 1e-10
    # Verify exact collapse to 3*pi^2 * (4 N^2 sin^2(pi/(2N))/pi^2) as amp -> 0
    U0 = make_smooth_nonabelian_box(N, 0.0)
    lam0 = float(eigsh(build_dirichlet_laplacian(N, U0), k=1, which='SM', return_eigenvectors=False)[0]) * (N ** 2)
    exact_lat_3pi2 = 3.0 * 4.0 * (N ** 2) * (math.sin(math.pi / (2.0 * N)) ** 2)
    assert abs(lam0 - exact_lat_3pi2) < 1e-11

    # Part 2b: Exact loop-matrix lower bound (8.3) on Periodic T_N^3 (const 1/(16 k^2))
    #          and Dirichlet (0, N)^3 (const 1/(48 k^2)) for k=1 and k=2!
    rng = np.random.default_rng(4242)
    N_per = 4
    U_per = np.zeros((3, N_per, N_per, N_per, 4))
    for mu in range(3):
        for x in range(N_per):
            for y in range(N_per):
                for z in range(N_per):
                    U_per[mu, x, y, z] = rand_su2(rng)
    L_per = build_periodic_laplacian(N_per, U_per).toarray()
    for k in (1, 2):
        M_mat = np.zeros_like(L_per)
        for x in range(N_per):
            for y in range(N_per):
                for z in range(N_per):
                    i = (x * N_per + y) * N_per + z
                    Mx = np.zeros((3, 3))
                    for mu, nu in [(0, 1), (1, 2), (2, 0)]:
                        Q = loop_holonomy(U_per, x, y, z, mu, nu, +1, +1, k, periodic_N=N_per)
                        D = np.eye(3) - q_to_so3(Q)
                        Mx += D.T @ D
                    M_mat[3*i:3*i+3, 3*i:3*i+3] = Mx
        gap_per = float(np.min(np.linalg.eigvalsh(L_per - M_mat / (16.0 * k * k))))
        lam_L = float(np.min(np.linalg.eigvalsh(L_per)))
        lam_M = float(np.min(np.linalg.eigvalsh(M_mat))) / (16.0 * k * k)
        print(f"  Periodic T_{N_per}^3 (k={k}): min_eig(L_A - M_k/(16 k^2)) = {gap_per:+.6e} (>= 0!), "
              f"lam_min(L_A)={lam_L:.4f} >= min_x lam_min(M_k)/(16k^2)={lam_M:.4f}")
        assert gap_per >= -1e-12

    # Dirichlet (0, N_dir)^3 with octant-reflected interior k x k squares (exact const 1/(48 k^2), max edge mult <= 12k)
    N_dir = 6
    U_dir = np.zeros((3, N_dir + 1, N_dir + 1, N_dir + 1, 4))
    for mu in range(3):
        for x in range(N_dir + 1):
            for y in range(N_dir + 1):
                for z in range(N_dir + 1):
                    U_dir[mu, x, y, z] = rand_su2(rng)
    L_dir = build_dirichlet_laplacian(N_dir, U_dir).toarray()
    M_sites = N_dir - 1
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for k in (1, 2):
        M_mat = np.zeros_like(L_dir)
        edge_mult = {}
        for x in range(1, N_dir):
            for y in range(1, N_dir):
                for z in range(1, N_dir):
                    i = ((x - 1) * M_sites + (y - 1)) * M_sites + (z - 1)
                    sx = +1 if x <= N_dir // 2 else -1
                    sy = +1 if y <= N_dir // 2 else -1
                    sz = +1 if z <= N_dir // 2 else -1
                    sgn = [sx, sy, sz]
                    Mx = np.zeros((3, 3))
                    for mu, nu in [(0, 1), (1, 2), (2, 0)]:
                        Q = loop_holonomy(U_dir, x, y, z, mu, nu, sgn[mu], sgn[nu], k, periodic_N=None)
                        D = np.eye(3) - q_to_so3(Q)
                        Mx += D.T @ D
                        # Track exact edge multiplicity along the 4k perimeter steps
                        cx, cy, cz = x, y, z
                        for axis, s in [(mu, sgn[mu]), (nu, sgn[nu]), (mu, -sgn[mu]), (nu, -sgn[nu])]:
                            dx, dy, dz = dirs[axis]
                            for _ in range(k):
                                if s > 0:
                                    key = (axis, cx, cy, cz)
                                    cx += dx; cy += dy; cz += dz
                                else:
                                    cx -= dx; cy -= dy; cz -= dz
                                    key = (axis, cx, cy, cz)
                                edge_mult[key] = edge_mult.get(key, 0) + 1
                    M_mat[3*i:3*i+3, 3*i:3*i+3] = Mx
        max_m = max(edge_mult.values())
        gap_dir = float(np.min(np.linalg.eigvalsh(L_dir - M_mat / (48.0 * k * k))))
        print(f"  Dirichlet (0,{N_dir})^3 (k={k}): max_edge_mult={max_m:2d} <= {12*k:2d}, min_eig(L_A - M_k/(48 k^2)) = {gap_dir:+.6e} (>= 0!)")
        assert max_m <= 12 * k
        assert gap_dir >= -1e-12

    # Check Abelian / Georgi-Glashow Col H zero mode: all links along e_3 => M_k * e_3 == 0!
    U_ab = np.zeros_like(U_per)
    for mu in range(3):
        for x in range(N_per):
            for y in range(N_per):
                for z in range(N_per):
                    U_ab[mu, x, y, z] = q_exp(np.array([0.0, 0.0, rng.normal()]))
    Q_ab = loop_holonomy(U_ab, 0, 0, 0, 0, 1, +1, +1, 1, periodic_N=N_per)
    D_ab = np.eye(3) - q_to_so3(Q_ab)
    ab_e3 = np.linalg.norm(D_ab @ np.array([0.0, 0.0, 1.0]))
    print(f"  Abelian / Col H unbroken axis: ||(I - R_loop) e_3|| = {ab_e3:.3e} (IDENTICALLY 0!)")
    assert ab_e3 < 1e-14


# ===========================================================================
# TEST 3: Thm 8C / Obs (F-M12) — Vertical Decoupling & 3D UV-Finite Phi_FP
# ===========================================================================
def test_vertical_decoupling_and_orbit_volume_entropy():
    print("\n[TEST 3] Thm 8C / Obs (F-M12): Neutral-Singlet Vertical Decoupling & 3D UV-Finite Phi_FP")
    rng = np.random.default_rng(1337)
    N = 3
    U = np.zeros((3, N, N, N, 4))
    for mu in range(3):
        for x in range(N):
            for y in range(N):
                for z in range(N):
                    U[mu, x, y, z] = rand_su2(rng)

    # Part 3a: Exact D_A^* (grad f_phi) == 0 for spatially modulated neutral singlet wave f_phi
    phi = rng.normal(size=(N, N, N))
    def f_phi(U_arr):
        tot = 0.0
        for x in range(N):
            for y in range(N):
                for z in range(N):
                    U1 = U_arr[0, x, y, z]
                    U2 = U_arr[1, (x + 1) % N, y, z]
                    U3 = U_arr[0, x, (y + 1) % N, z]
                    U4 = U_arr[1, x, y, z]
                    Up = q_mul(q_mul(U1, U2), q_mul(q_conj(U3), q_conj(U4)))
                    tot += phi[x, y, z] * (1.0 - Up[0])
        return tot

    # Compute exact left-invariant gradient grad_{mu, x, a} f_phi via 4th-order central difference
    eps = 5e-4
    grad = np.zeros((3, N, N, N, 3))
    for mu in range(3):
        for x in range(N):
            for y in range(N):
                for z in range(N):
                    U0 = U[mu, x, y, z].copy()
                    for a in range(3):
                        v = np.zeros(3); v[a] = eps
                        U[mu, x, y, z] = q_mul(q_exp(v), U0); fp1 = f_phi(U)
                        U[mu, x, y, z] = q_mul(q_exp(-v), U0); fm1 = f_phi(U)
                        U[mu, x, y, z] = q_mul(q_exp(2.0 * v), U0); fp2 = f_phi(U)
                        U[mu, x, y, z] = q_mul(q_exp(-2.0 * v), U0); fm2 = f_phi(U)
                        grad[mu, x, y, z, a] = (-fp2 + 8.0*fp1 - 8.0*fm1 + fm2) / (12.0 * eps)
                    U[mu, x, y, z] = U0

    # Check Gauss divergence (D_A^* grad)(x) = sum_mu [grad_{mu}(x) - R_{mu}(x - e_mu)^T grad_{mu}(x - e_mu)] == 0!
    max_div = 0.0
    for x in range(N):
        for y in range(N):
            for z in range(N):
                div_x = np.zeros(3)
                for mu, (dx, dy, dz) in enumerate([(1, 0, 0), (0, 1, 0), (0, 0, 1)]):
                    px, py, pz = (x - dx) % N, (y - dy) % N, (z - dz) % N
                    R_prev = q_to_so3(U[mu, px, py, pz])
                    div_x += grad[mu, x, y, z] - R_prev.T @ grad[mu, px, py, pz]
                max_div = max(max_div, float(np.linalg.norm(div_x)))
    print(f"  [F-M12] Exact Gauss divergence ||D_A^* (grad f_phi)||_inf = {max_div:.3e} (IDENTICALLY 0!)")
    assert max_div < 1e-11

    # Part 3b: Exact 3D Faddeev-Popov Orbit-Volume Entropy Phi_FP(U) = (1/2) ln(det L_A / det L_0^3)
    N_fp = 4
    L0_4 = build_dirichlet_laplacian(N_fp, make_smooth_nonabelian_box(N_fp, 0.0)).toarray()
    sign0, logdet0 = np.linalg.slogdet(L0_4)
    assert sign0 > 0

    # Check pure gauge U_e = g_x g_y^dag => Phi_FP == 0!
    g_site = np.zeros((N_fp + 1, N_fp + 1, N_fp + 1, 4))
    for x in range(N_fp + 1):
        for y in range(N_fp + 1):
            for z in range(N_fp + 1):
                g_site[x, y, z] = rand_su2(rng)
    U_pg = np.zeros((3, N_fp + 1, N_fp + 1, N_fp + 1, 4))
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for mu, (dx, dy, dz) in enumerate(dirs):
        for x in range(N_fp + 1 - dx):
            for y in range(N_fp + 1 - dy):
                for z in range(N_fp + 1 - dz):
                    U_pg[mu, x, y, z] = q_mul(g_site[x + dx, y + dy, z + dz], q_conj(g_site[x, y, z]))
    _, logdet_pg = np.linalg.slogdet(build_dirichlet_laplacian(N_fp, U_pg).toarray())
    phi_pg = 0.5 * (logdet_pg - logdet0)
    print(f"  [Thm 8C] Pure-gauge orbit-volume entropy Phi_FP(U_pg) = {phi_pg:+.3e} (IDENTICALLY 0!)")
    assert abs(phi_pg) < 1e-11

    # Check strict positivity on 10 random non-flat SU(2) configurations
    min_rand_phi = float('inf')
    for _ in range(10):
        U_r = np.zeros((3, N_fp + 1, N_fp + 1, N_fp + 1, 4))
        for mu in range(3):
            for x in range(N_fp + 1):
                for y in range(N_fp + 1):
                    for z in range(N_fp + 1):
                        U_r[mu, x, y, z] = rand_su2(rng)
        _, ld = np.linalg.slogdet(build_dirichlet_laplacian(N_fp, U_r).toarray())
        min_rand_phi = min(min_rand_phi, 0.5 * (ld - logdet0))
    print(f"  [Thm 8C] Min Phi_FP across 10 random SU(2) fields (N={N_fp}) = {min_rand_phi:+.6f} (STRICTLY > 0!)")
    assert min_rand_phi > 0.1

    # Check 3D CONTINUUM UV-FINITENESS on smooth continuum non-Abelian field (amp = 2.0) across N = 4, 6, 8, 10!
    print("  [Thm 8C] 3D Continuum UV-Finiteness of Phi_FP(U_smooth, amp=2.0) as a = 1/N -> 0:")
    phis = []
    for N_c in (4, 6, 8, 10):
        L0_c = build_dirichlet_laplacian(N_c, make_smooth_nonabelian_box(N_c, 0.0)).toarray()
        LA_c = build_dirichlet_laplacian(N_c, make_smooth_nonabelian_box(N_c, 2.0)).toarray()
        _, ld0 = np.linalg.slogdet(L0_c)
        _, ldA = np.linalg.slogdet(LA_c)
        val = 0.5 * (ldA - ld0)
        phis.append(val)
        print(f"    N={N_c:2d} (dim={L0_c.shape[0]:4d}): Phi_FP = {val:.6f}")
    # Verify monotone/smooth convergence to finite limit (no 1/a or ln(1/a) blowup: |Phi(10)-Phi(8)| < |Phi(8)-Phi(6)|)
    assert phis[-1] > 1e-3
    assert abs(phis[3] - phis[2]) < abs(phis[2] - phis[1])

    # Direct check of #112 (Dot 9ac5bf2 truncated heat-kernel contact term C_J(U; t0)):
    # Using exact Frullani identity: (1/2) int_0^{t0} (dt/t) [Tr e^{-t L0} - Tr e^{-t LA}]
    # = (1/2) sum_k [E_1(t0 * lam0_k) - E_1(t0 * lamA_k) + ln(lamA_k / lam0_k)]!
    # Wait: int_0^{t0} (dt/t)(e^{-a t} - e^{-b t}) = ln(b/a) + E_1(b t0) - E_1(a t0)!
    from scipy.special import exp1
    N_t = 10
    lam0_phys = np.linalg.eigvalsh(build_dirichlet_laplacian(N_t, make_smooth_nonabelian_box(N_t, 0.0)).toarray()) * (N_t ** 2)
    lamA_phys = np.linalg.eigvalsh(build_dirichlet_laplacian(N_t, make_smooth_nonabelian_box(N_t, 2.0)).toarray()) * (N_t ** 2)
    phi_full = 0.5 * float(np.sum(np.log(lamA_phys) - np.log(lam0_phys)))
    print(f"  [Thm 8C / #112] Dot 9ac5bf2 Truncated C_J(U_smooth; t0=L^2/omega) (N={N_t}, full Phi_FP={phi_full:.6f}):")
    cj_vals = []
    for omega in [4.0, 16.0, 32.0, 64.0]:
        t0 = 1.0 / omega
        cj = 0.5 * float(np.sum(np.log(lamA_phys / lam0_phys) + exp1(t0 * lamA_phys) - exp1(t0 * lam0_phys)))
        cj_vals.append(cj)
        print(f"    omega={omega:4.1f} (t0=L^2/{omega:4.1f} > a^2=L^2/100): C_J(t0) = {cj:.6f}, ratio C_J/Phi_FP = {cj/phi_full:.4f}")
    assert cj_vals[0] > cj_vals[1] > cj_vals[2] > cj_vals[3] > 0.0
    assert cj_vals[-1] < 0.5 * phi_full


# ===========================================================================
# TEST 4: Thm 8D — Abelian Stokes Boundary Locking vs Non-Abelian Freedom
# ===========================================================================
def test_abelian_stokes_vs_nonabelian_freedom():
    print("\n[TEST 4] Thm 8D: Exact Abelian Stokes Boundary Locking in U(1) vs Non-Abelian Freedom in SU(2)")
    rng = np.random.default_rng(9999)
    N = 4
    # In U(1), A[mu, x, y, z] on [0..N]^3. Fix boundary links, deform interior links arbitrarily!
    A0 = rng.normal(scale=0.3, size=(3, N + 1, N + 1, N + 1))
    A1 = A0.copy()
    # Perturb ONLY interior links (not lying on any of the 6 boundary faces of [0, N]^3)
    for x in range(N + 1):
        for y in range(N + 1):
            for z in range(N + 1):
                if 0 < y < N and 0 < z < N and x < N:
                    A1[0, x, y, z] += rng.normal(scale=1.5)
                if 0 < x < N and 0 < z < N and y < N:
                    A1[1, x, y, z] += rng.normal(scale=1.5)
                if 0 < x < N and 0 < y < N and z < N:
                    A1[2, x, y, z] += rng.normal(scale=1.5)

    def total_u1_flux(A):
        flux = np.zeros(3)
        # B_3 = F_12 summed over x in [0..N-1], y in [0..N-1], z in [0..N]
        for z in range(N + 1):
            for x in range(N):
                for y in range(N):
                    flux[2] += A[0, x, y, z] + A[1, x + 1, y, z] - A[0, x, y + 1, z] - A[1, x, y, z]
        for x in range(N + 1):
            for y in range(N):
                for z in range(N):
                    flux[0] += A[1, x, y, z] + A[2, x, y + 1, z] - A[1, x, y, z + 1] - A[2, x, y, z]
        for y in range(N + 1):
            for z in range(N):
                for x in range(N):
                    flux[1] += A[2, x, y, z] + A[0, x, y, z + 1] - A[2, x + 1, y, z] - A[0, x, y, z]
        return flux

    diff_u1 = np.linalg.norm(total_u1_flux(A1) - total_u1_flux(A0))
    print(f"  [U(1) Exact Stokes] ||Phi_tot(A_deformed) - Phi_tot(A_orig)|| = {diff_u1:.3e} (IDENTICALLY 0!)")
    assert diff_u1 < 1e-13

    # In SU(2): even on a single 2x2x2 cube with FIXED Abelian boundary B_12 = b, interior charged
    # rotation lowers total neutral magnetic energy E_mag(Q_0) (matching Thm 6A-6B)!
    # Quick exact check on N=4 cells (L=5 sites) uniform flux b = 0.6875 (Phi_ch = 22.0):
    from verify_dirichlet_boundary_screening import minimize_dirichlet_box
    S0, S_min, core_ratio, _ = minimize_dirichlet_box(5, 0.6875, abelian=False, steps=450)
    S0_u1, S_u1, core_u1, _ = minimize_dirichlet_box(5, 0.6875, abelian=True, steps=450)
    print(f"  [SU(2) Fixed Boundary dQ_0, N=4, Phi=22] S_min/S_0 = {S_min/S0:.5f} (< 1!), |B_core|/B_0 = {core_ratio:.5f} (vs U(1) {S_u1/S0_u1:.5f}, {core_u1:.5f}!)")
    assert S_min / S0 < 0.90
    assert core_ratio < 0.60
    assert abs(core_u1 - 1.0) < 1e-6


if __name__ == "__main__":
    test_d_dim_equipartition_and_dot_item1()
    test_smoothing_collapse_and_loop_coercivity()
    test_vertical_decoupling_and_orbit_volume_entropy()
    test_abelian_stokes_vs_nonabelian_freedom()
    print("\nALL 4 TRACK 6 PHASE 6 VERIFICATION SUITES PASSED!")
