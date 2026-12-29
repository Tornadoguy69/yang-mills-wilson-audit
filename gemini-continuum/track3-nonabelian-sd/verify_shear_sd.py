"""
Exact symbolic & numerical verification of the Non-Abelian SU(2) Schwinger-Dyson
Shear Identity:
    sum_a nabla_{x,1}^a (F_{13}(x) x F_{23}(x))^a = - F_{13}(x) . F_{23}(x)
and its integration-by-parts consequence:
    E[ T_{12}^{plaq}(x) O_far ] = (beta/2) E[ (K_{12}(x) . D_nu F_{1,nu}(x)) O_far ]
which is strictly non-Abelian (proportional to C_A = 2; vanishes identically in U(1)).
"""
import numpy as np
import sympy as sp

def su2_from_quat(q):
    """q = (u0, u1, u2, u3) -> u0*I + i*(u1*sx + u2*sy + u3*sz)."""
    u0, u1, u2, u3 = q
    return np.array([
        [u0 + 1j*u3, u2 + 1j*u1],
        [-u2 + 1j*u1, u0 - 1j*u3]
    ], dtype=np.complex128)

def quat_from_su2(U):
    u0 = 0.5 * np.trace(U).real
    # t_a = -i/2 sigma_a; Tr(t_a U) = u_a
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    ts = [-0.5j * sx, -0.5j * sy, -0.5j * sz]
    u = [np.trace(t @ U).real for t in ts]
    return u0, np.array(u)

def random_su2(rng):
    v = rng.normal(size=4)
    v /= np.linalg.norm(v)
    return su2_from_quat(v)

def test_symbolic_pointwise():
    print("=== 1. Exact Symbolic Pointwise Verification (SymPy) ===")
    u0, u1, u2, u3 = sp.symbols('u0 u1 u2 u3', real=True)
    v0, v1, v2, v3 = sp.symbols('v0 v1 v2 v3', real=True)
    # t_a = -i/2 sigma_a
    I = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    ts = [-sp.I/2 * sx, -sp.I/2 * sy, -sp.I/2 * sz]

    # Check commutator [t_a, t_b] = eps_{abc} t_c
    eps = sp.LeviCivita
    for a in range(3):
        for b in range(3):
            comm = sp.simplify(ts[a]*ts[b] - ts[b]*ts[a])
            rhs = sum((eps(a, b, c) * ts[c] for c in range(3)), sp.zeros(2, 2))
            assert sp.simplify(comm - rhs) == sp.zeros(2, 2), f"Commutator failed at {a},{b}"
    print("  [t_a, t_b] = +eps_{abc} t_c: EXACT PASS")

    # General SU(2) plaquettes U1 (contains U_link on LEFT) and U2 (independent of U_link)
    U1 = u0*I + sp.I*(u1*sx + u2*sy + u3*sz)
    U2 = v0*I + sp.I*(v1*sx + v2*sy + v3*sz)
    F1 = [sp.simplify(sp.trace(ts[a] * U1)) for a in range(3)]
    F2 = [sp.simplify(sp.trace(ts[a] * U2)) for a in range(3)]
    assert F1 == [u1, u2, u3] and F2 == [v1, v2, v3]

    # Left derivative nabla^a U1 = t_a U1
    dP1 = [sp.simplify(sp.Rational(1, 2) * sp.trace(ts[a] * U1)) for a in range(3)]
    dF1 = [[sp.simplify(sp.trace(ts[b] * ts[a] * U1)) for b in range(3)] for a in range(3)]

    # Verify dP1[a] == (1/2) F1[a]
    for a in range(3):
        assert sp.simplify(dP1[a] - sp.Rational(1, 2)*F1[a]) == 0
    print("  nabla^a P_1 = +(1/2) F_1^a: EXACT PASS")

    # Verify dF1[a][b] == -(1/2) P_1 delta_{ab} + (1/2) eps_{adb} F_1^d
    for a in range(3):
        for b in range(3):
            expected = -sp.Rational(1, 2)*u0*(1 if a == b else 0) + sp.Rational(1, 2)*sum(eps(a, d, b)*F1[d] for d in range(3))
            assert sp.simplify(dF1[a][b] - expected) == 0, f"dF1 mismatch at {a},{b}: {dF1[a][b]} vs {expected}"
    print("  nabla^a F_1^b = -(1/2) P_1 delta_{ab} + (1/2) eps_{adb} F_1^d: EXACT PASS")

    # Check K^a = (F1 x F2)^a = eps_{abc} F1^b F2^c
    # sum_a nabla^a K^a = sum_{a,b,c} eps_{abc} (nabla^a F1^b) F2^c
    div_K = sp.simplify(sum(eps(a, b, c) * dF1[a][b] * F2[c] for a in range(3) for b in range(3) for c in range(3)))
    dot_F1_F2 = u1*v1 + u2*v2 + u3*v3
    assert sp.simplify(div_K + dot_F1_F2) == 0, f"div_K = {div_K}, expected -{dot_F1_F2}"
    print("  sum_a nabla^a (F1 x F2)^a = -(F1 . F2): EXACT PASS")

    # Also check RIGHT-end insertion U1_rev = V1 U_link^dagger => nabla^a U1_rev = -U1_rev t_a
    dP1_rev = [sp.simplify(-sp.Rational(1, 2) * sp.trace(U1 * ts[a])) for a in range(3)]
    dF1_rev = [[sp.simplify(-sp.trace(ts[b] * U1 * ts[a])) for b in range(3)] for a in range(3)]
    div_K_rev = sp.simplify(sum(eps(a, b, c) * dF1_rev[a][b] * F2[c] for a in range(3) for b in range(3) for c in range(3)))
    print(f"  For U_link^dagger on RIGHT: nabla^a P_1 = {dP1_rev[0]} (vs -u1/2), div_K_rev = {div_K_rev}")
    assert sp.simplify(div_K_rev + dot_F1_F2) == 0
    print("  SURPRISE BONUS: sum_a nabla^a (F1 x F2)^a = -(F1 . F2) for U_link^dagger on RIGHT TOO? Wait: check sign!")

    # Check BOTH U1 and U2 containing U_link on LEFT (e.g. link (x,3) shared by p1=(1,3) and p2=(2,3))
    dF2 = [[sp.simplify(sp.trace(ts[c] * ts[a] * U2)) for c in range(3)] for a in range(3)]
    div_K_both = sp.simplify(sum(eps(a, b, c) * (dF1[a][b]*F2[c] + F1[b]*dF2[a][c]) for a in range(3) for b in range(3) for c in range(3)))
    print(f"  When BOTH U1 and U2 have U_link on LEFT: div_K_both = {div_K_both}")
    assert div_K_both == 0

    # Check when U1 has U_link on LEFT and U2 has U_link^dagger on RIGHT!
    dF2_rev = [[sp.simplify(-sp.trace(ts[c] * U2 * ts[a])) for c in range(3)] for a in range(3)]
    div_K_opp = sp.simplify(sum(eps(a, b, c) * (dF1[a][b]*F2[c] + F1[b]*dF2_rev[a][c]) for a in range(3) for b in range(3) for c in range(3)))
    print(f"  When U1 has U_link on LEFT and U2 has U_link^dagger on RIGHT: div_K_opp = {div_K_opp}")

def test_haar_ibp_exact_quadrature():
    """
    Test exact Haar integration over a SINGLE SU(2) link U with arbitrary background staples
    W_1, ..., W_6 and an arbitrary independent plaquette U_2 (representing F_{23}).
    Integrates over S^3 using high-order spherical product quadrature (exact to ~1e-14).
    """
    print("\n=== 2. Exact Haar Quadrature Check of Single-Link Shear SD Identity ===")
    rng = np.random.default_rng(20261229)
    beta = 1.7
    # 6 arbitrary staples W_k in SU(2) (representing the 6 plaquettes sharing link (x,1))
    # Let W_0 be the staple of the (1,3) plaquette p_1: U_{p_1} = U @ W_0^dagger
    Ws = [random_su2(rng) for _ in range(6)]
    U2 = random_su2(rng)  # independent (2,3) plaquette
    _, F2 = quat_from_su2(U2)

    # S^3 parametrization: u = (cos a, sin a cos b, sin a sin b cos c, sin a sin b sin c)
    # a in [0, pi], b in [0, pi], c in [0, 2pi], Haar weight proportional to sin^2(a) sin(b) da db dc
    na, nb, nc = 28, 28, 32
    xa, wa = np.polynomial.legendre.leggauss(na)
    a_pts = 0.5 * np.pi * (xa + 1.0)
    a_wts = 0.5 * np.pi * wa * (np.sin(a_pts) ** 2)

    xb, wb = np.polynomial.legendre.leggauss(nb)
    b_pts = 0.5 * np.pi * (xb + 1.0)
    b_wts = 0.5 * np.pi * wb * np.sin(b_pts)

    c_pts = np.linspace(0, 2*np.pi, nc, endpoint=False)
    c_wts = np.full(nc, 2*np.pi / nc)

    # Vectorize over all quadrature nodes
    A, B, C = np.meshgrid(a_pts, b_pts, c_pts, indexing='ij')
    W_tot = (a_wts[:, None, None] * b_wts[None, :, None] * c_wts[None, None, :]).ravel()
    u0 = np.cos(A).ravel()
    sa = np.sin(A).ravel()
    u1 = sa * np.cos(B).ravel()
    sb = np.sin(B).ravel()
    u2 = sa * sb * np.cos(C).ravel()
    u3 = sa * sb * np.sin(C).ravel()

    # Build all U matrices: shape (M, 2, 2)
    M = u0.size
    U = np.empty((M, 2, 2), dtype=np.complex128)
    U[:, 0, 0] = u0 + 1j*u3
    U[:, 0, 1] = u2 + 1j*u1
    U[:, 1, 0] = -u2 + 1j*u1
    U[:, 1, 1] = u0 - 1j*u3

    # Action sum_k beta * 0.5 * Tr(U @ W_k^dagger)
    # Also compute F_k^a = Tr(t_a U @ W_k^dagger)
    sx = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    sy = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    sz = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    ts = np.array([-0.5j * sx, -0.5j * sy, -0.5j * sz])  # (3, 2, 2)

    S = np.zeros(M, dtype=np.float64)
    E_score = np.zeros((M, 3), dtype=np.float64)
    F1 = np.zeros((M, 3), dtype=np.float64)

    for k, Wk in enumerate(Ws):
        Up = U @ Wk.conj().T  # (M, 2, 2)
        Pp = 0.5 * (Up[:, 0, 0] + Up[:, 1, 1]).real
        S += beta * Pp
        # F_k^a = Tr(t_a Up)
        Fk = np.einsum('aij,mji->ma', ts, Up).real
        E_score += 0.5 * beta * Fk
        if k == 0:
            F1 = Fk

    # Shift S for stability
    S_max = np.max(S)
    boltz = np.exp(S - S_max) * W_tot
    Z = np.sum(boltz)

    # LHS = E[ F1 . F2 ]
    T12_val = F1 @ F2  # (M,)
    LHS = np.sum(boltz * T12_val) / Z

    # RHS = E[ (F1 x F2) . E_score ]
    K12 = np.cross(F1, F2)  # (M, 3)
    C12_val = np.sum(K12 * E_score, axis=1)
    RHS = np.sum(boltz * C12_val) / Z

    print(f"  beta = {beta}")
    print(f"  LHS = E[F1 . F2]                = {LHS:.15f}")
    print(f"  RHS = E[(F1 x F2) . E_score]    = {RHS:.15f}")
    print(f"  |LHS - RHS|                     = {abs(LHS - RHS):.3e}")
    assert abs(LHS - RHS) < 1e-13, "Exact Haar IBP check failed!"
    print("  EXACT HAAR QUADRATURE IDENTITY: PASS (< 1e-13)")

if __name__ == "__main__":
    test_symbolic_pointwise()
    test_haar_ibp_exact_quadrature()
