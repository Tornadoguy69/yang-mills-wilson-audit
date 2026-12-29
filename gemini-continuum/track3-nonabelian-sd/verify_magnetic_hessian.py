"""
Exact SymPy verification of the 1st and 2nd variation of a Wilson plaquette
P_p = (1/2) Tr(U_p) under a general link deformation U_r(s) = exp(s v_r) U_r,
and specifically for a single-direction parallel-transported deformation (Dot 11:23).
"""
import sympy as sp

def main():
    s = sp.Symbol('s', real=True)
    # Build Pauli matrices and t_a = -i/2 sigma_a
    I = sp.eye(2)
    sx = sp.Matrix([[0, 1], [1, 0]])
    sy = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    sz = sp.Matrix([[1, 0], [0, -1]])
    ts = [-sp.I/2 * sx, -sp.I/2 * sy, -sp.I/2 * sz]

    def vec_to_alg(v):
        return v[0]*ts[0] + v[1]*ts[1] + v[2]*ts[2]

    # General SU(2) plaquette U_p = u0 I + i (u1 sx + u2 sy + u3 sz)
    u0, u1, u2, u3 = sp.symbols('u0 u1 u2 u3', real=True)
    Up = u0*I + sp.I*(u1*sx + u2*sy + u3*sz)
    F = sp.Matrix([u1, u2, u3])

    # General transported Lie algebra elements w1, w2, w3, w4 in su(2)
    # U_p(s) = exp(s w1) exp(s w2) exp(s w3) exp(s w4) U_p
    w_vecs = [sp.Matrix(sp.symbols(f'w{k}_1 w{k}_2 w{k}_3', real=True)) for k in range(1, 5)]
    ws = [vec_to_alg(v) for v in w_vecs]

    # Exact expansion of exp(s w1)...exp(s w4) to order s^2
    def exp2(M):
        return I + s*M + sp.Rational(1, 2)*s**2*(M*M)

    prod = exp2(ws[0]) * exp2(ws[1]) * exp2(ws[2]) * exp2(ws[3]) * Up
    P_s = sp.expand(sp.Rational(1, 2) * sp.trace(prod))
    d1 = sp.simplify(sp.diff(P_s, s).subs(s, 0))
    d2 = sp.simplify(sp.diff(P_s, s, 2).subs(s, 0))

    W_sum = sum(w_vecs, sp.zeros(3, 1))
    # Predicted d1 = (1/2) F . W_sum
    pred_d1 = sp.Rational(1, 2) * F.dot(W_sum)
    assert sp.simplify(d1 - pred_d1) == 0, f"d1 mismatch: {sp.simplify(d1 - pred_d1)}"
    print("1st variation: D_v P_p = +(1/2) F_p . (sum_r w_r): EXACT PASS")

    # Predicted d2 = -(1/4) u0 |W_sum|^2 + (1/2) F . (sum_{r<q} w_r x w_q)
    cross_sum = sp.zeros(3, 1)
    for r in range(4):
        for q in range(r+1, 4):
            cross_sum += w_vecs[r].cross(w_vecs[q])
    pred_d2 = -sp.Rational(1, 4) * u0 * W_sum.dot(W_sum) + sp.Rational(1, 2) * F.dot(cross_sum)
    diff_d2 = sp.simplify(d2 - pred_d2)
    print(f"2nd variation check (d2 - pred_d2) = {diff_d2}")
    assert diff_d2 == 0, f"d2 mismatch: {diff_d2}"
    print("2nd variation: D_v^2 (-P_p) = +(1/4) P_p |W_sum|^2 - (1/2) F_p . (sum_{r<q} w_r x w_q): EXACT PASS")

    # Now test single-direction parallel-transported deformation!
    # U_p = U_1 U_2 U_3^dagger U_4^dagger.
    # Deform U_1 -> exp(s v1) U_1, U_3 -> exp(s v3) U_3, keep U_2, U_4 fixed.
    # Then U_p(s) = exp(s v1) U_1 U_2 U_3^dagger exp(-s v3) U_4^dagger
    #             = exp(s v1) U_p U_4 exp(-s v3) U_4^dagger
    #             = exp(s v1) exp(-s Ad_{U_p}(Ad_{U_4}(v3))) U_p
    # Set Ad_{U_4}(v3) = v1 (exact parallel transport of v1 across link 4 to site x+nu!).
    # Then w1 = v1, w2 = 0, w3 = -Ad_{U_p}(v1), w4 = 0!
    v = sp.Matrix(sp.symbols('v1 v2 v3', real=True))
    v_alg = vec_to_alg(v)
    Up_dag = u0*I - sp.I*(u1*sx + u2*sy + u3*sz)
    # Ad_{Up}(v_alg) = Up * v_alg * Up^dagger (valid when u0^2 + |F|^2 = 1)
    Ad_v_alg = sp.simplify(Up * v_alg * Up_dag)
    # Extract vector components: Tr(t_a * (c_b t_b)) = -(1/2) c_a => c_a = -2 Tr(t_a M)
    Ad_v = sp.Matrix([sp.simplify(-2 * sp.trace(ts[a] * Ad_v_alg)) for a in range(3)])

    # Check Rodrigues formula (modulo u0^2 + u1^2 + u2^2 + u3^2 = 1)
    # Note: Up = cos(theta/2) I + i sin(theta/2) n.sigma = exp(-theta n.t)
    # So Ad_{Up}(v) = v - 2 u0 (F x v) + 2 F x (F x v)
    rodrigues_minus = v - 2*u0*F.cross(v) + 2*F.cross(F.cross(v))
    rodrigues_plus = v + 2*u0*F.cross(v) + 2*F.cross(F.cross(v))
    sub_unit = {u0**2: 1 - u1**2 - u2**2 - u3**2}
    err_minus = sp.simplify((Ad_v - rodrigues_minus).subs(sub_unit))
    err_plus = sp.simplify((Ad_v - rodrigues_plus).subs(sub_unit))
    print(f"Ad_{{Up}}(v) vs (v - 2 u0 F x v + 2 F x (F x v)): {err_minus.T}")
    print(f"Ad_{{Up}}(v) vs (v + 2 u0 F x v + 2 F x (F x v)): {err_plus.T}")

    # Compute exact D_v(-P_p) and D_v^2(-P_p) directly from U_p(s) = exp(s v1) U_p exp(-s v1)!
    # WAIT A SECOND! If Ad_{U_4}(v3) = v1, then U_p(s) = exp(s v1) U_p exp(-s v1)!!
    # THAT'S A CONJUGATION OF U_p!! ITS TRACE IS IDENTICALLY CONSTANT!!
    U_conj = exp2(v_alg) * Up * exp2(-v_alg)
    P_conj = sp.simplify(sp.Rational(1, 2) * sp.trace(U_conj))
    print(f"For EXACT parallel transport Ad_{{U_4}}(v3) = v1: P_p(s) = {P_conj} (IDENTICALLY CONSTANT!)")

    # Now check BOTH pieces of D_v^2(-P_p) separately for w1 = v, w3 = -Ad_{Up}(v)!
    W_pt = v - Ad_v
    kin_term = sp.simplify((sp.Rational(1, 4) * u0 * W_pt.dot(W_pt)).subs(sub_unit))
    curv_term = sp.simplify((-sp.Rational(1, 2) * F.dot(v.cross(-Ad_v))).subs(sub_unit))
    F_cross_v_sq = F.cross(v).dot(F.cross(v))
    print(f"  Kinetic term  +(1/4) P_p |v - Ad_Up(v)|^2  = {sp.factor(kin_term)}")
    print(f"  Curvature term -(1/2) F . (v x (-Ad_Up v)) = {sp.factor(curv_term)}")
    print(f"  Sum (kinetic + curvature)                  = {sp.simplify((kin_term + curv_term).subs(sub_unit))}")
    print(f"  Expected u0 * |F x v|^2                    = {sp.factor(u0 * F_cross_v_sq)}")

    # Now what if v3 is scaled by (1 + eps), i.e., a TAPERED parallel transport Ad_{U_4}(v3) = alpha * v1?
    alpha = sp.Symbol('alpha', real=True)
    U_taper = exp2(v_alg) * Up * exp2(-alpha * v_alg)
    P_taper = sp.expand(sp.Rational(1, 2) * sp.trace(U_taper))
    d1_taper = sp.simplify(sp.diff(-P_taper, s).subs(s, 0))
    d2_taper = sp.simplify(sp.diff(-P_taper, s, 2).subs(s, 0))
    print(f"\nTapered parallel transport Ad_{{U_4}}(v3) = alpha * v1:")
    print(f"  D_v (-P_p)   = {sp.factor(d1_taper)}")
    print(f"  D_v^2 (-P_p) = {sp.factor(d2_taper)}")

if __name__ == "__main__":
    main()
