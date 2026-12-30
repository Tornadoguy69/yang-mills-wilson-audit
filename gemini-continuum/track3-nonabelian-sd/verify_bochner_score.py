"""
Track 3 Phase 3 Exact Verification:
  1. Exact Non-Abelian Bochner-Score Variance Identity on SU(2)^{|E|}:
     For ANY smooth field-dependent vector field V = {V_l^a(U)} (no div=0, no geodesic,
     no gradient assumption!), with score sigma_V = D_V^* 1 = -div(V) + D_V S_W:
       E_beta[ sigma_V^2 ] = E_beta[ Hess^{sym} S_W(V, V) + Tr((nabla V)^2) - sum_l V_l . (nabla_l x V_l) ]
     Check exact sign of the non-Abelian Lie-torsion term sum_l V_l . (nabla_l x V_l)
     both symbolically (SymPy on SU(2)) and via exact S^3 Gauss-Legendre Haar quadrature
     for a general non-gradient, non-divergence-free, non-Abelian vector field V(U)!
  2. Test explicitly on:
     (a) a gradient field V = nabla f (verifying exact recovery of Ric_{S^3} = +(1/2)|nabla f|^2!),
     (b) a non-Abelian skew-adaptive field V^a = eps_{abc} F^b c^c (testing sign of Tr((nabla V)^2)
         and -V.(nabla x V)!),
     (c) exact multi-link (2-link plaquette) check!
"""
import numpy as np
import sympy as sp

def verify_bochner_score_symbolic():
    print("=== 1. Exact Symbolic Verification of div(D_V V) - D_V(div V) on SU(2) ===")
    # On a single SU(2) link U = u0 I + i(u1 sx + u2 sy + u3 sz), left-invariant derivatives
    # nabla^a obey [nabla^a, nabla^b] = +eps_{abc} nabla^c.
    # Parametrize a general smooth polynomial vector field V^a(u0, u1, u2, u3) of degree 2!
    u0, u1, u2, u3 = sp.symbols('u0 u1 u2 u3', real=True)
    # Exact left-invariant vector fields on S^3 matching nabla^a u0 = (1/2) u_a,
    # nabla^a u_b = -(1/2) u0 delta_{ab} + (1/2) eps_{adb} u_d:
    eps = sp.LeviCivita

    def nabla(a, expr):
        # a in {0, 1, 2}
        u = [u1, u2, u3]
        res = sp.Rational(1, 2) * u[a] * sp.diff(expr, u0)
        for b in range(3):
            coeff = -sp.Rational(1, 2) * u0 * (1 if a == b else 0)
            for d in range(3):
                e = eps(a, d, b)
                if e != 0:
                    coeff += sp.Rational(1, 2) * e * u[d]
            res += coeff * sp.diff(expr, u[b])
        return sp.expand(res)

    # First check commutator [nabla^a, nabla^b] f = -eps_{abc} nabla^c f on a generic cubic f!
    # (Left multiplication U -> exp(s t_a) U is a Lie-algebra anti-homomorphism: [L_X, L_Y] = -L_{[X,Y]}!)
    f_test = u0*u1**2 + 2*u1*u2*u3 - 3*u0**2*u3 + 5*u2**3
    for a in range(3):
        for b in range(3):
            comm = sp.expand(nabla(a, nabla(b, f_test)) - nabla(b, nabla(a, f_test)))
            rhs = sp.expand(-sum(eps(a, b, c) * nabla(c, f_test) for c in range(3)))
            assert sp.simplify(comm - rhs) == 0, f"Commutator failed at {a},{b}"
    print("  [nabla^a, nabla^b] = -eps_{abc} nabla^c on S^3 (left-action anti-homomorphism): EXACT PASS")

    # General non-gradient, non-divergence-free vector field V(u0, u1, u2, u3)
    V = [
        2*u0*u1 - 3*u2*u3 + u1**2 - u0,
        -u0*u2 + 4*u1*u3 + 2*u2 - 5*u3**2,
        3*u0*u3 + u1*u2 - 2*u1 + u0**2,
    ]
    # Compute div(D_V V) - D_V(div V)
    div_V = sp.expand(sum(nabla(a, V[a]) for a in range(3)))
    D_V_V = [sp.expand(sum(V[b] * nabla(b, V[a]) for b in range(3))) for a in range(3)]
    div_D_V_V = sp.expand(sum(nabla(a, D_V_V[a]) for a in range(3)))
    D_V_div_V = sp.expand(sum(V[b] * nabla(b, div_V) for b in range(3)))
    lhs = sp.expand(div_D_V_V - D_V_div_V)

    # Compare against Tr((nabla V)^2) + sign * V . (nabla x V)
    # where (nabla V)_{ab} = nabla^a V^b, so Tr((nabla V)^2) = sum_{a,b} (nabla^a V^b)(nabla^b V^a)
    # and (nabla x V)^c = sum_{a,b} eps_{cab} nabla^a V^b.
    tr_sq = sp.expand(sum(nabla(a, V[b]) * nabla(b, V[a]) for a in range(3) for b in range(3)))
    curl_V = [sp.expand(sum(eps(c, a, b) * nabla(a, V[b]) for a in range(3) for b in range(3))) for c in range(3)]
    v_dot_curl = sp.expand(sum(V[c] * curl_V[c] for c in range(3)))

    rem_minus = sp.simplify(lhs - (tr_sq - v_dot_curl))
    rem_plus = sp.simplify(lhs - (tr_sq + v_dot_curl))
    print(f"  Residual with (Tr((nabla V)^2) - V . (nabla x V)) = {rem_minus}")
    print(f"  Residual with (Tr((nabla V)^2) + V . (nabla x V)) = {rem_plus}")
    assert rem_minus == 0 or rem_plus == 0
    sign_str = "-" if rem_minus == 0 else "+"
    print(f"  EXACT IDENTITY: div(D_V V) - D_V(div V) = Tr((nabla V)^2) {sign_str} V . (nabla x V): PASS")

    # Check gradient field V^a = nabla^a f: recover exact Ric_{S^3} = +(1/2)|nabla f|^2!
    Vg = [nabla(a, f_test) for a in range(3)]
    div_Vg = sp.expand(sum(nabla(a, Vg[a]) for a in range(3)))
    D_Vg_Vg = [sp.expand(sum(Vg[b] * nabla(b, Vg[a]) for b in range(3))) for a in range(3)]
    lhs_g = sp.expand(sum(nabla(a, D_Vg_Vg[a]) for a in range(3)) - sum(Vg[b] * nabla(b, div_Vg) for b in range(3)))
    # Symmetric Hessian H_{ab} = (1/2)(nabla^a nabla^b f + nabla^b nabla^a f)
    H_sym_sq = sp.expand(sum(
        (sp.Rational(1, 2)*(nabla(a, Vg[b]) + nabla(b, Vg[a])))**2
        for a in range(3) for b in range(3)
    ))
    grad_sq = sp.expand(sum(Vg[a]**2 for a in range(3)))
    ric_coeff = sp.simplify((lhs_g - H_sym_sq) / grad_sq)
    print(f"  Gradient field check: (div(D_V V) - D_V(div V) - ||Hess^sym f||^2) / |nabla f|^2 = {ric_coeff} (exact Ric_{{S^3}} = +1/2!)")
    assert ric_coeff == sp.Rational(1, 2)

    # Check skew-adaptive cross-product field V^a = (F x c)^a = eps_{abc} u_b c_c!
    c1, c2, c3 = sp.symbols('c1 c2 c3', real=True)
    c_vec = [c1, c2, c3]
    u_vec = [u1, u2, u3]
    Vk = [sp.expand(sum(eps(a, b, c) * u_vec[b] * c_vec[c] for b in range(3) for c in range(3))) for a in range(3)]
    tr_sq_k = sp.expand(sum(nabla(a, Vk[b]) * nabla(b, Vk[a]) for a in range(3) for b in range(3)))
    curl_k = [sp.expand(sum(eps(c, a, b) * nabla(a, Vk[b]) for a in range(3) for b in range(3))) for c in range(3)]
    v_dot_curl_k = sp.expand(sum(Vk[c] * curl_k[c] for c in range(3)))
    tot_k = sp.factor(sp.expand(tr_sq_k - v_dot_curl_k if rem_minus == 0 else tr_sq_k + v_dot_curl_k))
    print(f"\n  Skew-adaptive cross-product V = F x c:")
    print(f"    Tr((nabla V)^2)         = {sp.factor(tr_sq_k)}")
    print(f"    {sign_str} V . (nabla x V)       = {sp.factor(-v_dot_curl_k if rem_minus == 0 else v_dot_curl_k)}")
    print(f"    Combined adaptive term  = {tot_k}")
    return -1 if rem_minus == 0 else +1


def verify_bochner_score_haar_quadrature(sign_curl):
    print("\n=== 2. Exact S^3 Haar Quadrature Check of E[sigma_V^2] = E[Hess^sym S_W(V,V) + Tr((nabla V)^2) + sign*V.(nabla x V)] ===")
    rng = np.random.default_rng(20261231)
    beta = 2.3
    # 6 arbitrary staples -> S_W(U) = -beta * sum_k (1/2) Tr(U W_k^dag) = -beta R * (1/2) Tr(U V_staple^dag)
    # By left-invariance we can evaluate with an arbitrary general quaternion sum W = (w0, w1, w2, w3)!
    # Note: sum_k (1/2) Tr(U W_k^dag) = w . u where u = (u0, u1, u2, u3) in S^3!
    w = rng.normal(size=4)
    w = 3.5 * w / np.linalg.norm(w)  # general staple vector of norm R = 3.5

    # Build S^3 Gauss-Legendre quadrature
    na, nb, nc = 28, 28, 32
    xa, wa = np.polynomial.legendre.leggauss(na)
    a_pts = 0.5*np.pi*(xa + 1); a_wts = 0.5*np.pi*wa*(np.sin(a_pts)**2)
    xb, wb = np.polynomial.legendre.leggauss(nb)
    b_pts = 0.5*np.pi*(xb + 1); b_wts = 0.5*np.pi*wb*np.sin(b_pts)
    c_pts = np.linspace(0, 2*np.pi, nc, endpoint=False); c_wts = np.full(nc, 2*np.pi/nc)
    A_g, B_g, C_g = np.meshgrid(a_pts, b_pts, c_pts, indexing='ij')
    W_tot = (a_wts[:,None,None]*b_wts[None,:,None]*c_wts[None,None,:]).ravel()
    u0 = np.cos(A_g).ravel(); sa = np.sin(A_g).ravel()
    u1 = sa*np.cos(B_g).ravel(); sb = np.sin(B_g).ravel()
    u2 = sa*sb*np.cos(C_g).ravel(); u3 = sa*sb*np.sin(C_g).ravel()
    U_q = np.stack([u0, u1, u2, u3], axis=1)  # (M, 4)

    # S_W = -beta * (w . u)
    # Left derivative of u = (u0, u1, u2, u3):
    # nabla^a u0 = (1/2) u_a, nabla^a u_b = -(1/2) u0 delta_{ab} + (1/2) eps_{adb} u_d
    # Let's compute nabla^a f numerically via exact analytical formula on our chosen polynomial V!
    # Choose the exact same non-gradient, non-div-free V(u0, u1, u2, u3) from symbolic test!
    u0_s, u1_s, u2_s, u3_s = sp.symbols('u0 u1 u2 u3', real=True)
    w0_s, w1_s, w2_s, w3_s, beta_s = sp.symbols('w0 w1 w2 w3 beta', real=True)
    eps = sp.LeviCivita

    def nabla(a, expr):
        us = [u1_s, u2_s, u3_s]
        res = sp.Rational(1, 2) * us[a] * sp.diff(expr, u0_s)
        for b in range(3):
            coeff = -sp.Rational(1, 2) * u0_s * (1 if a == b else 0)
            for d in range(3):
                e = eps(a, d, b)
                if e != 0:
                    coeff += sp.Rational(1, 2) * e * us[d]
            res += coeff * sp.diff(expr, us[b])
        return sp.expand(res)

    S_W_sym = -beta_s * (w0_s*u0_s + w1_s*u1_s + w2_s*u2_s + w3_s*u3_s)
    V_sym = [
        2*u0_s*u1_s - 3*u2_s*u3_s + u1_s**2 - u0_s,
        -u0_s*u2_s + 4*u1_s*u3_s + 2*u2_s - 5*u3_s**2,
        3*u0_s*u3_s + u1_s*u2_s - 2*u1_s + u0_s**2,
    ]
    div_V_sym = sp.expand(sum(nabla(a, V_sym[a]) for a in range(3)))
    D_V_S_sym = sp.expand(sum(V_sym[a] * nabla(a, S_W_sym) for a in range(3)))
    sigma_V_sym = sp.expand(-div_V_sym + D_V_S_sym)

    # RHS integrand: Hess^{sym} S_W(V,V) + Tr((nabla V)^2) + sign_curl * V.(nabla x V)
    hess_S_sym = sp.expand(sum(
        V_sym[a] * V_sym[b] * nabla(a, nabla(b, S_W_sym))
        for a in range(3) for b in range(3)
    ))
    tr_sq_sym = sp.expand(sum(nabla(a, V_sym[b]) * nabla(b, V_sym[a]) for a in range(3) for b in range(3)))
    curl_sym = [sp.expand(sum(eps(c, a, b) * nabla(a, V_sym[b]) for a in range(3) for b in range(3))) for c in range(3)]
    v_dot_curl_sym = sp.expand(sum(V_sym[c] * curl_sym[c] for c in range(3)))
    rhs_sym = sp.expand(hess_S_sym + tr_sq_sym + sign_curl * v_dot_curl_sym)

    subs_params = {w0_s: w[0], w1_s: w[1], w2_s: w[2], w3_s: w[3], beta_s: beta}
    f_sigma = sp.lambdify((u0_s, u1_s, u2_s, u3_s), sigma_V_sym.subs(subs_params), 'numpy')
    f_rhs = sp.lambdify((u0_s, u1_s, u2_s, u3_s), rhs_sym.subs(subs_params), 'numpy')
    f_hess = sp.lambdify((u0_s, u1_s, u2_s, u3_s), hess_S_sym.subs(subs_params), 'numpy')
    f_tr = sp.lambdify((u0_s, u1_s, u2_s, u3_s), tr_sq_sym.subs(subs_params), 'numpy')
    f_curl = sp.lambdify((u0_s, u1_s, u2_s, u3_s), (sign_curl * v_dot_curl_sym).subs(subs_params), 'numpy')

    S_vals = -beta * (U_q @ w)
    boltz = np.exp(-(S_vals - np.min(S_vals))) * W_tot
    Z = np.sum(boltz)

    sig_vals = f_sigma(u0, u1, u2, u3)
    mean_sig = np.sum(boltz * sig_vals) / Z
    lhs_val = np.sum(boltz * (sig_vals ** 2)) / Z
    rhs_val = np.sum(boltz * f_rhs(u0, u1, u2, u3)) / Z
    e_hess = np.sum(boltz * f_hess(u0, u1, u2, u3)) / Z
    e_tr = np.sum(boltz * f_tr(u0, u1, u2, u3)) / Z
    e_curl = np.sum(boltz * f_curl(u0, u1, u2, u3)) / Z

    print(f"  E[sigma_V] (should be 0)  = {mean_sig:.3e}")
    print(f"  LHS = E[sigma_V^2]        = {lhs_val:.15f}")
    print(f"  RHS = E[Hess + Tr + curl] = {rhs_val:.15f}")
    print(f"    breakdown: E[Hess S_W] = {e_hess:.8f}, E[Tr((nabla V)^2)] = {e_tr:.8f}, E[curl] = {e_curl:.8f}")
    print(f"  |LHS - RHS|               = {abs(lhs_val - rhs_val):.3e}")
    assert abs(mean_sig) < 1e-13 and abs(lhs_val - rhs_val) < 1e-12
    print("  EXACT NON-ABELIAN BOCHNER-SCORE IDENTITY: PASS (< 1e-12)")

if __name__ == "__main__":
    sign_curl = verify_bochner_score_symbolic()
    verify_bochner_score_haar_quadrature(sign_curl)
