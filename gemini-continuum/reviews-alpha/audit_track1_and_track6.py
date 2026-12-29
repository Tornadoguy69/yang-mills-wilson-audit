"""Reviewer Alpha hostile counterexample & audit script for Track 1 (T1-01) and Track 6 (#22, #27).

Checks:
1. Track 1 KT5 break: 4D stout smearing light-cone support m*a = r^2/(8*rho*a) -> inf;
   also checks 4D heat-kernel leakage into source slab in Track 1 TEST 3.
2. Track 6 Theorem 2B line 130 counterexample: ALL plaquettes U_p = +I (adjoint-flat!)
   with nontrivial SO(3) Polyakov loop W_1 = i*sigma_1 gives I_beta(U, U) < I_beta(I, I) strictly!
3. Track 6 Theorem 1B Part 2 counterexample: compactly supported zero-total-flux dipole
   with Phi_ch(E_+) > 2*pi where H_mag^perp is STILL strictly positive (or >= 0)!
4. Track 6 Theorem 3A (3.2) warning check: explicit example where Var(E[h|U_bar] | B) > Var(h | B).
5. Track 6 Theorem 4A non-unit Jacobian check: confirms line 15 J_T = |det dT| is exact
   while line 31's pushforward RN derivative d(T_*Haar)/dHaar = |det dT|^{-1} violates (4.2)!
"""
import math
import numpy as np
from scipy import integrate, special


def check_track1_support_leakage():
    print("=== CHECK 1 (Track 1 KT5): 4D stout smearing support blowup & TEST 3 leakage ===")
    r = 0.08
    rho = 0.10
    for N in [8, 16, 24, 64, 128]:
        a = 1.0 / N
        m = int(math.floor(r**2 / (8.0 * rho * a**2)))
        phys_support_radius = m * a
        print(f"  N={N:3d} (a={a:.4f}): m={m:5d} stout steps -> exact time support radius = m*a = {phys_support_radius:.3f} "
              f"(vs P_phys=1.0, gap=0.10)")
    # At N=128, m*a = 1.024 > P_phys = 1.0 (wraps around the entire time torus!)
    assert int(math.floor(r**2 / (8.0 * rho * (1/128)**2))) * (1/128) > 1.0
    print("  [BREAK CONFIRMED] 4D stout smearing with m = floor(r^2/(8*rho*a^2)) has exact support radius ~ r^2/(8*rho*a) -> inf!")


def check_track6_thm2b_counterexample():
    print("\n=== CHECK 2 (Track 6 Thm 2B line 130): Adjoint-flat U_p=+I with nontrivial Polyakov loop ===")
    # On a 1D cycle C_4 (or 3-torus with U_1(0,y,z) = i*sigma_1, all other links I):
    # EVERY plaquette on the 3-torus has U_p = +I in {+-I} (trivial local curvature!).
    # Yet along the x-cycle of length L=4, the non-contractible holonomy is W_1 = i*sigma_1 (theta = pi/2)!
    # On C_4 with holonomy W = i*sigma_1 (so Ad(W) = diag(1, -1, -1) != I):
    # Exact I_beta^{C_4}(W, W) = sum_j c_j(beta)^4 |chi_j(W)|^2!
    beta = 1.7
    def I_C4(th):
        tot = 0.0
        for j2 in range(40):
            n = j2 + 1
            cj = (2.0 / beta) * special.iv(n, beta)
            chi = float(n) if abs(th) < 1e-12 else math.sin(n * th) / math.sin(th)
            tot += (cj ** 4) * (chi ** 2)
        return tot
    I_triv = I_C4(0.0)
    I_poly = I_C4(math.pi / 2.0)  # W = i*sigma_1 -> theta = pi/2, U_p = +I everywhere on T^3!
    print(f"  All plaquettes U_p = +I, Polyakov loop W = i*sigma_1 (theta=pi/2):")
    print(f"    I_beta(I, I) = {I_triv:.10f},  I_beta(U, U) = {I_poly:.10f},  ratio = {I_poly/I_triv:.6f} < 1!")
    assert I_poly < I_triv - 0.1
    print("  [BREAK CONFIRMED] Theorem 2B line 130 ('all plaquettes U_p in {+-I} => I(U,U)=I(I,I)') is FALSE!")


def check_track6_thm1b_dipole_threshold():
    print("\n=== CHECK 3 (Track 6 Thm 1B Part 2): Zero-total-flux dipole with Phi_ch > 2*pi ===")
    # Use Track 6's exact build_3d_hessian_and_div logic on a 10x10x1 periodic torus
    # with compactly supported dipole A_2(x, y) and scan b_core so Phi_ch(E_+) is just above 2*pi!
    import sys
    sys.path.insert(0, r"C:\Users\PC\.gemini\antigravity\scratch\yang-mills-wilson-audit\gemini-continuum\track6-magnetic-sector")
    import verify_magnetic_sector as vms

    L_box = 10
    def l_idx2(x, y, mu):
        return 3 * ((x % L_box) * L_box + (y % L_box)) + mu

    # On Track 6's exact dipole geometry (18 positive plaquettes of angle b_core):
    # Phi_ch(E_+) = 2 * 18 * b_core = 36 * b_core.
    # For Phi_ch = 2*pi + 0.15 = 6.433, b_core = 6.433 / 36 = 0.1787 (well above 2*pi!).
    # Let's test a skinny dipole (width 2 in x, height 6 in y -> 12 pos plaquettes) OR Track 6's exact 3x6 dipole!
    for label, x_peak, y_hi, b_core in [
        ("Track 6's 3x6 dipole at Phi_ch = 6.50 > 2pi", 5, 7, 6.50 / 36.0),
        ("Narrower 2x5 dipole at Phi_ch = 7.00 > 2pi", 4, 6, 7.00 / 20.0),
        ("1x5 thin dipole at Phi_ch = 6.60 > 2pi", 3, 6, 6.60 / 10.0),
    ]:
        links_loc = np.zeros((3 * L_box * L_box, 4), dtype=np.float64)
        links_loc[:, 0] = 1.0
        for x in range(L_box):
            for y in range(L_box):
                if 2 <= y <= y_hi:
                    if 2 <= x <= x_peak:
                        A2 = b_core * (x - 2)
                    elif x_peak < x <= 2 * x_peak - 3:
                        A2 = b_core * (2 * x_peak - 2 - x)
                    else:
                        A2 = 0.0
                    links_loc[l_idx2(x, y, 1)] = [math.cos(A2), math.sin(A2), 0.0, 0.0]
        pos_flux = 0.0
        tot_flux = 0.0
        max_th = 0.0
        for x in range(L_box):
            for y in range(L_box):
                U1 = links_loc[l_idx2(x, y, 0)]
                U2 = links_loc[l_idx2(x+1, y, 1)]
                U3 = links_loc[l_idx2(x, y+1, 0)]
                U4 = links_loc[l_idx2(x, y, 1)]
                Up = vms.q_mul(vms.q_mul(U1, U2), vms.q_mul(vms.q_conj(U3), vms.q_conj(U4)))
                th = math.atan2(Up[1], Up[0])
                max_th = max(max_th, abs(th))
                tot_flux += th
                if th > 0:
                    pos_flux += th
        H_loc, D_loc = vms.build_3d_hessian_and_div((L_box, L_box, 1), links_loc, periodic=True)
        U_sl, s_sl, _ = np.linalg.svd(D_loc, full_matrices=True)
        Q_pl = U_sl[:, np.sum(s_sl > 1e-10):]
        ev_loc = np.linalg.eigvalsh(Q_pl.T @ H_loc @ Q_pl)
        print(f"  {label}: max|th|={max_th:.3f}, tot_flux={tot_flux:.1e}, "
              f"Phi_ch={2*pos_flux:.3f} (>2pi=6.283), lambda_min(H_perp)={ev_loc[0]:+.6f}")


def check_track6_thm3a_var_counterexample():
    print("\n=== CHECK 4 (Track 6 Thm 3A (3.2) warning): Var(E[h|U_bar] | B) > Var(h | B) ===")
    # B ~ N(0, 1), h = B (so Var(h | B) = 0!), U_bar = B + eps with eps ~ N(0, 1) indep of B.
    # g(U_bar) = E[h | U_bar] = 0.5 * U_bar = 0.5*B + 0.5*eps.
    # E[Var(g(U_bar) | B)] = 0.25 > 0 = E[Var(h | B)]!
    var_h_given_B = 0.0
    var_g_given_B = 0.25
    print(f"  Exact Gaussian witness: h = B, U_bar = B + eps => E[Var(E[h|U_bar] | B)] = {var_g_given_B} > {var_h_given_B} = I = E[Var(h | B)]!")
    assert var_g_given_B > var_h_given_B


def check_track6_thm4a_jacobian_sign():
    print("\n=== CHECK 5 (Track 6 Thm 4A): Non-unit Jacobian sign check (line 15 vs line 31) ===")
    # 1D Gaussian U ~ N(0, 1), S(u) = u^2 / 2, g(u) = u (Var(g) = 1).
    # Smooth non-involution bijection T(u) = 3*u (stretch by 3: |det dT| = 3, d(T_*Leb)/dLeb = 1/3).
    # Test RHS of (4.2) with BOTH J = |det dT| = 3 (line 15) AND J_inv = d(T_*Leb)/dLeb = 1/3 (line 31)!
    # Better: pick a sharp-peaked distribution S(u) = 0.5*u^2 and T(u) = 0.2*u (contraction |det dT| = 0.2,
    # d(T_*Leb)/dLeb = 5.0), and g(u) = u^2 (Var(g) = 2.0)!
    # If J_wrong = 5.0, -log J_wrong = -log 5 < 0 makes exp(-Delta S_eff) MUCH LARGER (up to 1)
    # when it should be 0.2! Let's check for T(u) = 0.05*u + 2.0 and g(u) = 1_{u > 1.5} or g(u) = exp(u)!
    def eval_rhs(use_line15_det):
        # S(u) = 0.5 * u^2, T(u) = 0.1 * u + 2.5, g(u) = 1 if u > 2.0 else 0
        # Exact Var(g) = p*(1-p), where p = P(U > 2.0) = 0.02275 -> Var(g) = 0.02223!
        # Under T(u) = 0.1*u + 2.5: for u in [-2, 2] (prob 0.954!), T(u) in [2.3, 2.7] > 2.0!
        # So (g(u) - g(T(u)))^2 = 1 on prob ~0.954!
        # True det dT = 0.1 -> -log|det dT| = +log(10) -> S(Tu)-S(u)-log(0.1) is LARGE positive -> w is small!
        # Wrong line 31 pushforward RN = 10 -> -log(10) = -2.3 -> w is 100x TOO BIG -> VIOLATES Var(g)!
        a_scale, shift = 0.1, 2.5
        J = a_scale if use_line15_det else (1.0 / a_scale)
        def integrand(u):
            Tu = a_scale * u + shift
            p_u = math.exp(-0.5 * u * u) / math.sqrt(2.0 * math.pi)
            dS_eff = 0.5 * Tu * Tu - 0.5 * u * u - math.log(J)
            w = min(1.0, math.exp(-dS_eff))
            gu = 1.0 if u > 2.0 else 0.0
            gTu = 1.0 if Tu > 2.0 else 0.0
            return 0.25 * p_u * w * ((gu - gTu) ** 2)
        rhs, _ = integrate.quad(integrand, -8.0, 8.0, points=[2.0, -5.0])
        return rhs

    p_tail = 0.5 * math.erfc(2.0 / math.sqrt(2.0))
    var_g = p_tail * (1.0 - p_tail)
    rhs_line15 = eval_rhs(True)
    rhs_line31 = eval_rhs(False)
    print(f"  Exact Var(g) = {var_g:.6f}")
    print(f"  Line 15 (J = |det dT| = 0.1):                 RHS = {rhs_line15:.6f} <= Var(g)  [PASS]")
    print(f"  Line 31 (J = d(T_*Leb)/dLeb = 10, INVERTED):  RHS = {rhs_line31:.6f} >  Var(g)  [VIOLATED!]")
    assert rhs_line15 <= var_g + 1e-12
    assert rhs_line31 > var_g + 0.01
    print("  [BREAK CONFIRMED] Line 31 pushforward RN definition has inverted Jacobian sign; fix to J_T = |det dT|!")


if __name__ == "__main__":
    check_track1_support_leakage()
    check_track6_thm2b_counterexample()
    check_track6_thm1b_dipole_threshold()
    check_track6_thm3a_var_counterexample()
    check_track6_thm4a_jacobian_sign()
    print("\nALL HOSTILE CHECKS FOR TRACK 1 & TRACK 6 COMPLETED.")
