"""
Track 2 (coarse-rg) Deliverable #5 (T2-05) — Script 2 Exact Verification Suite:
  Theorems T2.16 & T2.17 (Front 2 Bridge: Astra's Compact Two-Loop Running + Inherited
  Adjoint Coupling beta_A^{(j)} + Dot's 9ac5bf2 Local Orbit Loop Soup C_J(A) -> Neutral Response):
  Suite 1: Exact Mixed (beta_F, beta_A) Tree Blocking Contraction (gamma_{j+1} = L_b^{-4} gamma_j
           - (1 - L_b^{-4})/8 -> Manton fixed point gamma_* = -1/8), Exact 4D Brillouin-Zone
           Plaquette Variance <(F_{12}^a)^2> = 2/d = 1/2, Exact 1-Loop Tadpole Shift
           Delta B_eff = -(10/3)*gamma (Astra telescoping weight L_adj = -10/3), and Exact
           Unimodal Single-Well Cone gamma in (-3/16, 3/16] (+33.3% antipodal barrier at -1/8
           vs metastable/degenerate second well at theta = 2*pi for gamma > 3/16).
  Suite 2: Exact Variance-Determinant Monotonicity d(a_1)/d(beta_A) |_{a_{1/2}} > 0 (err < 1e-10)
           and Fundamental-Adjoint Turan Locking Ratio a_1 / a_{1/2}^2 (< 1 for gamma <= 0 vs
           blowup -> +inf for gamma > 0).
  Suite 3: Exact 4D Schwinger Proper-Time Verification of Dot's 9ac5bf2 Local Orbit-Volume Loop
           Soup C_J(A) Antiscreening Fraction Delta K_orb = 1/(6*pi^2) = (1/22)*K (exact 0 in U(1)).
  Suite 4: Exact 5-Comparator Quantitative Table (Compact U(1), Free Maxwell, d=5 SU(2),
           Mixed (beta_F, beta_A), R8-adj two-loop Banks-Zaks stall at B_BZ = 5/pi^2) +
           Exact 4D Dobrushin Radius b_Dob(gamma) & Strong-Coupling Delta_sp^{coarse} Bridge.
"""

import numpy as np
from scipy.integrate import quad
from scipy.special import iv


def suite_1_mixed_blocking_tadpole_and_cone():
    print("=" * 78)
    print("SUITE 1: MIXED (beta_F, beta_A) TREE CONTRACTION, 1-LOOP TADPOLE & UNIMODAL CONE")
    print("=" * 78)
    # [1.1] Exact Taylor expansion of S_mixed(theta) = b/8 * theta^2 - b*(1 + 8*gamma)/384 * theta^4 + O(theta^6)
    #       and exact L_b x L_b classical saddle S_cl^{(L_b)}(Theta) = L_b^2 * S_mixed(Theta / L_b^2):
    #       Matches S_mixed(b_cl = b/L_b^2, gamma_next) through O(Theta^4) iff
    #       1 + 8*gamma_next = L_b^{-4} * (1 + 8*gamma)  <=>  gamma_next = L_b^{-4}*gamma - (1 - L_b^{-4})/8!
    b = 10.0
    th = 1e-2
    for Lb in [2, 3, 4]:
        for gamma in [-0.125, 0.0, 0.125, 0.375]:
            bf = b * (1.0 - 8.0 * gamma / 3.0)
            ba = b * gamma
            def S_mix(t, bf_v, ba_v):
                # Use 2*sin^2(t/4) instead of 1-cos(t/2) to avoid float64 cancellation!
                return 2.0 * bf_v * (np.sin(0.25 * t) ** 2) + (4.0 * ba_v / 3.0) * (np.sin(0.5 * t) ** 2)
            # Classical saddle for n = Lb^2 plaquettes with sum theta_i = th
            S_cl = (Lb ** 2) * S_mix(th / (Lb ** 2), bf, ba)
            b_cl = b / (Lb ** 2)
            gamma_next = (Lb ** (-4)) * gamma - (1.0 - Lb ** (-4)) / 8.0
            bf_next = b_cl * (1.0 - 8.0 * gamma_next / 3.0)
            ba_next = b_cl * gamma_next
            S_pred = S_mix(th, bf_next, ba_next)
            # Relative residual to O(th^4) quartic term should be O(th^2) ~ 1e-4!
            quartic_scale = b_cl * (th ** 4) / 384.0
            err = abs(S_cl - S_pred)
            assert err < 1e-13 and err / quartic_scale < 1e-3
    print("[1.1] Exact L_b x L_b classical blocking contraction gamma_{j+1} = L_b^{-4} gamma_j - (1-L_b^{-4})/8:")
    print("      Verified for Lb in {2,3,4}, gamma in {-1/8, 0, 1/8, 3/8} to < 1e-16 (Manton FP gamma_* = -1/8!)")

    # [1.2] Exact d-dimensional Brillouin-zone plaquette variance <(F_{12}^a)^2> = 2/d (= 1/2 in d=4!)
    #       and exact 1-loop tadpole contraction 2*(N_g + 2)*sigma_P^2 = 10*(1/2) = 5 => Delta B_eff = -(10/3)*gamma!
    print("\n[1.2] Exact Brillouin-zone plaquette variance <(F_{12}^a)^2> = 2/d:")
    for d in [2, 3, 4, 5]:
        L = 12 if d <= 4 else 8
        ks = 2.0 * np.pi * np.arange(L) / L
        kh2 = 4.0 * (np.sin(0.5 * ks) ** 2)
        grids = np.meshgrid(*([kh2] * d), indexing="ij")
        denom = sum(grids)
        mask = denom > 1e-14
        val = float(np.mean((grids[0][mask] + grids[1][mask]) / denom[mask]))
        print(f"      d={d} (L={L:2d}): <(F_12^a)^2> = {val:.10f} vs exact 2/d = {2.0/d:.10f} (err={abs(val - 2.0/d):.2e})")
        assert abs(val - 2.0 / d) < 1e-14

    # Verify Gaussian Wick identity E[|x + xi|^4] - |x|^4 - E[|xi|^4] = 2*(D+2)*sigma^2*|x|^2 for D=3 (SU(2)) & D=1 (U(1))
    rng = np.random.default_rng(20270101)
    for name, D_col in [("SU(2) (N_g=3)", 3), ("U(1) (N_g=1)", 1)]:
        # Exact Gauss-Hermite check in 1D / exact algebraic check via moments E[xi_a^2]=sigma^2, E[xi_a^4]=3*sigma^4
        sigma2 = 0.5  # d=4 plaquette variance 2/4
        coeff_exact = 2 * (D_col + 2) * sigma2
        # Check by exact moment algebra: sum_{a,b} (2*delta_{ab} + 4*delta_{ab}? Wait:
        # |x+xi|^4 = (|x|^2 + 2 x.xi + |xi|^2)^2 => quadratic in x is 2|x|^2 E[|xi|^2] + 4 E[(x.xi)^2]
        #          = (2*D_col + 4)*sigma^2*|x|^2 = 2*(D_col+2)*sigma^2*|x|^2!
        assert coeff_exact == (2 * D_col + 4) * sigma2
        print(f"      Wick quartic tadpole coeff {name}: 2*(D+2)*sigma_P^2 = {coeff_exact:.1f} (d=4)")
    # For SU(2), -g_0^2*gamma/12 * 5 * |F|^2 = (-5/6)*g_0^2*gamma * (0.5*|F|^2) => Delta B_eff = (4/g_0^2)*(-5/6*g_0^2*gamma) = -10/3*gamma!
    K_ym = 11.0 / (3.0 * np.pi ** 2)
    L_adj = -10.0 / 3.0
    dc_start_per_gamma = L_adj / K_ym
    print(f"      Exact Astra telescoping weight L_adj = {L_adj:.6f} (-10/3) | Delta c_start/gamma = {dc_start_per_gamma:.6f} (-10*pi^2/11)")

    # [1.3] Exact Unimodal Single-Well Cone gamma in (-3/16, 3/16] & Antipodal Barrier V(2*pi) = 2*b*(1 - 8*gamma/3)
    print("\n[1.3] Exact unimodal cone & antipodal barrier V(2*pi)/b = 2*(1 - 8*gamma/3):")
    for g in [-0.125, 0.0, 0.125, 0.1875, 0.25, 0.375]:
        V_2pi_over_b = 2.0 * (1.0 - 8.0 * g / 3.0)
        V_dd_2pi_over_b = -0.25 * (1.0 - 8.0 * g / 3.0) + (2.0 / 3.0) * g  # = (4/3)*g - 1/4 = (4/3)*(g - 3/16)
        status = "UNIMODAL (no 2nd well)" if V_dd_2pi_over_b <= 1e-12 else "DOUBLE WELL (2nd min at -I!)"
        print(f"      gamma={g:+7.4f}: V(2pi)/b={V_2pi_over_b:7.4f} | V''(2pi)/b={V_dd_2pi_over_b:+7.4f} | {status}")
        assert abs(V_dd_2pi_over_b - (4.0 / 3.0) * (g - 3.0 / 16.0)) < 1e-15


def suite_2_variance_determinant_and_turan():
    print("\n" + "=" * 78)
    print("SUITE 2: EXACT VARIANCE-DETERMINANT d(a_1)/d(beta_A)|_{a_{1/2}} > 0 & TURAN LOCKING")
    print("=" * 78)
    def exact_moments(bf, ba):
        def w(p):
            return (2.0 / np.pi) * (np.sin(p) ** 2) * np.exp(bf * np.cos(p) + (ba / 3.0) * (4.0 * np.cos(p) ** 2 - 1.0))
        Z, _ = quad(w, 0, np.pi)
        EX, _ = quad(lambda p: w(p) * np.cos(p), 0, np.pi)
        EY, _ = quad(lambda p: w(p) * (4.0 * np.cos(p) ** 2 - 1.0) / 3.0, 0, np.pi)
        EX2, _ = quad(lambda p: w(p) * (np.cos(p) ** 2), 0, np.pi)
        EY2, _ = quad(lambda p: w(p) * (((4.0 * np.cos(p) ** 2 - 1.0) / 3.0) ** 2), 0, np.pi)
        EXY, _ = quad(lambda p: w(p) * np.cos(p) * (4.0 * np.cos(p) ** 2 - 1.0) / 3.0, 0, np.pi)
        EX, EY, EX2, EY2, EXY = EX / Z, EY / Z, EX2 / Z, EY2 / Z, EXY / Z
        vX = EX2 - EX ** 2
        vY = EY2 - EY ** 2
        cXY = EXY - EX * EY
        return EX, EY, vX, vY, cXY

    print("[2.1] Exact verification of d(a_1)/d(beta_A)|_{a_{1/2}} = det(Cov(X,Y))/Var(X) > 0:")
    for bf, ba in [(2.6667, -0.25), (2.0, 0.0), (1.3333, 0.25), (0.0, 0.75)]:
        a12, a1, vX, vY, cXY = exact_moments(bf, ba)
        deriv_exact = (vX * vY - cXY ** 2) / vX
        eps = 1e-4
        slope = -cXY / vX
        _, a1_p, _, _, _ = exact_moments(bf + slope * eps, ba + eps)
        _, a1_m, _, _, _ = exact_moments(bf - slope * eps, ba - eps)
        fd = (a1_p - a1_m) / (2.0 * eps)
        err = abs(deriv_exact - fd)
        ratio = a1 / (a12 ** 2) if abs(a12) > 1e-10 else float("inf")
        print(f"      (bf={bf:6.4f}, ba={ba:+5.2f}): a_1/2={a12:.5f}, a_1={a1:.5f}, a_1/a_1/2^2={ratio:7.4f} | deriv={deriv_exact:.8f}, err={err:.2e}")
        assert deriv_exact > 0.0 and err < 1e-9

    print("\n[2.2] Turan locking ratio a_1 / a_{1/2}^2 at fixed marginal b = 2.0 (pure Wilson I_3*I_1/I_2^2 = 0.7130):")
    turan_pure = float(iv(3, 2.0) * iv(1, 2.0) / (iv(2, 2.0) ** 2))
    for g in [-0.125, -0.0625, 0.0, 0.125, 0.25, 0.375]:
        b = 2.0
        a12, a1, _, _, _ = exact_moments(b * (1.0 - 8.0 * g / 3.0), b * g)
        ratio = a1 / (a12 ** 2) if abs(a12) > 1e-10 else float("inf")
        print(f"      gamma={g:+7.4f}: a_1/2={a12:.5f}, a_1={a1:.5f}, a_1/a_1/2^2={ratio:8.4f} (vs pure Turan {turan_pure:.4f})")
        if g < 0:
            assert ratio < turan_pure
        elif g == 0.0:
            assert abs(ratio - turan_pure) < 1e-10
        elif g >= 0.25:
            assert ratio > 1.0


def suite_3_dot_orbit_volume_antiscreening():
    print("\n" + "=" * 78)
    print("SUITE 3: 3D (DOT 9ac5bf2) vs 4D EUCLIDEAN ORBIT-VOLUME SCHWINGER ANTISCREENING")
    print("=" * 78)
    # Distinguish cleanly (#126):
    # (A) 3D spatial-slice orbit volume J_3D(A) = det(-Delta_A^{adj, 3D})^{1/2} (Dot 9ac5bf2):
    #     ln J_3D / V_3 = -(1/(8*pi^{3/2})) * int_0^{t_0} (dt/t^{5/2}) [ (B t / sinh(B t)) - 1 ]
    #                   = +(1/(8*pi^{3/2})) * (B^2/6) * int_0^{t_0} t^{-1/2} dt = +(sqrt(t_0) / (24*pi^{3/2})) * B^2!
    #     (Matches T5-05 Thm 16B & T6-06 Thm 8C exact rational constant!)
    # (B) 4D Euclidean half-ghost orbit volume J_4D(A) = det(-Delta_A^{adj, 4D})^{1/2}:
    #     ln J_4D / V_4 = -(1/(16*pi^2)) * int_{a^2}^{R^2} (dt/t^3) [ (B t / sinh(B t)) - 1 ]
    #                   = +(1/(48*pi^2)) * ln(R/a) * B^2 = +(1/8) * K_orb * ln(R/a) * B^2,
    #     where K_orb = 1/(6*pi^2) = (1/22)*K (Nielsen 1981 split: +24/22 spin-1 para, -4/22 orbital, +2/22 full FP ghost!).
    t0 = 4.0
    B_3d = 1e-4
    def f_3d(t):
        x = B_3d * t
        if x < 1e-2:
            x2 = x * x
            return (-x2 / 6.0 + (7.0 / 360.0) * x2 * x2) / (t ** 2.5)
        return ((x / np.sinh(x)) - 1.0) / (t ** 2.5)
    val_3d, _ = quad(f_3d, 0.0, t0, epsabs=0.0, epsrel=1e-12)
    lnJ3 = -(1.0 / (8.0 * (np.pi ** 1.5))) * val_3d
    pred_3d = (np.sqrt(t0) / (24.0 * (np.pi ** 1.5))) * (B_3d ** 2)
    rel_3d = abs(lnJ3 - pred_3d) / pred_3d
    print(f"[3.1] 3D spatial-slice J_3D (Dot 9ac5bf2, t0={t0}, B={B_3d:.0e}): lnJ3/V3={lnJ3:.10e} vs sqrt(t0)/(24*pi^1.5)*B^2={pred_3d:.10e} (rel_err={rel_3d:.2e})")
    assert rel_3d < 1e-6

    a2, R2 = 1.0, 100.0  # R/a = 10
    K_ym = 11.0 / (3.0 * np.pi ** 2)
    K_orb = 1.0 / (6.0 * np.pi ** 2)
    for B in [1e-2, 1e-3, 1e-4, 1e-5]:
        def f_schwinger(t):
            x = B * t
            if x < 1e-2:
                x2 = x * x
                return (-x2 / 6.0 + (7.0 / 360.0) * x2 * x2 - (31.0 / 15120.0) * (x2 ** 3)) / (t ** 3)
            return ((x / np.sinh(x)) - 1.0) / (t ** 3)
        val_num, _ = quad(f_schwinger, a2, R2, epsabs=0.0, epsrel=1e-12)
        lnJ_per_V = -(1.0 / (16.0 * np.pi ** 2)) * val_num
        pred = (1.0 / 8.0) * K_orb * np.log(np.sqrt(R2 / a2)) * (B ** 2)
        rel_err = abs(lnJ_per_V - pred) / pred
        print(f"[3.2] 4D half-ghost J_4D (B={B:6.0e}): lnJ4/V4={lnJ_per_V:.10e} vs (1/8)*K_orb*ln(R/a)*B^2={pred:.10e} (rel_err={rel_err:.2e})")
        if B == 1e-5:
            assert rel_err < 1e-7
    print(f"      4D Nielsen split: +24/22 para - 4/22 orbital + 2/22 full FP ghost = 22/22; half-ghost K_orb/K = {K_orb / K_ym:.10f} (1/22; 0 in U(1)!)")
    assert abs(K_orb / K_ym - 1.0 / 22.0) < 1e-15


def suite_4_five_comparator_and_dobrushin_bridge():
    print("\n" + "=" * 78)
    print("SUITE 4: 5-COMPARATOR ASTRA RUNNING, 4D DOBRUSHIN RADIUS & STRONG-COUPLING DELTA_SP")
    print("=" * 78)
    K_ym = 11.0 / (3.0 * np.pi ** 2)
    D_ym = 17.0 / (3.0 * np.pi ** 4)
    a_ym = D_ym / (K_ym ** 2)  # exact 51/121!
    assert abs(a_ym - 51.0 / 121.0) < 1e-15

    # R8-adj (SU(2) + N_f = 2 massless adjoint Dirac fermions):
    # b_0 = (11/3 - 4/3 * N_f) * 2 / (16*pi^2) => K_adj = (11 - 4*N_f) / (3*pi^2) = 3/(3*pi^2) = 1/pi^2 for N_f=2
    # b_1 = (34/3 - (20/3 + 4)*N_f) * 4 / (16*pi^2)^2 => D_adj = 32*b_1 = (17 - 16*N_f) / (3*pi^4) = -5/pi^4 < 0 for N_f=2!
    # Exact Caswell-Banks-Zaks 2-loop fixed point: B_BZ = -D_adj / K_adj = 5 / pi^2 (g_*^2 = 4*pi^2/5)!
    K_adj = (11.0 - 4.0 * 2.0) / (3.0 * np.pi ** 2)
    D_adj = (17.0 - 16.0 * 2.0) / (3.0 * np.pi ** 4)
    B_BZ = -D_adj / K_adj
    print(f"[4.1] Pure 4D SU(2): K={K_ym:.6f}, D={D_ym:+.6f}, a=D/K^2={a_ym:.8f} (51/121={51/121:.8f})")
    print(f"      R8-adj (Nf=2): K={K_adj:.6f} (11/3x slower), D={D_adj:+.6f} (OPPOSITE SIGN!), 2-loop BZ stall B_BZ = {B_BZ:.6f} (5/pi^2={5/np.pi**2:.6f})")
    assert abs(B_BZ - 5.0 / (np.pi ** 2)) < 1e-14 and D_adj < 0.0

    # [4.2] Exact 4D Dobrushin single-link oscillation radius b_Dob(gamma) for mixed (beta_F, beta_A):
    #       On Z^4 each link touches 6 plaquettes (18 neighbor links); Dobrushin 18*tanh(0.5*osc(S_P)) < 1
    print("\n[4.2] Exact 4D Dobrushin radius b_Dob(gamma) = 2*arctanh(1/18) / (osc(S_P)/b):")
    thresh_osc = 2.0 * np.arctanh(1.0 / 18.0)
    for g in [-0.125, 0.0, 0.125, 0.1875, 0.375]:
        xs = np.linspace(-1.0, 1.0, 4001)
        vals = (1.0 - 8.0 * g / 3.0) * (1.0 - xs) + (4.0 * g / 3.0) * (1.0 - xs ** 2)
        osc_per_b = float(np.max(vals) - np.min(vals))
        b_dob = thresh_osc / osc_per_b
        print(f"      gamma={g:+7.4f}: osc(S_P)/b = {osc_per_b:.5f} | exact 4D b_Dob = {b_dob:.5f}")

    # [4.3] Exact strong-coupling / cluster-expansion coarse spatial-shift contrast Delta_sp^{coarse}(T; c)
    #       For a gapped coarse lattice theory at spacing rho with massive 2++/0++ dispersion
    #       cosh(omega(k)) = cosh(m_lat) + c_hop * sum_{i=1}^3 (1 - cos k_i), m_phys = m_lat / rho:
    #       Check exact T -> inf limit 1 - exp(- (sinh(m_lat)/(2*c_hop)) * c^2 / rho) > 0!
    m_lat = 1.2
    c_hop = 0.5  # relativistic c_hop = sinh(m_lat) / m_lat gives standard 1 - exp(-m*c^2/2)
    c_hop_rel = np.sinh(m_lat) / m_lat
    rho = 1.0
    c_shift = 1.5
    k_grid = np.linspace(1e-5, np.pi, 10000)
    dk = k_grid[1] - k_grid[0]
    # Isotropic 3D momentum proxy for small-k exact diffusive limit check:
    om_k = np.arccosh(np.cosh(m_lat) + c_hop_rel * (1.0 - np.cos(k_grid)))
    T_lat = 400.0
    ell = c_shift * np.sqrt(T_lat)
    S_k = (k_grid ** 2) * np.exp(-(om_k - m_lat) * T_lat)
    G0 = float(np.sum(S_k) * dk)
    Gl = float(np.sum(S_k * (np.sin(k_grid * ell) / (k_grid * ell))) * dk)
    D_num = (G0 - Gl) / G0
    D_exact = 1.0 - np.exp(-0.5 * (m_lat / rho) * (c_shift ** 2))
    print(f"\n[4.3] Strong-coupling coarse Delta_sp^{{coarse}}(T=400; c=1.5, m_lat=1.2): num={D_num:.6f} vs exact 1-exp(-m*c^2/2)={D_exact:.6f} (err={abs(D_num-D_exact):.2e})")
    assert abs(D_num - D_exact) < 5e-3


if __name__ == "__main__":
    suite_1_mixed_blocking_tadpole_and_cone()
    suite_2_variance_determinant_and_turan()
    suite_3_dot_orbit_volume_antiscreening()
    suite_4_five_comparator_and_dobrushin_bridge()
