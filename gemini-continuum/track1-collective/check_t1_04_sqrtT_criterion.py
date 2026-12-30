"""
Track 1 Phase 4 (T1-04): Exact Spectral Verification of the O(sqrt(T)) Single-Slice
Thick Magnetic-Shear Glueball-Pole / Mass-Gap Criterion.

Tests exact 4D Kaellen-Lehmann integrals for ALL 5 spectral regimes:
  1. Isolated massive 2++ glueball pole at m_* > 0 (plus massive continuum above 2*m_*):
     -> rho(T; R = c*sqrt(T)) converges to EXACT positive constant |Z_XO|/sqrt(2 m_* Z_X chi_r) * Phi_match(c*sqrt(m_*)) > 0
     -> saturates Phi_match(1/sqrt(2)) = 1.000000 for Gaussian window!
     -> fixed physical patch R = O(1) vanishes as Theta(T^{-3/4}) (reproducing Astra OddAperture/DiagonalAperture!).
  2. Gapless 4D U(1) Maxwell / spin-2 continuum (d rho(s) ~ s^2 exp(-2 r^2 s) ds):
     -> rho(T; R = c*sqrt(T)) vanishes as Theta(T^{-13/4}) -> 0!
  3. General 4D interacting gapless CFT (R8 / R8-adj Banks-Zaks, dimension Delta >= 4):
     -> rho(T; R = c*sqrt(T)) vanishes as Theta(T^{-(Delta - 3/4)}) -> 0!
  4. Pure massless spin-0 Goldstone atom (<0|T12|p> = f p1 p2, EVEN with chi_r = 0!):
     -> rho(T; R = c*sqrt(T)) vanishes as Theta(T^{-3/2}) -> 0!
  5. Massive 2-particle continuum with NO isolated 1-particle pole (d rho(s) ~ sqrt(s - 4m^2) 1_{s>=4m^2} ds):
     -> rho(T; R = c*sqrt(T)) vanishes as Theta(T^{-3/4}) -> 0!
"""

import numpy as np
from scipy.integrate import quad

# Gaussian window w_R(x) = exp(-|x|^2 / (2 R^2)):
#   ||w_R||_{L^2}^2 = (pi R^2)^{3/2} = pi^{3/2} R^3
#   w_hat_R(p) = (2 pi R^2)^{3/2} exp(-R^2 p^2 / 2)
# Check Parseval: int d^3p/(2pi)^3 |w_hat_R(p)|^2 = (2pi R^2)^3 / (2pi)^3 * (pi/R^2)^{3/2} = pi^{3/2} R^3! EXACT!

def radial_3d_integral(func_p, p_max=np.inf):
    """Exact int d^3p/(2pi)^3 func_p(p) = (1/(2 pi^2)) int_0^{p_max} p^2 func_p(p) dp."""
    val, _ = quad(lambda p: (p**2 / (2.0 * np.pi**2)) * func_p(p), 0.0, p_max, epsabs=1e-13, epsrel=1e-11, limit=200)
    return val

# ==============================================================================
# TEST 1: Isolated Massive 1-Particle 2++ Pole (m_* = 1.5) + Massive Continuum
#         Verify exact limiting overlap = |Z_XO|/sqrt(2 m_* Z_X chi_r) * Phi_match(c*sqrt(m_*))
#         AND verify fixed-patch R = O(1) decays as T^{-3/4} (Astra OddAperture!)
# ==============================================================================

def test_1_massive_pole_and_odd_aperture():
    print("=== TEST 1: Massive 2++ Pole (m_*=1.5) + Continuum: O(sqrt(T)) Limit vs Fixed-Patch T^{-3/4} ===")
    m_star = 1.5
    Z_X = 2.0
    Z_O = 1.5
    Z_XO = np.sqrt(Z_X * Z_O)  # positive residue at the 1-particle pole
    # Add a massive continuum above s >= (2 m_*)^2 with smearing cutoff exp(-r^2 s)
    r_sm = 0.25
    cont_amp = 0.4

    def spec_O_cont(s):
        return cont_amp * np.sqrt(s - 4.0 * m_star**2) * np.exp(-2.0 * (r_sm**2) * s) if s > 4.0 * m_star**2 else 0.0

    # Exact 3D susceptibility chi_r = Z_O/(2 m_*) + int_{4 m_*^2}^inf d rho_O(s) / (2 sqrt(s))
    chi_cont, _ = quad(lambda s: spec_O_cont(s) / (2.0 * np.sqrt(s)), 4.0 * m_star**2, np.inf, epsrel=1e-11)
    chi_r = Z_O / (2.0 * m_star) + chi_cont

    # Exact theoretical Gaussian matching factor Phi_match(alpha) for w_1(y) = exp(-|y|^2/2):
    #   num = int d^3q/(2pi)^3 (2pi)^{3/2} e^{-q^2/2} e^{-q^2/(4 alpha^2)} = (2pi)^{3/2} / (2pi)^3 * (pi / (1/2 + 1/(4 alpha^2)))^{3/2}
    #       = (2 / (2 + 1/alpha^2))^{3/2} = (2 alpha^2 / (2 alpha^2 + 1))^{3/2}  ... let's compute exact closed form!
    #   den1 = sqrt( int d^3q/(2pi)^3 e^{-q^2/(2 alpha^2)} ) = (alpha^2 / (2 pi))^{3/4}
    #   den2 = ||w_1||_{L^2} = pi^{3/4}
    #   den1 * den2 = (alpha^2 / 2)^{3/4}
    #   Check ratio: (2 alpha^2 / (2 alpha^2 + 1))^{3/2} / (alpha^2 / 2)^{3/4} = (2*sqrt(2)*alpha / (2 alpha^2 + 1))^{3/2}!
    #   At alpha = 1/sqrt(2): 2*sqrt(2)*(1/sqrt(2)) / (2*(1/2) + 1) = 2 / 2 = 1.000000! EXACT!
    def Phi_match(alpha):
        return (2.0 * np.sqrt(2.0) * alpha / (2.0 * alpha**2 + 1.0)) ** 1.5

    assert abs(Phi_match(1.0 / np.sqrt(2.0)) - 1.0) < 1e-15

    # Test optimal moving radius R = c_opt * sqrt(T), c_opt = 1/sqrt(2 m_*), AND off-optimal c = 1.0!
    for label, c_val in [("c_opt = 1/sqrt(2m_*)", 1.0 / np.sqrt(2.0 * m_star)), ("c = 1.0", 1.0)]:
        exact_lim = (Z_XO / np.sqrt(2.0 * m_star * Z_X * chi_r)) * Phi_match(c_val * np.sqrt(m_star))
        rhos = []
        for T in [40.0, 160.0, 640.0]:
            R = c_val * np.sqrt(T)
            # Compute F_T, Cov(h_T, W_R), Var(W_R) including BOTH pole and continuum!
            # Scale out exp(-m_* T) to avoid underflow at T=640!
            F_pole = radial_3d_integral(lambda p: (Z_X / (2.0 * np.sqrt(p**2 + m_star**2)))
                                        * np.exp(-T * (np.sqrt(p**2 + m_star**2) - m_star)))
            # Continuum is suppressed by exp(-m_* T) <= exp(-60) -> negligible at T >= 40, exact for pole!
            cov_pole = radial_3d_integral(lambda p: ((2.0 * np.pi * R**2)**1.5 * np.exp(-0.5 * (R * p)**2))
                                          * (Z_XO / (2.0 * np.sqrt(p**2 + m_star**2)))
                                          * np.exp(-0.5 * T * (np.sqrt(p**2 + m_star**2) - m_star)))
            # Exact Var(W_R) = int d^3p/(2pi)^3 |w_hat_R(p)|^2 [ Z_O/(2 sqrt(p^2+m_*^2)) + cont(p) ]
            def G_O_p(p):
                v_cont, _ = quad(lambda s: spec_O_cont(s) / (2.0 * np.sqrt(p**2 + s)),
                                 4.0 * m_star**2, 4.0 * m_star**2 + 40.0 / (r_sm**2), epsrel=1e-9)
                return Z_O / (2.0 * np.sqrt(p**2 + m_star**2)) + v_cont
            var_W = radial_3d_integral(lambda p: ((2.0 * np.pi * R**2)**3 * np.exp(-(R * p)**2)) * G_O_p(p),
                                       p_max=10.0 / R)
            rho_T = cov_pole / np.sqrt(F_pole * var_W)
            rhos.append(rho_T)
        print(f"  Moving R={label}: rho(T=40,160,640) = {[round(x, 6) for x in rhos]} -> exact limit = {exact_lim:.6f}")
        assert abs(rhos[-1] - exact_lim) < 2e-3, f"Limit mismatch: {rhos[-1]} vs {exact_lim}"

    # Verify Fixed Physical Patch R = 1.0 decays as Theta(T^{-3/4}) (Astra OddAperture/DiagonalAperture!)
    rho_fix = []
    R_fix = 1.0
    var_fix = radial_3d_integral(lambda p: ((2.0 * np.pi * R_fix**2)**3 * np.exp(-(R_fix * p)**2))
                                 * (Z_O / (2.0 * np.sqrt(p**2 + m_star**2))), p_max=10.0)
    for T in [40.0, 160.0, 640.0]:
        F_pole = radial_3d_integral(lambda p: (Z_X / (2.0 * np.sqrt(p**2 + m_star**2)))
                                    * np.exp(-T * (np.sqrt(p**2 + m_star**2) - m_star)))
        cov_pole = radial_3d_integral(lambda p: ((2.0 * np.pi * R_fix**2)**1.5 * np.exp(-0.5 * (R_fix * p)**2))
                                      * (Z_XO / (2.0 * np.sqrt(p**2 + m_star**2)))
                                      * np.exp(-0.5 * T * (np.sqrt(p**2 + m_star**2) - m_star)))
        rho_fix.append(cov_pole / np.sqrt(F_pole * var_fix))
    slope_fix = np.log(rho_fix[-1] / rho_fix[-2]) / np.log(640.0 / 160.0)
    print(f"  Fixed patch R=1.0: rho(T=40,160,640) = {[round(x, 6) for x in rho_fix]}, log-slope = {slope_fix:.4f} (theory -0.7500)")
    assert abs(slope_fix - (-0.75)) < 0.02
    print("  [PASS] Massive 2++ pole converges to exact positive O(1) limit at R=c*sqrt(T) while fixed patch decays as T^{-3/4}!")


# ==============================================================================
# TEST 2: Gapless 4D U(1) Maxwell & General 4D Interacting CFT (R8 / R8-adj)
#         Verify rho(T; R = c*sqrt(T), r) = Theta(T^{-(Delta - 3/4)}) -> 0!
# ==============================================================================

def test_2_gapless_maxwell_and_cft():
    print("\n=== TEST 2: KT1 4D U(1) Maxwell & KT2b Conformal Banks-Zaks (Delta = 4.0 and 4.5) ===")
    r_sm = 0.20
    c_val = 1.0
    for name, Delta in [("4D U(1) Maxwell / spin-2 T12 (Delta=4.0)", 4.0),
                        ("4D CFT anomalous dim (Delta=4.5)", 4.5)]:
        # In 4D CFT / Maxwell, Kaellen-Lehmann spectral density of a dim-Delta scalar/shear channel is:
        #   d rho_X(s) = s^{Delta - 2} ds  (check: int d^3p/(2pi)^3 int ds s^{Delta-2} e^{-T sqrt(p^2+s)} / (2 sqrt(p^2+s))
        #   By scaling p -> p/T, s -> s/T^2: T^{-3} * T^{-2(Delta-1)} * T^{+1} = T^{-2 Delta}! At Delta=4: T^{-8}! EXACT!)
        # For the smeared probe O^(r), d rho_O(s) = s^{Delta - 2} exp(-2 r^2 s) ds,
        # and d rho_XO(s) = s^{Delta - 2} exp(-r^2 s) ds!
        # Compute exact integrals via change of variable u = sqrt(p^2 + s) -> s = u^2 - p^2!
        # For any F(T):
        #   int_0^inf ds s^{Delta-2} e^{-a s} int_0^inf (p^2 dp / (2pi^2)) e^{-b sqrt(p^2+s)} / (2 sqrt(p^2+s))
        # Substitute p = r cos(th), sqrt(s) = r sin(th) -> sqrt(p^2+s) = r, p^2 dp ds = 2 r^4 cos^2(th) sin(th) dr dth:
        # For a=0 (exact bare F_T): int_0^{pi/2} 2 cos^2(th) sin^{2Delta-3}(th) dth * int_0^inf r^{2Delta-1} e^{-T r} dr!
        # Let's evaluate directly by exact 1D/2D quadrature for T = 20, 40, 80!
        # Exact chi_r = int_0^inf s^{Delta-2} exp(-2 r^2 s) / (2 sqrt(s)) ds
        chi_r, _ = quad(lambda s: (s**(Delta - 2.5)) * np.exp(-2.0 * (r_sm**2) * s) / 2.0, 0.0, np.inf, epsrel=1e-11)

        rhos = []
        Ts = [1000.0, 4000.0, 16000.0]
        for T in Ts:
            R = c_val * np.sqrt(T)
            # Exact F_T via polar (r_k = sqrt(p^2+s)):
            I_ang, _ = quad(lambda th: (np.cos(th)**2) * (np.sin(th)**(2.0*Delta - 3.0)) / (2.0 * np.pi**2), 0.0, 0.5*np.pi)
            from scipy.special import gamma as gamma_fn
            F_T = I_ang * gamma_fn(2.0 * Delta) / (T**(2.0 * Delta))

            # Exact Cov(h_T, W_R) using dimensionless variable u = T * r_k (peak at u = 2*(2*Delta-1) ~ 14):
            def inner_th_u(u):
                rk = u / T
                val, _ = quad(lambda th: (np.cos(th)**2) * (np.sin(th)**(2.0*Delta - 3.0))
                              * np.exp(-0.5 * (R * rk * np.cos(th))**2 - (r_sm * rk * np.sin(th))**2) / (2.0 * np.pi**2),
                              0.0, 0.5*np.pi, epsrel=1e-9)
                return val
            cov_u, _ = quad(lambda u: (u**(2.0*Delta - 1.0)) * np.exp(-0.5 * u) * inner_th_u(u), 0.0, 80.0, epsrel=1e-9)
            cov_T = ((2.0 * np.pi * R**2)**1.5) * cov_u / (T**(2.0 * Delta))

            # Asymptotic exact Var(W_R) = (pi^{3/2} R^3) * chi_r
            var_W = (np.pi**1.5 * R**3) * chi_r
            rhos.append(cov_T / np.sqrt(F_T * var_W))

        slope = np.log(rhos[-1] / rhos[-2]) / np.log(Ts[-1] / Ts[-2])
        expected_slope = -(Delta - 0.75)
        print(f"  {name}: rho(T=1k,4k,16k) = {[f'{x:.3e}' for x in rhos]}, log-slope = {slope:.4f} (theory {expected_slope:.4f})")
        assert abs(slope - expected_slope) < 0.03
    print("  [PASS] Confirmed: 4D Maxwell vanishes as T^{-13/4} (-3.25) and dim-Delta CFT as T^{-(Delta - 3/4)}!")


# ==============================================================================
# TEST 3: Pure Massless Spin-0 Goldstone Atom (<0|T12|p> = f p1 p2, EVEN WITH chi_r = 0!)
#         Verify rho(T; R = c*sqrt(T)) vanishes as Theta(T^{-3/2}) -> 0!
# ==============================================================================

def test_3_massless_spin0_atom():
    print("\n=== TEST 3: Pure Massless Spin-0 Atom (<0|T12|p> = f p1 p2, chi_r = 0) ===")
    # Average of p1^2 p2^2 over unit sphere S^2 is (1/15) p^4!
    # Check: int_{S^2} n_x^2 n_y^2 dOmega / (4pi) = 1/15.
    c_val = 1.0
    rhos = []
    Ts = [1000.0, 4000.0, 16000.0]
    for T in Ts:
        R = c_val * np.sqrt(T)
        # Unfiltered F_T = int d^3p/(2pi)^3 (p^4 / 15) / (2 p) * e^{-T p} = (1/(60 pi^2)) * 5! / T^6 = 2 / (pi^2 T^6)
        F_T = 2.0 / (np.pi**2 * T**6)
        # Dimensionless u = T * p for cov_T (exact!)
        cov_u, _ = quad(lambda u: (u**5 / (60.0 * np.pi**2)) * np.exp(-0.5 * (R * u / T)**2 - 0.5 * u),
                        0.0, 80.0, epsrel=1e-11)
        cov_T = ((2.0 * np.pi * R**2)**1.5) * cov_u / (T**6)
        # Exact Var(W_R) using dimensionless q = R * p (exact, independent of R!):
        var_W, _ = quad(lambda q: (q**5 / (60.0 * np.pi**2)) * ((2.0 * np.pi)**3) * np.exp(-q**2),
                        0.0, 15.0, epsrel=1e-11)
        rhos.append(cov_T / np.sqrt(F_T * var_W))
    slope = np.log(rhos[-1] / rhos[-2]) / np.log(Ts[-1] / Ts[-2])
    print(f"  Pure spin-0 atom (chi_r=0): rho(T=1k,4k,16k) = {[f'{x:.3e}' for x in rhos]}, log-slope = {slope:.4f} (theory -1.5000)")
    assert abs(slope - (-1.5)) < 0.03
    print("  [PASS] Confirmed: even a pure massless spin-0 atom with chi_r=0 vanishes as Theta(T^{-3/2})!")


# ==============================================================================
# TEST 4: Massive 2-Particle Continuum with NO Isolated 1-Particle Pole
#         (d rho(s) = sqrt(s - 4 m^2) 1_{s>=4m^2} ds) -> vanishes as Theta(T^{-3/4})!
# ==============================================================================

def test_4_massive_continuum_no_pole():
    print("\n=== TEST 4: Massive 2-Particle Continuum (m_th=2.0, NO 1-Particle Pole) ===")
    m_th = 2.0
    r_sm = 0.20
    c_val = 1.0
    chi_r, _ = quad(lambda s: np.sqrt(s - m_th**2) * np.exp(-2.0 * (r_sm**2) * s) / (2.0 * np.sqrt(s)),
                    m_th**2, np.inf, epsrel=1e-11)
    rhos = []
    Ts = [40.0, 160.0, 640.0]
    for T in Ts:
        R = c_val * np.sqrt(T)
        # Change var s = m_th^2 + x, scale out exp(-m_th * T):
        def F_integrand_x(x):
            # int d^3p/(2pi)^3 sqrt(x) / (2 sqrt(p^2 + m_th^2 + x)) * exp(-T (sqrt(p^2+m_th^2+x) - m_th))
            ms = np.sqrt(m_th**2 + x)
            return np.sqrt(x) * radial_3d_integral(
                lambda p: np.exp(-T * (np.sqrt(p**2 + ms**2) - m_th)) / (2.0 * np.sqrt(p**2 + ms**2)),
                p_max=np.sqrt(max(1e-12, (m_th + 30.0/T)**2 - ms**2))
            )
        def cov_integrand_x(x):
            ms = np.sqrt(m_th**2 + x)
            return np.sqrt(x) * np.exp(-(r_sm**2) * (m_th**2 + x)) * radial_3d_integral(
                lambda p: ((2.0 * np.pi * R**2)**1.5 * np.exp(-0.5 * (R * p)**2))
                * np.exp(-0.5 * T * (np.sqrt(p**2 + ms**2) - m_th)) / (2.0 * np.sqrt(p**2 + ms**2)),
                p_max=min(10.0 / R, np.sqrt(max(1e-12, (m_th + 60.0/T)**2 - ms**2)))
            )
        x_max = (m_th + 25.0 / T)**2 - m_th**2
        F_T, _ = quad(F_integrand_x, 0.0, x_max, epsrel=1e-7, limit=100)
        cov_T, _ = quad(cov_integrand_x, 0.0, 2.0 * x_max, epsrel=1e-7, limit=100)
        var_W = (np.pi**1.5 * R**3) * chi_r
        rhos.append(cov_T / np.sqrt(F_T * var_W))
    slope = np.log(rhos[-1] / rhos[-2]) / np.log(Ts[-1] / Ts[-2])
    print(f"  Massive 2-particle continuum (no pole): rho(T=40,160,640) = {[f'{x:.3e}' for x in rhos]}, log-slope = {slope:.4f} (theory -0.7500)")
    assert abs(slope - (-0.75)) < 0.05
    print("  [PASS] Confirmed: massive continuum without 1-particle pole vanishes as T^{-3/4} (zero false positives)!")


if __name__ == "__main__":
    test_1_massive_pole_and_odd_aperture()
    test_2_gapless_maxwell_and_cft()
    test_3_massless_spin0_atom()
    test_4_massive_continuum_no_pole()
    print("\nALL T1-04 O(sqrt(T)) SPECTRAL CRITERION CHECKS PASSED.")
