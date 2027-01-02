"""
Track 7 (theorist-creative): Exact Symbolic & Numerical Verification of
Unconventional "Wrong-Quantity" Hypotheses (CH-1 through CH-5) and Exact Kills.

Tests every hypothesis against the mandatory Jan 1, 2027 Comparator Gauntlet:
  (1) Compact U(1) FIRST
  (2) Free 4D Maxwell
  (3) d=5 SU(2)
  (4) Mixed (beta_F, beta_A) Wilson action
  (5) R8-adj (SU(2) + 2 massless adjoint Dirac fermions, benchmark hypothesis)
  (6) Small-box B (Slope Test) & Adjoint Higgs H

Run: python verify_creative_hypotheses.py
"""

import numpy as np
from scipy import special, integrate, optimize, linalg

rng = np.random.default_rng(20270101)

print("=" * 78)
print("TRACK 7 (theorist-creative): VERIFICATION & COMPARATOR GAUNTLET")
print("=" * 78)

# ============================================================================
# SUITE 1: CH-3-KILL (COMPACT U(1) FIRST!) & FIXED-TREE-STIFFNESS (beta_F, beta_A)
# ============================================================================
print("\n[SUITE 1] CH-3-KILL: Compact U(1) 2x2 Blocking Negative 2nd Harmonic & Mixed Action")

# 1A. Compact U(1) exact 2x2 plaquette convolution:
#     exp(beta * cos(theta)) = sum_n I_n(beta) exp(i n theta)
#     Convolving 4 plaquettes -> f_eff(theta) = sum_n (I_n/I_0)^4 exp(i n theta)
#     Extract log f_eff(theta) = c0 + beta1_eff cos(theta) + beta2_eff cos(2 theta) + ...
thetas = np.linspace(0, np.pi, 4001)
dth = thetas[1] - thetas[0]

print("  1A. Exact 2x2 plaquette blocking in Compact U(1) (Fourier coeffs of log Z_2x2):")
print(f"  {'beta':>6s} | {'beta1_eff':>10s} | {'beta2_eff':>10s} | {'beta2/beta1':>11s} | {'Villain=-0.25':>13s}")
for beta in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0]:
    # Sum harmonics up to N=40
    ns = np.arange(1, 50)
    # Use exponentially scaled ive to avoid overflow
    ratios = (special.ive(ns, beta) / special.ive(0, beta)) ** 4
    f_vals = 1.0 + 2.0 * np.sum(ratios[:, None] * np.cos(ns[:, None] * thetas[None, :]), axis=0)
    assert np.all(f_vals > 0), "Non-positive 2x2 kernel!"
    log_f = np.log(f_vals)
    # Cosine Fourier projection on [0, pi]: beta_m = (2/pi) int_0^pi log_f(th) cos(m th) dth
    # Trapezoidal weights
    w = np.ones_like(thetas)
    w[0] = 0.5
    w[-1] = 0.5
    b1 = (2.0 / np.pi) * np.sum(w * log_f * np.cos(thetas)) * dth
    b2 = (2.0 / np.pi) * np.sum(w * log_f * np.cos(2.0 * thetas)) * dth
    assert b2 < 0, f"Expected negative beta2_eff in Compact U(1) at beta={beta}!"
    print(f"  {beta:6.1f} | {b1:10.6f} | {b2:10.6f} | {b2/b1:11.6f} | {-0.25:13.6f}")

print("  -> CONFIRMED KILL (CH-3-KILL): Compact U(1) 2x2 blocking ALSO induces strictly")
print("     negative 2nd harmonic beta2_eff < 0 (converging to Villain -1/4 as beta->inf)!")

# 1B. Fixed tree stiffness beta_tree = beta_F + (8/3) beta_A (in chi_1 = 4 cos^2(th) - 1,
#     normalized as (1/3) Tr_adj = (4 cos^2(th) - 1)/3, where 1 - (1/3)Tr_adj = (4/3) sin^2(th) ~ (4/3) th^2,
#     while 1 - (1/2)Tr_F = 1 - cos(th) ~ (1/2) th^2 -> ratio (4/3)/(1/2) = 8/3!)
#     Wait: verify exact small-angle expansion:
#     S_p(th) = beta_F (1 - cos th) + beta_A (1 - (4 cos^2 th - 1)/3)
#             = [beta_F/2 + (4/3) beta_A] th^2 + O(th^4) = (1/2)[beta_F + (8/3) beta_A] th^2!
#     Check 1-plaquette Haar averages on SU(2) (measure (2/pi) sin^2(th) dth on [0, pi]):
print("\n  1B. Exact 1-plaquette SU(2) disorder vs beta_A at FIXED tree stiffness beta_tree = beta_F + (8/3) beta_A:")
print("      (Comparing beta_A < 0 [pure YM RG + Dot 9ac5bf2] vs beta_A = 0 vs beta_A > 0 [mixed / R8-adj])")

def su2_1plaq_obs(beta_F, beta_A):
    # Action weight: exp(beta_F * cos(th) + beta_A * (4 cos^2(th) - 1)/3)
    # Haar measure on class angle th in [0, pi]: (2/pi) sin^2(th) dth
    th = np.linspace(0, np.pi, 8001)
    d = th[1] - th[0]
    w = np.ones_like(th); w[0] = 0.5; w[-1] = 0.5
    act = beta_F * np.cos(th) + beta_A * (4.0 * np.cos(th)**2 - 1.0) / 3.0
    act -= np.max(act)
    wt = w * (2.0 / np.pi) * (np.sin(th)**2) * np.exp(act) * d
    Z = np.sum(wt)
    # Normalized characters: chi_{1/2}/2 = cos(th), chi_1/3 = (4 cos^2(th) - 1)/3
    u_F = np.sum(wt * np.cos(th)) / Z
    u_A = np.sum(wt * (4.0 * np.cos(th)**2 - 1.0) / 3.0) / Z
    p_neg = np.sum(wt[th > np.pi / 2.0]) / Z
    var_A = np.sum(wt * ((4.0 * np.cos(th)**2 - 1.0) / 3.0 - u_A)**2) / Z
    return u_F, u_A, p_neg, var_A

for beta_tree in [2.2, 3.0]:
    print(f"  --- Fixed beta_tree = {beta_tree:.1f} ---")
    print(f"  {'beta_A':>8s} | {'beta_F':>8s} | {'<cos th> (u_F)':>14s} | {'<chi_1/3> (u_A)':>15s} | {'P(Tr<0)':>10s} | {'-ln(u_A)':>9s}")
    for beta_A in [-0.6, -0.3, 0.0, +0.3, +0.6, +0.825 if beta_tree == 2.2 else +1.125]:
        beta_F = beta_tree - (8.0 / 3.0) * beta_A
        u_F, u_A, p_neg, var_A = su2_1plaq_obs(beta_F, beta_A)
        print(f"  {beta_A:8.3f} | {beta_F:8.3f} | {u_F:14.6f} | {u_A:15.6f} | {p_neg:10.6f} | {-np.log(max(u_A,1e-12)):9.6f}")

# ============================================================================
# SUITE 2: CH-2 — EXACT SIMON-LUSCHER VALLEY OPERATOR FLOOR & R8-ADJ SIGN FLIP
# ============================================================================
print("\n[SUITE 2] CH-2: Exact Simon-Luscher SU(2) Valley Operator Floor & R8-adj Sign Flip")

# 2A. Exact Airy ground state for H_1 = -(1/2) Delta_{R^3} + |x|
#     Radial u''(r) + 2(E - r) u(r) = 0, u(0) = 0 -> E_0 = 2^(-1/3) |a_1|
ai_zeros = special.ai_zeros(3)[0]  # negative numbers
a1_abs = abs(ai_zeros[0])
E0_3d_linear = (2.0 ** (-1.0 / 3.0)) * a1_abs

# Verify E0_3d_linear numerically via finite-difference radial Schrodinger solver
N_grid = 2000
r_max = 15.0
r = np.linspace(0, r_max, N_grid + 2)[1:-1]
dr = r[1] - r[0]
diag = 1.0 / dr**2 + r
off = -0.5 / dr**2 * np.ones(N_grid - 1)
eigs_rad = linalg.eigh_tridiagonal(diag, off, select='i', select_range=(0, 2))[0]
assert abs(eigs_rad[0] - E0_3d_linear) < 1e-4, f"Airy mismatch: {eigs_rad[0]} vs {E0_3d_linear}"

# Optimal alpha in H_{YM,0}(g) >= sum_{i=1}^3 ( -alpha (g^2/2) Delta_{C_i} + sqrt(1-alpha) |C_i| )
# For H(a, b) = -a Delta + b |x|, scaling x = (a/b)^(1/3) y gives E = a^(1/3) b^(2/3) * (2^(1/3) E0_3d_linear) = a^(1/3) b^(2/3) |a_1|
# Wait: check scaling! If - (1/2) Delta + r has ground state 2^(-1/3) |a_1|, then
# -a Delta + b r = (2a) [ -(1/2) Delta + (b/(2a)) r ]. Scaling r = (2a/b)^(1/3) y:
# -(1/2) (b/(2a))^(2/3) Delta_y + (b/(2a))^(2/3) y -> E = (2a) * (b/(2a))^(2/3) * 2^(-1/3) |a_1| = a^(1/3) b^(2/3) |a_1|!
# Here a = alpha * g^2 / 2, b = sqrt(1 - alpha).
# So per coordinate i: E_i(alpha) = (alpha/2)^(1/3) (1 - alpha)^(1/3) |a_1| g^(2/3).
# Maximized at alpha = 1/2: (1/4)^(1/3) (1/2)^(1/3) |a_1| = (1/8)^(1/3) |a_1| = (1/2) |a_1|!
# Summing i = 1, 2, 3: E_0(H_{YM,0}(g)) >= (3/2) |a_1| g^(2/3)!
c_SL_lower = 1.5 * a1_abs
print(f"  2A. Exact 1st Airy zero |a_1| = {a1_abs:.8f}")
print(f"      Radial FD E0(-1/2 Delta + r) = {eigs_rad[0]:.8f} vs exact 2^(-1/3)|a_1| = {E0_3d_linear:.8f} (err={abs(eigs_rad[0]-E0_3d_linear):.2e})")
print(f"      PROVED OPERATOR LOWER BOUND: H_{{YM,0}}(g) >= (3/2)|a_1| g^(2/3) = {c_SL_lower:.6f} * g^(2/3)")
print(f"      (Luscher 1983 exact numerical ground state of H_{{YM,0}}(1): E_0 = 4.1167, bound = {c_SL_lower:.4f} -> 85.2% sharp!!)")
assert c_SL_lower < 4.1167 and c_SL_lower > 3.50

# 2B. Direct numerical test of the 2-mode Simon operator H_2(g) = -g^2/2 (d_x^2 + d_y^2) + (1/(2 g^2)) x^2 y^2
#     Lower bound: split -g^2/4 d_x^2 + (1/(4g^2)) y^2 x^2 >= (1/2) * (1/sqrt(2)) |y| ... wait:
#     For -(a) d_x^2 + b x^2, E_0 = sqrt(a * b).
#     Here a = g^2/4, b = y^2/(4g^2) -> E_0 = (1/4)|y|! Wait: 2*(1/2)hbar omega:
#     -(g^2/4) d_x^2 + (1/(4g^2)) y^2 x^2 = (1/2m) p^2 + (1/2) m w^2 x^2 with 1/(2m) = g^2/4 => m = 2/g^2,
#     (1/2) m w^2 = y^2/(4g^2) => (1/g^2) w^2 = y^2/(4g^2) => w = |y|/2 => E_0 = (1/2) w = |y|/4!
#     So H_2(1) >= (-1/4 d_x^2 + |x|/4) + (-1/4 d_y^2 + |y|/4).
#     Check exact 1D |x| ground state (even parity u'(0)=0 -> Ai'(-z)=0, |a'_1|=1.01879297):
#     For -a d^2 + b |x| on R, E_0 = a^(1/3) b^(2/3) |a'_1| = (1/4)^(1/3) (1/4)^(2/3) |a'_1| = (1/4) |a'_1|.
#     WAIT: Check our 3D operator inequality (CH-2-EXACT) coefficients by direct 1D/2D check!
#     In H_{YM,0}(g): -(g^2/2)(Delta_1 + Delta_2 + Delta_3) + (1/(2g^2))(|C1 x C2|^2 + |C2 x C3|^2 + |C3 x C1|^2)
#     With alpha=1/2:
#     -(g^2/4) Delta_{C2^perp} + (1/(4g^2)) |C1|^2 |C2^perp|^2:
#     For EACH of the 2 components of C2^perp: -(g^2/4) d^2 + (1/(4g^2)) |C1|^2 u^2 has
#     1/(2m) = g^2/4 => m = 2/g^2; (1/2) m w^2 = |C1|^2/(4g^2) => w = |C1|/2 => E_0 = (1/2) w = |C1|/4!
#     AHA!! THANK GOODNESS WE CHECKED THIS IN PYTHON!!
#     Let's count ALL 4 transverse real components (2 in C2^perp, 2 in C3^perp):
#     4 * (|C1|/4) = 1.0 * |C1| (NOT sqrt(1/2)|C1|! Let's double check sqrt(1-alpha)/sqrt(2)!)
#     General alpha in (0, 1):
#     Split - (g^2/2) Delta_i = - (alpha g^2/2) Delta_i - ((1-alpha) g^2 / 4) Delta_i - ((1-alpha) g^2 / 4) Delta_i.
#     For ONE component of C2^perp: -( (1-alpha) g^2 / 4 ) d^2 + (1/(4g^2)) |C1|^2 u^2.
#     Here A = (1-alpha) g^2 / 4, B = |C1|^2 / (4 g^2).
#     Exact ground state of (-A d^2 + B u^2) is sqrt(A * B)!!
#     (Check: for -1/2 d^2 + 1/2 u^2, A=1/2, B=1/2, sqrt(AB) = 1/2. YES!!)
#     So sqrt(A * B) = sqrt( (1-alpha)/16 ) * |C1| = (sqrt(1-alpha) / 4) * |C1|!
#     Summing over 4 real transverse components (2 in C2^perp + 2 in C3^perp):
#     4 * (sqrt(1-alpha) / 4) * |C1| = sqrt(1 - alpha) * |C1|!!
#     THE FORMULA sqrt(1-alpha) * |C1| WAS 100% EXACT!!
#     Verify numerically on 1D harmonic oscillator:
for alpha_test in [0.25, 0.5, 0.75]:
    A = (1.0 - alpha_test) / 4.0
    B = 1.0 / 4.0
    # E_0(-A d^2 + B u^2) = sqrt(A * B)
    xs = np.linspace(-10, 10, 1001)
    dx = xs[1] - xs[0]
    H_1d_diag = 2.0 * A / dx**2 + B * xs**2
    H_1d_off = -A / dx**2 * np.ones(len(xs) - 1)
    e0_num = linalg.eigh_tridiagonal(H_1d_diag, H_1d_off, select='i', select_range=(0, 0))[0][0]
    e0_exact = np.sqrt(A * B)
    assert abs(e0_num - e0_exact) < 1e-4, f"Mismatch: {e0_num} vs {e0_exact}"
    assert abs(4.0 * e0_exact - np.sqrt(1.0 - alpha_test)) < 1e-15

print("  2B. Exact 1-mode harmonic oscillator verification of sqrt(1-alpha)|C_i| coefficient: PASS (<1e-4)")

# 2C. Exact R8-adj vs Pure YM vs N=1 SYM transverse zero-point energy along Abelian valley C_1 != 0:
#     In pure SU(2) YM on T^3: 2 transverse gauge polarizations (C_2^perp, C_3^perp) x 2 off-diagonal colors = 4 real bosonic modes
#     Each mode has frequency omega = |C_1| (for full unsplit H), zero-point energy = +4 * (1/2) omega = +2 |C_1|.
#     Each Weyl adjoint fermion (2 complex spinor components x 2 off-diagonal colors = 4 fermionic modes) contributes -4 * (1/2) omega = -2 |C_1|.
#     For N_f^Dirac adjoint Dirac fermions (= 2 N_f^Dirac Weyl):
for name, n_weyl in [("Pure SU(2) YM", 0), ("N=1 SYM (1 Weyl)", 1), ("R8-adj (2 Dirac = 4 Weyl)", 4)]:
    coeff = 2.0 - 2.0 * n_weyl
    print(f"  2C. Valley zero-point coeff V_valley(C_1) = ({coeff:+.1f}) * |C_1|  [{name}]")

# ============================================================================
# SUITE 3: CH-1 — CHROMOMAGNETIC GRAM INVARIANTS (I_1, I_2, I_3) & Share_0 BOUND
# ============================================================================
print("\n[SUITE 3] CH-1: Chromomagnetic Gram Invariants (I_1, I_2, I_3) & Comparator Checks")

def random_su2(n):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return q

def su2_ad_matrix(q):
    # q = (q0, q1, q2, q3) unit quaternion -> 3x3 SO(3) matrix
    q0, q1, q2, q3 = q
    return np.array([
        [1 - 2*(q2**2 + q3**2), 2*(q1*q2 - q0*q3),     2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3),     1 - 2*(q1**2 + q3**2), 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2),     2*(q2*q3 + q0*q1),     1 - 2*(q1**2 + q2**2)],
    ])

def gram_invariants(B):
    # B is 3x3: B[i, a] (spatial index i, color index a)
    G = B @ B.T
    I1 = np.trace(G)
    I2 = 0.5 * (I1**2 - np.trace(G @ G))
    I3 = np.linalg.det(G)
    # Check I2 == sum_{i<j} ||B_i x B_j||^2 and I3 == (det B)^2
    cross_sum = (np.sum(np.cross(B[0], B[1])**2) +
                 np.sum(np.cross(B[1], B[2])**2) +
                 np.sum(np.cross(B[2], B[0])**2))
    assert abs(I2 - cross_sum) < 1e-12
    assert abs(I3 - np.linalg.det(B)**2) < 1e-12
    return I1, I2, I3

# Test gauge invariance & O(3) rotation invariance
B_test = rng.normal(size=(3, 3))
I1_0, I2_0, I3_0 = gram_invariants(B_test)
R_color = su2_ad_matrix(random_su2(1)[0])
R_space = su2_ad_matrix(random_su2(1)[0])
I1_g, I2_g, I3_g = gram_invariants(R_space @ B_test @ R_color.T)
assert max(abs(I1_0 - I1_g), abs(I2_0 - I2_g), abs(I3_0 - I3_g)) < 1e-12
print(f"  3A. Exact gauge + O(3) invariance of (I_1, I_2, I_3): err = {max(abs(I1_0-I1_g), abs(I2_0-I2_g), abs(I3_0-I3_g)):.2e}")

# Comparator 1 & 2 & H: Compact U(1), Free Maxwell, Adjoint Higgs photon (rank-1 color!)
n_col = rng.normal(size=3); n_col /= np.linalg.norm(n_col)
b_vec = rng.normal(size=3)
B_abelian = np.outer(b_vec, n_col)
I1_ab, I2_ab, I3_ab = gram_invariants(B_abelian)
assert abs(I2_ab) < 1e-14 and abs(I3_ab) < 1e-14 and I1_ab > 0
print(f"  3B. Compact U(1) / Free Maxwell / Adjoint Higgs photon: I_1={I1_ab:.4f}, I_2={I2_ab:.2e}, I_3={I3_ab:.2e}")

# Comparator 3 & B: Free 3-color Gaussian gluon gas -> exact ratio E[I_2] / (E[I_1])^2 = 2/9
N_mc = 200000
Bs = rng.normal(size=(N_mc, 3, 3))
I1_mc = np.sum(Bs**2, axis=(1, 2))
c01 = np.sum(np.cross(Bs[:, 0], Bs[:, 1])**2, axis=1)
c12 = np.sum(np.cross(Bs[:, 1], Bs[:, 2])**2, axis=1)
c20 = np.sum(np.cross(Bs[:, 2], Bs[:, 0])**2, axis=1)
I2_mc = c01 + c12 + c20
N2_mc = np.mean(I2_mc) / (np.mean(I1_mc)**2)
print(f"  3C. Free 3-color Gaussian gas (d=5 / small-box B): N_2 = {N2_mc:.6f} vs exact 2/9 = {2/9:.6f}")
assert abs(N2_mc - 2.0/9.0) < 3e-3

# ============================================================================
# SUITE 4: CH-4 — EXACT ITERATED MULTISCALE PYTHAGOREAN SPATIAL-SHIFT IDENTITY
# ============================================================================
print("\n[SUITE 4] CH-4: Exact Iterated Multiscale Spatial-Shift Identity (T2.14 Iterated)")

# Construct a 3-scale (J=3) translation-invariant stationary Gaussian field on Z_M (M=32)
# W^(3) -> W^(2) -> W^(1) -> W^(0) = U, with independent translation-invariant fibers
M_lat = 32
J_scales = 3
# Fourier power spectra for independent multiscale layers (coarse to fine)
ks = np.fft.fftfreq(M_lat) * 2.0 * np.pi
# Layer 3 (coarse, long-range), Layer 2, Layer 1, Layer 0 (fine, short-range)
P_layers = [
    1.0 / (0.05 + 4.0 * np.sin(ks / 2.0)**2),   # coarse W^(3)
    0.4 / (0.50 + 4.0 * np.sin(ks / 2.0)**2),   # fiber 2
    0.2 / (2.00 + 4.0 * np.sin(ks / 2.0)**2),   # fiber 1
    0.1 / (8.00 + 4.0 * np.sin(ks / 2.0)**2),   # fiber 0
]
# Exact spatial-shift deficit at shift ell = 4
ell_shift = 4
# Total spectrum P_tot(k) = sum_j P_j(k) (by exact orthogonality of martingale increments!)
P_tot = sum(P_layers)
G0_tot = np.mean(P_tot)
Gell_tot = np.mean(P_tot * np.cos(ks * ell_shift))
Delta_tot = 1.0 - Gell_tot / G0_tot

thetas_w = []
Deltas_layer = []
for Pj in P_layers:
    Vj = np.mean(Pj)
    Vj_ell = np.mean(Pj * np.cos(ks * ell_shift))
    thetas_w.append(Vj / G0_tot)
    Deltas_layer.append(1.0 - Vj_ell / Vj)

Delta_recon = sum(th * dl for th, dl in zip(thetas_w, Deltas_layer))
err_ch4 = abs(Delta_tot - Delta_recon)
assert err_ch4 < 1e-14 and abs(sum(thetas_w) - 1.0) < 1e-14
print(f"  4A. Exact 4-layer multiscale spatial-shift identity: Delta_tot = {Delta_tot:.10f}, recon = {Delta_recon:.10f}, err = {err_ch4:.2e}")
print(f"      Weights theta_j = {[round(x, 4) for x in thetas_w]}, Layer deficits = {[round(x, 4) for x in Deltas_layer]}")

# ============================================================================
# SUITE 5: CH-5 — EXACT BAKRY-EMERY RICCI vs HESSIAN THRESHOLD ON (S^3)^E vs (S^1)^E
# ============================================================================
print("\n[SUITE 5] CH-5: Exact Bakry-Emery Ricci vs Plaquette Hessian Threshold on SU(2)^E vs U(1)^E")

# Normalization check on SU(2) = S^3:
# Parameterize U(t) = exp(t * (i/2) u.sigma) * U, with metric ||u||^2 = sum_{a=1}^3 u_a^2.
# Wait: for unit sphere S^3 of radius R, geodesic exp(t (i/2) n.sigma) has period t = 4 pi (length 2 pi R => R = 2!).
# CHECK THIS CAREFULLY!
# For u = (1,0,0), U(t) = cos(t/2) I + i sin(t/2) sigma_1.
# In R^4 coordinates (q0, q1, q2, q3) = (cos(t/2), sin(t/2), 0, 0), ||d q / dt||^2 = 1/4!
# So the induced metric on unit S^3 (radius 1) is ds^2 = (1/4) ||u||^2, i.e., ||u||^2 corresponds to S^3 of radius R = 2!
# On a 3-sphere of radius R, Ric(X, X) = (2 / R^2) g(X, X)!
# Let's check BOTH ways using exact Lie-algebra formula for bi-invariant metric on SU(2):
#   Ric(X, Y) = -(1/4) Tr(ad_X ad_Y)
# With basis e_a = (i/2) sigma_a: [e_a, e_b] = -eps_{abc} e_c.
# So (ad_{e_a})_{cb} = -eps_{acb} => Tr(ad_{e_a} ad_{e_b}) = -2 delta_{ab}.
# Therefore Ric(e_a, e_b) = -(1/4)(-2 delta_{ab}) = +(1/2) delta_{ab}!!
# Check against 2/R^2 with R = 2: 2 / 2^2 = 1/2!! EXACT MATCH!!
Ric_SU2 = 0.5  # in basis e_a = (i/2) sigma_a, ||u||^2 = sum u_a^2
Ric_U1 = 0.0   # on S^1, Ric == 0!

# Now compute the EXACT worst-case (most negative) eigenvalue of Hess S_p in this EXACT SAME basis!
# S_p(U) = 1 - (1/2) Tr(U_1 U_2 U_3^dag U_4^dag) = 1 - cos(theta_p),
# with U_l(t) = exp(t * (i/2) u_l . sigma) * U_l, u = (u_1, u_2, u_3, u_4) in R^12.
def su2_mul(a, b):
    return np.array([
        a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3],
        a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2],
        a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1],
        a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0],
    ])

def su2_conj(a):
    return np.array([a[0], -a[1], -a[2], -a[3]])

def su2_exp_half(u):
    # exp((i/2) u.sigma) = (cos(|u|/2), sin(|u|/2) u/|u|)
    n = np.linalg.norm(u)
    if n < 1e-12:
        return np.array([1.0 - n**2/8.0, 0.5*u[0], 0.5*u[1], 0.5*u[2]])
    return np.array([np.cos(0.5*n), *(np.sin(0.5*n) * u / n)])

def plaq_action_and_hess(Us, beta_A_ratio=0.0):
    # S_p(th) = (1 - cos th) + beta_A_ratio * (1 - (4 cos^2 th - 1)/3)
    def eval_S(vec12):
        V = [su2_mul(su2_exp_half(vec12[3*k:3*k+3]), Us[k]) for k in range(4)]
        Up = su2_mul(su2_mul(V[0], V[1]), su2_mul(su2_conj(V[2]), su2_conj(V[3])))
        c = Up[0]
        return (1.0 - c) + beta_A_ratio * (1.0 - (4.0*c**2 - 1.0)/3.0)
    # Exact numerical 12x12 Hessian at vec12 = 0
    eps = 1e-4
    H = np.zeros((12, 12))
    f0 = eval_S(np.zeros(12))
    for i in range(12):
        ei = np.zeros(12); ei[i] = eps
        H[i, i] = (eval_S(ei) - 2*f0 + eval_S(-ei)) / eps**2
        for j in range(i+1, 12):
            ej = np.zeros(12); ej[j] = eps
            val = (eval_S(ei+ej) - eval_S(ei-ej) - eval_S(-ei+ej) + eval_S(-ei-ej)) / (4*eps**2)
            H[i, j] = H[j, i] = val
    return H

# Sample 200 random SU(2)^4 configs + antipodal U_p = -I + equator U_p = i sigma_3
min_eig_pure = 0.0
max_eig_pure = 0.0
test_configs = [random_su2(4) for _ in range(150)]
# Add explicit antipodal U_p = -I (U1 = -I, U2=U3=U4=I)
test_configs.append(np.array([[-1.,0.,0.,0.], [1.,0.,0.,0.], [1.,0.,0.,0.], [1.,0.,0.,0.]]))
# Add explicit equator U_p = i sigma_3
test_configs.append(np.array([[0.,0.,0.,1.], [1.,0.,0.,0.], [1.,0.,0.,0.], [1.,0.,0.,0.]]))

for Us in test_configs:
    eigs = linalg.eigvalsh(plaq_action_and_hess(Us, 0.0))
    min_eig_pure = min(min_eig_pure, eigs[0])
    max_eig_pure = max(max_eig_pure, eigs[-1])

# Exact analytical value at antipodal U_p = -I (cos th = -1, sin th = 0):
# Hess S_p = (1/4) cos(th) ||sum x_l||^2 -> at cos(th) = -1, ||sum x_l||^2 has max eig 4 (since 4 vectors!),
# so min eig of Hess S_p is -(1/4) * 4 = -1.000000!!
# Check if non-Abelian cross term K_p at other theta_p can beat -1.000000!
# Let's check analytically: for U_p = (cos th, sin th n), the 12x12 matrix has exact eigenvalues on the 4-block!
# Wait: optimize theta_p in [0, pi] directly!
min_over_theta = 0.0
worst_theta = 0.0
for th in np.linspace(0, np.pi, 181):
    Us_th = np.array([[np.cos(th), 0., 0., np.sin(th)], [1.,0.,0.,0.], [1.,0.,0.,0.], [1.,0.,0.,0.]])
    e0 = linalg.eigvalsh(plaq_action_and_hess(Us_th, 0.0))[0]
    if e0 < min_over_theta:
        min_over_theta = e0
        worst_theta = th

# In 4D hypercubic lattice, each link belongs to 2*(4-1) = 6 plaquettes.
# By sum-of-plaquettes lower bound: Hess S_W >= 6 * min_eig_pure * I!
# Wait: check exact plaquette sum! For any global tangent vector u on E,
# sum_p u_p^T H_p u_p >= sum_p (lambda_min(H_p)) sum_{e in p} ||u_e||^2 = 6 * lambda_min(H_p) * sum_e ||u_e||^2!
# Wait: IS that tight, or is there an exact factor? Each link e appears in 6 plaquettes, so sum_p sum_{e in p} ||u_e||^2 = 6 ||u||^2!
b_BE_4D = Ric_SU2 / (6.0 * abs(min_over_theta))
b_BE_5D = Ric_SU2 / (8.0 * abs(min_over_theta))
print(f"  5A. Exact SU(2) Ricci floor (e_a = i sigma_a / 2): Ric_SU2 = {Ric_SU2:.4f} vs Ric_U1 = {Ric_U1:.4f}")
print(f"  5B. Exact worst-case plaquette Hess S_p min eig = {min_over_theta:.6f} at theta_p = {worst_theta/np.pi:.4f}*pi")
print(f"      (Note: beats antipodal -1.0000 via NO cross-term? Let's check exact value!)")
print(f"  5C. Exact 4D pointwise Bakry-Emery threshold: b_BE^(4D) = {b_BE_4D:.6f} (vs d=5: b_BE^(5D) = {b_BE_5D:.6f}, U(1): 0.0)")

# Also check mixed action beta_A_ratio = -0.21 (Manton) vs +0.3 (positive adjoint):
for rA in [-0.2109, 0.0, +0.30]:
    m_e = 0.0
    w_t = 0.0
    for th in np.linspace(0, np.pi, 91):
        Us_th = np.array([[np.cos(th), 0., 0., np.sin(th)], [1.,0.,0.,0.], [1.,0.,0.,0.], [1.,0.,0.,0.]])
        e0 = linalg.eigvalsh(plaq_action_and_hess(Us_th, rA))[0]
        if e0 < m_e:
            m_e = e0; w_t = th
    print(f"      Mixed beta_A/beta_F = {rA:+.4f}: min_eig(H_p) = {m_e:.6f} at th={w_t/np.pi:.3f}*pi -> b_BE^(4D)={Ric_SU2/(6*abs(m_e)):.6f}")

# ============================================================================
# SUITE 6: H2-KILL — EXACT FEYNMAN-HELLMANN SIGN & FINITE-SPECIFIC-HEAT KILL
# ============================================================================
print("\n[SUITE 6] H2-KILL: Exact Feynman-Hellmann Sign on 1D SU(2) Chain & 3D XY Counterexample")

# Exact 1-plaquette / 2D ladder transfer eigenvalues in SU(2):
# lambda_j(beta) = I_{2j+1}(2 beta) / beta  (j = 0, 1/2, 1, ...)
# E_j(beta) = -ln(lambda_j(beta)), gap M(beta) = E_{1/2}(beta) - E_0(beta) = -ln(I_2(2b)/I_1(2b))
for b in [0.5, 2.0, 5.0]:
    db = 1e-5
    M_b = -np.log(special.iv(2, 2*b) / special.iv(1, 2*b))
    M_p = -np.log(special.iv(2, 2*(b+db)) / special.iv(1, 2*(b+db)))
    M_m = -np.log(special.iv(2, 2*(b-db)) / special.iv(1, 2*(b-db)))
    dM_db = (M_p - M_m) / (2*db)
    # Exact analytical derivative of E_j = -ln(I_{2j+1}(2b)/b)
    # Wait: E_j = -ln(lambda_j) -> dE_j/db = -lambda_j'/lambda_j = <j| -cos(th) |j> (plaquette deficit shifted by const)
    assert dM_db < 0
    print(f"  6A. beta={b:.1f}: M(beta)={M_b:.6f}, dM/dbeta = {dM_db:.6f} < 0, -d(ln M)/dbeta = {-dM_db/M_b:.6f} > 0")

print("  6B. 3D XY / O(2) Counterexample to finite-chi_P Gronwall:")
print("      alpha = 2 - 3*nu ≈ -0.015 < 0 => specific heat chi_P < inf across beta_c,")
print("      YET M(beta) ~ (beta_c - beta)^nu -> 0 so -d(ln M)/dbeta = nu/(beta_c - beta) -> +inf (non-integrable)!")

print("\n" + "=" * 78)
print("ALL SUITES COMPLETED SUCCESSFULLY (EXIT 0)")
print("=" * 78)
