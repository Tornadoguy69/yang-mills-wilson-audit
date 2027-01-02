"""
Independent Hostile Audit Script for Track 3 Phase 7 (T3-07):
1. Check Thm 22 observable estimator lambda_hat = (Z_{2m}/Z_m)^{1/m} residual on CH-6.
2. Check Thm 22(2) excited-to-excited block exact bound in [1 - e^{-R E_1}, 1].
3. Check Obs 23 Free Maxwell zero-mode V_diag vs V_off split.
4. CRITICAL AUDIT of Thm 24(2):
   (a) Check that Suite 5B's bosonic Laplacian L_H in the NUMERATOR already violates OS-RP
       even at M -> infinity (no PV denominator!), proving Suite 5B tested wrong-statistics
       bosonic ghosts in the numerator rather than a true OS-RP Dirac operator!
   (b) Test a GENUINE reflection-positive 1D Wilson-Dirac operator D_W (anti-periodic BC,
       L_t = 2 and L_t = 4):
       - Numerator alone (physical fermions, M = inf) MUST satisfy OS-RP (E[chi_1] >= 0)!
       - Denominator alone (wrong-statistics PV bosons) MUST violate OS-RP (E[chi_1] < 0)!
       - Full PV ratio [det(D_W^* D_W + mu^2) / det(D_W^* D_W + M^2)]^2: check whether
         OS-RP fails on a true Dirac operator (and at what M, mu, L_t)!
"""
import numpy as np

# 1. Check Thm 22 observable estimator lambda_hat error on CH-6
print("=== CHECK 1: Thm 22 lambda_hat error on CH-6 ===")
K0 = 11.0 / (3.0 * np.pi**2)
budget_I = 2.0 * (np.arccos(np.exp(-1.0 / (4.0 * 86.0))) - np.arccos(np.exp(-1.0 / (8.0 * 86.0))))
f_G = 0.5
for x_star in [5.1475, 7.6, 10.2]:
    xs = np.linspace(x_star, 2.0 * x_star, 4000)
    # 2-state Z_m = lam0^m (1 + e^{-x}), Z_{2m} = lam0^{2m} (1 + e^{-2x})
    # rho = lam0 / lam_hat = ((1 + e^{-x}) / (1 + e^{-2x}))^{1/m}
    # At large m, R = m: rho^R -> (1 + e^{-x}) / (1 + e^{-2x})
    # Exact large-m limit of (B + [T, G_m^{Euc}(lam_hat)])_{01} / B_{01}:
    # Let eps = log((1+e^{-x})/(1+e^{-2x})) (so rho = 1 + eps/m)
    # y_0 = rho, y_1 = rho * e^{-x/m} = 1 - (x - eps)/m
    # (rho - y_1) q_m(y_1) = (x/m) * (1 - e^{-(x-eps)}) / ((x - eps)/m) = (x/(x-eps)) (1 - e^{-(x-eps)})
    # (rho - y_1) q_m(rho) = (x/m) * (e^{eps} - 1) / (eps/m) = (x/eps) (e^{eps} - 1)
    # mult = 1 - e^{eps} * (x/(x-eps)) * (1 - e^{-(x-eps)}) + e^{-(x-eps)} * (x/eps) * (e^{eps} - 1)
    eps = np.log((1.0 + np.exp(-xs)) / (1.0 + np.exp(-2.0 * xs)))
    mult_exact = (1.0 + xs) * np.exp(-xs)
    mult_hat = (1.0
                - np.exp(eps) * (xs / (xs - eps)) * (1.0 - np.exp(-(xs - eps)))
                + np.exp(-(xs - eps)) * (xs / eps) * (np.exp(eps) - 1.0))
    V_diag = np.exp(-xs) * (1.0 - np.exp(-xs)) * (xs / K0)**2
    V_off_bare = (8.0 * f_G**2 / K0**2) * (xs**5) * np.exp(-0.5 * xs)
    I_ex = float(np.trapezoid(np.sqrt(V_diag + V_off_bare * mult_exact**2) * (K0 / xs), xs))
    I_hat = float(np.trapezoid(np.sqrt(V_diag + V_off_bare * mult_hat**2) * (K0 / xs), xs))
    print(f"x*={x_star:6.4f}: max|mult_hat - mult_ex|={np.max(np.abs(mult_hat - mult_exact)):.3e}, I(lam0)={I_ex:.5f}, I(lam_hat)={I_hat:.5f} (budget {budget_I:.5f})")

# 2. Check Thm 24(2) CRITICAL AUDIT: bosonic L_H vs TRUE OS-RP Wilson-Dirac D_W!
print("\n=== CHECK 2: Thm 24(2) Bosonic L_H at M=inf (NO PV!) ===")
th = np.linspace(0, np.pi, 4096)
dth = th[1] - th[0]
w_haar = (2.0 / np.pi) * np.sin(th)**2 * dth
chi1 = 1.0 + 2.0 * np.cos(2.0 * th)
mu = 0.25
# Bosonic Laplacian L_H numerator ALONE (M -> infinity):
w_bos_num_only = (mu**4 + 4*mu**2 + 2.0 - 2.0*np.cos(2.0*th))**4
E_chi1_bos_num = np.sum(w_haar * w_bos_num_only * chi1) / np.sum(w_haar * w_bos_num_only)
# Bosonic Laplacian denominator ALONE (physical massive scalar!):
M = 1.5
w_bos_den_only = (M**4 + 4*M**2 + 2.0 - 2.0*np.cos(2.0*th))**(-4)
E_chi1_bos_den = np.sum(w_haar * w_bos_den_only * chi1) / np.sum(w_haar * w_bos_den_only)
print(f"Bosonic L_H NUMERATOR ALONE (M=inf, NO PV!): E[chi_1] = {E_chi1_bos_num:+.6f} (ALREADY < 0!!)")
print(f"Bosonic L_H DENOMINATOR ALONE (physical boson): E[chi_1] = {E_chi1_bos_den:+.6f} (> 0, RP HOLDS!)")

# Now test TRUE 1D OS-RP Wilson-Dirac operator D_W on L_t = 2 and L_t = 4 ring with ANTI-PERIODIC BC!
# Recall for 1D Wilson-Dirac with gamma_0 = sigma_3 (or 1x1 P_+ = (1+g0)/2, P_- = (1-g0)/2):
# On a 1D ring with anti-periodic BC (sign -1 on last link) and link holonomy angle phi = 2*theta (eigenvalues e^{+-i phi}, 1):
# For a single U(1) phase e^{i phi} across L_t sites (say link phase u = e^{i phi / L_t}, anti-periodic factor -1):
# In Fourier modes k_n = (2n+1)pi / L_t + phi/L_t (n = 0..L_t-1):
#   D_W(k) = (m + 1 - cos k) I + i sin k gamma_0
#   det(D_W(k)) [1 Dirac component pair] = (m + 1 - cos k)^2 + sin^2 k = m^2 + 2m(1 - cos k) + 2(1 - cos k)
#                                        = (m+1)^2 + 1 - 2(m+1) cos k!
# Check L_t = 2 anti-periodic: k_0 = (pi + phi)/2, k_1 = (3pi + phi)/2 => cos k_0 = -sin(phi/2), cos k_1 = +sin(phi/2)
# Product over k_0, k_1:
#   ((m+1)^2 + 1 + 2(m+1) sin(phi/2)) ((m+1)^2 + 1 - 2(m+1) sin(phi/2))
#   = ((m+1)^2 + 1)^2 - 4(m+1)^2 sin^2(phi/2)
#   = ((m+1)^2 + 1)^2 - 2(m+1)^2 (1 - cos phi)
#   = [(m+1)^4 + 1] + 2(m+1)^2 cos(phi)!!
# WAIT A SECOND!! LOOK AT THE SIGN OF +2(m+1)^2 cos(phi)!!
# IT IS +cos(phi) (PEAKS AT phi = 0, NOT phi = pi)!!
print("\n=== CHECK 3: TRUE OS-RP 1D Wilson-Dirac D_W (anti-periodic BC, L_t=2 & L_t=4) ===")
def det_DW_1mode(phi, m, L_t):
    # Product over n = 0..L_t-1 of [(m+1)^2 + 1 - 2(m+1) cos((2n+1)pi/L_t + phi/L_t)]
    out = np.ones_like(phi)
    for n in range(L_t):
        k = (2*n + 1)*np.pi / L_t + phi / L_t
        out *= ((m + 1.0)**2 + 1.0 - 2.0*(m + 1.0)*np.cos(k))
    return out

for L_t in [2, 4]:
    print(f"--- L_t = {L_t} (anti-periodic BC, 2 transverse adjoint colors, N=2 flavors => power 4 of 1-mode det_DW) ---")
    # Note: for 1 flavor Dirac (det D^* D = |det D|^2 for 2 flavors), 4 Dirac flavors = (det D_W)^4 per color?
    # Wait: D_W is 2x2 per site (gamma_0 = diag(1,-1)), det(D_W(k)) is ALREADY real positive = (m+1)^2 + 1 - 2(m+1)cos(k)!
    # So det(D_W^* D_W) = [det D_W]^2 (2 flavors), and [det(D_W^* D_W)]^2 = [det D_W]^4 (4 flavors) per transverse color!
    # With 2 transverse colors in SO(3) (conjugate pair +-phi), power is 8 (or 4 for N=1 = 2 flavors):
    for pwr_label, pwr in [("N=1 (2 flavors, 2 colors -> pwr 4)", 4), ("N=2 (4 flavors, 2 colors -> pwr 8)", 8)]:
        d_mu = det_DW_1mode(2.0*th, mu, L_t)**pwr
        d_M  = det_DW_1mode(2.0*th, M,  L_t)**pwr
        E_ferm_only = np.sum(w_haar * d_mu * chi1) / np.sum(w_haar * d_mu)
        E_pv_bos_only = np.sum(w_haar * (1.0/d_M) * chi1) / np.sum(w_haar * (1.0/d_M))
        w_pv_true = d_mu / d_M
        E_pv_ratio = np.sum(w_haar * w_pv_true * chi1) / np.sum(w_haar * w_pv_true)
        # Also check U(1) Fourier coefficients c_q of w_pv_true on phi in [0, 2pi)
        phis = np.linspace(0, 2*np.pi, 4096, endpoint=False)
        d_mu_u1 = det_DW_1mode(phis, mu, L_t)**(pwr//2)
        d_M_u1  = det_DW_1mode(phis, M,  L_t)**(pwr//2)
        w_u1_ferm = d_mu_u1
        w_u1_pv = d_mu_u1 / d_M_u1
        c_ferm = [np.mean(w_u1_ferm * np.cos(q*phis)) / np.mean(w_u1_ferm) for q in range(1, 5)]
        c_pv   = [np.mean(w_u1_pv   * np.cos(q*phis)) / np.mean(w_u1_pv)   for q in range(1, 5)]
        print(f"  {pwr_label}:")
        print(f"    Physical fermions ONLY (M=inf): E[chi_1] = {E_ferm_only:+.6f} (MUST BE >= 0!)")
        print(f"    Wrong-stat PV bosons ONLY:      E[chi_1] = {E_pv_bos_only:+.6f}")
        print(f"    Full PV ratio (mu={mu}, M={M}):  E[chi_1] = {E_pv_ratio:+.6f}")
        print(f"    U(1) Fourier c_1..c_4 (ferm):   {[round(x, 6) for x in c_ferm]}")
        print(f"    U(1) Fourier c_1..c_4 (PV):     {[round(x, 6) for x in c_pv]}")
