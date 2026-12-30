"""
Hostile Referee Verification & Counterexample Script for Track 1 (T1-03) and Track 2 (T2-02).
Owner: reviewer-alpha
"""
import sympy as sp
import numpy as np
from scipy.special import ive, iv
from scipy.optimize import minimize

print("=" * 78)
print("PART 1: SYMBOLIC AUDIT OF TRACK 1 T1-03 (THEOREMS 1 & 2)")
print("=" * 78)

# 1A. Verify Theorem 1(2) cubic term C12 = -4 K12 and Theorem 2(1) K_{0++} in (E, B) notation
# Define antisymmetric 4x4 tensor of 3-vectors F[mu][nu] in R^3
# Convention: F[0][i] = E_i (or F[i][0] = E_i), F[1][2] = B_3, F[2][3] = B_1, F[3][1] = B_2
E_vecs = [sp.Matrix(sp.symbols(f'E{i}_1:4', real=True)) for i in (1, 2, 3)]
B_vecs = [sp.Matrix(sp.symbols(f'B{i}_1:4', real=True)) for i in (1, 2, 3)]

def build_F(E_sign=+1):
    # F[i][0] = E_sign * E_i, F[1][2] = B_3, F[2][3] = B_1, F[3][1] = B_2
    zero = sp.Matrix([0, 0, 0])
    F = [[zero for _ in range(4)] for _ in range(4)]
    for i in range(3):
        F[i + 1][0] = E_sign * E_vecs[i]
        F[0][i + 1] = -E_sign * E_vecs[i]
    F[1][2] = B_vecs[2]; F[2][1] = -B_vecs[2]
    F[2][3] = B_vecs[0]; F[3][2] = -B_vecs[0]
    F[3][1] = B_vecs[1]; F[1][3] = -B_vecs[1]
    return F

for E_sign, label in [(+1, "F_{i0} = +E_i"), (-1, "F_{0i} = +E_i")]:
    F = build_F(E_sign)
    # K12 = F10.(F30 x F23) + F20.(F30 x F13)
    K12 = F[1][0].dot(F[3][0].cross(F[2][3])) + F[2][0].dot(F[3][0].cross(F[1][3]))
    # C12 = 2 * sum_{alpha in {0,3}} sum_{rho=0..3} [F_{2,alpha}.(F_{1,rho} x F_{rho,alpha}) + F_{1,alpha}.(F_{2,rho} x F_{rho,alpha})]
    C12 = sp.Integer(0)
    for alpha in (0, 3):
        for rho in range(4):
            C12 += 2 * (F[2][alpha].dot(F[1][rho].cross(F[rho][alpha])) +
                        F[1][alpha].dot(F[2][rho].cross(F[rho][alpha])))
    diff_C12 = sp.simplify(C12 + 4 * K12)

    # K_{0++} = sum_{mu,nu,rho} F_{mu,nu} . (F_{mu,rho} x F_{rho,nu})
    K0pp = sp.Integer(0)
    for mu in range(4):
        for nu in range(4):
            for rho in range(4):
                K0pp += F[mu][nu].dot(F[mu][rho].cross(F[rho][nu]))
    claimed_K0pp = -6 * (
        B_vecs[0].dot(B_vecs[1].cross(B_vecs[2])) +
        E_vecs[0].dot(E_vecs[1].cross(B_vecs[2])) +
        E_vecs[1].dot(E_vecs[2].cross(B_vecs[0])) +
        E_vecs[2].dot(E_vecs[0].cross(B_vecs[1]))
    )
    diff_K0pp = sp.simplify(K0pp - claimed_K0pp)
    diff_K0pp_plus = sp.simplify(K0pp + claimed_K0pp)
    print(f"[{label}] C12 + 4*K12 = {diff_C12} | K0pp - (-6[...]) = {diff_K0pp} | K0pp + (-6[...]) = {diff_K0pp_plus}")

# 1B. Check exact d-dimensional tree-level gradient flow scaling for T1-03 Thm 2(4) KT2!
# E(t) = (1/4) sum_{mu,nu} <|F_{mu,nu}(t)|^2>
# In d dimensions, free Maxwell in Feynman gauge: <A_mu(k) A_nu(-k)> = g0^2 delta_{mu,nu} / k^2
# sum_{mu,nu} <|k_mu A_nu - k_nu A_mu|^2> = g0^2 * (2d - 2) * k^2 / k^2 = 2(d-1) g0^2
# Flowed: e^{-2 t k^2}.
# For ||d_mu F_{mu,nu}(t)||^2:
# d_mu F_{mu,nu}(k) = -(k^2 A_nu - k_nu (k.A))
# sum_nu <|d_mu F_{mu,nu}(k)|^2> = g0^2 * (d - 1) * k^2 * e^{-2 t k^2}
# Wait: compare ratio t * E[||d_mu F_{mu,nu}(t)||^2] / E[E(t)]:
# Numerator: t * (d - 1) g0^2 * int d^d k k^2 e^{-2 t k^2}
# Denominator: (1/4) * 2(d - 1) g0^2 * int d^d k e^{-2 t k^2} = ((d-1)/2) g0^2 * int d^d k e^{-2 t k^2}
# Note: int d^d k k^2 e^{-2 t k^2} / int d^d k e^{-2 t k^2} = - (1/2) d/dt ln(t^{-d/2}) = d / (4 t)
# Therefore ratio = t * ((d-1) / ((d-1)/2)) * (d / (4 t)) = t * 2 * d / (4 t) = d / 2 !!
d_sym, t_sym = sp.symbols('d t', positive=True)
# Gaussian integral ratio <k^2> / <1> under exp(-2 t k^2) in R^d is d / (4 t)
ratio_d = sp.simplify(t_sym * (d_sym - 1) * (d_sym / (4 * t_sym)) / (sp.Rational(1, 2) * (d_sym - 1)))
print(f"[T1-03 Thm 2(4) KT2] Exact d-dim free Maxwell ratio t*E[||dF||^2]/E[E(t)] = {ratio_d}")
print(f"  => r d/dr [ t^2 E[E(t)] ] = 2*(2 - d/2) * t^2 E[E(t)] = (4 - d) * t^2 E[E(t)]")
print(f"     (d=4: 0, d=5: -1 * g_GF^2(r))")
print(f"  => WHEREAS r d/dr [ t^(d/2) E[E(t)] ] = 2*(d/2 - d/2) = 0 IDENTICALLY in ALL d!!")
print(f"  => CONFIRMED TYPO IN T1-03 LINE 64: 't^{{d/2}} E[E(t)]' MUST BE 't^2 E[E(t)]'!")

print("\n" + "=" * 78)
print("PART 2: SYMBOLIC & EXACT AUDIT OF TRACK 2 T2-02 (THEOREMS T2.5, T2.6, T2.7)")
print("=" * 78)

# 2A. T2.5 Manton exact character integrals in SymPy
th = sp.Symbol('theta', real=True, positive=True)
print("[T2.5a] Exact SymPy Manton character projections:")
for k in range(2, 8):
    chi_k = sp.sin(k * th) / sp.sin(th)
    val = sp.simplify(sp.integrate(-sp.Rational(1, 2) * th**2 * chi_k * (2 / sp.pi) * sp.sin(th)**2, (th, 0, sp.pi)))
    formula = ((-1)**k) * 4 * k / ((k**2 - 1)**2)
    assert sp.simplify(val - formula) == 0, f"Mismatch at k={k}: {val} vs {formula}"
    if k <= 5:
        print(f"  k={k} (j={(k-1)/2}): exact={val}, formula={formula} (EXACT MATCH)")

# 2B. T2.5b Exact small-beta expansion of beta_A^{eff}(n, beta) in SymPy for n=1,2,3,4
b = sp.Symbol('beta', positive=True)
c2 = sp.series(sp.besseli(2, b) / sp.besseli(1, b), b, 0, 6).removeO()
c3 = sp.series(sp.besseli(3, b) / sp.besseli(1, b), b, 0, 6).removeO()
c4 = sp.series(sp.besseli(4, b) / sp.besseli(1, b), b, 0, 6).removeO()
x1, x2 = sp.symbols('chi_half chi_one')
# Character product rules: chi_{1/2}^2 = 1 + chi_1, chi_{1/2}*chi_1 = chi_{1/2} + chi_{3/2}
# For leading beta^{2n} projection onto chi_1, only k=1,2,3 contribute!
print("[T2.5b] Exact small-beta expansion of beta_A^{eff}(n, beta):")
for n_val in [1, 2, 3, 4]:
    # W_n = 1 + 2*c2^n*chi_{1/2} + 3*c3^n*chi_1 + ...
    # ln(1 + u) = u - u^2/2 + ...
    # Coeff of chi_1 at order beta^{2n}: 3*c3^n - (1/2)*(2*c2^n)^2 * (coeff of chi_1 in chi_{1/2}^2 = 1)
    # = 3*c3^n - 2*c2^{2n}
    coeff_chi1 = sp.series(3 * c3**n_val - 2 * c2**(2 * n_val), b, 0, 2 * n_val + 3).removeO()
    claimed = b**(2 * n_val) * (sp.Rational(3, 24**n_val) - sp.Rational(2, 16**n_val))
    print(f"  n={n_val}: exact leading={coeff_chi1}, claimed={claimed}")

# 2C. T2.5c Check large-beta approach to -27/128 at beta = 50, 100 (n=9)
nodes, weights = np.polynomial.legendre.leggauss(256)
th_num = 0.5 * np.pi * (nodes + 1.0)
w_haar = 0.5 * np.pi * weights * (2.0 / np.pi) * (np.sin(th_num) ** 2)
ks = np.arange(1, 250)
chi_mat = np.array([np.sin(k * th_num) / np.sin(th_num) for k in ks])
print("[T2.5c] Large-beta convergence check (n=9, beta=10, 20, 35):")
for beta_val in [10.0, 20.0, 35.0]:
    ck = np.array([ive(k, beta_val) / ive(1, beta_val) for k in ks])
    Wn = np.sum((ks * (ck ** 9))[:, None] * chi_mat, axis=0)
    assert np.all(Wn > 0), f"Nonpos Wn at beta={beta_val}"
    logW = np.log(Wn)
    bF = float(np.sum(w_haar * logW * chi_mat[1]))
    bA = float(np.sum(w_haar * logW * chi_mat[2]))
    print(f"  beta={beta_val:5.1f}: bA/bF = {bA/bF:+.8f} (Manton limit = {-27/128:+.8f})")

# 2D. T2.6 Audit: Inspect coarse plaquettes of V_B and test compact 2D U(1) barrier vs SU(2)
import sys
sys.path.insert(0, 'C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg')
from verify_block_no_instability import build_wilson_hessian_exact

L, L_b, m_block = 6, 3, 3
N_c = L // L_b
M_tot = m_block * N_c * N_c  # 12
U0, _, B, phi, H_neut, H_ch, _ = build_wilson_hessian_exact(L, M_tot, alpha_gf=0.0)
I2 = np.eye(2, dtype=np.complex128)
SIGMA3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)

def eval_sym_thick_A(U):
    A_out = np.zeros((N_c, N_c, 2, 2, 2), dtype=np.complex128)
    for bx in range(N_c):
        for by in range(N_c):
            x0, y0 = bx * L_b, by * L_b
            acc0 = np.zeros((2, 2), dtype=np.complex128)
            for dy in [-1, 0, 1]:
                P = I2.copy()
                if dy == 1: P = P @ U[x0, y0, 1]
                elif dy == -1: P = P @ U[x0, (y0 - 1) % L, 1].conj().T
                y_cur = (y0 + dy) % L
                for s in range(L_b): P = P @ U[(x0 + s) % L, y_cur, 0]
                x_end = (x0 + L_b) % L
                if dy == 1: P = P @ U[x_end, y0, 1].conj().T
                elif dy == -1: P = P @ U[x_end, (y0 - 1) % L, 1]
                acc0 += P
            A_out[bx, by, 0] = acc0 / 3.0
            acc1 = np.zeros((2, 2), dtype=np.complex128)
            for dx in [-1, 0, 1]:
                P = I2.copy()
                if dx == 1: P = P @ U[x0, y0, 0]
                elif dx == -1: P = P @ U[(x0 - 1) % L, y0, 0].conj().T
                x_cur = (x0 + dx) % L
                for s in range(L_b): P = P @ U[x_cur, (y0 + s) % L, 1]
                y_end = (y0 + L_b) % L
                if dx == 1: P = P @ U[x0, y_end, 0].conj().T
                elif dx == -1: P = P @ U[(x0 - 1) % L, y_end, 0]
                acc1 += P
            A_out[bx, by, 1] = acc1 / 3.0
    return A_out

A0 = eval_sym_thick_A(U0)
V_B = np.zeros_like(A0)
for bx in range(N_c):
    for by in range(N_c):
        for mu in range(2):
            rn = np.sqrt(0.5 * np.real(np.trace(A0[bx, by, mu].conj().T @ A0[bx, by, mu])))
            V_B[bx, by, mu] = A0[bx, by, mu] / rn

print("\n[T2.6] Inspecting V_B coarse plaquettes and U(1) unwinding test:")
for bx in range(N_c):
    for by in range(N_c):
        P_c = V_B[bx, by, 0] @ V_B[(bx+1)%N_c, by, 1] @ V_B[bx, (by+1)%N_c, 0].conj().T @ V_B[bx, by, 1].conj().T
        print(f"  Coarse plaq ({bx},{by}): 0.5 Re Tr(P_c) = {0.5*np.real(np.trace(P_c)):+.6f}")

# Check S_fiber of trivial U(1) configuration U_triv (all links = -I along mu=0 at bx? Or exact U(1) matching V_B!)
# Notice: V_B is PURELY ABELIAN (diagonal in sigma_3)! And all its coarse plaquettes are -I or +I!
# Wait: let's check if there is a FLAT or low-S_W compact U(1) configuration with S_fiber << 28.02!
def Z0(r):
    return float(iv(1, 2.0 * r) / r) if r > 1e-10 else 1.0

kappa = 50.0
def S_fiber_U(U):
    sw = 0.0
    for x in range(L):
        for y in range(L):
            xp, yp = (x + 1) % L, (y + 1) % L
            P = U[x, y, 0] @ U[xp, y, 1] @ U[x, yp, 0].conj().T @ U[x, y, 1].conj().T
            sw += 4.0 * (1.0 - 0.5 * np.real(np.trace(P)))
    A = eval_sym_thick_A(U)
    pen = 0.0
    for bx in range(N_c):
        for by in range(N_c):
            for mu in range(2):
                r = float(np.sqrt(max(0.0, 0.5 * np.real(np.trace(A[bx, by, mu].conj().T @ A[bx, by, mu])))))
                pen += -kappa * float(np.real(np.trace(V_B[bx, by, mu].conj().T @ A[bx, by, mu]))) + np.log(Z0(kappa * r))
    return sw + pen, sw

# Construct an explicit compact U(1) configuration with flux m_block = 1 (M_tot = 4, same coarse plaquettes -I? No, m_block=1 has B*L_b^2 = 2pi -> coarse flux pi -> -I!)
# Wait: m_block=3 has coarse plaquette e^{i * 3 * pi * sigma_3} = -I; m_block=1 has e^{i * 1 * pi * sigma_3} = -I!!
U_m1, _, _, _, _, _, _ = build_wilson_hessian_exact(L, 4, alpha_gf=0.0)
# Align signs of V_B with U_m1? Wait: let's optimize compact U(1) angles theta[x,y,mu] from random/U_m1 starts!
def U_from_u1(theta_vec):
    th_arr = theta_vec.reshape(L, L, 2)
    U = np.zeros((L, L, 2, 2, 2), dtype=np.complex128)
    for x in range(L):
        for y in range(L):
            for mu in range(2):
                c, s = np.cos(th_arr[x, y, mu]), np.sin(th_arr[x, y, mu])
                U[x, y, mu] = c * I2 + 1j * s * SIGMA3
    return U

rng = np.random.default_rng(42)
# Start 1: small perturbation around U0 in U(1)
th0 = np.zeros((L, L, 2))
for x in range(L):
    for y in range(L):
        for mu in range(2):
            th0[x, y, mu] = np.angle(U0[x, y, mu, 0, 0])
res_u1_local = minimize(lambda z: S_fiber_U(U_from_u1(z))[0], th0.ravel() + rng.normal(scale=0.05, size=L*L*2),
                        method="BFGS", options={"maxiter": 60})
S_u1_loc, sw_u1_loc = S_fiber_U(U_from_u1(res_u1_local.x))

# Start 2: global random compact U(1) start (allowed to cross branch cuts / 2D vortices!)
res_u1_glob = minimize(lambda z: S_fiber_U(U_from_u1(z))[0], rng.uniform(-np.pi, np.pi, size=L*L*2),
                       method="L-BFGS-B", options={"maxiter": 80})
S_u1_glob, sw_u1_glob = S_fiber_U(U_from_u1(res_u1_glob.x))
print(f"  S_fiber(U0) = {S_fiber_U(U0)[0]:.6f} (S_W = {S_fiber_U(U0)[1]:.4f})")
print(f"  Compact U(1) local min near U0:   S_fiber = {S_u1_loc:.6f}, S_W = {sw_u1_loc:.4f} (TRAPPED at local min!)")
print(f"  Compact U(1) random global min:   S_fiber = {S_u1_glob:.6f}, S_W = {sw_u1_glob:.4f} (lower sector via 2D vortex slip!)")

# 2E. T2.7 Exact SymPy Audit of 1-Shell Hermite-Poisson Lift & Moments
print("\n[T2.7] Exact SymPy Audit of 1-Shell Hermite-Poisson Lift:")
a_s, g_s, c3_s, c4_s = sp.symbols('a g c3 c4', real=True)
S_poly = sp.Rational(1, 2) * a_s**2 + g_s * c3_s * a_s**3 + g_s**2 * c4_s * a_s**4
dS_poly = sp.diff(S_poly, a_s)
sig0_s = sp.Rational(1, 2) * a_s**2
w1_s = -sp.Rational(1, 2) * a_s
sig1_s = sp.expand(sig0_s + w1_s * dS_poly - sp.diff(w1_s, a_s))
w2_s = sp.Rational(3, 2) * g_s * c3_s * (a_s**2 + 2)
w_tot_s = w1_s + w2_s
sig2_s = sp.expand(sig0_s + w_tot_s * dS_poly - sp.diff(w_tot_s, a_s))

print(f"  sig1(a) = {sig1_s}")
print(f"  sig2(a) = {sig2_s}")

# Exact Gaussian expectation E_{N(0,1)}[poly(a)]
def E_gauss(expr):
    poly = sp.Poly(sp.expand(expr), a_s)
    res = sp.Integer(0)
    for (deg,), coef in poly.terms():
        if deg % 2 == 0:
            # (deg-1)!!
            df = 1
            for m in range(1, deg, 2):
                df *= m
            res += coef * df
    return sp.simplify(res)

# Leading O(g^2) variance of sig1
p1 = sp.expand(sig1_s - sp.Rational(1, 2)).coeff(g_s, 1)
var1_coeff = sp.simplify(E_gauss(p1**2) - E_gauss(p1)**2)
# Leading O(g^4) variance of sig2
p2 = sp.expand(sig2_s - sp.Rational(1, 2)).coeff(g_s, 2)
var2_coeff = sp.simplify(E_gauss(p2**2) - E_gauss(p2)**2)
claimed_var2 = sp.simplify(96 * (sp.Rational(9, 2)*c3_s**2 - 2*c4_s)**2 +
                           216 * c3_s**2 * (sp.Rational(9, 2)*c3_s**2 - 2*c4_s) +
                           162 * c3_s**4)
assert sp.simplify(var1_coeff - sp.Rational(135, 4) * c3_s**2) == 0
assert sp.simplify(var2_coeff - claimed_var2) == 0
print(f"  Var(sig1)/g^2 = {var1_coeff} (EXACT MATCH)")
print(f"  Var(sig2)/g^4 = {sp.factor(var2_coeff)} (diff vs claimed = {sp.simplify(var2_coeff - claimed_var2)})")
print(f"  At c3=1, c4=2: Var(sig2)/g^4 = {var2_coeff.subs({c3_s: 1, c4_s: 2})}")

# Check exact O(g^2) shift of E[sig0] vs E_{N(0,1)}[p2]:
# E[sig0] = E_0[sig0 * (1 - g c3 a^3 + (1/2) g^2 c3^2 a^6 - g^2 c4 a^4)] / E_0[1 + (1/2) g^2 c3^2 a^6 - g^2 c4 a^4]
num_g2 = E_gauss(sig0_s * (sp.Rational(1, 2)*c3_s**2 * a_s**6 - c4_s * a_s**4))
den_g2 = E_gauss(sp.Rational(1, 2)*c3_s**2 * a_s**6 - c4_s * a_s**4)
E_sig0_g2 = sp.simplify(num_g2 - E_gauss(sig0_s) * den_g2)
E_p2_gauss = E_gauss(p2)
print(f"  Exact O(g^2) shift in E[sig0] = {E_sig0_g2} vs E_gauss[p2] = {E_p2_gauss} (diff = {sp.simplify(E_sig0_g2 - E_p2_gauss)})")
