"""
Exact KT1/KT6 Counterexample Audit of Track 2 T2-02 Theorem T2.6:
Checks U(1) gradient, U(1) Hessian of S_fiber(U | V_B) at U0, and exact U(1) vs SU(2)
unwinding trajectory (tracking min plaquette along the descent path!).
Owner: reviewer-alpha
"""
import sys
import numpy as np
from scipy.special import iv
from scipy.optimize import minimize

sys.path.insert(0, 'C:/Users/PC/.gemini/antigravity/scratch/yang-mills-wilson-audit/gemini-continuum/track2-coarse-rg')
from verify_block_no_instability import build_wilson_hessian_exact

L, L_b, m_block = 6, 3, 3
N_c = L // L_b
M_tot = m_block * N_c * N_c  # 12
U0, _, B, phi, H_neut, H_ch, _ = build_wilson_hessian_exact(L, M_tot, alpha_gf=0.0)
I2 = np.eye(2, dtype=np.complex128)
SIGMA3 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
kappa = 50.0

def Z0(r):
    return float(iv(1, 2.0 * r) / r) if r > 1e-10 else 1.0

def eval_sym_thick_A_u1(th):
    # Pure U(1) version: U[x,y,mu] = exp(i * th[x,y,mu] * sigma_3), so A_b is diagonal exp(i*...)
    # Top-left entry a_b in C; |A_b| = |a_b|, Re Tr(V_b^dag A_b) = 2 Re(conj(v_b) * a_b)
    A = np.zeros((N_c, N_c, 2), dtype=np.complex128)
    e = np.exp(1j * th)
    for bx in range(N_c):
        for by in range(N_c):
            x0, y0 = bx * L_b, by * L_b
            acc0 = 0.0 + 0.0j
            for dy in (-1, 0, 1):
                p = 1.0 + 0.0j
                if dy == 1: p *= e[x0, y0, 1]
                elif dy == -1: p *= np.conj(e[x0, (y0 - 1) % L, 1])
                y_cur = (y0 + dy) % L
                for s in range(L_b): p *= e[(x0 + s) % L, y_cur, 0]
                x_end = (x0 + L_b) % L
                if dy == 1: p *= np.conj(e[x_end, y0, 1])
                elif dy == -1: p *= e[x_end, (y0 - 1) % L, 1]
                acc0 += p
            A[bx, by, 0] = acc0 / 3.0
            acc1 = 0.0 + 0.0j
            for dx in (-1, 0, 1):
                p = 1.0 + 0.0j
                if dx == 1: p *= e[x0, y0, 0]
                elif dx == -1: p *= np.conj(e[(x0 - 1) % L, y0, 0])
                x_cur = (x0 + dx) % L
                for s in range(L_b): p *= e[x_cur, (y0 + s) % L, 1]
                y_end = (y0 + L_b) % L
                if dx == 1: p *= np.conj(e[x0, y_end, 0])
                elif dx == -1: p *= e[(x0 - 1) % L, y_end, 0]
                acc1 += p
            A[bx, by, 1] = acc1 / 3.0
    return A

th0 = np.zeros((L, L, 2))
for x in range(L):
    for y in range(L):
        for mu in range(2):
            th0[x, y, mu] = np.angle(U0[x, y, mu, 0, 0])

A0 = eval_sym_thick_A_u1(th0)
V_B = A0 / np.abs(A0)

def S_fiber_u1(th_vec):
    th = th_vec.reshape(L, L, 2)
    # Plaquette angles
    tp = th[:, :, 0] + np.roll(th[:, :, 1], -1, axis=0) - np.roll(th[:, :, 0], -1, axis=1) - th[:, :, 1]
    cos_p = np.cos(tp)
    sw = float(4.0 * np.sum(1.0 - cos_p))
    A = eval_sym_thick_A_u1(th)
    pen = 0.0
    for bx in range(N_c):
        for by in range(N_c):
            for mu in range(2):
                r = abs(A[bx, by, mu])
                pen += -kappa * 2.0 * np.real(np.conj(V_B[bx, by, mu]) * A[bx, by, mu]) + np.log(Z0(kappa * r))
    return sw + pen, sw, float(np.min(cos_p)), float(np.mean(cos_p))

S0, sw0, minp0, meanp0 = S_fiber_u1(th0.ravel())
print(f"U0 in pure U(1): S_fiber={S0:.6f}, S_W={sw0:.4f}, min_plaq={minp0:.4f}, mean_plaq={meanp0:.4f}")

# 1. Compute exact U(1) gradient and Hessian of S_fiber at U0!
n = L * L * 2
h = 1e-5
grad = np.zeros(n)
for i in range(n):
    ep = th0.ravel().copy(); ep[i] += h
    em = th0.ravel().copy(); em[i] -= h
    grad[i] = (S_fiber_u1(ep)[0] - S_fiber_u1(em)[0]) / (2 * h)

H_fib = np.zeros((n, n))
for i in range(n):
    for j in range(i, n):
        epp = th0.ravel().copy(); epp[i] += h; epp[j] += h
        epm = th0.ravel().copy(); epm[i] += h; epm[j] -= h
        emp = th0.ravel().copy(); emp[i] -= h; emp[j] += h
        emm = th0.ravel().copy(); emm[i] -= h; emm[j] -= h
        val = (S_fiber_u1(epp)[0] - S_fiber_u1(epm)[0] - S_fiber_u1(emp)[0] + S_fiber_u1(emm)[0]) / (4 * h * h)
        H_fib[i, j] = H_fib[j, i] = val

evals = np.linalg.eigvalsh(H_fib)
n_neg = int(np.sum(evals < -1e-6))
print(f"U(1) S_fiber at U0: ||grad|| = {np.linalg.norm(grad):.6e}, n_neg_eigs(Hess S_fiber) = {n_neg}, min_ev = {evals[0]:+.6f}")
print(f"  Lowest 10 U(1) eigenvalues of Hess(S_fiber): {np.round(evals[:10], 4)}")

# 2. Trace steepest-descent / BFGS trajectory from U0 + tiny 1e-3 U(1) noise, recording min_plaq at EVERY step!
rng = np.random.default_rng(7)
hist = []
def cb(xk):
    sf, sw, minp, meanp = S_fiber_u1(xk)
    hist.append((sf, sw, minp, meanp))

x0_pert = th0.ravel() + rng.normal(scale=1e-3, size=n)
cb(x0_pert)
res = minimize(lambda z: S_fiber_u1(z)[0], x0_pert, method="BFGS", callback=cb, options={"maxiter": 100})
sf_f, sw_f, minp_f, meanp_f = S_fiber_u1(res.x)
min_plaq_along_path = min(h_row[2] for h_row in hist)
print(f"\nPure U(1) BFGS descent from U0 + 1e-3 noise ({len(hist)} steps):")
print(f"  Start: S_fiber={hist[0][0]:+.6f}, S_W={hist[0][1]:.4f}, min_plaq={hist[0][2]:+.4f}")
print(f"  End:   S_fiber={sf_f:+.6f}, S_W={sw_f:.4f}, min_plaq={minp_f:+.4f}, mean_plaq={meanp_f:+.4f}")
print(f"  Global min_plaq encountered along U(1) descent path: {min_plaq_along_path:+.4f}")
# Print a few intermediate snapshots
for idx in np.linspace(0, len(hist)-1, min(8, len(hist)), dtype=int):
    sf, sw, mp, avp = hist[idx]
    print(f"    step {idx:3d}: S_fiber={sf:+10.4f}, S_W={sw:7.4f}, min_plaq={mp:+.4f}, mean_plaq={avp:+.4f}")

# 3. Check exact m_block=1 Abelian configuration (M_tot=4, same coarse plaquettes -I!)
# Construct m_block=1 Landau gauge U(1) and test S_fiber!
U_m1, _, _, _, _, _, _ = build_wilson_hessian_exact(L, 4, alpha_gf=0.0)
th_m1 = np.zeros((L, L, 2))
for x in range(L):
    for y in range(L):
        for mu in range(2):
            th_m1[x, y, mu] = np.angle(U_m1[x, y, mu, 0, 0])
# Adjust by pure gauge / sign flip along x0=0..2 if needed to align V_B signs:
# Actually optimize starting from th_m1 directly (and check if pure gauge aligns A(U_m1) to V_B)!
res_m1 = minimize(lambda z: S_fiber_u1(z)[0], th_m1.ravel(), method="BFGS", options={"maxiter": 80})
sf_m1, sw_m1, minp_m1, meanp_m1 = S_fiber_u1(res_m1.x)
print(f"\nPure U(1) m_block=1 sector minimum (ZERO charged gluons!):")
print(f"  S_fiber={sf_m1:+.6f}, S_W={sw_m1:.4f}, min_plaq={minp_m1:+.4f}, mean_plaq={meanp_m1:+.4f}")
# Compute winding number sum(arg(exp(i*tp))) / (2*pi) for U0, res.x, res_m1.x!
for name, vec in [("U0 (m_block=3)", th0.ravel()), ("U(1) BFGS from U0", res.x), ("U(1) m_block=1 min", res_m1.x)]:
    th = vec.reshape(L, L, 2)
    tp = th[:, :, 0] + np.roll(th[:, :, 1], -1, axis=0) - np.roll(th[:, :, 0], -1, axis=1) - th[:, :, 1]
    tp_wrap = np.angle(np.exp(1j * tp))
    Q_top = np.sum(tp_wrap) / (2 * np.pi)
    print(f"  [{name}] Exact lattice U(1) winding Q = sum(arg U_p)/(2pi) = {Q_top:+.6f}")
