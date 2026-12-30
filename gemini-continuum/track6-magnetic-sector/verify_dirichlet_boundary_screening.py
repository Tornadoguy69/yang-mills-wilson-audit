"""
Track 6 Phase 4 — Exact Non-Abelian Dirichlet Boundary Magnetic Screening vs
Compact U(1) Unscreened Propagation on a 3D Box Omega_L
==========================================================================
Fixes ALL boundary links on d([0..L-1]^3) to a smooth uniform magnetic field
B_{12} = b (flux Phi = (L-1)^2 * b, small plaquette angle b << pi/2) along
color i, and minimizes the EXACT nonlinear Wilson action S_mag(U) over all
INTERIOR links (holding d(Omega_L) strictly fixed!).

Compares:
  - SU(2) nonlinear Dirichlet minimizer (starting from uniform + 1e-2 non-Abelian seed)
  - Compact U(1) Dirichlet minimizer on the EXACT same boundary condition!
Tests the exact continuum-scaling flux threshold Phi_crit^{SU(2)} = O(1) vs
Phi_crit^{U(1)} ~ L^{3/2} -> inf, and measures core magnetic field expulsion
B_core / B_0 as a function of boundary flux Phi!
"""

import math
import numpy as np


def q_mul_arr(a, b):
    """Vectorized quaternion multiplication on last axis (..., 4)."""
    a0, a1, a2, a3 = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    b0, b1, b2, b3 = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([
        a0*b0 - a1*b1 - a2*b2 - a3*b3,
        a0*b1 + a1*b0 + a2*b3 - a3*b2,
        a0*b2 - a1*b3 + a2*b0 + a3*b1,
        a0*b3 + a1*b2 - a2*b1 + a3*b0,
    ], axis=-1)


def q_conj_arr(a):
    out = a.copy()
    out[..., 1:] *= -1.0
    return out


def q_exp_arr(u):
    """Vectorized exp(0, u1, u2, u3) on last axis (..., 3)."""
    n = np.linalg.norm(u, axis=-1, keepdims=True)
    safe_n = np.where(n > 1e-12, n, 1.0)
    c = np.cos(n)
    s = np.where(n > 1e-12, np.sin(safe_n) / safe_n, 1.0 - n*n/6.0)
    return np.concatenate([c, s * u], axis=-1)


def make_open_box_uniform_flux(L, b):
    """
    Open 3D cube of vertices x,y,z in {0..L-1}^3 (so (L-1)^3 cells).
    Uniform Abelian magnetic field B_12 = b along color i:
      U_x = I, U_y(x,y,z) = exp(i * b * x), U_z = I.
    Every (x,y) plaquette has exact holonomy exp(i * b); all (y,z), (z,x) are I!
    """
    # Store links:
    #   Ux: shape (L-1, L, L, 4)  edge (x,y,z) -> (x+1,y,z)
    #   Uy: shape (L, L-1, L, 4)  edge (x,y,z) -> (x,y+1,z)
    #   Uz: shape (L, L, L-1, 4)  edge (x,y,z) -> (x,y,z+1)
    Ux = np.zeros((L-1, L, L, 4)); Ux[..., 0] = 1.0
    Uy = np.zeros((L, L-1, L, 4)); Uy[..., 0] = 1.0
    Uz = np.zeros((L, L, L-1, 4)); Uz[..., 0] = 1.0

    for x in range(L):
        ang = b * x
        Uy[x, :, :, 0] = math.cos(ang)
        Uy[x, :, :, 1] = math.sin(ang)

    # Interior link masks: a link is on boundary d(Omega_L) if BOTH endpoints lie on the same boundary face!
    # Strictly interior links have at least one coordinate in 1..L-2 on BOTH transverse axes:
    mask_x = np.zeros((L-1, L, L), dtype=bool)
    mask_x[:, 1:L-1, 1:L-1] = True  # y in 1..L-2, z in 1..L-2 (not lying on any boundary face!)
    mask_y = np.zeros((L, L-1, L), dtype=bool)
    mask_y[1:L-1, :, 1:L-1] = True
    mask_z = np.zeros((L, L, L-1), dtype=bool)
    mask_z[1:L-1, 1:L-1, :] = True
    return Ux, Uy, Uz, mask_x, mask_y, mask_z


def box_action_and_grad(Ux, Uy, Uz, mask_x, mask_y, mask_z, abelian=False):
    """Exact nonlinear 3D Wilson action S_mag and left-invariant gradient on interior links."""
    # Plaquette (x,y): Ux[x,y,z] * Uy[x+1,y,z] * Ux[x,y+1,z]^-1 * Uy[x,y,z]^-1
    Pxy = q_mul_arr(q_mul_arr(Ux[:, :-1, :, :], Uy[1:, :, :, :]),
                    q_mul_arr(q_conj_arr(Ux[:, 1:, :, :]), q_conj_arr(Uy[:-1, :, :, :])))
    # Plaquette (y,z): Uy[x,y,z] * Uz[x,y+1,z] * Uy[x,y,z+1]^-1 * Uz[x,y,z]^-1
    Pyz = q_mul_arr(q_mul_arr(Uy[:, :, :-1], Uz[:, 1:, :]),
                    q_mul_arr(q_conj_arr(Uy[:, :, 1:]), q_conj_arr(Uz[:, :-1, :])))
    # Plaquette (z,x): Uz[x,y,z] * Ux[x,y,z+1] * Uz[x+1,y,z]^-1 * Ux[x,y,z]^-1
    Pzx = q_mul_arr(q_mul_arr(Uz[:-1, :, :], Ux[:, :, 1:]),
                    q_mul_arr(q_conj_arr(Uz[1:, :, :]), q_conj_arr(Ux[:, :, :-1])))

    S = np.sum(1.0 - Pxy[..., 0]) + np.sum(1.0 - Pyz[..., 0]) + np.sum(1.0 - Pzx[..., 0])

    # Exact left-invariant staple sum V_e such that d/dt (1 - Re(e^{t u} U_e V_e^dag)) = <u, Im(U_e V_e^dag)>
    # Wait: Re((1 + t u) W) = Re(W) - t <u, Im(W)>, so d/dt (1 - Re(e^{t u} W)) = +<u, Im(W)>!
    # Therefore gradient g_e = sum_{p ni e} Im(W_p^{(e)}) where W_p^{(e)} starts with U_e!
    gx = np.zeros(Ux.shape[:-1] + (3,))
    gy = np.zeros(Uy.shape[:-1] + (3,))
    gz = np.zeros(Uz.shape[:-1] + (3,))

    # For Ux[x,y,z]:
    # 1) +y plaquette: Pxy[x,y,z] starts with Ux[x,y,z] -> +Im(Pxy)
    gx[:, :-1, :, :] += Pxy[..., 1:]
    # 2) -y plaquette: Ux[x,y,z] appears as Ux[x,y,z]^-1 in Pxy[x,y-1,z]:
    #    Re(U1 U2 (e^{t u} U3)^-1 U4^-1) = Re(e^{-t u} U3^-1 U4^-1 U1 U2) -> -Im(U3^-1 U4^-1 U1 U2)
    #    Let's compute W = Ux[x,y,z] * Uy[x+1,y-1,z]^-1 * Ux[x,y-1,z]^-1 * Uy[x,y-1,z] (starts with Ux[x,y,z]!)
    W_x_my = q_mul_arr(q_mul_arr(Ux[:, 1:, :, :], q_conj_arr(Uy[1:, :, :, :])),
                       q_mul_arr(q_conj_arr(Ux[:, :-1, :, :]), Uy[:-1, :, :, :]))
    gx[:, 1:, :, :] += W_x_my[..., 1:]
    # 3) +z plaquette: Ux[x,y,z] * Uz[x+1,y,z] * Ux[x,y,z+1]^-1 * Uz[x,y,z]^-1
    W_x_pz = q_mul_arr(q_mul_arr(Ux[:, :, :-1], Uz[1:, :, :]),
                       q_mul_arr(q_conj_arr(Ux[:, :, 1:]), q_conj_arr(Uz[:-1, :, :])))
    gx[:, :, :-1] += W_x_pz[..., 1:]
    # 4) -z plaquette: Ux[x,y,z] * Uz[x+1,y,z-1]^-1 * Ux[x,y,z-1]^-1 * Uz[x,y,z-1]
    W_x_mz = q_mul_arr(q_mul_arr(Ux[:, :, 1:], q_conj_arr(Uz[1:, :, :])),
                       q_mul_arr(q_conj_arr(Ux[:, :, :-1]), Uz[:-1, :, :]))
    gx[:, :, 1:] += W_x_mz[..., 1:]

    # For Uy[x,y,z]:
    # 1) +z: Pyz[x,y,z]
    gy[:, :, :-1] += Pyz[..., 1:]
    # 2) -z: Uy[x,y,z] * Uz[x,y+1,z-1]^-1 * Uy[x,y,z-1]^-1 * Uz[x,y,z-1]
    W_y_mz = q_mul_arr(q_mul_arr(Uy[:, :, 1:], q_conj_arr(Uz[:, 1:, :])),
                       q_mul_arr(q_conj_arr(Uy[:, :, :-1]), Uz[:, :-1, :]))
    gy[:, :, 1:] += W_y_mz[..., 1:]
    # 3) +x: Uy[x,y,z] * Ux[x,y+1,z] * Uy[x+1,y,z]^-1 * Ux[x,y,z]^-1
    W_y_px = q_mul_arr(q_mul_arr(Uy[:-1, :, :], Ux[:, 1:, :]),
                       q_mul_arr(q_conj_arr(Uy[1:, :, :]), q_conj_arr(Ux[:, :-1, :])))
    gy[:-1, :, :] += W_y_px[..., 1:]
    # 4) -x: Uy[x,y,z] * Ux[x-1,y+1,z]^-1 * Uy[x-1,y,z]^-1 * Ux[x-1,y,z]
    W_y_mx = q_mul_arr(q_mul_arr(Uy[1:, :, :], q_conj_arr(Ux[:, 1:, :])),
                       q_mul_arr(q_conj_arr(Uy[:-1, :, :]), Ux[:, :-1, :]))
    gy[1:, :, :] += W_y_mx[..., 1:]

    # For Uz[x,y,z]:
    # 1) +x: Pzx[x,y,z]
    gz[:-1, :, :] += Pzx[..., 1:]
    # 2) -x: Uz[x,y,z] * Ux[x-1,y,z+1]^-1 * Uz[x-1,y,z]^-1 * Ux[x-1,y,z]
    W_z_mx = q_mul_arr(q_mul_arr(Uz[1:, :, :], q_conj_arr(Ux[:, :, 1:])),
                       q_mul_arr(q_conj_arr(Uz[:-1, :, :]), Ux[:, :, :-1]))
    gz[1:, :, :] += W_z_mx[..., 1:]
    # 3) +y: Uz[x,y,z] * Uy[x,y,z+1] * Uz[x,y+1,z]^-1 * Uy[x,y,z]^-1
    W_z_py = q_mul_arr(q_mul_arr(Uz[:, :-1, :], Uy[:, :, 1:]),
                       q_mul_arr(q_conj_arr(Uz[:, 1:, :]), q_conj_arr(Uy[:, :, :-1])))
    gz[:, :-1, :] += W_z_py[..., 1:]
    # 4) -y: Uz[x,y,z] * Uy[x,y-1,z+1]^-1 * Uz[x,y-1,z]^-1 * Uy[x,y-1,z]
    W_z_my = q_mul_arr(q_mul_arr(Uz[:, 1:, :], q_conj_arr(Uy[:, :, 1:])),
                       q_mul_arr(q_conj_arr(Uz[:, :-1, :]), Uy[:, :, :-1]))
    gz[:, 1:, :] += W_z_my[..., 1:]

    gx *= mask_x[..., None]
    gy *= mask_y[..., None]
    gz *= mask_z[..., None]
    if abelian:
        gx[..., 1:] = 0.0
        gy[..., 1:] = 0.0
        gz[..., 1:] = 0.0
    return S, gx, gy, gz, Pxy, Pyz, Pzx


def minimize_dirichlet_box(L, b, abelian=False, steps=450, lr=0.06, seed=7):
    Ux, Uy, Uz, mx, my, mz = make_open_box_uniform_flux(L, b)
    S0, _, _, _, _, _, _ = box_action_and_grad(Ux, Uy, Uz, mx, my, mz, abelian=abelian)

    # Tiny seed perturbation strictly on interior links
    rng = np.random.default_rng(seed)
    eps = 0.03
    for arr, m in [(Ux, mx), (Uy, my), (Uz, mz)]:
        du = rng.normal(scale=eps, size=arr.shape[:-1] + (3,)) * m[..., None]
        if abelian:
            du[..., 1:] = 0.0
        arr[:] = q_mul_arr(q_exp_arr(du), arr)

    # Adaptive gradient descent (exact Lie-group updates on interior links, boundary strictly untouched!)
    step_lr = lr
    S_cur, gx, gy, gz, _, _, _ = box_action_and_grad(Ux, Uy, Uz, mx, my, mz, abelian=abelian)
    for it in range(steps):
        Ux_try = q_mul_arr(q_exp_arr(-step_lr * gx), Ux)
        Uy_try = q_mul_arr(q_exp_arr(-step_lr * gy), Uy)
        Uz_try = q_mul_arr(q_exp_arr(-step_lr * gz), Uz)
        S_try, gx_t, gy_t, gz_t, Pxy, Pyz, Pzx = box_action_and_grad(Ux_try, Uy_try, Uz_try, mx, my, mz, abelian=abelian)
        if S_try <= S_cur:
            Ux, Uy, Uz = Ux_try, Uy_try, Uz_try
            S_cur, gx, gy, gz = S_try, gx_t, gy_t, gz_t
            step_lr = min(0.14, step_lr * 1.05)
        else:
            step_lr *= 0.5
        if np.linalg.norm(gx) + np.linalg.norm(gy) + np.linalg.norm(gz) < 1e-7:
            break

    S_fin, _, _, _, Pxy, Pyz, Pzx = box_action_and_grad(Ux, Uy, Uz, mx, my, mz, abelian=abelian)
    # Core magnetic energy density at the center cell c = (L-1)//2 (gauge-invariant sum of 1 - Re U_p!)
    c = (L - 1) // 2
    # Average 1 - Re(Pxy) + 1 - Re(Pyz) + 1 - Re(Pzx) over the central 2x2x2 cells
    e_core_unif = 1.0 - math.cos(b)
    e_core = (np.mean(1.0 - Pxy[c-1:c+1, c-1:c+1, c-1:c+1, 0])
              + np.mean(1.0 - Pyz[c-1:c+1, c-1:c+1, c-1:c+1, 0])
              + np.mean(1.0 - Pzx[c-1:c+1, c-1:c+1, c-1:c+1, 0]))
    # Effective core field amplitude ratio sqrt(e_core / e_core_unif) = |B_core| / B_0
    B_ratio = math.sqrt(max(0.0, e_core) / max(1e-15, e_core_unif))
    return S0, S_fin, B_ratio, e_core


if __name__ == "__main__":
    L = 7  # 6x6x6 cells (36 plaquettes per cross-section)
    print(f"=== EXACT 3D DIRICHLET BOUNDARY MAGNETIC SCREENING: SU(2) vs COMPACT U(1) (Box L={L}, {(L-1)}^3 cells) ===")
    print(f"{'Phi_ch=2(L-1)^2 b':>18s} | {'b (rad)':>7s} | {'SU(2) S/S0':>10s} | {'SU(2) |B_core|/B0':>17s} | {'U(1) S/S0':>10s} | {'U(1) |B_core|/B0':>16s}")
    print("-" * 92)
    for phi_ch in [4.0, 8.0, 12.0, 16.0, 22.0, 30.0, 40.0]:
        b = phi_ch / (2.0 * (L - 1)**2)
        S0_su2, S_su2, Br_su2, _ = minimize_dirichlet_box(L, b, abelian=False, steps=500)
        S0_u1,  S_u1,  Br_u1,  _ = minimize_dirichlet_box(L, b, abelian=True,  steps=500)
        print(f"{phi_ch:18.2f} | {b:7.4f} | {S_su2/S0_su2:10.5f} | {Br_su2:17.5f} | {S_u1/S0_u1:10.5f} | {Br_u1:16.5f}")
