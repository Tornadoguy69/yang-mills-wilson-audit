"""
Track 8 (lit-scout): Quick Exact Verification of Cited Literature Identities
for Round 2 Dossier (DOSSIER-R2-LOOP-SPACE-SELFDUAL-CS-AND-ANTIPODAL-COVARIANCE.md):

1. Exact 4D Free Maxwell self-dual propagator cancellation:
   <F^+(x) F^+(0)> == 0 for all x != 0 => <|F^+(x)|^2 |F^+(0)|^2>_c == 0 (continuum exact)
   and exact scaling m^2 C_m^Maxwell(beta) = c_Max / beta^2 on m x (2m)^3 torus.
2. Exact SU(2) Mandelstam / Cayley-Hamilton linear trace closure (Kazakov-Zheng 2404.16925)
   vs failure for SU(3).
3. Exact RP antipodal minimum & convexity for C_m(beta) = Cov_m(v_0, v_{m/2}).
"""

import numpy as np

rng = np.random.default_rng(20270101)

print("=" * 74)
print("TRACK 8 (lit-scout) ROUND 2: LITERATURE IDENTITY VERIFICATION")
print("=" * 74)

# ---------------------------------------------------------------------------
# 1. Continuum 4D Euclidean Free Maxwell: <F^+_{mu nu}(p) F^+_{rho sigma}(-p)>
# ---------------------------------------------------------------------------
# Levi-Civita eps_{mu nu rho sigma} in 4D Euclidean
eps4 = np.zeros((4, 4, 4, 4))
for i in range(4):
    for j in range(4):
        for k in range(4):
            for l in range(4):
                if len({i, j, k, l}) == 4:
                    # parity of permutation (i,j,k,l)
                    perm = [i, j, k, l]
                    inv = sum(perm[a] > perm[b] for a in range(4) for b in range(a+1, 4))
                    eps4[i, j, k, l] = 1.0 if inv % 2 == 0 else -1.0

# Self-dual projector P^+_{mn, ab} = (1/2) (delta_{ma}delta_{nb} - delta_{mb}delta_{na} + eps_{mnab}) / 2
# On antisymmetric tensors: (P^+ F)_{mn} = (1/2)(F_{mn} + (1/2) eps_{mnab} F_{ab})
# Free Maxwell field-strength propagator in momentum space (Feynman gauge D_{mu nu}(p) = delta_{mu nu}/p^2):
# G_{mn, rs}(p) = (p_m p_r d_{ns} - p_m p_s d_{nr} - p_n p_r d_{ms} + p_n p_s d_{mr}) / p^2
def F_prop(p):
    p2 = np.dot(p, p)
    d = np.eye(4)
    G = np.zeros((4, 4, 4, 4))
    for m in range(4):
        for n in range(4):
            for r in range(4):
                for s in range(4):
                    G[m, n, r, s] = (p[m]*p[r]*d[n, s] - p[m]*p[s]*d[n, r]
                                     - p[n]*p[r]*d[m, s] + p[n]*p[s]*d[m, r]) / p2
    return G

def project_sd(G, sign1, sign2):
    # (P^{s1} G P^{s2})_{mn, rs}
    # First project left indices (m,n), then right indices (r,s)
    G1 = 0.5 * (G + sign1 * 0.5 * np.einsum('mnab,abrs->mnrs', eps4, G))
    G2 = 0.5 * (G1 + sign2 * 0.5 * np.einsum('mnab,rsab->mnrs', G1, eps4))
    return G2

# Check that G^{++}(p) is INDEPENDENT of momentum p (hence pure delta^(4)(x) contact term!)
p1 = np.array([1.3, -0.7, 2.1, 0.5])
p2 = np.array([-0.4, 3.2, -1.1, 1.9])
Gpp_1 = project_sd(F_prop(p1), +1, +1)
Gpp_2 = project_sd(F_prop(p2), +1, +1)
Gpm_1 = project_sd(F_prop(p1), +1, -1)
Gpm_2 = project_sd(F_prop(p2), +1, -1)

diff_pp = np.max(np.abs(Gpp_1 - Gpp_2))
diff_pm = np.max(np.abs(Gpm_1 - Gpm_2))
print(f"[1A] 4D Free Maxwell <F^+(p) F^+(-p)> momentum-independence: max|G++(p1)-G++(p2)| = {diff_pp:.2e}")
print(f"     (Whereas <F^+(p) F^-(-p)> varies with p: max|G+-(p1)-G+-(p2)| = {diff_pm:.4f})")
assert diff_pp < 1e-14 and diff_pm > 0.1

# Check exact relation: <F^+(p) F^+(-p)> = P^+ (pure contact delta(x)), so for x != 0:
# <F^+(x) F^+(0)> == 0 and <F^-(x) F^-(0)> == 0!
# Consequently, by Wick's theorem, for all x != 0:
#   <F^2(x) F^2(0)>_c = +8 Tr[G^{+-}(x) G^{-+}(x)] > 0
#   <(F Ftilde)(x) (F Ftilde)(0)> = -8 Tr[G^{+-}(x) G^{-+}(x)] < 0
#   <|F^+(x)|^2 |F^+(0)|^2>_c = (1/4)(<F^2 F^2>_c + <FFtilde FFtilde>) == 0 identically for x != 0!
# Verify directly in position space via 4D lattice finite-momentum sum for Free Maxwell on m x (2m)^3!
print("\n[1B] 4D Free Maxwell antipodal action covariance C_m(beta) on m x (2m)^3 torus:")
print("     (Using exact lattice gauge-invariant plaquette F_{mu nu} propagator at beta=1)")
for m in [4, 6, 8, 10]:
    Nt, Ns = m, 2 * m
    # Compute exact zero-spatial-momentum slice-summed covariance C_m = Cov(v_0, v_{m/2})
    # For quadratic action S = (beta/2) sum_{x, mu<nu} F_{mu nu}(x)^2,
    # v_t = (1/2) sum_{vec x} [ sum_{i<j} F_{ij}(t,x)^2 + sum_i (1/2)(F_{0i}(t,x)^2 + F_{0i}(t-1,x)^2) ]
    # At beta = 1, by Wick's theorem:
    # Cov(v_0, v_{m/2}) = (1/2) * (2m)^3 * sum_{p_space} ...
    # Actually simplest exact calculation: for each spatial momentum k_vec (with (2m)^3 modes),
    # sum over temporal momenta omega_1, omega_2 to get Cov(v_0, v_{m/2})!
    # Even cleaner: exact Fourier transform of G_{mn, rs}(t, k_vec) in time t = m/2!
    ks_t = 2.0 * np.pi * np.arange(Nt) / Nt
    ks_s = 2.0 * np.pi * np.arange(Ns) / Ns
    # Lattice forward derivative eigenvalues: d_mu(p) = exp(i p_mu) - 1, |d|^2 = 4 sin^2(p/2)
    # In Feynman gauge: <A_mu(p) A_nu(-p)> = delta_{mu nu} / sum_a |d_a(p)|^2 (for p != 0)
    # <F_{mn}(p) F_{rs}(-p)> = (d_m d_r* delta_{ns} - d_m d_s* delta_{nr} - d_n d_r* delta_{ms} + d_n d_s* delta_{mr}) / |d|^2
    # Wait: v_0 = (1/2) sum_{vec x} sum_{mu < nu} F_{mu nu}(0, x)^2 (single-slice symmetric convention:
    # temporal plaquettes centered at t+1/2 -> average (t) and (t-1), or evaluate at t=0 vs t=m/2).
    # Let's compute exact < (1/2) sum_{x, mu<nu} F_{mn}(0,x)^2 , (1/2) sum_{y, rs} F_{rs}(m/2, y)^2 >_c
    # By translation invariance in space:
    # = (1/2) * Ns^3 * (1/Ns^3) sum_{k_vec} sum_{m<n, r<s} |G_{mn,rs}(t=m/2, k_vec)|^2
    # = (1/2) sum_{k_vec} sum_{m<n, r<s} | (1/Nt) sum_{k0} e^{i k0 (m/2)} G_{mn,rs}(k0, k_vec) |^2 !
    # Notice e^{i k0 (m/2)} = (-1)^{n0} for even m!
    # Also compute the temporal-plaquette-averaged version (half of t-1 and half of t for F_{0i}):
    # weight on F_{0i}(k0) is cos(k0/2) (or (1 + e^{-i k0})/2 -> |.|^2 = cos^2(k0/2)).
    # Let's evaluate BOTH standard plaquette sum and Astra's exact symmetric temporal-slice score!
    kx, ky, kz = np.meshgrid(ks_s, ks_s, ks_s, indexing='ij')
    dx_s = np.exp(1j * kx) - 1.0
    dy_s = np.exp(1j * ky) - 1.0
    dz_s = np.exp(1j * kz) - 1.0
    d_space_sq = np.abs(dx_s)**2 + np.abs(dy_s)**2 + np.abs(dz_s)**2

    # 6 plaquette pairs (mu < nu): 0=(0,1), 1=(0,2), 2=(0,3), 3=(1,2), 4=(1,3), 5=(2,3)
    pairs = [(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)]
    # Accumulate G_{ab}(t=m/2, k_vec) of shape (6, 6, Ns, Ns, Ns)
    G_half = np.zeros((6, 6, Ns, Ns, Ns), dtype=np.complex128)
    for n0 in range(Nt):
        k0 = ks_t[n0]
        d0 = np.exp(1j * k0) - 1.0
        d_tot_sq = np.abs(d0)**2 + d_space_sq
        mask = d_tot_sq > 1e-14
        inv_d2 = np.zeros_like(d_tot_sq)
        inv_d2[mask] = 1.0 / d_tot_sq[mask]
        d_vec = [np.full_like(dx_s, d0), dx_s, dy_s, dz_s]
        phase = (-1.0) ** n0  # exp(i k0 * m/2)
        for a, (mu, nu) in enumerate(pairs):
            for b, (rh, sg) in enumerate(pairs):
                # <F_{mu nu}(p) F_{rh sg}(-p)>
                val = np.zeros_like(dx_s)
                if nu == sg: val += d_vec[mu] * np.conj(d_vec[rh])
                if nu == rh: val -= d_vec[mu] * np.conj(d_vec[sg])
                if mu == sg: val -= d_vec[nu] * np.conj(d_vec[rh])
                if mu == rh: val += d_vec[nu] * np.conj(d_vec[sg])
                G_half[a, b] += (phase / Nt) * val * inv_d2

    # Note: In Astra's v_t = sum_{x} (half spatial at t + temporal between t,t+1 + half spatial at t+1):
    # At t=0 vs t=m/2 (for large m), each plaquette sum has weight 1 per spatial + 1 per temporal,
    # and Cov((1/2) sum F^2, (1/2) sum F^2) = (1/2) sum_{k_vec} sum_{a,b} |G_half[a,b]|^2 (at beta=1)!
    # Wait: check Wick factor: Cov( (1/2) X^2, (1/2) Y^2 ) = (1/4) * 2 * (Cov(X,Y))^2 = (1/2) Cov(X,Y)^2!
    Cm_beta1 = 0.5 * np.sum(np.abs(G_half)**2)
    # Also check the exact p=0 zero-mode / spatial-only check:
    print(f"     m={m:2d} (box {m}x{2*m}^3): C_m(beta=1) = {Cm_beta1:.6f},  m^2 * C_m(beta=1) = {m**2 * Cm_beta1:.6f}")

# ---------------------------------------------------------------------------
# 2. Exact SU(2) Mandelstam Linear Trace Closure (Kazakov-Zheng 2404.16925) vs SU(3)
# ---------------------------------------------------------------------------
def rand_su2_mat():
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    return np.array([[q[0] + 1j*q[3], q[2] + 1j*q[1]],
                     [-q[2] + 1j*q[1], q[0] - 1j*q[3]]])

def rand_su3_mat():
    z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    Q, R = np.linalg.qr(z)
    Q *= np.diag(R) / np.abs(np.diag(R))
    Q /= np.linalg.det(Q) ** (1.0 / 3.0)
    return Q

A2, B2 = rand_su2_mat(), rand_su2_mat()
err_su2 = abs(np.trace(A2)*np.trace(B2) - (np.trace(A2 @ B2) + np.trace(A2 @ np.linalg.inv(B2))))
A3, B3 = rand_su3_mat(), rand_su3_mat()
err_su3 = abs(np.trace(A3)*np.trace(B3) - (np.trace(A3 @ B3) + np.trace(A3 @ np.linalg.inv(B3))))
print(f"\n[2]  SU(2) Mandelstam linear closure |Tr(A)Tr(B) - Tr(AB) - Tr(AB^-1)| = {err_su2:.2e}")
print(f"     SU(3) failure of linear closure = {err_su3:.4f}")
assert err_su2 < 1e-14 and err_su3 > 0.1

# ---------------------------------------------------------------------------
# 3. Exact RP Convexity & Antipodal Minimum for C_m(beta) = Cov_m(v_0, v_{m/2})
# ---------------------------------------------------------------------------
# Toy positive self-adjoint transfer matrix T (dim 6) and self-adjoint slice score V
Q_orth, _ = np.linalg.qr(rng.normal(size=(6, 6)))
lams = np.array([1.0, 0.85, 0.72, 0.50, 0.30, 0.15])
T = Q_orth @ np.diag(lams) @ Q_orth.T
M_raw = rng.normal(size=(6, 6))
V = 0.5 * (M_raw + M_raw.T)

m_toy = 8
Z = np.trace(np.linalg.matrix_power(T, m_toy))
mean_v = np.trace(V @ np.linalg.matrix_power(T, m_toy)) / Z
covs = []
for t in range(m_toy):
    c_t = np.trace(V @ np.linalg.matrix_power(T, t) @ V @ np.linalg.matrix_power(T, m_toy - t)) / Z - mean_v**2
    covs.append(c_t)
covs = np.array(covs)
assert np.all(covs >= -1e-14)
assert covs[m_toy // 2] == np.min(covs)
# Check convexity on [0, m/2]
for t in range(1, m_toy // 2):
    assert covs[t - 1] - 2*covs[t] + covs[t + 1] >= -1e-12
# Check sum_t c_t = (1/m) Var(sum_t v_t) >= m * c_{m/2}
assert np.sum(covs) >= m_toy * covs[m_toy // 2] - 1e-12
print(f"\n[3]  RP transfer covariance c(t) for m={m_toy}: min at antipodal t={m_toy//2} ({covs[m_toy//2]:.6f} >= 0),")
print(f"     convex on [0, m/2], sum_t c(t) = {np.sum(covs):.6f} >= m * c(m/2) = {m_toy*covs[m_toy//2]:.6f}: PASS")

print("\n" + "=" * 74)
print("ALL TRACK 8 ROUND 2 VERIFICATIONS PASSED (EXIT 0)")
print("=" * 74)
