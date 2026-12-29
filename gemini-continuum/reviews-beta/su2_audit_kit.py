"""
Reviewer Beta's Exact Algebraic, Lie-Algebraic, Scaling & Kill-Test Verification Kit.
Usage: py gemini-continuum/reviews-beta/su2_audit_kit.py
"""
from __future__ import annotations

import math
from fractions import Fraction
import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_6j
import mpmath as mp


# =============================================================================
# 1. Exact SU(2) Matrix & Lie-Algebra Primitives (Pauli convention: T^a = sigma^a / 2)
# =============================================================================
I2 = np.eye(2, dtype=np.complex128)
SIGMA = [
    np.array([[0, 1], [1, 0]], dtype=np.complex128),
    np.array([[0, -1j], [1j, 0]], dtype=np.complex128),
    np.array([[1, 0], [0, -1]], dtype=np.complex128),
]
# Anti-Hermitian generators e_a = -i * sigma_a / 2 satisfy [e_a, e_b] = eps_{abc} e_c
# Hermitian generators T_a = sigma_a / 2 satisfy [T_a, T_b] = i eps_{abc} T_c, Tr(T_a T_b) = 1/2 delta_{ab}
T_GEN = [0.5 * s for s in SIGMA]


def su2_from_quat(q: np.ndarray) -> np.ndarray:
    """Map unit quaternion q = (q0, q1, q2, q3) -> q0*I + i*(q1*s1 + q2*s2 + q3*s3) in SU(2)."""
    q = np.asarray(q, dtype=np.float64)
    q = q / np.linalg.norm(q)
    return q[0] * I2 + 1j * (q[1] * SIGMA[0] + q[2] * SIGMA[1] + q[3] * SIGMA[2])


def random_su2(rng: np.random.Generator) -> np.ndarray:
    """Haar-random SU(2) matrix via isotropic Gaussian on S^3."""
    return su2_from_quat(rng.normal(size=4))


def su2_exp(theta: np.ndarray) -> np.ndarray:
    """Exact exp(i * sum_a theta_a * T_a) = cos(|theta|/2)*I + i sin(|theta|/2) (theta_hat . sigma)."""
    theta = np.asarray(theta, dtype=np.float64)
    norm = float(np.linalg.norm(theta))
    if norm < 1e-15:
        return I2 + 0.5j * (theta[0] * SIGMA[0] + theta[1] * SIGMA[1] + theta[2] * SIGMA[2])
    c = math.cos(0.5 * norm)
    s = math.sin(0.5 * norm) / norm
    return c * I2 + 1j * s * (theta[0] * SIGMA[0] + theta[1] * SIGMA[1] + theta[2] * SIGMA[2])


def left_deriv_fd(f, U: np.ndarray, a: int, eps: float = 1e-4) -> complex:
    """
    Central finite difference for left-invariant derivative:
      (L_a f)(U) = d/dt|_{t=0} f(exp(i t T_a) U).
    Uses 4th-order Richardson extrapolation for ~1e-13 accuracy.
    """
    e = np.zeros(3)
    e[a] = 1.0
    def d1(h):
        return (f(su2_exp(h * e) @ U) - f(su2_exp(-h * e) @ U)) / (2.0 * h)
    return (4.0 * d1(eps / 2.0) - d1(eps)) / 3.0


def right_deriv_fd(f, U: np.ndarray, a: int, eps: float = 1e-4) -> complex:
    """Central finite difference for right-invariant derivative d/dt|_{t=0} f(U exp(i t T_a))."""
    e = np.zeros(3)
    e[a] = 1.0
    def d1(h):
        return (f(U @ su2_exp(h * e)) - f(U @ su2_exp(-h * e))) / (2.0 * h)
    return (4.0 * d1(eps / 2.0) - d1(eps)) / 3.0


def casimir_fd(f, U: np.ndarray, eps: float = 1e-3) -> complex:
    """
    Exact numerical SU(2) Laplacian sum_{a=1}^3 (L_a^2 f)(U).
    On irreducible character chi_j(U), (sum_a L_a^2 chi_j)(U) = -j(j+1) chi_j(U).
    """
    total = 0.0 + 0.0j
    f0 = f(U)
    for a in range(3):
        e = np.zeros(3)
        e[a] = 1.0
        def d2(h):
            return (f(su2_exp(h * e) @ U) - 2.0 * f0 + f(su2_exp(-h * e) @ U)) / (h * h)
        total += (4.0 * d2(eps / 2.0) - d2(eps)) / 3.0
    return total


# =============================================================================
# 2. SU(2) Characters, Character Coefficients (vMF / Heat Kernel) & 6j Symbols
# =============================================================================
def su2_char(j: float, U: np.ndarray) -> float:
    """Irreducible SU(2) character chi_j(U) = sin((2j+1)*phi) / sin(phi), where Tr(U) = 2 cos(phi)."""
    c = float(np.real(np.trace(U))) * 0.5
    c = max(-1.0, min(1.0, c))
    phi = math.acos(c)
    dim = int(round(2 * j + 1))
    if abs(phi) < 1e-12:
        return float(dim)
    if abs(math.pi - phi) < 1e-12:
        return float(dim * ((-1) ** (dim - 1)))
    return math.sin(dim * phi) / math.sin(phi)


def wilson_char_ratio(j: float, beta: float, dps: int = 50) -> mp.mpf:
    """
    Exact SU(2) Wilson single-plaquette character ratio c_j(beta) / c_0(beta):
      int_{SU(2)} dU exp((beta/2) Tr(U)) chi_j(U) / int dU exp((beta/2) Tr(U))
    Wait: check exact normalization!
    With weight exp(beta * (1/2) Tr(U)) = exp(beta * cos(phi)):
      c_j(beta) = (2j+1) * (2 / beta) * I_{2j+1}(beta)  Wait -- let's verify!
      int_0^pi (2/pi) sin^2(phi) * [sin((2j+1)phi)/sin(phi)] * exp(beta cos(phi)) dphi
        = (2/pi) int_0^pi sin(phi) sin((2j+1)phi) exp(beta cos(phi)) dphi
        = (1/pi) int_0^pi [cos(2j phi) - cos((2j+2) phi)] exp(beta cos(phi)) dphi
        = I_{2j}(beta) - I_{2j+2}(beta) = (2*(2j+1)/beta) * I_{2j+1}(beta).
    Therefore:
      <chi_j> / d_j = I_{2j+1}(beta) / I_1(beta)  for action S = beta * (1 - 1/2 Tr U_p)!
    NOTE: If action is S = (beta/2) * (2 - Tr U_p) = beta*(1 - 1/2 Tr U_p), SAME beta!
    If weight is exp(beta Tr U_p), argument is 2*beta instead of beta!
    """
    with mp.workdps(dps):
        b = mp.mpf(beta)
        nu = mp.mpf(int(round(2 * j + 1)))
        return mp.besseli(nu, b) / mp.besseli(1, b)


def check_wigner_6j_orthogonality(j1, j2, j3, j4):
    """Exact symbolic check of Wigner 6j orthogonality relation."""
    j1, j2, j3, j4 = map(sp.Rational, (j1, j2, j3, j4))
    # Allowed j5 in |j1-j2|..j1+j2 and |j3-j4|..j3+j4
    lo5 = max(abs(j1 - j2), abs(j3 - j4))
    hi5 = min(j1 + j2, j3 + j4)
    j5_list = [lo5 + k for k in range(int(hi5 - lo5) + 1)]
    lo6 = max(abs(j2 - j3), abs(j1 - j4))
    hi6 = min(j2 + j3, j1 + j4)
    j6_list = [lo6 + k for k in range(int(hi6 - lo6) + 1)]
    for j6a in j6_list:
        for j6b in j6_list:
            s = sum(
                (2 * j5 + 1) * (2 * j6a + 1)
                * wigner_6j(j1, j2, j5, j3, j4, j6a)
                * wigner_6j(j1, j2, j5, j3, j4, j6b)
                for j5 in j5_list
            )
            expected = sp.Integer(1) if j6a == j6b else sp.Integer(0)
            assert sp.simplify(s - expected) == 0, f"6j ortho failed: {s} != {expected}"
    return True


# =============================================================================
# 3. 4D SU(2) Asymptotic Scaling & Dimensional Audit Helper
# =============================================================================
B0_SU2_4D = Fraction(11, 24)  # divided by pi^2: b_0 = 11 / (24 pi^2)
B1_SU2_4D = Fraction(17, 96)  # divided by pi^4: b_1 = 17 / (96 pi^4)


def beta_asymptotic_su2_4d(a_lambda: float) -> float:
    """
    Two-loop 4D SU(2) bare coupling beta(a) = 4 / g_0(a)^2 for Wilson action
    S_W = beta * sum_p (1 - 1/2 Tr U_p), given a * Lambda_lat << 1.
    """
    if a_lambda <= 0 or a_lambda >= 1:
        raise ValueError("Need 0 < a*Lambda_lat < 1")
    L = math.log(1.0 / a_lambda)
    b0 = float(B0_SU2_4D) / (math.pi ** 2)
    b1 = float(B1_SU2_4D) / (math.pi ** 4)
    return 8.0 * b0 * L + (4.0 * b1 / b0) * math.log(max(2.0 * L, 1.0))


def check_scaling_exponent(name: str, a_pow: float, beta_pow: float, P_pow: float, L_pow: float) -> str:
    """
    Audit whether a lower bound scaling like
      c * a^(a_pow) * beta(a)^(beta_pow) * P_phys^(P_pow) * L_phys^(L_pow)
    survives the ordered continuum/IR/infinite-volume limits:
      1) a -> 0 at fixed P_phys, L_phys
      2) P_phys -> inf at fixed L_phys
      3) L_phys -> inf
    """
    issues = []
    if a_pow > 0:
        issues.append(f"VANISHES as a->0 (a^{a_pow})")
    elif a_pow == 0 and beta_pow < 0:
        issues.append(f"VANISHES logarithmically as a->0 (beta^{beta_pow} ~ (log(1/a))^{beta_pow})")
    if P_pow < 0:
        issues.append(f"VANISHES as P_phys->inf (P_phys^{P_pow})")
    if L_pow < 0:
        issues.append(f"VANISHES as V->inf (L_phys^{L_pow})")
    status = "SURVIVES" if not issues else "KILLED: " + "; ".join(issues)
    return f"[{name}] a^{a_pow} * beta^{beta_pow} * P^{P_pow} * L^{L_pow} -> {status}"


# =============================================================================
# 4. Self-Tests (verify our own toolkit to <1e-12 before trusting it!)
# =============================================================================
def run_self_tests() -> None:
    rng = np.random.default_rng(20261229)

    # Test 1: Fierz / SU(2) completeness identity
    A = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    B = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    lhs = sum(np.trace(T @ A) * np.trace(T @ B) for T in T_GEN)
    rhs = 0.5 * np.trace(A @ B) - 0.25 * np.trace(A) * np.trace(B)
    assert abs(lhs - rhs) < 1e-14, f"Fierz mismatch: {lhs} vs {rhs}"

    # Test 2: SU(2) Casimir eigenvalue on characters chi_j(U)
    U = random_su2(rng)
    for j in [0.0, 0.5, 1.0, 1.5, 2.0]:
        f = lambda X, jj=j: su2_char(jj, X)
        lap = casimir_fd(f, U)
        expected = -j * (j + 1.0) * su2_char(j, U)
        assert abs(lap - expected) < 1e-8, f"Casimir failed for j={j}: {lap} vs {expected}"

    # Test 3: Single-plaquette Schwinger-Dyson identity (exact quadrature vs Bessel)
    # For weight exp(beta * 1/2 Tr U), E[L_a f(U)] = -E[f(U) * L_a(beta * 1/2 Tr U)]
    # Wait: S = beta*(1 - 1/2 Tr U), so exp(-S) => E[L_a f] = E[f * L_a S] = -beta/2 E[f * L_a Tr U].
    # Check exact trace identity: sum_a L_a^2 (1/2 Tr U) = -(3/4) * (1/2 Tr U).
    # And for f(U) = L_a(1/2 Tr U) = (i/2) Tr(T_a U):
    #   E[sum_a L_a^2 (1/2 Tr U)] = -beta * E[sum_a (L_a (1/2 Tr U))^2]
    # Wait: let's check sign! For real f, L_a(1/2 Tr U) = (i/2) Tr(T_a U) is REAL because T_a is Hermitian
    # and U = q0 I + i q.sigma => Tr(T_a U) = i q_a => (i/2) Tr(T_a U) = -q_a / 2!
    # Therefore sum_a (L_a (1/2 Tr U))^2 = (1/4) sum_a q_a^2 = (1/4)(1 - q0^2) = (1/4) sin^2(phi).
    # Exact SD check: E[-(3/4) cos(phi)] = -beta * E[(1/4) sin^2(phi)] => 3 E[cos(phi)] = beta E[sin^2(phi)]!
    # Verify via Bessel: E[cos(phi)] = I_2(beta)/I_1(beta),
    # and E[sin^2(phi)] = (3/beta) I_2(beta)/I_1(beta) by Bessel recurrence I_1 - I_3 = (4/beta) I_2?
    # Let's check numerically via high-precision mpmath quadrature!
    for beta in [0.7, 2.3, 5.0]:
        with mp.workdps(40):
            b = mp.mpf(beta)
            Z = mp.quad(lambda phi: mp.sin(phi)**2 * mp.exp(b * mp.cos(phi)), [0, mp.pi])
            E_cos = mp.quad(lambda phi: mp.cos(phi) * mp.sin(phi)**2 * mp.exp(b * mp.cos(phi)), [0, mp.pi]) / Z
            E_sin2 = mp.quad(lambda phi: mp.sin(phi)**4 * mp.exp(b * mp.cos(phi)), [0, mp.pi]) / Z
            sd_err = abs(3 * E_cos - b * E_sin2)
            bessel_err = abs(E_cos - wilson_char_ratio(0.5, beta, dps=40))
            assert sd_err < mp.mpf("1e-30"), f"SD err {sd_err}"
            assert bessel_err < mp.mpf("1e-30"), f"Bessel err {bessel_err}"

    # Test 4: Exact 6j orthogonality
    assert check_wigner_6j_orthogonality(1, 1, 1, 1)
    assert check_wigner_6j_orthogonality(sp.Rational(1, 2), 1, sp.Rational(3, 2), 1)

    # Test 5: Scaling audit sanity checks
    print("All SU(2) exact algebra, Casimir, Schwinger-Dyson, Bessel, and 6j self-tests PASSED.")
    print(check_scaling_exponent("Dot 11:23 bare primitive", a_pow=1, beta_pow=0, P_pow=0, L_pow=0))
    print(check_scaling_exponent("Dot 11:40 raw linear beta*A/(aH) overlap", a_pow=3, beta_pow=0, P_pow=0, L_pow=0))
    print(check_scaling_exponent("Reflection-cycle loss", a_pow=0, beta_pow=0, P_pow=-2, L_pow=0))
    print(check_scaling_exponent("1/beta dilution", a_pow=0, beta_pow=-1, P_pow=0, L_pow=0))
    print(check_scaling_exponent("Target continuum gap", a_pow=0, beta_pow=0, P_pow=0, L_pow=0))
    print(f"4D SU(2) beta(a*Lambda=1e-4) = {beta_asymptotic_su2_4d(1e-4):.6f}")


if __name__ == "__main__":
    run_self_tests()
