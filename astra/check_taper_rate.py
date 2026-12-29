"""Power bookkeeping for the two tapers and exact skew Fejer coefficients."""
from fractions import Fraction as Q


def check_scales():
    width = 10
    beta = 60
    gronwall = 2*4
    radial = 2 + 2*gronwall
    taper = 1 + gronwall
    ordinary = [2-width, width+radial-Q(beta, 2), taper-width,
                radial-Q(beta, 2)]
    assert max(ordinary) < -Q(1, 2)
    assert 2*beta == 120
    slow_beta, eta = 6000, -48
    assert width - slow_beta < eta
    assert eta > -Q(slow_beta, 120)
    repaired = [2-width, radial+Q(width+eta, 2), taper-width,
                radial+Q(eta, 2)]
    assert max(repaired) < -Q(1, 2)
    assert 2*slow_beta == 12000


def check_fejer():
    # alpha=pi/2, cos(k alpha) repeats.
    for m in range(2, 101):
        c = {0: Q(0)}
        for k in range(1, m):
            cosine = (1, 0, -1, 0)[k % 4]
            c[k] = -2*cosine*(1-Q(k, m))/k
            c[-k] = -c[k]
            assert k*c[k] == -2*cosine*(1-Q(k, m))
        assert sum(c.values()) == 0
        assert sum(k*k*abs(v) for k, v in c.items()) <= 4*m*m
        assert sum(abs(k*v) for k, v in c.items()) <= 4*m
        assert sum(map(abs, c.values())) <= 4*sum(Q(1, k) for k in range(1, m))


if __name__ == "__main__":
    check_scales()
    check_fejer()
    print("PASS ordinary and slow power margins, 99 Fejer orders")
