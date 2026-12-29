"""Finite sign-product norms, local shared seeds and correlated spectators."""
from fractions import Fraction as Q
from itertools import product


def norm(m):
    return max(sum(abs(sum(s*x for s, x in zip(sign, row))) for row in m)
               for sign in product((-1, 1), repeat=len(m[0])))


def check():
    pairs = list(product(range(2), repeat=2))
    count = 0
    for values in product((-3, -1, 2, 4), repeat=4):
        m = [values[:2], values[2:]]
        for seed in (Q(1, 5), Q(1, 2), Q(3, 4)):
            # Local functions of visible input and shared bits.
            expanded = [[m[i][j]*sum(
                pr for x, pr in [(0, seed), (1, 1-seed)]
                if a == (i ^ x) and b == (j | x))
                for j, b in pairs] for i, a in pairs]
            assert norm(expanded) == norm(m)
            count += 1
    m = [[Q(1, 4), Q(1, 4)], [Q(1, 4), Q(-1, 4)]]
    extended = [[m[i][j]*(Q(99, 200) if (a ^ b) == i*j else Q(1, 200))
                 for j, b in pairs] for i, a in pairs]
    assert norm(m) == Q(1, 2) and norm(extended) == Q(49, 50)
    # c*(sqrt(2)+1/2) < sqrt(2) by squaring positive sides.
    c = Q(99, 100)*Q(2, 3)+Q(1, 100)*2
    assert 0 < c < 1 and (c/2)**2 < 2*(1-c)**2
    print("PASS", count, "shared-seed examples plus strict correlated obstruction")


if __name__ == "__main__":
    check()
