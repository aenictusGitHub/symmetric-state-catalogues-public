"""Exact checks for support restrictions on 22-qubit AC subspaces."""

from fractions import Fraction
from itertools import combinations, product
from math import lcm


LEVELS = range(-11, 12)


def kernel(degree, x, y):
    """Polynomial reproducing kernel for the uniform Dicke levels."""
    result = 1 + Fraction(x * y, 44)
    if degree == 2:
        result += Fraction((x*x - 44) * (y*y - 44), 1540)
    return result


def supports_at_minimum_size(t, k):
    """List multiplicities satisfying the necessary trace identity."""
    degree = t // 2
    size = (degree + 1) * k
    weights = [1 / kernel(degree, x, x) for x in range(12)]
    counts = []
    for i, weight in enumerate(weights):
        other_lcd = lcm(*(w.denominator for j, w in enumerate(weights) if j != i))
        capacity = 1 if i == 0 else 2
        counts.append([c for c in range(capacity+1)
                       if (c * weight * other_lcd).denominator == 1])
    return [
        tuple(c)
        for c in product(*counts)
        if sum(c) == size and sum(m*w for m,w in zip(c,weights)) == k
    ]


def verify():
    moments = [sum(Fraction(x**p, 23) for x in LEVELS) for p in range(5)]
    assert moments == [1, 0, 44, 0, 3476]
    assert moments[4] - moments[2]**2 == 1540
    for t, k in ((2, 5), (3, 3), (4, 2)):
        possible = supports_at_minimum_size(t, k)
        if t < 4:
            assert not possible
        else:
            assert possible == [(0, 0, 0, 2, 0, 0, 0, 0, 2, 0, 0, 2)]
            nodes = (-11, -8, -3, 3, 8, 11)
            groups = ((-11, -3, 8), (-8, 3, 11))
            assert all(
                (kernel(2, x, y) == 0) == any(x in g and y in g for g in groups)
                for x, y in combinations(nodes, 2)
            )
            pairs = [(x, x+3) for x in nodes if x+3 in nodes]
            assert pairs == [(-11, -8), (8, 11)]
        print(f't={t}, k={k}: minimum-size support excluded')

    polynomials = [
        ((-9, 1, 0), range(-11, -3)),
        ((9, 1, 0), range(4, 12)),
        ((36, 7, -1), range(-11, -6)),
        ((-53, -10, 1), range(-6, 6)),
        ((-454, 55, 19), range(6, 12)),
    ]
    for (a, b, c), window in polynomials:
        values = {x:a*x + b*(x*x-44) + c*x**3 for x in LEVELS}
        assert sum(values.values()) == 0
        assert all(values.values())
        assert [x for x in values if values[x]>0] == list(window)
    residue_certificates = [
        # Modulus, excitation residue, centered polynomial coefficients.
        (2, 1, (160, -76, -4, 1)),
        (3, 0, (392, -66, -7, 1)),
        (3, 1, (85, -75, -5, 1)),
        (3, 2, (0, -90, 0, 1)),
    ]
    for modulus, residue, (a, b, c, d) in residue_certificates:
        values = {x:a*x + b*(x*x-44) + c*x**3 + d*(x**4-3476) for x in LEVELS}
        assert sum(values.values()) == 0
        assert sum(value >= 0 for x,value in values.items() if (x+11) % modulus == residue) <= 1

    print('Diagonal inertia windows verified in integer arithmetic')

if __name__ == '__main__':
    verify()
