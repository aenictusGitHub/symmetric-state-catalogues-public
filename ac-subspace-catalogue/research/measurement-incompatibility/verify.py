"""Reproduce the exact spin and signed Gram matrix calculations with SymPy."""

from itertools import combinations, permutations, product
from math import comb

from sympy import I, Matrix, Rational, eye, expand, simplify, sqrt, symbols, trace, zeros


def dicke_amplitudes(n, terms):
    return [terms.get(r, 0) for r in range(n + 1)]


def schmidt_matrix(amplitudes, order):
    n = len(amplitudes) - 1
    return Matrix(order + 1, n - order + 1, lambda i, j: (
        amplitudes[i + j] * sqrt(Rational(comb(order, i) * comb(n - order, j), comb(n, i + j)))
    ))


def reduction(amplitudes, order):
    matrix = schmidt_matrix(amplitudes, order)
    return simplify(matrix * matrix.H)


def sector_from_purities(amplitudes, weight):
    n = len(amplitudes) - 1
    return simplify(comb(n, weight) * sum(
        (-1)**(weight - r) * comb(weight, r) * 2**r * trace(reduction(amplitudes, r)**2)
        for r in range(weight + 1)
    ))


def verify_constellations():
    hexagon = dicke_amplitudes(8, {1: 1 / sqrt(2), 7: 1 / sqrt(2)})
    cube_edges = dicke_amplitudes(12, {
        0: sqrt(10) / 8, 4: -sqrt(22) / 8, 8: -sqrt(22) / 8, 12: sqrt(10) / 8,
    })
    doubled = dicke_amplitudes(12, {2: sqrt(7) / 4, 6: -sqrt(2) / 4, 10: sqrt(7) / 4})
    assert reduction(hexagon, 1) == eye(2) / 2
    assert reduction(hexagon, 2).diagonal() == Matrix([[Rational(3, 8), Rational(1, 4), Rational(3, 8)]])
    assert trace(reduction(hexagon, 2)**2) == Rational(11, 32)
    assert reduction(cube_edges, 3) == reduction(doubled, 3) == eye(4) / 4
    assert trace(reduction(cube_edges, 4)**2) == Rational(11, 54)
    assert sector_from_purities(hexagon, 2) == Rational(21, 2)
    assert sector_from_purities(cube_edges, 2) == 22
    assert sector_from_purities(cube_edges, 4) == Rational(385, 3)

    a2, b2 = (schmidt_matrix(v, 2) for v in (cube_edges, doubled))
    assert simplify(a2 * b2.H) == zeros(3)
    a3, b3 = (schmidt_matrix(v, 3) for v in (cube_edges, doubled))
    cross = simplify(a3 * b3.H)
    assert cross == -cross.H and cross[0, 2] == sqrt(385) / 220

    assert reduction(cube_edges, 4)[0, 0] - Rational(1, 5) == Rational(1, 180)
    assert reduction(doubled, 4)[0, 0] - Rational(1, 5) == -Rational(7, 660)
    a4, b4 = (schmidt_matrix(v, 4) for v in (cube_edges, doubled))
    assert simplify(a4 * b4.H + b4 * a4.H) == zeros(5)

    z = symbols("z")
    for sign in (-1, 1):
        ray = [sqrt(Rational(21, 32)) * a + sign * sqrt(Rational(11, 32)) * b
               for a, b in zip(cube_edges, doubled)]
        assert reduction(ray, 5) == eye(6) / 6
        assert reduction(ray, 6)[0, 0] == Rational(193, 1344)
        polynomial = expand(sum(simplify(c * sqrt(comb(12, r))) * z**r
                                for r, c in enumerate(ray)))
        polynomial = expand(polynomial / polynomial.coeff(z, 12))
        phi = (1 + sqrt(5)) / 2
        # The three cyclic coordinate families of a regular icosahedron
        # each give one quartic factor. Rotation by pi/2 sends z to iz.
        cartesian_polynomial = (
            (z**4 + (2 + 4 * phi**2) * z**2 + 1)
            * (z**4 + 2 * (phi**2 - 1) / (1 + phi**2) * z**2 + 1)
            * (z**4 - (2 + 4 / phi**2) * z**2 + 1)
        )
        assert simplify(expand(cartesian_polynomial.subs(z, z if sign == 1 else I * z) - polynomial)) == 0
    print("Exact Dicke reductions, Pauli sectors, 2-AC plane and icosahedral rays verified.")


def signs(n):
    return product((-1, 1), repeat=n)


def verify_signed_gram_matrices():
    """Enumerate all signed matrices once the three orthogonal pairs are fixed."""
    pairs = ((0, 1), (2, 3), (4, 5))
    edges = [edge for edge in combinations(range(6), 2) if edge not in pairs]
    target = ((1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1))

    def gram_entry(i, j):
        if i == j:
            return 0
        return sum(a * b for a, b in zip(target[i], target[j]))

    admissible = set()
    for weights in signs(len(edges)):
        matrix = [[0] * 6 for _ in range(6)]
        for (i, j), weight in zip(edges, weights):
            matrix[i][j] = matrix[j][i] = weight
        if all(sum(a * b for a, b in zip(matrix[i], matrix[j])) == 0
               for i, j in combinations(range(6), 2)):
            admissible.add(tuple(matrix[i][j] for i, j in edges))

    orbit = set()
    for p in permutations(range(6)):
        if any(gram_entry(p[i], p[j]) for i, j in pairs):
            continue
        for sign in signs(6):
            orbit.add(tuple(sign[i] * sign[j] * gram_entry(p[i], p[j]) for i, j in edges))
    assert admissible == orbit and len(orbit) == 64
    print("All 64 labeled Gram matrices with the fixed orthogonal matching belong to one orbit.")


def verify_icosahedral_threshold():
    phi = (1 + sqrt(5)) / 2
    axes = Matrix([(0, 1, phi), (0, -1, phi), (1, phi, 0), (-1, phi, 0),
                   (phi, 0, 1), (phi, 0, -1)]) / sqrt(1 + phi**2)
    squared_lengths = [
        simplify((vector := Matrix(1, 6, sign) * axes).dot(vector)) for sign in signs(6)
    ]
    expected = {6 + 2 * sqrt(5): 12, 6 - 2 * sqrt(5): 12,
                6 + 6 * sqrt(5) / 5: 20, 6 - 6 * sqrt(5) / 5: 20}
    assert set(squared_lengths) == set(expected)
    assert all(squared_lengths.count(value) == count for value, count in expected.items())
    print("The icosahedral maximum squared signed sum is 6 + 2 sqrt(5).")


if __name__ == "__main__":
    verify_constellations()
    verify_signed_gram_matrices()
    verify_icosahedral_threshold()
