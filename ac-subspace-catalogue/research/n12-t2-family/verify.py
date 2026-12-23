#!/usr/bin/env python3
"""Verify the two-phase family exactly and check or regenerate its JSON certificate."""

import argparse
import json
from itertools import product
from math import comb
from pathlib import Path

from sympy import I, Matrix, Rational, conjugate, cos, exp, eye, pi, simplify, sqrt, symbols, trace, zeros


N = 12
P, Q = symbols("p q")
SUPPORT = (0, 3, 6, 9, 12)


def family_basis():
    a, b, c = sqrt(462) / 54, sqrt(105) / 27, 4 * sqrt(2) / 9
    d, e = sqrt(30) / 18, sqrt(33) / 9
    basis = zeros(N + 1, 2)
    for r, row in zip(SUPPORT, [(a * Q, d * Q), (b * P, -e * P), (c, 0), (b, e), (a, -d)]):
        basis[r, 0], basis[r, 1] = row
    return basis


def on_torus(expression):
    return simplify(expression.xreplace({conjugate(P): 1 / P, conjugate(Q): 1 / Q}))


def schmidt_matrix(dicke):
    """Use normalized Dicke bases on the two-qubit part and its complement."""
    return Matrix(3, N - 1, lambda a, b: dicke[a + b] * sqrt(
        Rational(comb(2, a) * comb(N - 2, b), comb(N, a + b))
    ))


def strings(matrix):
    return [[str(entry) for entry in row] for row in matrix.tolist()]


def prove_tetrahedral_point(basis, tetrahedral):
    """Verify a collective rotation on homogeneous Dicke polynomials."""
    x, y = symbols("x y")
    c = sqrt((1 + 1 / sqrt(3)) / 2)
    s = sqrt((1 - 1 / sqrt(3)) / 2)
    alpha = (sqrt(3) + I) / 2
    beta = (sqrt(2 + sqrt(2)) + I * sqrt(2 - sqrt(2))) / 2
    # z rotation by -pi/4, y rotation by -acos(1/sqrt(3)), z rotation by pi/3.
    xx = beta * (c * alpha * x - s * conjugate(alpha) * y)
    yy = conjugate(beta) * (s * alpha * x + c * conjugate(alpha) * y)
    target = basis.subs({P: -1, Q: 1})
    for source_column, target_column, phase in [(0, 1, -I), (1, 0, -1)]:
        rotated = sum(tetrahedral[r, source_column] * sqrt(comb(N, r)) * xx**(N-r) * yy**r
                      for r in range(N + 1)).expand()
        for r in range(N + 1):
            amplitude = rotated.coeff(x, N-r).coeff(y, r) / sqrt(comb(N, r))
            assert simplify(amplitude - phase * target[r, target_column]) == 0


def verify():
    basis = family_basis()
    gram = (basis.H * basis).applyfunc(on_torus)
    assert gram == eye(2)
    schmidt = [schmidt_matrix(basis[:, a]) for a in range(2)]
    cross = {}
    for a, b in product(range(2), repeat=2):
        matrix = (schmidt[a] * schmidt[b].H).applyfunc(on_torus)
        assert matrix == (eye(3) / 3 if a == b else zeros(3))
        cross[f"{a + 1},{b + 1}"] = strings(matrix)

    jz = Matrix.diag(*(N // 2 - r for r in range(N + 1)))
    first = (basis.H * jz * basis).applyfunc(on_torus)
    second = (basis.H * jz**2 * basis).applyfunc(on_torus)
    assert first == zeros(2) and second == 14 * eye(2)

    # Matrix of the linear part of time reversal in the Dicke basis.
    flip = Matrix(N + 1, N + 1, lambda a, b: (-1)**b if a + b == N else 0)
    overlap = basis.H * flip * basis.conjugate()
    expected = Matrix.diag((96 + 77 * conjugate(Q) - 70 * conjugate(P)) / 243,
                           (22 * conjugate(P) - 5 * conjugate(Q)) / 27)
    assert (overlap - expected).applyfunc(simplify) == zeros(2)

    representative = {P: 1, Q: I}
    sample = basis.subs(representative)
    sample_overlap = overlap.subs(representative)
    sample_spectrum = [simplify(v * conjugate(v)) for v in sample_overlap.diagonal()]
    assert sample_spectrum == [Rational(6605, 59049), Rational(509, 729)]
    assert sum(sample_spectrum) == Rational(47834, 59049)

    eta, delta, epsilon = symbols("eta delta epsilon", real=True)
    in_angles = overlap.subs({P: exp(I * eta), Q: exp(I * (eta + delta))})
    spectrum = Matrix([simplify(v * conjugate(v)) for v in in_angles.diagonal()])
    jacobian = spectrum.jacobian([eta, delta]).subs({eta: 0, delta: pi / 2}).applyfunc(simplify)
    assert jacobian == Matrix([[-Rational(4928, 19683), -Rational(4004, 59049)],
                               [0, Rational(220, 729)]])
    assert jacobian.det() != 0

    near_tetra = overlap.subs({P: -1, Q: exp(I * epsilon)})
    near_trace = 2 - Rational(43384, 59049) * (1 - cos(epsilon))
    assert simplify(trace(near_tetra.H * near_tetra).rewrite(cos) - near_trace) == 0
    tetrahedral = zeros(N + 1, 2)
    for r, amplitude in {0: sqrt(10)/8, 4: -sqrt(22)/8, 8: -sqrt(22)/8, 12: sqrt(10)/8}.items():
        tetrahedral[r, 0] = amplitude
    for r, amplitude in {2: sqrt(7)/4, 6: -sqrt(2)/4, 10: sqrt(7)/4}.items():
        tetrahedral[r, 1] = amplitude
    assert tetrahedral.H * tetrahedral == eye(2)
    assert tetrahedral.H * flip * tetrahedral.conjugate() == eye(2)
    prove_tetrahedral_point(basis, tetrahedral)

    # Check the inertia at N=12 using the four total-spin sectors of j ⊗ 3/2.
    j, s = Rational(N, 2), Rational(3, 2)
    total_spins = [j - s + i for i in range(4)]
    couplings = [(ell * (ell + 1) - j * (j + 1) - s * (s + 1)) / 2 for ell in total_spins]
    eigenvalues = [x**2 - Rational(N - 4, 2) * x - Rational(5 * N * (N + 2), 16)
                   for x in couplings]
    assert eigenvalues == [Rational(399, 4), -Rational(15, 2), -Rational(225, 4), -Rational(15, 2)]
    positive_dimension = int(sum(2 * ell + 1 for ell, value in zip(total_spins, eigenvalues) if value > 0))
    assert positive_dimension // 4 == 2

    return {
        "n": N,
        "t": 2,
        "dimension": 2,
        "phaseConstraints": ["p*conjugate(p) = 1", "q*conjugate(q) = 1"],
        "support": list(SUPPORT),
        "exactFamilyCoefficients": strings(basis.T),
        "gram": strings(gram),
        "orderedCrossReductions": cross,
        "compressedJz": strings(first),
        "compressedJzSquared": strings(second),
        "timeReversalOverlapMatrix": strings(expected),
        "representative": {
            "p": "1",
            "q": "I",
            "exactCoefficients": strings(sample.T),
            "overlapSpectrum": list(map(str, sample_spectrum)),
            "overlapTrace": str(sum(sample_spectrum)),
            "spectrumJacobianAtEta0DeltaPiOver2": strings(jacobian),
            "jacobianDeterminant": str(jacobian.det()),
        },
        "tetrahedralMember": {
            "p": "-1",
            "q": "1",
            "overlapTrace": "2",
            "collectiveRotationZYZ": ["pi/3", "-acos(1/sqrt(3))", "-pi/4"],
            "rotatedCuboctahedron": "-I*v",
            "rotatedDoubledOctahedron": "-u",
            "nearbyOverlapTrace": str(near_trace),
        },
        "dimensionBound": {
            "auxiliarySpin": "3/2",
            "totalSpins": list(map(str, total_spins)),
            "witnessEigenvalues": list(map(str, eigenvalues)),
            "multiplicities": [int(2 * ell + 1) for ell in total_spins],
            "positiveDimension": positive_dimension,
            "upper": positive_dimension // 4,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate certificate.json after all checks pass.")
    args = parser.parse_args()
    path = Path(__file__).with_name("certificate.json")
    certificate = verify()
    if args.write:
        path.write_text(json.dumps(certificate, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == certificate, "Saved certificate differs from exact recomputation"
    print("Verified 36 ordered cross-reduction entries, the invariant spectrum and its Jacobian,")
    print("the collective rotation at the tetrahedral point, and the dimension bound.")


if __name__ == "__main__":
    main()
