"""Verify three-copy exclusions of anticoherent planes, using rigorous Arb intervals."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy

import numpy as np
from flint import arb, arb_mat, ctx


HERE = Path(__file__).resolve().parent
RACAH = HERE.parents[2] / "anticoherent-state-catalogue/research/n27-n30/n29-t7/validated_bootstrap.py"


def positive_margin(matrix):
    """Prove positive definiteness by a square dyadic congruence."""
    d = matrix.nrows()
    center = np.array([[float(matrix[i, j].mid()) for j in range(d)] for i in range(d)])
    eigenvalues, vectors = np.linalg.eigh((center + center.T) / 2)
    if eigenvalues.min() <= 0:
        raise ArithmeticError(f"Indefinite candidate at midpoint: {eigenvalues.min()}")
    basis = arb_mat((vectors / np.sqrt(eigenvalues)).tolist())
    transformed = basis.transpose() * matrix * basis
    bound = min(
        (transformed[i, i] - sum(abs(transformed[i, j]) for j in range(d) if i != j)).lower()
        for i in range(d)
    )
    if not bound > 0:
        raise ArithmeticError("Strict diagonal dominance could not be certified")
    return bound


def factors(records, J, labels, n):
    def gram(key):
        factor = records[f"{key}{J}"]
        if factor.ndim != 2 or len(factor) != len(labels) or not np.isfinite(factor).all():
            raise ValueError("Invalid partial-transpose factor")
        if key == "H" and any(np.any(row) for p, row in zip(labels, factor) if (n - p) % 2):
            raise ValueError("H must be supported on the symmetric pair sector")
        if not factor.shape[1]:
            return arb_mat(len(labels), len(labels))
        matrix = arb_mat(factor.tolist())
        return matrix * matrix.transpose()

    H = gram("H")
    G = gram("G")
    return -H, (2 * H) / 3 - G


def adjoint_blocks(n, labels, records, six):
    """Transpose the first local spin back, with doubled total spin J."""
    positions = {J: {p: i for i, p in enumerate(row)} for J, row in labels.items()}
    roots = {J: arb(J + 1).sqrt() for J in labels}
    matrices = {J: factors(records, J, row, n) for J, row in labels.items()}
    output = {
        J: (arb_mat(len(row), len(row)), arb_mat(len(row), len(row)))
        for J, row in labels.items()
    }
    for p in range(n + 1):
        for q in range(p, n + 1):
            js = [J for J in labels if p in positions[J] and q in positions[J]]
            ix = [(positions[J][p], positions[J][q]) for J in js]
            source = arb_mat([[M[a, b] for M in matrices[J]] for J, (a, b) in zip(js, ix)])
            if all(x.is_zero() for x in source.entries()):
                continue
            transform = arb_mat(len(js), len(js))
            for i, J in enumerate(js):
                for j in range(i + 1):
                    L = js[j]
                    value = (-1)**n * roots[J] * roots[L] * six(n, 2*p, J, n, 2*q, L)
                    transform[i, j] = transform[j, i] = value
            result = transform * source
            for i, (J, (a, b)) in enumerate(zip(js, ix)):
                for column, matrix in enumerate(output[J]):
                    matrix[a, b] = matrix[b, a] = result[i, column]
            six.cache_clear()
    return output


def verify(certificate, n, t, racah_path=RACAH):
    six = runpy.run_path(str(racah_path))["sixj_ball"]
    ctx.prec = 160
    with np.load(certificate, allow_pickle=False) as records:
        labels = {J: [p for p in range(n + 1) if abs(n - 2*p) <= J <= n + 2*p]
                  for J in range(n % 2, 3*n + 1, 2)}
        if sum((J + 1) * len(row) for J, row in labels.items()) != (n + 1)**3:
            raise ArithmeticError("Incomplete spin decomposition")
        scalar = records["scalar"]
        equations = records["coeffs"]
        if scalar.shape != (n + 1,) or not np.isfinite(scalar).all():
            raise ValueError("Invalid scalar weights")
        if equations.ndim != 2 or equations.shape[1] != 5 or not np.isfinite(equations).all():
            raise ValueError("Invalid contraction weights")
        blocks = adjoint_blocks(n, labels, records, six)

    weights = {}
    for p0, q0, ell0, h, g in equations.tolist():
        p, q, ell = int(p0), int(q0), int(ell0)
        if (p, q, ell) != (p0, q0, ell0) or not 0 <= p <= q <= n:
            raise ValueError("Invalid pair labels")
        if not max(1, q - p) <= ell <= min(t, p + q):
            raise ValueError("Invalid contraction rank")
        weights.setdefault((p, q), []).append((ell, arb(h), arb(g)))

    margins = []
    for J, row in labels.items():
        d = len(row)
        root = arb(J + 1).sqrt()
        H, G = blocks[J]
        I = arb_mat(np.eye(d).tolist())
        B = arb_mat(np.diag([(-1)**(n-p) for p in row]).tolist())
        A = arb_mat(d, d)
        for i, p in enumerate(row):
            delta = root * arb(float(scalar[p]))
            H[i, i] -= delta
            G[i, i] += 2 * delta
            for j in range(i, d):
                q = row[j]
                A[i, j] = A[j, i] = (-1)**n * arb((2*p+1)*(2*q+1)).sqrt() * six(
                    n, n, 2*p, n, J, 2*q)
                for ell, h, g in weights.get((p, q), []):
                    factor = (-1)**((n+J)//2+q) * root * six(n, n, 2*ell, 2*p, 2*q, J)
                    H[i, j] += h * factor
                    G[i, j] += g * factor
                H[j, i] = H[i, j]
                G[j, i] = G[i, j]
        R = H + (G * A + A * G) / 2
        AB = A * B
        BA = AB.transpose()
        C = AB * A
        # The input is permutation invariant and annihilates the alternating sector.
        alternating = (I - A - B - C + AB + BA) / 6
        invariant = (R + A*R*A + B*R*B + C*R*C + AB*R*BA + BA*R*AB) / 6
        lower = positive_margin(invariant + alternating)
        margins.append({"twiceSpin": J, "dimension": d, "congruenceMargin": str(lower.fmpq())})
        six.cache_clear()
    return {
        "n": n, "t": t, "excludedDimension": 2, "passed": True, "precisionBits": ctx.prec,
        "certificateSHA256": hashlib.sha256(certificate.read_bytes()).hexdigest(),
        "positiveBlocks": len(margins), "blocks": margins,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", nargs="*", type=Path)
    parser.add_argument("--racah", type=Path, default=RACAH)
    parser.add_argument("--report", type=Path)
    options = parser.parse_args()
    reports = []
    for path in options.certificates or sorted(HERE.glob("n*-t*.npz")):
        n, t = map(int, path.stem[1:].split("-t"))
        report = verify(path, n, t, options.racah)
        print(f"N={n}, order {t}: all {report['positiveBlocks']} spin blocks strictly positive", flush=True)
        reports.append(report)
    if options.report:
        options.report.write_text(json.dumps(reports, indent=2) + "\n")
