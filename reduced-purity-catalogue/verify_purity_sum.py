#!/usr/bin/env python3
"""Check all Dicke representatives against the two-copy purity identities.

The star norm in van Meer et al., arXiv:2612.19024v1, Eq. (57), is
Tr[(rho x rho) Pi_sym(2n)] for Hermitian rho. In the permutation average
for Pi_sym(2n), the image of the first block is a uniform n-subset of 2n.
Exactly C(n,t)^2 choices exchange t sites with the second block. Since rho
is supported on Sym^n, internal permutations act trivially. Each such term
therefore contributes the expectation of a t-site swap, Tr(rho_t^2).

Resolving the projector into coherent states gives (2n+1) times the sphere
average of Q^2, with Q(u) = <u^n|rho|u^n> and normalized area measure.
For a unit Hilbert-Schmidt spin tensor of rank ell this average of the
absolute square is b(n,ell) = n!^2/[(n-ell)!(n+ell+1)!]. To obtain b, take
J_+^ell, whose squared Hilbert-Schmidt norm is ell!^2 C(n+ell+1,2ell+1).
The coherent expectation has squared modulus [n!/(n-ell)!]^2 [p(1-p)]^ell,
where p is uniform on [0,1]. Integrate, normalize and use rotation covariance.
Hence the star norm squared is (2n+1) sum_ell b(n,ell) a_ell, with a_ell
the squared Hilbert-Schmidt norm of the rank-ell component. For pure rho,
Eqs. (13) and (63) give a mean Casimir eigenvalue of n/2 in these weights.

These floating-point checks compare three independently computed expressions.
They check the saved representatives, with no inference about optimality.
"""
import json
from math import comb, factorial, fsum, isfinite, sqrt
from pathlib import Path


def purity(c, n, t):
    matrix = [[c[i+j] * sqrt(comb(t, i)*comb(n-t, j)/comb(n, i+j))
               for j in range(n-t+1)] for i in range(t+1)]
    return fsum(abs(sum(x*y.conjugate() for x, y in zip(u, v)))**2
                for u in matrix for v in matrix)


def symmetric_projection(c, n):
    # Project |psi> tensor |psi> onto the 2n-qubit Dicke basis.
    terms = [z*sqrt(comb(n, i)) for i, z in enumerate(c)]
    return fsum(abs(sum(terms[i]*terms[s-i]
                        for i in range(max(0, s-n), min(n, s)+1)))**2 / comb(2*n, s)
                for s in range(2*n+1))


def multipole(c, n, ell):
    # T_(ell,ell) is proportional to J_+^ell. Use [J_-, T] to lower m.
    ladder = [sqrt((n-i)*(i+1)) for i in range(n)]
    diagonal = [sqrt(comb(i+ell, ell)*comb(n-i, ell)/comb(n+ell+1, 2*ell+1))
                for i in range(n-ell+1)]
    squared = 0.0
    for m in range(ell, -1, -1):
        expectation = sum(c[i+m].conjugate()*c[i]*v for i, v in enumerate(diagonal))
        squared += (2 if m else 1)*abs(expectation)**2
        if m:
            norm = sqrt((ell+m)*(ell-m+1))
            left = [ladder[i+m-1]*v for i, v in enumerate(diagonal)] + [0]
            right = [0] + [ladder[i]*v for i, v in enumerate(diagonal)]
            diagonal = [(u-v)/norm for u, v in zip(left, right)]
    return squared


def check(entry):
    n = entry["n"]
    c = [complex(*pair) for pair in entry["coefficients"]]
    if len(c) != n+1:
        raise ValueError(f"Incorrect number of coefficients in {entry['id']}")
    purities = [purity(c, n, t) for t in range(n+1)]
    weighted = fsum(comb(n, t)**2*p for t, p in enumerate(purities))/comb(2*n, n)
    spin = symmetric_projection(c, n)
    a = [multipole(c, n, ell) for ell in range(n+1)]
    weights = [(2*n+1)*factorial(n)**2*x/(factorial(n-ell)*factorial(n+ell+1))
               for ell, x in enumerate(a)]
    return {
        "normalization": abs(fsum(abs(z)**2 for z in c)-1),
        "catalogue purity": abs(purities[entry["k"]]-entry["decimal"]),
        "complementary purities": max(abs(p-q) for p, q in zip(purities, reversed(purities))),
        "two-copy projection vs. purities": abs(spin-weighted),
        "two-copy projection vs. multipoles": abs(spin-fsum(weights)),
        "multipole Parseval identity": abs(fsum(a)-1),
        "Casimir identity": abs(fsum((ell*(ell+1)-n/2)*w for ell, w in enumerate(weights))),
    }


if __name__ == "__main__":
    path = Path(__file__).resolve().parent / "data/catalogue.js"
    data = json.loads(path.read_text(encoding="utf-8").split("=", 1)[1].strip().rstrip(";"))
    entries = data["entries"]
    expected = {(n, k, mode) for n in data["qubitNumbers"]
                for k in range(1, n+1) for mode in ("min", "max")}
    if len(entries) != len(expected) or {(e["n"], e["k"], e["mode"]) for e in entries} != expected:
        raise ValueError("Missing or duplicate purity records")
    worst = {}
    for entry in entries:
        for name, error in check(entry).items():
            if not isfinite(error) or error > 1e-11:
                raise ArithmeticError(f"{entry['id']} failed {name}, residual {error}")
            worst[name] = max(error, worst.get(name, 0))
    print(f"Checked {len(entries)} representatives. Largest absolute residuals")
    for name, value in worst.items():
        print(f"  {name}  {value:.5g}")
