#!/usr/bin/env python3
"""Check the qubit Casimir sum rule from arXiv:2612.19024v1, Eqs. (57), (63).

For a normalized rank-l spin tensor on t qubits, the mean squared expectation
on uniformly distributed coherent states is b(t,l). Indeed, normalize J_+^l
by its squared Hilbert-Schmidt norm (l!)^2 C(t+l+1, 2l+1). Before normalization
the squared expectation is (t!/(t-l)!)^2 [p(1-p)]^l, with p uniform on [0,1].
Rotation covariance extends the result to all tensor components. Tracing
down to t qubits maps a coherent state to a coherent state, hence scales the
squared rank-l norm by b(t,l)/b(n,l). The coherent resolution of the identity
on 2n symmetric qubits then gives star norm squared (2n+1)b(n,l)a_l in (57).
The factor 2n+1 cancels in (63).

The purity form follows by weighting r_t with (t-n/2) C(n,t)^2 / C(2n,n).
Indeed C(n,t)^2 b(t,l) = b(n,l) C(n-l,n-t) C(n+l+1,n-t). Vandermonde gives
total weight b(n,l) C(2n+1,n-l) and mean n-t equal to (n-l)(n+l+1)/(2n+1).
This yields coefficient [l(l+1)-n/2] b(n,l) for a_l. The purity form also
vanishes directly by r_t = r_(n-t) for a pure state.

The script treats saved decimals as exact fractions. The tolerance only
accounts for rounding of the catalogue vectors. This tests consistency.
"""
from fractions import Fraction as F
import json
from math import comb, factorial
from pathlib import Path


def b(t, ell):
    return F(factorial(t)**2, factorial(t-ell) * factorial(t+ell+1))


def check(entry):
    n = entry["n"]
    sectors = [1, *entry["sectorVector"]]
    if len(sectors) != n+1:
        raise ValueError(f"{entry['id']} needs {n} nontrivial sectors")
    purities, multipoles = [], []
    for t in range(n+1):
        purity = sum(F(comb(t, k), comb(n, k)) * sectors[k]
                     for k in range(t+1)) / 2**t
        purities.append(purity)
        known = sum(b(t, ell) / b(n, ell) * value
                    for ell, value in enumerate(multipoles))
        multipoles.append((purity - known) * b(n, t) / b(t, t))

    casimir = sum((ell*(ell+1) - F(n, 2)) * b(n, ell) * value
                  for ell, value in enumerate(multipoles))
    reduced = sum((t - F(n, 2)) * comb(n, t)**2 * value
                  for t, value in enumerate(purities)) / comb(2*n, n)
    if casimir != reduced:
        raise ArithmeticError(f"Forms disagree for {entry['id']}")
    if abs(casimir) > F(1, 10**12) or min(multipoles) < -F(1, 10**12):
        raise ValueError(f"Inconsistent sector vector for {entry['id']}")
    return abs(casimir)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "data/catalogue.json"
    catalogue = json.loads(path.read_text(encoding="utf-8"), parse_float=F)
    entries = catalogue["entries"]
    expected = {(n, k, mode) for n in catalogue["qubitNumbers"]
                for k in range(1, n+1) for mode in ("min", "max")}
    if len(entries) != len(expected) or {(e["n"], e["k"], e["mode"]) for e in entries} != expected:
        raise ValueError("Incomplete or duplicate sector records")
    largest, name = max((check(e), e["id"]) for e in entries)
    print(f"Checked {len(entries)} sector vectors. Largest absolute Casimir residual "
          f"{float(largest):.6g} ({name}).")
