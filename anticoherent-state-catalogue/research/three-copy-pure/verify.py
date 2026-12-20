"""Rigorous three-copy tests of pure symmetric anticoherence. Requires python-flint."""
from functools import lru_cache
import hashlib
import json
from math import factorial as fac, prod
from pathlib import Path
from flint import arb, arb_mat, ctx


HERE = Path(__file__).resolve().parent
CASES = [(31, 8), (32, 8), (36, 9)]


@lru_cache(None)
def six(a, b, c, d, e, f):
    """Wigner 6-j symbol with all spin labels doubled."""
    triples = [(a,b,c), (a,e,f), (d,b,f), (d,e,c)]
    numerator = denominator = 1
    for x, y, z in triples:
        if not abs(x-y) <= z <= x+y or (x+y+z) % 2:
            return arb(0)
        s = (x+y+z)//2
        numerator *= fac(s-x)*fac(s-y)*fac(s-z)
        denominator *= fac(s+1)
    lo = [(x+y+z)//2 for x, y, z in triples]
    hi = [(a+b+d+e)//2, (a+c+d+f)//2, (b+c+e+f)//2]
    total = 0
    for z in range(max(lo), min(hi)+1):
        den = prod(fac(z-x) for x in lo) * prod(fac(x-z) for x in hi)
        value, remainder = divmod(fac(z+1), den)
        if remainder:
            raise ArithmeticError("Nonintegral Racah summand")
        total += (-1)**z * value
    return total * (arb(numerator)/denominator).sqrt()


def minimum_pivot(X):
    """Positive LDL pivots of the enclosed symmetric matrix imply strict positivity."""
    d = X.nrows()
    M = [[X[i, j] for j in range(d)] for i in range(d)]
    lower = []
    for i in range(d):
        pivot = M[i][i]
        if not pivot > 0:
            raise ArithmeticError(f"Pivot {i} is not strictly positive: {pivot}")
        lower.append(pivot.lower())
        for j in range(i+1, d):
            factor = M[j][i] / pivot
            for k in range(i+1, j+1):
                M[j][k] -= factor * M[k][i]
    return min(lower)


def verify(n, t):
    path = HERE / f"n{n}-t{t}.json"
    record = json.loads(path.read_text())
    scale = record["scale"]
    if (n, t) != (record["n"], record["t"]) or type(scale) is not int or scale <= 0:
        raise ValueError("Invalid metadata")
    weights = {}
    pairs = list(range(2*(n % 2), 2*n+1, 4))
    for p, q, ell, weight in record["multipliers"]:
        if not all(type(v) is int for v in (p, q, ell, weight)):
            raise ValueError("Expected integer coefficients")
        if p not in pairs or q not in pairs or p > q:
            raise ValueError("Invalid symmetric-pair labels")
        if not max(1, (q-p)//2) <= ell <= min(t, (p+q)//2):
            raise ValueError("Invalid contraction rank")
        weights.setdefault((p,q), []).append((ell, arb(weight)/scale))

    labels = {}
    G, H = {}, {}
    pivots = []
    for J in range(n % 2, 3*n+1, 2):
        ps = [p for p in pairs if abs(n-p) <= J <= n+p]
        if not ps:
            continue
        labels[J] = {p: i for i, p in enumerate(ps)}
        data = record["ppt"][str(J)]
        d = len(ps)
        if len(data) != d or any(len(row) != d for row in data):
            raise ValueError("Wrong block dimension")
        if any(type(x) is not int or x != data[j][i]
               for i, row in enumerate(data) for j, x in enumerate(row)):
            raise ValueError("Expected symmetric integer matrices")
        G[J] = arb_mat(data) / scale
        H[J] = arb_mat(d, d)
        pivots.append(minimum_pivot(G[J]))

    for u, p in enumerate(pairs):
        for q in pairs[u:]:
            js = [J for J, ix in labels.items() if p in ix and q in ix]
            for J in js:
                total = arb(0)
                for ell, weight in weights.get((p, q), []):
                    factor = (-1)**((n+J+q)//2) * arb((2*ell+1)*(J+1)).sqrt()
                    total += factor * six(n,n,2*ell,p,q,J) * weight
                if p != q:
                    total /= 2
                for L in js:
                    a, b = labels[L][p], labels[L][q]
                    factor = (-1)**n * arb((J+1)*(L+1)).sqrt()
                    total -= factor * six(n,p,J,n,q,L) * G[L][a,b]
                a, b = labels[J][p], labels[J][q]
                H[J][a,b] = H[J][b,a] = total
            six.cache_clear()

    for J, ix in labels.items():
        I = arb_mat([[int(p == q) for q in ix] for p in ix])
        A = arb_mat([[(-1)**n * arb((p+1)*(q+1)).sqrt() * six(n,n,p,n,J,q)
                      for q in ix] for p in ix])
        S = (I + 2*A) / 3
        pivots.append(minimum_pivot(S*H[J]*S + I-S))
    six.cache_clear()
    return dict(n=n, t=t, positive_blocks=len(pivots),
                minimum_pivot=str(min(pivots).fmpq()), precision_bits=ctx.prec,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def reports():
    with ctx.workprec(160):
        return [verify(n, t) for n, t in CASES]


def bounds():
    return {(r["n"], r["t"]): 0 for r in reports()}


if __name__ == "__main__":
    print(json.dumps(reports(), indent=2))
