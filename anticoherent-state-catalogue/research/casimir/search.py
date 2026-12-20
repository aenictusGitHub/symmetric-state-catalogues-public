"""Reproduce the two-copy LP search for symmetric qubits, 31 <= n <= 100.

Requires NumPy and SciPy. Only verify.py, using rational arithmetic and a
different formula for the recoupling coefficients, is needed to check the data.
"""
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog


def matrix(n):
    """Normalized Racah polynomials on the allowed two-copy spin channels."""
    js = list(range(n, -1, -2))
    rows = [[1] * len(js)]
    den = 1
    for l in range(n):
        v = (n+1)**2 - l*l
        u = (n+1)**2 - (l+1)**2
        den *= u
        new = []
        for i, j in enumerate(js):
            term = (2*(2*l+1)*j*(j+1) - (l+1)*u - l*v) * rows[-1][i]
            if l:
                term -= l*v*v*rows[-2][i]
            assert term % (l+1) == 0
            new.append(term // (l+1))
        rows.append(new)
    dens = [1]
    for l in range(1, n+1):
        dens.append(dens[-1] * ((n+1)**2 - l*l))
    return np.array([[x/d for x in row] for row, d in zip(rows, dens)])


def dual(n, t, g):
    # Maximize the uniform strict separation margin. The size normalization on
    # y is only to keep the floating point search bounded.
    res = linprog(np.r_[np.zeros(n), -1.], A_ub=np.c_[g[1:].T, np.ones(g.shape[1])],
                  b_ub=np.zeros(g.shape[1]),
                  bounds=[(-1., 1.)]*t + [(0., 1.)]*(n-t) + [(None, None)],
                  method='highs', options={'dual_feasibility_tolerance':1e-10,
                                           'primal_feasibility_tolerance':1e-10})
    if not res.success:
        raise ArithmeticError(res.message)
    if res.x[-1] < 1e-8:
        return None
    for scale in (10**4, 10**5, 10**6, 10**7, 10**8):
        y = np.rint(scale * res.x[:-1]).astype(int)
        if max(y @ g[1:]) < -0.01 and min(y[t:]) >= 0:
            return y.tolist()
    raise ArithmeticError('Could not round the dual witness at n=%d' % n)


def primal(n, t, g):
    m = g.shape[1]
    res = linprog(np.r_[np.zeros(m), -1.],
                  A_eq=np.c_[g[:t+1],np.zeros(t+1)], b_eq=np.r_[1.,np.zeros(t)],
                  A_ub=np.c_[np.r_[-g[t+1:],-np.eye(m)],np.ones(n-t+m)],
                  b_ub=np.zeros(n-t+m), bounds=(0, None), method='highs')
    if not res.success or res.x[-1] <= 0:
        raise ArithmeticError('Could not get interior feasible point at n=%d' % n)
    # Round off the free weights, then enforce the first t polynomial moments
    # exactly by interpolating on a well-conditioned subset of t+1 columns.
    pivots = set(qr(g[:t+1], mode='economic', pivoting=True)[2][:t+1].tolist())
    js = list(range(n, -1, -2))
    p = [Fraction(round(x*10**13), 10**13) for x in res.x[:-1]]
    for i in pivots:
        def poly(j):
            value = 1
            for k in pivots - {i}:
                value *= j*(j+1) - js[k]*(js[k]+1)
            return value
        target = Fraction(sum((2*j+1)*poly(j) for j in range(n+1)), (n+1)**2)
        p[i] = (target - sum(p[k]*poly(j) for k,j in enumerate(js) if k not in pivots))/poly(js[i])
    return list(map(str, p))


def main():
    records = []
    for n in range(31, 101):
        g = matrix(n)
        l, r = 0, n
        while r - l > 1:
            t = (l + r)//2
            if dual(n, t, g) is None:
                l = t
            else:
                r = t
        records.append(dict(n=n, upper=l, excludedOrder=r, dual=dual(n,r,g),
                            primal=primal(n,l,g)))
    data = dict(scope='Exact cutoffs of the two-copy relaxation only. '
                      'Primal solutions do not certify physical states.',
                dualIndex='l = 1,...,n', primalIndex='J = n,n-2,...,n mod 2',
                records=records)
    Path(__file__).with_name('certificates.json').write_text(json.dumps(data, indent=2)+'\n')
    print('Generated', len(records), 'records. Check with verify.py.')


if __name__ == '__main__':
    main()
