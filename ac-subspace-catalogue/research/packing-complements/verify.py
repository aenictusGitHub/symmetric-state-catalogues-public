"""Exact MacWilliams inequalities for rectangular error-space complements.

Run with Python 3. No third-party packages or optimization solvers are needed.
"""
from fractions import Fraction
from functools import lru_cache
import json
from math import factorial as fac
from pathlib import Path


HERE = Path(__file__).resolve().parent


@lru_cache(None)
def macwilliams(n, b):
    """Eq. (77) for qubits, by direct summation of a terminating 4F3."""
    result = []
    for a in range(n + 1):
        term = value = Fraction(2*b+1, n+1)
        for j in range(min(a, b)):
            term *= Fraction((j-a)*(j+a+1)*(j-b)*(j+b+1),
                             (j+1)**2*(j-n)*(j+n+2))
            value += term
        result.append(value)
    return result


def delta_squared(n, a):
    """Squared triangle factor for (N/2,N/2,a)."""
    return Fraction(fac(n-a)*fac(a)**2, fac(n+a+1))


@lru_cache(None)
def rectangular_multiplier(n, h, i, a):
    """Multiplier of the i-th error shell divided by the common triangle factors."""
    m = n - h
    factor = Fraction(fac(m-i)*fac(i)*fac(h+i), fac(n+i+1))
    total = sum(
        Fraction((-1)**z * fac(z+1),
                 fac(z-n-a) * fac(z-m-a) * fac(z-n-i)**2
                 * fac(n+i+a-z)**2 * fac(n+m-z))
        for z in range(n + max(a, i), min(n+i+a, n+m) + 1)
    )
    return (-1)**(n+i+a) * (n+1) * (h+2*i+1) * factor * total


@lru_cache(None)
def multipliers(n, t, k, h, i):
    m = n - h
    s = (t-h)//2
    if i <= s:
        return [rectangular_multiplier(n, h, i, a) for a in range(m+1)]
    shells = [multipliers(n, t, k, h, j) for j in range(s+1)]
    out = [-sum(column) for column in zip(*shells)]
    out[0] += Fraction((n+1)*(m+1), k)
    return out


def row(n, t, k, term):
    """Return one necessary nonnegative functional, validating the sign of its weight."""
    kind, *indices, weight = term
    if any(type(x) is not int for x in [*indices, weight]):
        raise ValueError(term)
    if kind in ('vanish', 'compression', 'shadow'):
        b, = indices
        if not 0 <= b <= n:
            raise ValueError(term)
        values = macwilliams(n, b)
        if kind == 'vanish' and 1 <= b <= t:
            return values
        if kind == 'compression' and (weight >= 0 or k == 1):
            return [k*x - int(a == b) for a, x in enumerate(values)]
        if kind == 'shadow' and (weight >= 0 or (k == 1 and (n-b) % 2)):
            return [(-1)**a * x for a, x in enumerate(values)]
        raise ValueError(term)
    if kind == 'mixed':
        h, i, g, j, b = indices
        m, l = n-h, n-g
        u, v = (t-h)//2, (t-g)//2
        if not (0 <= h < g <= t and 0 <= i <= u+1 and 0 <= j <= v+1 and 0 <= b <= l):
            raise ValueError(term)
        if m+1 < k*(u+1)*(h+u+1) or l+1 < k*(v+1)*(g+v+1):
            raise ValueError('Invalid packing dimensions')
        if weight < 0:
            raise ValueError(term)
        left = multipliers(n, t, k, h, i)
        right = multipliers(n, t, k, g, j)
        result = []
        for a in range(l+1):
            factor = delta_squared(n, a)*delta_squared(m, a)*delta_squared(l, a)
            channel = rectangular_multiplier(m, g-h, b, a) / (m+1)
            result.append(left[a] * right[a] * factor * channel)
        return result + [Fraction(0)]*g
    h, i, j, b = indices
    s = (t-h)//2
    m = n-h
    if not (0 <= h <= t and 0 <= i <= j == s+1 and 0 <= b <= m):
        raise ValueError(term)
    r = m+1 - k*(s+1)*(h+s+1)
    if r <= 0:
        raise ValueError('This certificate requires a positive complement dimension.')
    left = multipliers(n, t, k, h, i)
    right = multipliers(n, t, k, h, j)
    factors = [x*y*delta_squared(n, a)*delta_squared(m, a)
               for a, (x, y) in enumerate(zip(left, right))]
    values = macwilliams(m, b)
    if kind == 'proj' and i == j and (weight >= 0 or b == 0):
        coefficients = [r*x - int(a == b) for a, x in enumerate(values)]
    elif kind == 'shadowP' and weight >= 0:
        coefficients = [(-1)**a * x for a, x in enumerate(values)]
    elif kind == 'cross' and i < j and (weight >= 0 or b+i <= s):
        coefficients = values
    else:
        raise ValueError(term)
    return [x*y for x, y in zip(coefficients, factors)] + [Fraction(0)]*h


def margin(record):
    n, t, k = (record[key] for key in ('n', 't', 'k'))
    if not (1 <= t < n and k in (1, 2)):
        raise ValueError('Unsupported parameters')
    f = [Fraction(0)] * (n+1)
    for term in record['terms']:
        for a, x in enumerate(row(n, t, k, term)):
            f[a] += term[-1]*x
    q0 = Fraction(k, n+1)
    return -(q0*f[0] + (1-q0)*max(f[t+1:]))


def verify(filename, k):
    certified = {}
    for record in json.loads((HERE / filename).read_text()):
        key = (record['n'], record['t'])
        if key in certified or record['k'] != k:
            raise ValueError('Repeated index or incorrect dimension')
        gap = margin(record)
        if gap <= 0 or gap != Fraction(record['margin']):
            raise ArithmeticError(f'No verified separation for {key}')
        certified[key] = k-1
    return certified


def bounds():
    return verify('planes.json', 2)


def pure_bounds():
    return verify('pure.json', 1)


if __name__ == '__main__':
    for (n, t), upper in {**bounds(), **pure_bounds()}.items():
        print(f'K({n},{t}) <= {upper} verified in rational arithmetic.')
