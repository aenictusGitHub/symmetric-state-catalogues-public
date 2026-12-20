"""Independently verify both sides of each two-copy LP cutoff.

Uses only the Python standard library. Fractions and integers are exact.
No optimizer, numerical threshold or external catalogue is needed.
"""
from fractions import Fraction
from math import factorial, gcd
from pathlib import Path
import json


def check(ok, message):
    if not ok:
        raise ValueError(message)


def racah(n):
    """G(l,J) = (-1)^(n+J) (n+1) { n/2 n/2 l ; n/2 n/2 J }.

    Direct factorial sum for a Wigner 6j symbol, independent of the recurrence
    used in search.py. All four triangle square roots pair off exactly.
    """
    f = [factorial(i) for i in range(2*n+2)]
    square = [x*x for x in f]
    delta2 = [Fraction(f[n-k]*square[k], f[n+k+1]) for k in range(n+1)]

    def g(l, j):
        total = 0
        for z in range(n + max(j,l), min(2*n,n+j+l) + 1):
            divisor = (square[z-n-l] * square[z-n-j] * f[2*n-z]
                       * square[n+j+l-z])
            term, remainder = divmod(f[z+1], divisor)
            check(remainder == 0, 'Nonintegral Racah term')
            total += (-1)**z * term
        return (-1)**(n+j) * (n+1) * delta2[l] * delta2[j] * total

    return g


def verify(record):
    n, t, u = (record[k] for k in ('n','excludedOrder','upper'))
    check(type(t) is int and type(u) is int and 1 <= t <= n and t == u+1,
          'Invalid cutoff')
    y = [0] + record['dual']
    js = list(range(n, -1, -2))
    p = list(map(Fraction, record['primal']))
    check(len(y) == n+1 and all(type(x) is int for x in y), 'Invalid dual vector')
    check(all(x >= 0 for x in y[t+1:]), 'Invalid dual signs')
    check(len(p) == len(js) and min(p) >= 0 and sum(p) == 1, 'Invalid primal distribution')
    g = racah(n)
    # A direct discrete polynomial check fixes the sign and normalization
    # without relying on angular-momentum phase conventions.
    scores = [Fraction(0)]*len(js)
    previous = []
    for l in range(n+1):
        # The adjacent forbidden channel is the pure-state Casimir identity.
        b = Fraction(factorial(n)**2, factorial(n-l)*factorial(n+l+1))
        check(g(l,n-1) == (n+1)*b*(1-Fraction(2*l*(l+1), n)), 'Casimir identity')
        values = [g(l,j) for j in range(n+1)]
        check(values[n] == (n+1)*b, 'Top channel normalization')
        # Three-term recurrence proves polynomiality in j(j+1), inductively.
        if l == 0:
            check(all(x == 1 for x in values), 'Constant polynomial')
        else:
            k = l-1
            v, w = (n+1)**2-k*k, (n+1)**2-l*l
            for j, value in enumerate(values):
                check(l*w*value == (2*(2*k+1)*j*(j+1)-l*w-k*v)*prev[j]
                      - k*v*(older[j] if k else 0), 'Racah recurrence')
        older, prev = (prev if l else None), values
        # Orthogonality in the two-spin trace, using a common denominator
        # per row to keep the arithmetic over integers.
        den = 1
        for x in values:
            den *= x.denominator // gcd(den, x.denominator)
        row = [x.numerator * (den//x.denominator) for x in values]
        weighted = [(2*j+1)*x for j,x in enumerate(row)]
        for old in previous:
            check(sum(x*y for x,y in zip(weighted,old)) == 0, 'Orthogonality')
        check((2*l+1)*sum(x*y for x,y in zip(weighted,row)) ==
              (den*(n+1))**2, 'Orthogonal polynomial norm')
        previous.append(row)
        moment = Fraction(0)
        for i,j in enumerate(js):
            a = values[j]
            scores[i] += y[l] * a
            moment += p[i] * a
        if l == 0:
            check(moment == 1, 'Scalar moment')
        elif l <= u:
            check(moment == 0, 'Low-rank moment')
        else:
            check(moment >= 0, 'Negative multipole norm')
    check(max(scores) < 0, 'No strict separation at n=%d' % n)


def main():
    records = json.loads(Path(__file__).with_name('certificates.json').read_text())['records']
    check([r['n'] for r in records] == list(range(31,101)), 'Incorrect point counts')
    for record in records:
        verify(record)
    print('Verified 70 strict exclusions and 70 adjacent LP feasibility certificates.')
    print('The feasibility certificates do not establish existence of AC states.')


if __name__ == '__main__':
    main()
