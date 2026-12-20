"""Exact dual certificates excluding rank-two AC projectors. Python 3, no dependencies."""
from fractions import Fraction
from math import factorial

# (N, t, k, p[1:t+1], h, {b: w_b}). The signed linear combination is
# h (1 - sum q) - sum_{b=1}^t p_b B_b + sum_b w_b (k B_b - q_b).
CERTIFICATES = (
    (25, 5, 2, (6620, 5581, 3761, 2010, 1080), 320, {8: 65, 13: 16, 14: 12}),
    (42, 7, 2, (20450, 18409, 14130, 10606, 7378, 3822, 2073), 559,
     {10: 148, 12: 32, 17: 43, 18: 44, 19: 14, 31: 6}),
)


def racah(n, b, a):
    """Factorial six-j summation with j=N/2 and integer tensor ranks b, a."""
    f = factorial
    def delta(r):
        return Fraction(f(n-r)*f(r)**2, f(n+r+1))
    value = sum(Fraction((-1)**z * f(z+1),
                         f(z-n-b)**2 * f(z-n-a)**2 * f(2*n-z) * f(n+a+b-z)**2)
                for z in range(n+max(a, b), min(2*n, n+a+b)+1))
    return (-1)**(n+a+b) * (2*b+1) * delta(b) * delta(a) * value


def hypergeometric(n, b, a):
    """Independent terminating 4F3 expression in the same normalization."""
    term = total = Fraction(2*b+1, n+1)
    for r in range(min(a, b)):
        term *= Fraction((r-a)*(r+a+1)*(r-b)*(r+b+1),
                         (r+1)**2*(r-n)*(r+n+2))
        total += term
    return total


def verify(n, t, k, p, h, weights):
    if len(p) != t or not all(t < b <= n and w >= 0 for b, w in weights.items()):
        raise ValueError('Invalid dual weights')
    def coefficient(a):
        def entry(b):
            value = racah(n, b, a)
            if value != hypergeometric(n, b, a):
                raise ArithmeticError('Transform mismatch')
            return value
        return (-h - sum(x*entry(b) for b, x in enumerate(p, 1))
                + sum(w*(k*entry(b) - int(a == b)) for b, w in weights.items()))
    # q_0=k/(n+1), q_1=...=q_t=0, q_a>=0 thereafter.
    constant = h + Fraction(k, n+1)*coefficient(0)
    tail = [coefficient(a) for a in range(t+1, n+1)]
    if not (constant < 0 and max(tail) < 0):
        raise ArithmeticError('Invalid dual certificate')
    print(f'N={n}, t={t}, k={k}: constant={constant}, largest free coefficient='
          f'{max(tail)} (a={t+1+tail.index(max(tail))}), all {len(tail)+1} signs verified.')


if __name__ == '__main__':
    for certificate in CERTIFICATES:
        verify(*certificate)
