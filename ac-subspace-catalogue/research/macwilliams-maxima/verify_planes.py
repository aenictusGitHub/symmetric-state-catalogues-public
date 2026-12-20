"""Check integer combinations of MacWilliams and time-reversal weights."""
import json
from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
transform = runpy.run_path(str(HERE.parent / 'pi-codes' / 'verify.py'))
racah = transform['racah']
hypergeometric = transform['hypergeometric']


def checked_entry(n,b,a):
    value=racah(n,b,a)
    if value != hypergeometric(n,b,a):
        raise ArithmeticError('The two exact recoupling formulas disagree')
    return value


def verify_planes():
    pairs = set()
    for record in json.loads((HERE / 'planes.json').read_text()):
        n,t,k = (record[key] for key in ('n','t','k'))
        if k != 2 or not 1 <= t < n:
            raise ValueError('This certificate excludes planes by nesting')
        row = [Fraction(0)] * (n+1)
        for kind,b,w in record['terms']:
            if kind == 'vanish' and 1 <= b <= t:
                coefficient = lambda a: checked_entry(n,b,a)
            elif kind == 'compression' and t < b <= n and w >= 0:
                coefficient = lambda a: k*checked_entry(n,b,a) - int(a == b)
            elif kind == 'shadow' and 0 <= b <= n and w >= 0:
                coefficient = lambda a: (-1)**a * checked_entry(n,b,a)
            else:
                raise ValueError('Invalid linear constraint or multiplier sign')
            for a in range(n+1):
                row[a] += w * coefficient(a)
        q0 = Fraction(k,n+1)
        upper = q0*row[0] + (1-q0)*max(row[t+1:])
        if not upper < 0 or -upper != Fraction(record['margin']):
            raise ArithmeticError('No verified strict separation')
        pairs.add((n,t))
        print(f'N={n}, t={t}: exact separation by {-upper}.')
    return pairs


if __name__ == '__main__':
    verify_planes()
