"""Rigorous next-order checks for the algebraic Liège lines."""
from math import comb
from pathlib import Path
import json
import runpy


def strict_orders(directory):
    """Prove a nonzero next reduction entry throughout each isolating box."""
    verifier = runpy.run_path(str(directory / 'verify_witnesses.py'))
    F = verifier['F']
    for item in json.loads((directory / 'high-order.json').read_text()):
        if item['k'] != 1:
            raise ValueError('Expected a line witness')
        n, t = item['n'], item['t']
        entries, positions, scale = verifier['witness_amplitudes'](item)
        m = t+1
        equations = verifier['reduced_equations'](n, m, 1, entries, scale)
        # Extract the first row of the next reduced matrix, real and imaginary parts.
        row = equations[:2*(m+1)]
        if item.get('tetrahedral'):
            row = verifier['substitute_forms'](row, verifier['tetrahedral_map'](scale, positions))
        x = [F(v, item['denominator']) for v in item['center']]
        radius = F(item['radius'])
        for pos, polynomial in enumerate(row):
            value = F(0)
            spread = F(0)
            for (i,j), c in polynomial.items():
                if i == -1:
                    value += c
                else:
                    value += c*x[i]*x[j]
                    # Enlarging to a box varying every coordinate is safe.
                    spread += abs(c)*radius*(abs(x[i])+abs(x[j])+radius)
            j = pos//2
            lower = abs(value)-spread
            if lower > 0 and lower**2*comb(m,j) > F(1,10**20):
                yield (n,t), {'order':m, 'row':0, 'column':j, 'part':('real','imaginary')[pos%2],
                              'absoluteLowerBound':'1/10000000000',
                              'method':'Rational interval bound throughout the isolating box.'}
                break
        else:
            raise ArithmeticError(f'No strict order proved at N={n}, order {t}')


if __name__ == '__main__':
    directory = Path(__file__).resolve().parents[2] / 'ac-subspace-catalogue/research/macwilliams-maxima'
    witnesses = dict(strict_orders(directory))
    print(f'Certified strict individual AC order for {len(witnesses)} algebraic line witnesses.')
