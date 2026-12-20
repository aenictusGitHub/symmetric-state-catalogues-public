"""Exact lower bounds highlighted by the analytical graphs.

For order 2, three levels per vector solve the diagonal moment conditions.
One pair of vectors has a separation of two, cancelled by a triangle of phases.
For order 3 use scalar octahedral character spaces. Run the independent
catalogue audit to check all ordered cross reductions in the exported bases.
"""
from pathlib import Path
import sympy as sp
import runpy

HERE = Path(__file__).resolve().parent


def triangles():
    for n, step, starts in [
        (31, 11, [0, 3, 5, 8]), (32, 11, [0, 3, 5, 8]),
        (40, 14, [0, 3, 6, 8, 11]), (41, 14, [0, 3, 6, 8, 11]),
    ]:
        j = sp.Rational(n, 2)
        variance = j*(j+1)/3
        assert starts[-1]+2*step <= n and starts[-1] <= step-3
        assert [b-a for a,b in zip(starts, starts[1:])].count(2) == 1
        basis = []
        prev = None
        for start in starts:
            a = j-start
            b, c = a-step, a-2*step
            weights = [(variance+b*c)/(2*step**2), -(variance+a*c)/step**2,
                       (variance+a*b)/(2*step**2)]
            assert min(weights)>0 and sum(weights)==1
            phases = [1,1,1]
            if prev is not None:
                assert start >= prev+2
                if start == prev+2:
                    # For the three nonzero matrix elements of J_-^2,
                    # solve A + B exp(i theta) + C exp(i phi) = 0.
                    lengths = []
                    for l, w in enumerate(weights):
                        r = prev+l*step
                        lengths.append(sp.sqrt(last[l]*w*(r+1)*(r+2)*(n-r)*(n-r-1)))
                    A, B, C = lengths
                    x = (C*C-A*A-B*B)/(2*A*B)
                    assert 0 < 1-x*x
                    phases[1] = x+sp.I*sp.sqrt(1-x*x)
                    phases[2] = -(A+B*phases[1])/C
                    assert all(sp.simplify(sp.expand_complex(abs(p)**2-1))==0 for p in phases)
            row = [sp.S.Zero]*(n+1)
            for l, w in enumerate(weights):
                row[start+l*step] = sp.expand(sp.sqrt(w)*phases[l])
            basis.append(dict(exactCoefficients=list(map(str,row)),
                              coefficients=[[float(sp.re(z)),float(sp.im(z))] for z in row]))
            last, prev = weights, start
        k=len(basis)
        yield dict(id=f'triangle-n{n}-k{k}-t2', n=n, t=2, dimension=k, basis=basis,
                   label='Three Dicke levels per vector with a cancelling phase triangle')


def octahedral():
    molien = runpy.run_path(str(HERE/'molien/construct.py'))
    family = next(f for f in molien['definitions']() if f[0]=='octahedral')
    for n in (32,40):
        generators, _ = molien['generators_at_n'](family,n)
        basis, norms = molien['orthogonalize'](generators,n)
        assert len(basis) == molien['dimension_from_character']('octahedral',n) == 2
        assert molien['check_reductions'](basis,norms,n,3)['passed']
        assert not molien['check_reductions'](basis,norms,n,4)['passed']
        vectors = [molien['serialize_basis'](p,norm,n,i) for i,(p,norm) in enumerate(zip(basis,norms))]
        yield dict(id=f'molien-octahedral-n{n}-d2-t3', n=n, t=3, dimension=2,
                   group=family[0], character=family[-1], guaranteedOrder=3, verifiedAchievedOrder=3,
                   label='Octahedral invariant plane', basis=vectors)
