"""Verify AC subspaces defined by rational polynomial systems and isolating boxes."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, isqrt, prod
import json
from pathlib import Path

from flint import fmpq, fmpq_mat

F = fmpq


def amplitudes(n, k, parity=None, time_reversal=False):
    """Map real variables to binomial-scaled complex Dicke amplitudes."""
    if time_reversal and n % 2:
        raise ValueError('This real parametrization of time reversal requires even N')
    if time_reversal and parity is None:
        raise ValueError('Time-reversal witnesses here also specify parity')
    entries, positions = {}, []
    scale = [isqrt(comb(n, r)) for r in range(n+1)]
    for column in range(k):
        for r in range(n+1):
            if parity is not None and r % 2 != parity[column]:
                continue
            if time_reversal and r > n-r:
                continue
            parts = (r % 2,) if time_reversal and 2*r == n else (0, 1)
            for part in parts:
                i = len(positions)
                positions.append((r, column, part))
                entries[r, column, part] = (i, 1)
                if time_reversal and 2*r != n:
                    entries[n-r, column, part] = (i, (-1)**(r+part))
    return entries, positions, scale


def witness_amplitudes(record):
    """Expand the coefficient parametrization declared in a certificate."""
    n, k = record['n'], record['k']
    parity = record.get('parity')
    time_reversal = record.get('timeReversal', False)
    if not record.get('kramersPair', False):
        return amplitudes(n, k, parity, time_reversal)

    if n % 2 != 1 or k != 2 or parity is not None or time_reversal:
        raise ValueError('A Kramers-pair record requires an odd N and two unrestricted columns')
    # The first column is unrestricted. The second is its time reverse.
    entries, positions, scale = amplitudes(n, 1)
    for i, (r, _, part) in enumerate(positions):
        target = n-r
        entries[target, 1, part] = (i, (-1)**(target+part))
    return entries, positions, scale


def equations(n, t, k, entries, scale):
    """All real polynomial equations for the Gram matrix and spin compressions."""
    ans = []
    for q in range(t+1):
        for p in range(t-q+1):
            weights = [
                F(comb(n,r)*prod(n-r-a for a in range(q)),scale[r]*scale[r+q])
                * (F(comb(r,p)) - (F(comb(n,p),p+1) if q == 0 and p else F(0)))
                for r in range(n-q+1)
            ]
            norm = max(map(abs, weights))
            for a,b in product(range(k),repeat=2):
                if q==0 and a>b:
                    continue
                re,im=defaultdict(F),defaultdict(F)
                if q==0 and p==0 and a==b:
                    re[-1,-1]=-1/norm
                for r,w in enumerate(weights):
                    if not w:
                        continue
                    for pa,pb in product(range(2),repeat=2):
                        v=entries.get((r,a,pa))
                        u=entries.get((r+q,b,pb))
                        if v is None or u is None:
                            continue
                        i,si=v
                        j,sj=u
                        sign = -1 if pa==1 and pb==0 else 1
                        poly = re if pa==pb else im
                        poly[tuple(sorted((i,j)))]+=sign*si*sj*w/norm
                ans.extend({term:c for term,c in f.items() if c} for f in (re,im))
    return [poly for poly in ans if poly]


def reduced_equations(n, t, k, entries, scale):
    """Expand all cross reductions directly using normalized Dicke splitting."""
    ans = []
    for a,b,i,j in product(range(k),range(k),range(t+1),range(t+1)):
        re,im=defaultdict(F),defaultdict(F)
        # Clear the overall factor sqrt(binom(t,i)*binom(t,j)).
        if a==b and i==j:
            re[-1,-1]=-F(1,(t+1)*comb(t,i))
        for r in range(n-t+1):
            w=F(comb(n-t,r),scale[r+i]*scale[r+j])
            for pa,pb in product(range(2),repeat=2):
                v=entries.get((r+i,a,pa))
                u=entries.get((r+j,b,pb))
                if v is None or u is None:
                    continue
                x,sx=v
                y,sy=u
                # The second factor is complex conjugated.
                sign=-1 if pa==0 and pb==1 else 1
                poly=re if pa==pb else im
                poly[tuple(sorted((x,y)))]+=sign*sx*sy*w
        ans.extend({term:c for term,c in f.items() if c} for f in (re,im))
    return ans


def independent_rows(polys, reduced, selected):
    chosen=[polys[i] for i in selected]
    full=chosen+polys+reduced
    monomials=sorted({m for f in full for m in f})
    A=fmpq_mat([[f.get(m,0) for f in full] for m in monomials])
    B=fmpq_mat([[f.get(m,0) for f in chosen] for m in monomials])
    if A.rref()[1] != len(selected) or B.rref()[1] != len(selected):
        raise ArithmeticError('Selected equations do not span every cross reduction')


def evaluate(polys, x, sel):
    lookup={j:i for i,j in enumerate(sel)}
    J=[]
    y=[]
    variation=[]
    for f in polys:
        vals=[F(0)]*len(sel)
        higher=[F(0)]*len(sel)
        b=F(0)
        for (i,j),a in f.items():
            b+=a if i==-1 else a*x[i]*x[j]
            if i in lookup:
                vals[lookup[i]]+=a*x[j]
                if j in lookup:
                    higher[lookup[i]]+=abs(a)
            if j in lookup:
                vals[lookup[j]]+=a*x[i]
                if i in lookup:
                    higher[lookup[j]]+=abs(a)
        J.append(vals)
        y.append([b])
        variation.append(sum(higher))
    return fmpq_mat(J), fmpq_mat(y), fmpq_mat([[v] for v in variation])


def check_full_pure_bands(n, t):
    """Check individual reduction bands by interpolation on Dicke indices."""
    for q in range(t+1):
        for i in range(t+1-q):
            def factor(r):
                numerator=comb(n-t,r-i) if 0<=r-i<=n-t else 0
                return F(numerator,comb(n,r)*prod(n-r-a for a in range(q)))
            values=[factor(r) for r in range(t-q+1)]
            coefficients=[]
            while values:
                coefficients.append(values[0])
                values=[b-a for a,b in zip(values,values[1:])]
            for r in range(n-q+1):
                if factor(r)!=sum(c*comb(r,p) for p,c in enumerate(coefficients)):
                    raise ArithmeticError('Cross reduction exceeds the checked spin-band degree')
            if q==0:
                uniform=sum(c*F(comb(n,p),p+1) for p,c in enumerate(coefficients))
                if uniform!=F(1,(t+1)*comb(t,i)):
                    raise ArithmeticError('Incorrect trace for the diagonal reduction')

def check(record):
    n,t,k=(record[label] for label in ('n','t','k'))
    entries,positions,scale=witness_amplitudes(record)
    polys=equations(n,t,k,entries,scale)
    sel=record['variables']
    selected=record['equations']
    x=[F(v,record['denominator']) for v in record['center']]
    radius=F(record['radius'])
    if len(x)!=len(positions) or not 0 < radius or len(sel)!=len(selected) or len(set(sel))!=len(sel):
        raise ValueError('Invalid isolating-box dimensions')
    if any(not 0<=i<len(x) for i in sel) or any(not 0<=i<len(polys) for i in selected):
        raise ValueError('Index out of bounds')
    if k==1 and record.get('parity') is None and set(selected)==set(range(len(polys))):
        check_full_pure_bands(n,t)
    else:
        independent_rows(polys,reduced_equations(n,t,k,entries,scale),selected)
    J,y,var=evaluate([polys[i] for i in selected],x,sel)
    inverse=fmpq_mat([[F(x,record['inverseDenominator']) for x in row] for row in record['inverse']])
    product_at_center=inverse*J
    error=fmpq_mat([[sum(abs(int(i==j)-product_at_center[i,j]) for j in range(len(sel)))] for i in range(len(sel))])
    correction=inverse*y
    inv_abs=fmpq_mat([[abs(inverse[i,j]) for j in range(len(sel))] for i in range(len(sel))])
    residual=max(abs(correction[i,0]) for i in range(len(sel)))
    derivative_bound=error+inv_abs*var*radius
    contraction=max(derivative_bound[i,0] for i in range(len(sel)))
    if contraction>=1 or residual + contraction*radius >= radius:
        raise ArithmeticError('No verified strict contraction into the box')
    print(f'N={n}, t={t}, k={k}: {len(polys)} equations, {len(sel)} independent, '
          f'correction <= {float(Fraction(str(residual))):.3g}, '
          f'contraction <= {float(Fraction(str(contraction))):.3g}, exact.')
    return n,t,k


def verify_file(path=None):
    if path is None:
        path=Path(__file__).with_name('witnesses.json')
    return {check(record) for record in json.loads(path.read_text())}


if __name__=='__main__':
    verify_file()
