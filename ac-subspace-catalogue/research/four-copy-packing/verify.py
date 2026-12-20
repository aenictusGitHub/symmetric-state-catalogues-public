"""Rigorous four-copy exclusion of AC planes. Python 3, python-flint, NumPy."""
import argparse
import hashlib
import json
import runpy
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from flint import arb, arb_mat, ctx
import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent/'n21-t4/verify.py'))
_, _, sixj = prior['load_angular_code'](prior['ANGULAR'])
ctx.prec = 100


def verify(file):
    with np.load(file, allow_pickle=False) as data:
        n, t, power = map(int, (data['n'], data['t'], data['power']))
        coefficients = data['numerators']
    if (file.name != f'weights-{n}-{t}.npz' or coefficients.dtype != np.int32
            or coefficients.ndim != 1 or not 1 <= t < n or not 0 <= power <= 50):
        raise ValueError('Certificate header')
    P = [p for p in range(0, 2*n+1, 2) if (n-p//2)%2]
    low = [(S,q) for S in range(n%2,3*n+1,2) for q in P if abs(n-q)<=S<=n+q]
    weights = defaultdict(list)
    seq = iter(coefficients.tolist())
    for i,(S,p) in enumerate(low):
        for k in range(i,len(low)):
            T,q = low[k]
            if T-S > 2*t:
                break
            terms = [(ell, next(seq)) for ell in range(max(1,(T-S)//2),min(t,(T+S)//2)+1)]
            if terms:
                weights[S,T].append((i,k,[(ell,x) for ell,x in terms if x]))
    if next(seq,None) is not None:
        raise ValueError('Trailing multipliers')
    blocks = []
    dimension = 0
    @lru_cache(None)
    def swap(S,q,r):
        return (-1)**n * arb((q+1)*(r+1)).sqrt() * sixj(n,n,q,n,S,r)
    for J in range(0,4*n+1,2):
        pairs = [(p,q) for p in P for q in P if abs(p-q)<=J<=p+q
                 and (p<q or p==q and J%4==0)]
        if not pairs:
            continue
        d = len(pairs)
        dimension += (J+1)*d
        indices = [i for i,(S,q) in enumerate(low) if abs(n-S)<=J<=n+S]
        ix = {i:j for j,i in enumerate(indices)}
        by_spin, by_pair = defaultdict(list), defaultdict(list)
        for a,i in enumerate(indices):
            S,q = low[i]
            by_spin[S].append((a,q))
            by_pair[q].append((a,S))
        m = len(indices)
        C = arb_mat(m,d)
        h = 1/arb(2).sqrt()
        for b,(p,q) in enumerate(pairs):
            orientations = [(p,q,1)] if p==q else [(p,q,h),(q,p,(-1)**((p+q-J)//2)*h)]
            for u,v,scale in orientations:
                for a,S in by_pair[v]:
                    C[a,b] = scale*(-1)**((2*n+v+J)//2)*arb((u+1)*(S+1)).sqrt()*sixj(n,n,u,v,J,S)
        U = arb_mat(m,m)
        for S,rows in by_spin.items():
            for a,q in rows:
                for b,r in rows:
                    U[a,b] = swap(S,q,r)
        W = arb_mat(m,m)
        for (S,T),terms in weights.items():
            if S not in by_spin or T not in by_spin:
                continue
            scale = (-1)**((n+T+J)//2)*arb(J+1).sqrt()/(2**(power+1))
            coeff = {ell:scale*sixj(n,n,2*ell,S,T,J)
                     for ell in range(max(1,(T-S)//2),min(t,(S+T)//2)+1)}
            for i,k,entry in terms:
                a,b = ix[i],ix[k]
                value = sum(coeff[ell]*x for ell,x in entry)
                W[a,b] = W[b,a] = 2*value if a==b else value
        I = arb_mat(d,d)
        for a in range(d):
            I[a,a] = 1
        A = (I-2*(C.transpose()*U*C))/3
        Y = I-A
        H = C*Y
        Z = H.transpose()*W*H + A
        lower,estimate = prior['minimum_pivot'](Z)
        blocks.append(dict(twiceSpin=J,dimension=d,verifiedMargin=str(lower.fmpq()),
                           estimatedMinimumEigenvalue=estimate))
        print(n,t,J,d,float(lower),estimate,flush=True)
        sixj.cache_clear()
    D = n*(n+1)//2
    if dimension != D*(D+1)//2:
        raise ArithmeticError('Incomplete spin decomposition')
    return dict(n=n,t=t,excludedDimension=2,passed=True,strictPositiveBlocks=len(blocks),
                symmetricPairDimension=dimension,multipliers=len(coefficients),
                certificateSHA256=hashlib.sha256(file.read_bytes()).hexdigest(),blocks=blocks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sizes',nargs='*',type=int)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    reports = [verify(f) for f in sorted(HERE.glob('weights-*.npz'))
               if not args.sizes or int(f.stem.split('-')[1]) in args.sizes]
    if not reports or set(args.sizes)-{r['n'] for r in reports}:
        raise ValueError('Missing certificate')
    if args.output:
        args.output.write_text(json.dumps(reports,indent=2)+'\n')
