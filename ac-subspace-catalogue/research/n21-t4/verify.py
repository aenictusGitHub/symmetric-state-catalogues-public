"""Verify a four-copy exclusion of fourth-order AC planes on 21 qubits."""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import hashlib
import runpy
import json
from pathlib import Path
import time

from flint import arb, arb_mat, ctx, fmpq
import numpy as np


HERE = Path(__file__).resolve().parent
ANGULAR = HERE.parents[2] / 'anticoherent-state-catalogue/research/n27-n30/n29-t7'


def load_angular_code(directory):
    angular = runpy.run_path(str(directory/'angular.py'))
    racah = runpy.run_path(str(directory/'validated_bootstrap.py'))
    return angular['cg_ball'], angular['rank_tensor'], racah['sixj_ball']


def contraction_coefficient(cg, diagonal, n, J, S, T, ell):
    # Evaluate at the largest magnetic weight in the smaller spin.
    normalizer=abs(cg(S,T,2*ell,S,-S))
    if not normalizer>0:
        raise ArithmeticError('Could not enclose a nonzero reduced coefficient')
    total=sum(diagonal[i]*cg(n,S,J,2*i-n,S)*cg(n,T,J,2*i-n,S)
              for i in range(n+1))
    return total/(arb(J+1).sqrt()*normalizer)


def verify_witness():
    n,t=21,4
    denominator=16*663
    # Squared normalized Dicke amplitudes. The only occupied gap of size
    # at most four is the band q=4.
    numerators={0:915,4:13**2*14,8:17**2*7,13:17**2*7,17:13**2*14,21:915}
    from math import comb
    from fractions import Fraction
    assert sum(numerators.values())==denominator
    for a in range(t+1):
        diagonal=sum((Fraction(numerators[r]*comb(t,a)*comb(n-t,r-a),denominator*comb(n,r))
                      for r in numerators if 0<=r-a<=n-t),Fraction(0))
        assert diagonal==Fraction(1,t+1)
    pairs=[(r,r+4) for r in numerators if r+4 in numerators]
    assert pairs==[(0,4),(4,8),(13,17),(17,21)]
    for (r,s),(u,v) in zip(pairs,reversed(pairs)):
        assert (u,v)==(n-s,n-r)
        assert Fraction(comb(n-t,r)**2*numerators[r]*numerators[s],comb(n,r)*comb(n,s))==Fraction(
            comb(n-t,u)**2*numerators[u]*numerators[v],comb(n,u)*comb(n,v))
        assert (17 in (r,s))!=(17 in (u,v))
    return True


def minimum_pivot(matrix):
    """Validate positivity by a dyadic congruence and strict diagonal dominance."""
    mid=np.array([[float(matrix[i,j].mid()) for j in range(matrix.ncols())]
                  for i in range(matrix.nrows())])
    value,rotation=np.linalg.eigh((mid+mid.T)/2)
    if value[0]<=0:
        raise ArithmeticError(f'Candidate is not positive ({value[0]})')
    transform=arb_mat((rotation/np.sqrt(value)).tolist())
    # Every float in the congruence is interpreted as an exact dyadic.
    B=transform.transpose()*matrix*transform
    margin=min((B[i,i]-sum(abs(B[i,j]) for j in range(B.ncols()) if i!=j)).lower()
               for i in range(B.nrows()))
    if not margin>0:
        raise ArithmeticError('No verified strict diagonal dominance')
    # Positive definiteness of the square congruence also proves its
    # transform is invertible, so no numerical rank premise is required.
    return margin,float(value[0])


def verify(certificate,angular):
    start=time.monotonic()
    cg,rank_tensor,sixj=load_angular_code(angular)
    ctx.prec=160
    raw=certificate.read_bytes()
    d=json.loads(raw)
    n,t,k=(d[key] for key in ('n','t','excludedDimension'))
    if (n,t,k)!=(21,4,2):
        raise ValueError('This certificate is for 21 qubits at order four')
    denominator=d['multiplierDenominator']
    penalty=d['penalty']
    assert isinstance(denominator,int) and denominator>0 and isinstance(penalty,int) and penalty>0
    P=[p for p in range(0,2*n+1,2) if (n-p//2)%2]
    low=[(S,p) for S in range(n%2,3*n+1,2) for p in P if abs(n-p)<=S<=n+p]
    D={}
    for ell,S,p,T,q,x in d['multipliers']:
        if not (1<=ell<=t and (S,p) in low and (T,q) in low and (S,p)<=(T,q)
                and abs(S-T)<=2*ell<=S+T and isinstance(x,int)):
            raise ValueError('Invalid contraction multiplier')
        key=(ell,(S,p),(T,q))
        if key in D:
            raise ValueError('Duplicate contraction multiplier')
        D[key]=arb(fmpq(x,denominator))
    diagonals={ell:rank_tensor(n,ell) for ell in range(1,t+1)}

    @lru_cache(None)
    def contraction(J,S,T,ell):
        return contraction_coefficient(cg,diagonals[ell],n,J,S,T,ell)

    words=defaultdict(list)
    for word in combinations(range(n+1),4):
        words[2*sum(word)-4*n].append(word)
    multiplets=[]
    dim=0
    ambient_dimension=0
    penalty_scale=arb(8)/arb(24).sqrt()
    for J in range(0,4*n+1,2):
        pairs=[(p,q) for p in P for q in P if abs(p-q)<=J<=p+q]
        symmetric=[(p,q) for p,q in pairs if p<q or p==q and J%4==0]
        if not symmetric:
            continue
        ambient_dimension+=(J+1)*len(symmetric)
        def phase(p,q):
            return (-1)**((p+q-J)//2)
        lookup={pq:i for i,pq in enumerate(pairs)}
        K=arb_mat(len(pairs),len(symmetric))
        for i,(p,q) in enumerate(symmetric):
            K[lookup[p,q],i]=1 if p==q else 1/arb(2).sqrt()
            if p!=q:
                K[lookup[q,p],i]=phase(p,q)/arb(2).sqrt()
        wedge_dimension=len(words[J])-len(words[J+2])
        young_dimension=len(symmetric)-wedge_dimension
        if young_dimension<0:
            raise ArithmeticError('Inconsistent spin multiplicity')
        dim+=(J+1)*young_dimension
        indices=[(S,q) for S,q in low if abs(n-S)<=J<=n+S]
        R=arb_mat(len(indices),len(pairs))
        for a,(S,q) in enumerate(indices):
            for b,(p,q_b) in enumerate(pairs):
                if q==q_b:
                    R[a,b]=(-1)**((2*n+q+J)//2)*arb((p+1)*(S+1)).sqrt()*sixj(n,n,p,q,J,S)
        C=R*K
        index={key:i for i,key in enumerate(indices)}
        W=arb_mat(len(indices),len(indices))
        for (ell,left,right),weight in D.items():
            if left in index and right in index:
                i,j=index[left],index[right]
                c=contraction(J,left[0],right[0],ell)*weight
                W[i,j]+=c if i==j else c/2
                if i!=j:
                    W[j,i]+=c/2
        # The alternating four-body highest-weight overlap in the pair basis.
        F=arb_mat(len(words[J]),len(symmetric))
        def amplitude(p,q,a,b,c,d):
            m1,m2=2*(a+b-n),2*(c+d-n)
            return cg(n,n,p,2*a-n,2*b-n)*cg(n,n,q,2*c-n,2*d-n)*cg(p,q,J,m1,m2)
        for i,(a,b,c,d) in enumerate(words[J]):
            for h,(p,q) in enumerate(symmetric):
                overlap=amplitude(p,q,a,b,c,d)-amplitude(p,q,a,c,b,d)+amplitude(p,q,a,d,b,c)
                if p!=q:
                    swapped=amplitude(q,p,a,b,c,d)-amplitude(q,p,a,c,b,d)+amplitude(q,p,a,d,b,c)
                    overlap=(overlap+phase(p,q)*swapped)/arb(2).sqrt()
                F[i,h]=penalty_scale*overlap
        Z=C.transpose()*W*C+penalty*(F.transpose()*F)
        lower,estimate=minimum_pivot(Z)
        multiplets.append(dict(twiceSpin=J,symmetricPairDimension=len(symmetric),
                               youngDimension=young_dimension,verifiedCongruenceMargin=str(lower.fmpq()),
                               estimatedUnscaledMinimumEigenvalue=estimate))
        print(f'spin {J}/2, dimension {len(symmetric)}, verified congruence margin {float(lower):.12g}',
              flush=True)
    pair_dimension=n*(n+1)//2
    if ambient_dimension!=pair_dimension*(pair_dimension+1)//2:
        raise ArithmeticError('Incomplete symmetric pair decomposition')
    if dim!=(n+1)**2*((n+1)**2-1)//12:
        raise ArithmeticError('Incomplete Young decomposition')
    return dict(passed=True,n=n,t=t,excludedDimension=k,youngDimension=dim,
                symmetricPairDimension=ambient_dimension,
                strictPositiveBlocks=len(multiplets),multipliers=len(D),penalty=penalty,
                precisionBits=ctx.prec,certificateSHA256=hashlib.sha256(raw).hexdigest(),
                exactWitnessVerified=verify_witness(),blocks=multiplets,elapsedSeconds=time.monotonic()-start)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificate',type=Path,default=Path(__file__).with_name('certificate.json'))
    parser.add_argument('--angular',type=Path,default=ANGULAR)
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    report=verify(args.certificate,args.angular)
    if args.report:
        args.report.write_text(json.dumps(report,indent=2)+'\n')
    print('Exact exclusion verified:',len(report['blocks']),'positive blocks.')
