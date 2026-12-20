"""Constrained searches followed by unrestricted refinement."""
import argparse
import os
import sys
import json
from itertools import combinations_with_replacement
from pathlib import Path
for setting in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(setting,'1')

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0,str(Path(__file__).resolve().parent/'t34'))
from search import problem, independent_check

def theta(B):
    return (-1)**np.arange(len(B))[:,None]*B[::-1].conj()

def embeddings(n,k):
    d=n+1
    for q in (1,2,3,4,5,6):
        for residues in combinations_with_replacement(range(q),k if n%2==0 else 1):
            if n%2 and k!=2:
                continue
            generators=[]
            for j,a in enumerate(residues):
                if n%2==0 and (n-a)%q!=a:
                    break
                for r in range(a,d,q):
                    for z in (1,1j):
                        x=np.zeros((d,k),complex)
                        x[r,j]=z
                        if n%2==0:
                            x=(x+theta(x))/2
                        else:
                            x[:,1]=theta(x)[:,0]
                        generators.append(x)
            else:
                D=np.array(generators).reshape(len(generators),-1)
                A=np.r_[D.real.T,D.imag.T]
                u,s,_=np.linalg.svd(A,full_matrices=False)
                yield f'Theta cyclic {q} {residues}',u[:,s>1.e-10]
    # Real bases can also occur when the projector lacks time-reversal symmetry.
    for q in (1,2,3,4,5):
        for residues in combinations_with_replacement(range(q),k):
            mask=np.arange(d)[:,None]%q==np.array(residues)[None,:]
            if any(sum(mask[:,j])<residues.count(a) for j,a in enumerate(residues)):
                continue
            A=np.eye(2*d*k)[:,np.flatnonzero(mask)]
            yield f'real cyclic {q} {residues}',A

def run(n,t,k,out):
    out.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(413*n+17*t+k)
    f,j,unpack,coords=problem(n,t,k)
    best=np.inf
    attempts=[]
    for label,A in embeddings(n,k):
        test=j(A@rng.normal(size=A.shape[1]))@A
        keep=np.max(abs(test),axis=1)>1.e-10
        if not any(keep):
            continue
        def fun(x):return f(A@x)[keep]
        def jac(x):return j(A@x)[keep]@A
        local=np.inf
        for restart in range(24 if label.startswith('Theta cyclic 1') else 4 if A.shape[1]>15 else 2):
            B=rng.normal(size=A.shape[1]); B*=np.sqrt(k)/np.linalg.norm(B)
            sol=least_squares(fun,B,jac=jac,max_nfev=240,gtol=4e-12,ftol=3e-12,xtol=3e-12,
                              method='lm' if sum(keep)>=len(B) else 'trf')
            if np.linalg.norm(sol.fun)<local:
                local=np.linalg.norm(sol.fun)
                start=A@sol.x
            if local<1e-11:
                break
        # The constrained solve may be used solely to initialize the full problem.
        if local>1e-11:
            trial=least_squares(f,start,jac=j,max_nfev=180,gtol=4e-12,ftol=3e-12,xtol=3e-12,
                                method='lm' if f(start).size>=start.size else 'trf')
            start=trial.x
        Q,check=independent_check(unpack(start),n,t)
        error=check['maxCrossReductionFrobenius']
        attempts.append({'family':label,'restarts':restart+1,'constrainedTensorResidualL2':local,**check})
        if error<best:
            best=error
            report={'n':n,'t':t,'dimension':k,'found':best<1e-10,'bestFamily':label,'bestTensorResidualL2':local,
                    'maxCrossReductionFrobenius':best,'bestBasis':np.stack((Q.T.real,Q.T.imag),axis=-1).tolist()}
            print(n,t,k,label,local,best,flush=True)
        report['attempts']=attempts
        (out/f'reversal-n{n}-t{t}-k{k}.json').write_text(json.dumps(report,indent=2)+'\n')
        if best<1e-12:
            break

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('n',type=int)
    cli.add_argument('t',type=int)
    cli.add_argument('k',type=int)
    cli.add_argument('--out',type=Path,required=True)
    run(**vars(cli.parse_args()))
