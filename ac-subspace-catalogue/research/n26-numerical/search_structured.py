"""Follow-up searches from constrained supports and from lower-order codes."""
import argparse
import importlib.util
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

catalogue = Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('search',catalogue/'research/n21-24-numerical/t34/search.py')
search=importlib.util.module_from_spec(spec);spec.loader.exec_module(search)

def candidates(t,k,reference_basis,catalogue_data):
    n=26
    rng=np.random.default_rng(3492+t)
    table=json.loads(catalogue_data.read_text())
    for r in table['subspaces']:
        if r['n'] not in (24,25,26) or r['dimension']<k-1 or not t-1<=r['t']<=t+1:
            continue
        X=np.array([[complex(*x) for x in v['coefficients']] for v in r['basis']]).T
        for pad in range(n-r['n']+1):
            B=np.zeros((n+1,k),complex)
            B[pad:pad+len(X),:min(k,r['dimension'])]=X[:,:k]
            if r['dimension']<k:
                B[:,-1]=rng.normal(size=n+1)+1j*rng.normal(size=n+1)
            yield f"{r['id']} pad {pad}", np.linalg.qr(B)[0], None
    if t==5:
        r=json.loads(reference_basis.read_text())
        Z=np.array([[complex(*x) for x in v] for v in r['bestBasis']]).T
        for i in range(25):
            B=Z if i==0 else Z+rng.uniform(0.01,.22)*(rng.normal(size=Z.shape)+1j*rng.normal(size=Z.shape))/np.sqrt(n+1)
            yield f'perturb order-four plane {i}',np.linalg.qr(B)[0],None
    # Allocation of basis vectors to the eigenspaces of a z rotation.
    for q in (2,3) if t==2 else (2,3,4,5,6):
        for A in itertools.combinations_with_replacement(range(q),k):
            if k>2 and max(A.count(a) for a in set(A))>4:
                continue
            mask=np.arange(n+1)[:,None]%q==np.array(A)[None,:]
            for i in range(5 if q==2 and t==2 else 2):
                B=np.zeros((n+1,k),complex)
                for a in set(A):
                    ri=np.flatnonzero(mask[:,A.index(a)])
                    ci=np.flatnonzero(np.array(A)==a)
                    B[np.ix_(ri,ci)]=np.linalg.qr(rng.normal(size=(len(ri),len(ci)))+1j*rng.normal(size=(len(ri),len(ci))))[0]
                yield f'cyclic order {q}, residues {A}, start {i}', B, mask

def run(t,k,reference_basis,catalogue_data,output):
    report={'n':26,'t':t,'dimension':k,'method':'Continuation and cyclic-support complex least squares with normalized-Dicke cross-reduction verification.','attempts':[]}
    best=float('inf')
    for name,B,mask in candidates(t,k,reference_basis,catalogue_data):
        fun,jac,unpack,coords=search.problem(26,t,k,mask)
        x=coords(B); nonzero=np.max(abs(jac(x)),axis=1)>1e-14
        sol=least_squares(lambda v:fun(v)[nonzero],x,jac=lambda v:jac(v)[nonzero],
                          ftol=2e-12,gtol=2e-12,xtol=2e-12,max_nfev=300,
                          method='lm' if sum(nonzero)>=len(x) else 'trf')
        Q,c=search.independent_check(unpack(sol.x),26,t)
        err=c['maxCrossReductionFrobenius']
        report['attempts'].append({'seedName':name,'nfev':sol.nfev,'residualL2':float(np.linalg.norm(fun(sol.x))),**c})
        if err<best:
            best=err
            report.update(bestSeed=name,maxCrossReductionFrobenius=best,found=best<1e-10,
                          bestBasis=[[[z.real,z.imag] for z in col] for col in Q.T])
            print(t,len(report['attempts']),name,err,flush=True)
        output.write_text(json.dumps(report,indent=2)+'\n')
        if best<1e-12:
            break

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('t',type=int)
    p.add_argument('k',type=int)
    p.add_argument('--reference-basis',type=Path,default=Path(__file__).with_name('n26-t4-k2.json'))
    p.add_argument('--catalogue-data',type=Path,default=catalogue/'data/catalogue.json')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    run(a.t,a.k,a.reference_basis,a.catalogue_data,a.output)
