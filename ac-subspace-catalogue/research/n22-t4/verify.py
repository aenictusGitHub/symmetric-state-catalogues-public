"""Rigorous check of the 22-qubit order-four exclusion. NumPy, python-flint."""
from functools import lru_cache
from math import factorial as fac, prod
from pathlib import Path
from fractions import Fraction
from math import comb
import hashlib
import json
import sys
import numpy as np
from flint import ctx, arb, arb_mat

ctx.prec = 112
N = 22
archive = np.load(Path(__file__).with_name("dual.npz"), allow_pickle=False)
data = {(int(a), int(b)): archive[key] for key in archive.files
        if "_" in key for a,b in [key.split("_")]}

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

@lru_cache(None)
def six(a,b,c,d,e,f):
    """Wigner 6j, doubled spins. The signed sum is an integer."""
    triangles = [(a,b,c),(a,e,f),(d,b,f),(d,e,c)]
    if any((x+y+z)%2 or not abs(x-y)<=z<=x+y for x,y,z in triangles):
        return arb(0)
    A = [(x+y+z)//2 for x,y,z in triangles]
    B = [(a+b+d+e)//2,(a+c+d+f)//2,(b+c+e+f)//2]
    num = prod(fac(h-x)*fac(h-y)*fac(h-z) for (x,y,z),h in zip(triangles,A))
    den = prod(fac(h+1) for h in A)
    z = sum((-1)**i * (fac(i+1)//(prod(fac(i-h) for h in A)*prod(fac(h-i) for h in B)))
            for i in range(max(A),min(B)+1))
    return z*(arb(num)/den).sqrt()

def admissible(j,s):
    return abs(N-s)<=j<=N+s

def identity(d):
    return arb_mat(np.eye(d,dtype=int).tolist())

def orthonormalize(A):
    """Enclose A(A' A)^(-1/2) by three terms and an entrywise tail."""
    I = identity(A.ncols())
    R = I - A.transpose()*A
    bound = arb(2)**-33
    check(all(sum(abs(x) for x in row) < bound for row in R.tolist()), "Gram")
    # ||R||_2 <= ||R||_infty (symmetric). Binomial coefficients are <= 1.
    err = arb(0, 2*bound**3)
    B = I + R/2 + (R*R)*3/8
    return A * arb_mat([[x+err for x in row] for row in B.tolist()])

def floating(A):
    return np.array([[float(x.mid()) for x in row] for row in A.tolist()])

def exchange(j, left, right):
    """Compress (12) in the two paths with common grandparent.
    Each path dictionary contains (spins q per row, parent isometry)."""
    blocks = []
    for s,(qs,L) in sorted(left.items()):
        if not admissible(j,s):
            continue
        rows = [[] for _ in range(L.ncols())]
        lt = L.transpose()
        for t,(qt,R) in sorted(right.items()):
            if not admissible(j,t):
                continue
            scale = (-1)**((t-s)//2)*arb((s+1)*(t+1)).sqrt()
            # Rows with the same q are ordered by the same multiplicity label.
            rr = R.tolist()
            table = {}
            for q,row in zip(qt,rr):
                table.setdefault(q,[]).append(row)
            cols = []
            for q in qs:
                if q in table:
                    c = scale*six(N,q,s,N,j,t)
                    cols.append([c*x for x in table[q].pop(0)])
                else:
                    cols.append([0]*R.ncols())
            for row,part in zip(rows,(lt*arb_mat(cols)).tolist()):
                row.extend(part)
        blocks.extend(rows)
    return arb_mat(blocks)

def parents():
    H = {11: {s:([N],identity(1)) for s in range(2,2*N,4)}}
    for shape,mu,ev,others,total in [
            (21,11,arb(1)/2,[-1],4048),
            (22,21,-1,[1,-arb(1)/3],23276),
            (31,21,1,[-1,-arb(1)/3],37950)]:
        path = H[mu]
        H[shape] = {}
        for tag,j in sorted(data):
            if tag!=shape:
                continue
            check(j>=0 and j%2==0, "spin")
            q = [s for s,(_,G) in sorted(path.items()) if admissible(j,s)
                 for _ in range(G.ncols())]
            Y = arb_mat(data[tag,j].tolist())/(2**46)
            check(len(q)==Y.nrows(), "rows")
            S = exchange(j,path,path)
            for w in others:
                Y = (S*Y - Y*w)/(ev-w)
            H[shape][j] = (q,orthonormalize(Y))
        size = sum((j+1)*G.ncols() for j,(_,G) in H[shape].items())
        check(size==total,"incomplete parent")
        print("Verified parent",shape,size,flush=True)
    return H[22],H[31]

def weights(dims,spins):
    a = archive["dual"]
    check(a.dtype.kind=="i", "integer weights")
    pos = 0
    M = {}
    for s,m in dims.items():
        for t,p in dims.items():
            if s>t or t-s>8 or not any(admissible(j,s) and admissible(j,t) for j in spins):
                continue
            for ell in range(max(1,(t-s)//2),min(4,(t+s)//2)+1):
                M[s,t,ell] = arb_mat(m,p,a[pos:pos+m*p].tolist())
                pos += m*p
    check(pos==len(a)==1374987, "weights")
    return M

def block(j,A,B,M,dims,d):
    # Eigensolver proposes columns only. Project onto the +1/2 eigenspace.
    R = exchange(j,A,A)
    _,U = np.linalg.eigh(floating(R))
    Y = arb_mat(U[:,-d:].tolist())
    H = R*Y + Y/2
    G = (exchange(j,B,A)*H)*2/arb(3).sqrt()
    rows = []
    for path,X in [(A,H),(B,G)]:
        ss = [s for s,(_,F) in sorted(path.items()) if admissible(j,s)
              for _ in range(F.ncols())]
        check(len(ss)==X.nrows(),"stack")
        rows.extend(zip(ss,X.tolist()))
    rows.sort(key=lambda x:x[0])
    E = arb_mat([r for s,r in rows])
    ix = {}
    k = 0
    for s,m in dims.items():
        if admissible(j,s):
            ix[s] = k
            k += m
    check(k==len(rows),"weight dimension")
    W = [[0]*k for _ in range(k)]
    for s in ix:
        for t in ix:
            if t<s or t-s>8:
                continue
            D = arb_mat(dims[s],dims[t])
            for ell in range(max(1,(t-s)//2),min(4,(t+s)//2)+1):
                f = (-1)**((N+t+j)//2)*arb(2*ell+1).sqrt()*six(N,N,2*ell,s,t,j)
                D += M[s,t,ell]*f
            for u,row in enumerate(D.tolist(),ix[s]):
                for v,x in enumerate(row,ix[t]):
                    if u<=v:
                        W[u][v] = W[v][u] = x
    Z = E.transpose()*(arb_mat(W)*E)/(2**18)
    # Floating Cholesky is a proposal only. Require Z-LL' > I/64.
    C = np.linalg.cholesky(floating(Z)-np.eye(d)/32)
    L = arb_mat(C.tolist())
    R = Z - L*L.transpose()
    check(R.nrows()==R.ncols()==d and all(
        r[i] > arb(1)/64 + sum(abs(x) for b,x in enumerate(r) if b!=i)
        for i,r in enumerate(R.tolist())), ("positivity",j))
    print("J =",j,"multiplicity =",d,"verified > 1/64",flush=True)

def attainment():
    # The five Dicke indices are separated by 5, so all off-diagonals vanish.
    numerators = {1:99, 6:154, 11:119, 16:154, 21:99}
    check(sum(numerators.values())==625, "normalization")
    for a in range(5):
        val = sum(Fraction(p*comb(4,a)*comb(18,r-a),625*comb(N,r))
                  for r,p in numerators.items() if 0<=r-a<=18)
        check(val==Fraction(1,5), "four-body marginal")

def main():
    attainment()
    A,B = parents()
    dims = {s:sum(path[s][1].ncols() for path in (A,B) if s in path)
            for s in sorted(set(A)|set(B))}
    spins = {j:int(data[tag,j].item()) for tag,j in sorted(data) if tag==32}
    check(all(j>=0 and j%2==0 and d>0 for j,d in spins.items()),"spins")
    M = weights(dims,spins)
    for j,d in spins.items():
        block(j,A,B,M,dims,d)
    check(sum((j+1)*d for j,d in spins.items())==290950, "incomplete shape")
    if "--report" in sys.argv:
        report = dict(passed=True, exactWitnessVerified=True, N=22, t=4, maximum=1,
                      shape=[3,2], precisionBits=ctx.prec, strictPositiveBlocks=len(spins),
                      blockSizesByDoubledSpin=spins, totalDimension=290950,
                      strictLowerBoundInTestCoordinates="1/64",
                      certificateSHA256=hashlib.sha256(Path(__file__).with_name("dual.npz").read_bytes()).hexdigest())
        Path(__file__).with_name("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS",len(spins),"blocks,",sum(spins.values()),"columns, dimension 290950")

if __name__=="__main__":
    main()
