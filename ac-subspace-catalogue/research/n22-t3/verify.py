"""Rigorous check of the 22-qubit order-three exclusion. NumPy, python-flint."""
from functools import lru_cache
from math import factorial as fac, prod
from pathlib import Path
import numpy as np
from flint import ctx, arb, arb_mat

ctx.prec = 125
ctx.threads = 5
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
    """Enclose A(A' A)^(-1/2) by four terms and an entrywise tail."""
    I = identity(A.ncols())
    R = I - A.transpose()*A
    bound = arb(2)**-31
    check(all(sum(abs(x) for x in row) < bound for row in R.tolist()), "Gram")
    # ||R||_2 <= ||R||_infty (symmetric). Binomial coefficients are <= 1.
    err = arb(0, 2*bound**4)
    B = I + R/2 + (R*R)*3/8 + (R*R*R)*5/16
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
            (111,11,-1,[arb(1)/2],1771),
            (211,111,arb(1)/3,[-1],31878),
            (221,211,-1,[1,-arb(1)/4],244398)]:
        path = H[mu]
        H[shape] = {}
        for tag,j in sorted(data):
            if tag!=shape:
                continue
            check(j>=0 and j%2==0, "spin")
            q = [s for s,(_,G) in sorted(path.items()) if admissible(j,s)
                 for _ in range(G.ncols())]
            Y = arb_mat(data[tag,j].tolist())/(2**49)
            check(len(q)==Y.nrows(), "rows")
            S = exchange(j,path,path)
            for w in others:
                Y = (S*Y - Y*w)/(ev-w)
            H[shape][j] = (q,orthonormalize(Y))
        size = sum((j+1)*G.ncols() for j,(_,G) in H[shape].items())
        check(size==total,"incomplete parent")
        print("Verified parent",shape,size,flush=True)
    return H[221]

def weights(dims,spins):
    a = archive["dual"]
    check(a.dtype.kind=="i", "integer weights")
    pos = 0
    M = {}
    for s,m in dims.items():
        for t,p in dims.items():
            if s>t or t-s>6 or not any(admissible(j,s) and admissible(j,t) for j in spins):
                continue
            for ell in range(max(1,(t-s)//2),min(3,(t+s)//2)+1):
                M[s,t,ell] = a[pos:pos+m*p].reshape(m,p)
                pos += m*p
    check(pos==len(a)==11376193, "weights")
    return M

import sys,hashlib,json,runpy

def propose(j,A,ss,d):
    # Recreate an approximate frame. None of these floating operations is trusted.
    L = {}
    for s in ss:
        q,R = A[s]
        L[s] = floating(R)
    mat = []
    for s in ss:
        row = []
        for t in ss:
            qs,qt = A[s][0],A[t][0]
            common = set(qs)&set(qt)
            ids = [i for i,q in enumerate(qs) if q in common]
            idt = [i for i,q in enumerate(qt) if q in common]
            w = {q:float(six(N,q,s,N,j,t)) for q in common}
            c = (-1)**((t-s)//2)*np.sqrt((s+1)*(t+1))
            row.append((L[s][ids].T*(c*np.array([w[qs[i]] for i in ids])))@L[t][idt])
        mat.append(np.hstack(row))
    R = np.vstack(mat)
    Y = np.random.default_rng(42+j).standard_normal((len(R),d))
    for _ in range(2):
        Z = R@Y + Y/3
        Y = np.linalg.qr(R@Z-Z/2)[0]
    return Y

def block(j,A,M,dims,d):
    ss = [s for s in dims if admissible(j,s)]
    Y = propose(j,A,ss,d)
    check(Y.shape==(sum(dims[s] for s in ss),d),'seeds')
    Q = {}
    i = 0
    for s in ss:
        Q[s] = arb_mat(Y[i:i+dims[s]].tolist())
        i += dims[s]
    # Compute residual of compressed swap via each grandparent block.
    tables = {}
    for t in ss:
        q,G = A[t]
        tab = {}
        for u,row in zip(q,(G*Q[t]).tolist()):
            tab.setdefault(u,[]).append(row)
        for u,rows in tab.items():
            tables[t,u] = arb_mat(rows)
    residual = arb(0)
    for s in ss:
        qs,G = A[s]
        z = []
        for q in sorted(set(qs)):
            tot = sum((tables[t,q]*((-1)**((t-s)//2)*arb((s+1)*(t+1)).sqrt()*six(N,q,s,N,j,t))
                       for t in ss if (t,q) in tables),arb_mat(qs.count(q),d))
            z.extend(tot.tolist())
        R = G.transpose()*arb_mat(z) + Q[s]
        residual += sum(x.abs_upper()**2 for x in R)
    del tables
    # spectral gap 2/3, hence the Frobenius distance to the true projection
    delta = residual.sqrt()*3/2
    Wbound = arb(0)
    Z = arb_mat(d,d)
    for s in ss:
        V = arb_mat(dims[s],d)
        for t in ss:
            a,b = min(s,t),max(s,t)
            if b-a>6:
                continue
            D = arb_mat(dims[a],dims[b])
            for ell in range(max(1,(b-a)//2),min(3,(b+a)//2)+1):
                f = (-1)**((N+b+j)//2)*arb(2*ell+1).sqrt()*six(N,N,2*ell,a,b,j)
                D += arb_mat(M[a,b,ell].tolist())*f
            if t==s:
                D = (D+D.transpose())/2
            D = D/(2**9)
            Wbound += sum(x.abs_upper()**2 for x in D)
            V += (D if s<=t else D.transpose()) * Q[t]
        Z += Q[s].transpose()*V
    # ||Y|| <= 2 verified by a Gram bound
    gram = sum((q.transpose()*q for q in Q.values()),arb_mat(d,d))
    check(all(sum(abs(x)for x in r)<4 for r in gram.tolist()),"Y norm")
    err = 4*delta*Wbound.sqrt()

    check(err<arb(1)/4,"projection error")
    L = arb_mat(np.linalg.cholesky(floating(Z)-np.eye(d)/2).tolist())
    R = Z - L*L.transpose()
    check(all(r[i] > arb(3)/8 + sum(abs(x) for h,x in enumerate(r) if h!=i)
              for i,r in enumerate(R.tolist())), ("positivity",j))
    print("J =",j,"multiplicity =",d,"verified > 1/8",flush=True)

def main():
    base = Path(__file__).resolve().parents[1]/"macwilliams-maxima"
    witness = next(x for x in json.loads((base/"witnesses.json").read_text())
                   if (x["n"],x["t"],x["k"])==(22,3,2))
    chk = runpy.run_path(str(base/"verify_witnesses.py"))["check"]
    check(chk(witness)==(22,3,2),"attainment")
    A = parents()
    dims = {s:G.ncols() for s,(_,G) in sorted(A.items())}
    spins = {j:int(data[tag,j].item()) for tag,j in sorted(data) if tag==222}
    check(all(j>=0 and j%2==0 and d>0 for j,d in spins.items()),"spins")
    M = weights(dims,spins)
    for j,d in spins.items():
        block(j,A,M,dims,d)
    check(sum((j+1)*d for j,d in spins.items())==896126, "incomplete shape")
    if "--report" in sys.argv:
        report = dict(passed=True, exactWitnessVerified=True, N=22, t=3, maximum=2,
                      shape=[2,2,2], precisionBits=ctx.prec, strictPositiveBlocks=len(spins),
                      blockSizesByDoubledSpin=spins, totalDimension=896126,
                      strictLowerBoundInTestCoordinates="1/8",
                      certificateSHA256=hashlib.sha256(Path(__file__).with_name("dual.npz").read_bytes()).hexdigest())
        Path(__file__).with_name("verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS",len(spins),"blocks,",sum(spins.values()),"columns, dimension 896126")

if __name__=="__main__":
    main()
