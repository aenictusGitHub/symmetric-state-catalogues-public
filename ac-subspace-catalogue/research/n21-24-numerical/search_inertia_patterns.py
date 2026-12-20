"""Look for smaller positive indices using all feasible sign patterns in the given range."""
from fractions import Fraction as F
import sys
import numpy as np
from scipy.optimize import linprog

def subsets(weights, budget, start=0, prefix=(), minimum=0):
    for i in range(start,len(weights)):
        rest=budget-weights[i]
        if rest<0:break
        candidate=prefix+(i,)
        # Every realizable sign pattern of a degree-t polynomial has at most t transitions.
        transitions=2*len(candidate)-2*sum(j==k+1 for k,j in zip(candidate,candidate[1:]))-int(candidate[0]==0)-int(candidate[-1]==len(weights)-1)
        if transitions<=minimum:
            yield candidate
        if rest>=weights[i]:
            yield from subsets(weights,rest,i+1,candidate,minimum)

def search(n,t,k):
    total=0
    for b in range(1,151):
        spins=list(range(abs(n-b),n+b+1,2))
        w=np.array(spins)+1
        length=len(w)
        x=[F(z*(z+2)-n*(n+2)-b*(b+2),8) for z in spins]
        scale=max(map(abs,x))
        powers=[[v**p for p in range(1,t+1)] for v in x]
        mu=[sum(int(w[i])*powers[i][p] for i in range(length))/int(sum(w)) for p in range(t)]
        Q=[[powers[i][p]-mu[p] for p in range(t)] for i in range(length)]
        A=np.array([[float(a/scale**(j+1)) for j,a in enumerate(row)] for row in Q])
        A/=np.linalg.norm(A,axis=1)[:,None]
        limit=k*(b+1)-1
        for pattern in subsets(w,limit,minimum=t):
            sign=np.ones(length)
            sign[list(pattern)]=-1
            X=A*sign[:,None]
            res=linprog(np.zeros(t), A_ub=X,b_ub=-np.ones(length),bounds=[(None,None)]*t,method='highs')
            total+=1
            if res.success:
                c=[F(float(y)).limit_denominator(10**12)/scale**(p+1) for p,y in enumerate(res.x)]
                vals=[sum(a*v for a,v in zip(row,c)) for row in Q]
                if all(value!=0 for value in vals) and sum(int(weight) for weight,value in zip(w,vals) if value>0)<=limit:
                    print('certificate',n,t,k,b,pattern,list(map(str,c)),flush=True)
                    return
    print('no inertia certificate',n,t,k,'patterns',total,flush=True)

if __name__=='__main__':search(*map(int,sys.argv[1:]))
