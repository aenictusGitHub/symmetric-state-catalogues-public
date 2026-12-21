"""Exact necessary spectral constraints on a hypothetical five-plane."""
from fractions import Fraction as F
from math import prod

ms = [19,21,23,25]
x = {m:m*(m+2) for m in ms}
p = {m:prod(x[m]-x[q] for q in ms if q!=m) for m in ms}
v = {m:F(p[19],p[m]) for m in ms}
a = {m:F(m+1,23*4) for m in ms}
for h in range(3):
    assert sum(x[m]**h * v[m] for m in ms)==0
lo = max(-a[m]/v[m] for m in ms if v[m]>0)
hi = min(-a[m]/v[m] for m in ms if v[m]<0)
assert (lo,hi)==(-F(50,483),F(2,23))
assert a[21]+v[21]*hi==a[23]+v[23]*lo==0
D = 4*5
nlo,nhi = (D-(m+1-2*5) for m in (23,21))
assert (nlo,nhi)==(6,8)
# Tracing out 3 qubits from the projector P.
L,R = ((a[19]+z)*F(23,20) for z in (lo,hi))
assert (L,R)==(F(11,84),F(7,20))
rest = D-nlo-nhi
total = 5-nlo*L-nhi*R
assert total==F(99,70) and L<total/rest<R
assert nlo*L**2+nhi*R**2+total**2/rest==F(20819,14700)
print("19-qubit marginal of P:",L,"at least",nlo,"times,",R,"at least",nhi,"times")
print("Other six eigenvalues sum to",total)

# A second auxiliary space, of doubled spin 4.

def extreme_cg_squared(n,s,m,r,top):
    """Squared CG coefficient for physical excitation r and auxiliary pole.
    Only one term survives in the factorial sum."""
    from math import factorial as f
    h = (n+s-m)//2
    z = h if top else 0
    q = 0 if top else s
    out = r+q-h
    den = prod(f(i) for i in [z,h-z,r-z,s-q-z,n-h-r+z,q-h+z])
    num = (m+1)*prod(f(i) for i in [h,n-h,s-h,r,n-r,q,s-q,out,m-out])
    return F(num,f(n+s-h+1)*den**2)

def cross(a,b,m):
    return extreme_cg_squared(22,a,m,3,True)*extreme_cg_squared(22,b,m,0,False)

ms = [18,20,22,24,26]
u = {m:F((728-m*(m+2))*(504-m*(m+2)),368*144) for m in ms}
assert list(u.values())==[1,F(8,23),-F(25,276),-F(65,276),0]
const = sum((m+1)*u[m] for m in ms)/115
assert const==F(11,69)
b = {m:cross(2,4,m)*F(69,m+1)/cross(3,3,19) for m in ms[1:-1]}
assert b[20]==F(483,40) and sum(u[m]*b[m] for m in b)==0
null = 25-19
assert null==21-3*5
minimum = null*const/u[20]
assert minimum==F(11,4)
upper = F(5,4)+(25*F(21,115)-minimum)/b[20]*F(23,20)**2
assert upper==F(1217,840)
allowed = []
for i in range(nlo,D+1):
    for j in range(nhi,D-i+1):
        m = D-i-j
        mass = 5-i*L-j*R
        if not m:
            assert mass!=0
            continue
        if L<mass/m<R and i*L**2+j*R**2+mass**2/m<=upper:
            allowed.append((i,j))
assert allowed==[(6,8),(6,9),(7,8),(7,9)]
assert const*F(23,19)==F(11,57)
print("19-qubit purity upper bound:",upper,"possible endpoint counts:",allowed)
