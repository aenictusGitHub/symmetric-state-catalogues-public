"""Verify the attaining lines and the 35-qubit lower bounds. Requires SymPy."""
from pathlib import Path
import json
import sympy as sp

root = Path(__file__).resolve().parents[2]
data = json.loads((root / 'data/catalogue.json').read_text())
entries = {(e['n'], e['t']): e for e in data['entries']}
spaces = {s['id']: s for s in data['subspaces']}
for n, t, sid in ((25, 5, 'line-radical-n25-t5'), (35, 5, 'line-exact-order-n35-t5'),
                  (42, 7, 'line-ac-n42-t7')):
    e = entries[n,t]
    assert e['lower'] == spaces[sid]['dimension'] == 1 and sid in e['subspaceIds']
    if n != 35:
        assert e['upper'] == 1 and e['status'] == 'proven' and 'pi-macwilliams' in e['proofIds']
    v = spaces[sid]['basis'][0]
    c = [sp.sympify(x) for x in v['exactCoefficients']]
    assert len(c) == n + 1 and all(not x.has(sp.Float) for x in c)
    assert max(abs(complex(x) - complex(*z)) for x,z in zip(c,v['coefficients'])) < 1e-14
    for r in (range(3,t+1) if n==35 else [t]):
        assert entries[n,r]['lower'] == 1 and sid in entries[n,r]['subspaceIds']
        A = sp.Matrix(r+1,n-r+1,lambda a,b: c[a+b]*sp.sqrt(
            sp.binomial(r,a)*sp.binomial(n-r,b)/sp.binomial(n,a+b)))
        assert (A*A.H - sp.eye(r+1)/(r+1)).applyfunc(sp.simplify) == sp.zeros(r+1)
        print(f'N={n}, t={r} verified the full symmetric reduction I/{r+1}')
for (n,t),e in entries.items():
    c = e['piCodeBound']
    assert c['singletonUpper'] == (n-t+1)//(t+1)
    H = (t+1)*(t+2)
    if n < H:
        k=c['casimirUpper']
        assert k*(H-n)<H<=(k+1)*(H-n) and e['upper']<=k
    else:
        assert c['casimirUpper'] is None
    assert (c['macWilliamsUpper'] is not None)==((n,t) in {(25,5),(42,7)})
print(f'Validated strict integer bounds for {len(entries)} pairs.')
