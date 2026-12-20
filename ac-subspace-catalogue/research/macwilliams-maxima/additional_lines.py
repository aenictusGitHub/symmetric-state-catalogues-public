"""Recheck and expose three exact lines from the companion pure-state catalogue."""
from contextlib import redirect_stdout
from io import StringIO
from math import comb, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import runpy
import shutil

import sympy as sp

HERE = Path(__file__).resolve().parent
PURE = HERE.parents[2] / 'anticoherent-state-catalogue'
URL = '../anticoherent-state-catalogue/'
STATES = {
    (27, 5): 'dihedral-n27-t5',
    (28, 6): 'certified-algebraic-n28-t6',
    (30, 7): 'octahedral-n30-t7',
}


def _verify_radicals(state, source):
    """Check all entries using the exact amplitudes, independent of the export."""
    n, t = state['n'], state['achievedOrder']
    if source['exactCoefficients'] != state['exactCoefficients']:
        raise ValueError('The radical coefficients differ from their source')
    c = [sp.sympify(v) for v in state['exactCoefficients']]
    matrix = sp.Matrix(t+1, n-t+1, lambda i,j: c[i+j]*sp.sqrt(
        sp.Rational(comb(t,i)*comb(n-t,j), comb(n,i+j))))
    deviation = matrix*matrix.H - sp.eye(t+1)/(t+1)
    if any(sp.simplify(sp.expand_complex(z)) != 0 for z in deviation):
        raise ArithmeticError('Radical reduction failed')
    return [complex(z.evalf(32)) for z in c]


def _verify_algebraic(folder):
    """Reconstruct the rational N=28 proof without rewriting the companion report."""
    with TemporaryDirectory() as work:
        for name in ('certificate.json', 'verify_independently.py'):
            shutil.copyfile(folder/name, Path(work)/name)
        with redirect_stdout(StringIO()):
            checked = runpy.run_path(str(Path(work)/'verify_independently.py'))
    if not checked['report']['passed'] or (checked['n'], checked['t']) != (28, 6):
        raise ArithmeticError('Algebraic reduction failed')
    x = checked['x0']
    return [sqrt(comb(28,r))/d * complex(x[r],x[29+r])
            for r,d in enumerate(checked['scales'])]


def records():
    """Yield the same basis fields as representatives.records(), plus source links."""
    data = json.loads((PURE/'data/catalogue.json').read_text())
    states = {s['id']: s for s in data['states']}
    radical_path = 'research/n27-n30/radical-witnesses/states.json'
    radicals = {s['id']:s for s in json.loads((PURE/radical_path).read_text())['states']}
    for (n,t), key in STATES.items():
        state = states[key]
        if (state['n'],state['achievedOrder'],state['status']) != (n,t,'proven-existence'):
            raise ValueError(f'Unexpected companion state {key}')
        if n == 28:
            path = 'research/n27-n30/n28-t6/certificate.json'
            checked = _verify_algebraic((PURE/path).parent)
            exact = None
            definition = dict(state['implicitAlgebraicDefinition'])
            for name in ('certificateUrl', 'proofUrl'):
                definition[name] = URL + definition[name].removeprefix('./')
        else:
            path = radical_path
            checked = _verify_radicals(state, radicals[key])
            exact = [state['exactCoefficients']]
            definition = dict(state['construction'])
        amplitudes = state['coefficients']
        if len(amplitudes) != n+1 or any(abs(complex(*z)-w)>3e-14
                                         for z,w in zip(amplitudes, checked)):
            raise ValueError(f'Exported amplitudes do not match {key}')
        certificate = URL+path
        definition.update(certificate=certificate, parameters={'n':n, 't':t, 'k':1},
                          method=state['verification']['method'])
        references = [
            {'label':'Pure state and exact construction',
             'url':URL+f'index.html#n={n}&t={t}&state={key}'},
            {'label':'Rational root certificate' if n==28 else 'Exact radical amplitudes',
             'url':certificate},
            {'label':'Independent verification',
             'url':URL+str(Path(path).with_name('independent-verification.json'))},
        ]
        yield {'id':'line-'+key, 'n':n, 't':t, 'k':1, 'seed':key,
               'label':state['label'], 'rows':[amplitudes], 'exact':exact,
               'certificate':certificate, 'definition':definition,
               'method':definition['method'], 'formula':state['stateLatex'],
               'notes':state['provenance'], 'references':references}


if __name__ == '__main__':
    for record in records():
        print(record['id'], 'verified')
