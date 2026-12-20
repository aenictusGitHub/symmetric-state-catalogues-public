"""Certified lines and plane exclusions beyond the original MacWilliams table."""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PURE = HERE.parents[1] / 'anticoherent-state-catalogue/research/three-copy-pure'
TABLE = set(range(1,27)) | {31,32,35,40,41,42}
STANDARD = 'high-order-exact-lines'
SOURCE = 'https://arxiv.org/pdf/2612.19024v1#page=24'
NOTES = {
    STANDARD: 'A certified state spans a line. The rectangular spin-tensor bound, including its equality test when needed, excludes dimension two.',
    'packing-complements': 'A certified state spans a line. Applying the MacWilliams transform to the unused orthogonal complements of spin-tensor packings excludes every AC plane.',
    'three-copy': 'A certified state spans a line. A three-copy certificate using permutation symmetry and partial transposition excludes every AC plane.',
    'four-copy-packing': 'A certified state spans a line. The four-copy certificate is strictly positive in every spin block and excludes every AC plane.',
}
PACKING = {
    6: [28,30],
    7: [30,32,34,36,37,38,39],
    8: [36,40,44,45,46,47,48],
    9: [48,50,52,54,55,56,57,58,59],
    10: [60,62,64,65,66,67,68,69,70],
    11: [70,72,74,*range(75,84)],
    12: [84,86,*range(88,97)],
    13: [96,98,100],
}


def checked_reports(folder):
    """Check saved interval runs and bind each result to the exact input file."""
    root = HERE/folder
    reports = json.loads((root/'verification.json').read_text())
    seen = set()
    for report in reports:
        n, t = report['n'], report['t']
        triple = folder == 'three-copy'
        name = f'n{n}-t{t}.npz' if triple else f'weights-{n}-{t}.npz'
        path = root/name
        blocks = report['blocks']
        if (path in seen or not report['passed'] or report['excludedDimension'] != 2
                or hashlib.sha256(path.read_bytes()).hexdigest() != report['certificateSHA256']):
            raise ValueError(f'Certificate mismatch for {path}')
        seen.add(path)
        key = 'congruenceMargin' if triple else 'verifiedMargin'
        count = report['positiveBlocks' if triple else 'strictPositiveBlocks']
        D = n*(n+1)//2
        expected = (n+1)**3 if triple else D*(D+1)//2
        if (len(blocks) != count or len({b['twiceSpin'] for b in blocks}) != count
                or sum((b['twiceSpin']+1)*b['dimension'] for b in blocks) != expected
                or any(Fraction(b[key]) <= 0 for b in blocks)):
            raise ValueError(f'Incomplete verification for {path}')
    if not reports or set(root.glob('*.npz')) != seen:
        raise ValueError('Missing verification records')
    return reports


def plane_proofs():
    bounds = runpy.run_path(str(HERE/'packing-complements/verify.py'))['bounds']()
    out = {pair:'packing-complements' for pair in bounds}
    for folder in ('three-copy','four-copy-packing'):
        for r in checked_reports(folder):
            out[r['n'],r['t']] = folder
    return out


def maxima(planes):
    return {**{(n,t):STANDARD for t,ns in PACKING.items() for n in ns}, **planes}


def zero_bounds():
    pairs = runpy.run_path(str(PURE/'verify.py'))['bounds']()
    return set(pairs)


def proofs():
    descriptions = {
        'packing-complements': ('MacWilliams inequalities for packing complements',
            r'Q_{\mathrm{free}}=I-\sum_i Q_i',
            'Include the orthogonal complement of the error images as a projector. Cross terms, time reversal and transfers between two output spins give extra linear inequalities in the original spin weights. A rational linear combination has strictly negative upper bound.'),
        'three-copy': ('Three-copy obstruction for AC planes',
            r'X=\int (UPU^\dagger)^{\otimes 3}\,dU',
            'For a rank-two projector the alternating component vanishes. Permutation averaging, vanishing contractions and positivity after partial transposition yield a contradiction in the spin decomposition.'),
        'four-copy-packing': ('Four-copy obstruction for AC planes',
            r'Y=I-\Pi_{\wedge^4 V},\qquad Y C^\dagger W C Y + I-Y\succ0',
            'The square of a decomposable bivector lies in the Young component of shape (2,2). Recoupling a single transposition gives its projector. The vanishing tensor contractions would pair to zero with a strictly positive operator.'),
    }
    for folder,(title,formula,body) in descriptions.items():
        path = 'research/'+folder+'/'
        refs = [{'label':'Proof and verification instructions','url':path+'README.md'},
                {'label':'Arithmetic verifier','url':path+'verify.py'}]
        if folder=='packing-complements':
            refs.append({'label':'Exact rational certificates','url':path+'planes.json'})
        else:
            refs.append({'label':'Verified margins for every spin block','url':path+'verification.json'})
            for f in sorted((HERE/folder).glob('*.npz')):
                refs.append({'label':'Certificate · '+f.stem,'url':path+f.name})
        refs.append({'label':'van Meer et al. · Appendix B.3, Eq. (77)','url':SOURCE})
        yield dict(id=folder,title=title,formulaLatex=formula,summary=NOTES[folder],
                   bodyHtml='<p>'+body+'</p>',references=refs)
    yield dict(id=STANDARD,title='Exact lines attaining the spin-tensor bound',
               formulaLatex=r'K(N,2r)\le\left\lfloor\frac{N+1}{(r+1)^2}\right\rfloor,\quad K(N,2r+1)\le\left\lfloor\frac{N}{(r+1)(r+2)}\right\rfloor',
               summary=NOTES[STANDARD],
               bodyHtml='<p>The state in the selected entry has an exact reduced-state certificate. Tracing out additional spins preserves the normalized symmetric identity. The dimension bound and its equality obstruction are evaluated at the selected order.</p>',
               references=[{'label':'Proof of the dimension bound and equality test','url':'research/general-bounds/index.html'},
                           {'label':'Certified algebraic lines','url':'research/macwilliams-maxima/README.md'}])
    yield dict(id='three-copy-pure',title='Three-copy pure-state exclusion',
               summary='Excluding all pure states excludes every nonzero AC subspace.',
               formulaLatex=r'K(N,t)=0',
               bodyHtml='<p>Every unit vector in a nonzero AC subspace would be a pure state of the required order, in contradiction with the three-copy certificate.</p>',
               references=[{'label':'Pure-state proof and certificates','url':'../anticoherent-state-catalogue/research/three-copy-pure/README.md'}])
