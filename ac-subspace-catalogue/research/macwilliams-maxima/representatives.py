"""Read verified algebraic witnesses and evaluate their isolating-box centres."""
import json
from math import comb, isqrt, sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PATH = 'research/macwilliams-maxima/'
SOURCE = 'https://arxiv.org/pdf/2612.19024v1#page=24'
PROOF = 'macwilliams-and-packing-maxima'
N25_PROOF = 'n25-ac3-ac4-maxima'
N25_PATH = 'research/n25-t3-t4/'
N25_MAXIMA = {(25,3):3, (25,4):2}
N26_PROOF = 'n26-ac3-ac4-maxima'
N26_PATH = 'research/n26-numerical/'
N26_MAXIMA = {(26,3):3, (26,4):2}
ROTATION_PATH = 'research/rotation-moduli/'
ROTATION_PROOF = 'maximal-subspaces-modulo-rotations'
ROTATION_CASES = {(21,2), (21,3), (24,3), (25,3), (25,4), (26,3), (26,4)}
OPEN_SEARCH_PATH = 'research/n21-24-numerical/'
OPEN_SEARCH_PROOF = 'ac-subspace-open-cases-survey'
EXISTENCE = 'macwilliams-algebraic-witnesses'
EXACT_MAXIMA = {
    (21,2):4, (21,3):2, (24,3):3, (25,2):5,
    (31,6):1, (32,6):1, (40,7):1, (41,7):1, (42,8):1,
    **{(n,t):1 for t,lo,hi in (
        (8,49,51), (9,60,64), (10,71,74), (11,84,89), (12,97,100),
    ) for n in range(lo,hi+1)},
}

def rotation_class_count():
    report=json.loads((HERE.parents[1] / ROTATION_PATH / 'verification.json').read_text())
    return report['isolatedN25ClassesLowerBound']



def witness_records(certificate):
    verifier = runpy.run_path(str(HERE / 'verify_witnesses.py'))
    all_records = json.loads((HERE.parents[1] / certificate).read_text())
    for item in all_records:
        n, t, k = verifier['check'](item)
        entries, positions, scale = verifier['witness_amplitudes'](item)
        center = verifier['expanded_center'](item, positions, scale)
        rows = [[[0.0,0.0] for _ in range(n+1)] for _ in range(k)]
        for (r,a,part),(i,sign) in entries.items():
            value = sign*center[i]/item['denominator']
            rows[a][r][part] = value*sqrt(comb(n,r))/scale[r]
        key = f'n{n}-k{k}-t{t}'
        params={'n':n,'t':t,'k':k}
        if 'representativeIndex' in item:
            params['representativeIndex']=item['representativeIndex']
        yield {'id': 'isolated-' + key, 'n':n, 't':t, 'k':k, 'rows':rows,
               'seed':item.get('seed'), 'certificate':certificate,
               'definition':{'certificate':certificate,
                             'parameters':params,
                             'radius':item['radius'],
                             'method':'Unique root of the rational quadratic equations in the listed isolating box.'},
               'formula':r'c_{ra}=\frac{\sqrt{\binom{N}{r}}}{\lfloor\sqrt{\binom{N}{r}}\rfloor}(x_{ra}+i y_{ra})'}


def records():
    yield from witness_records(PATH+'witnesses.json')
    yield from witness_records(PATH+'high-order.json')


def n25_records():
    yield from witness_records(N25_PATH+'witnesses.json')


def n26_records():
    yield from witness_records(N26_PATH+'witnesses.json')


def time_reverse_record(record):
    n=record['n']
    rows=[[[(-1)**r*row[n-r][0],-(-1)**r*row[n-r][1]]
           for r in range(n+1)] for row in record['rows']]
    definition={**record['definition'],'method':'Spin time reverse of the basis defined by the linked rational certificate.',
                'spinTimeReversal':True}
    return {**record,'id':record['id']+'-time-reverse','rows':rows,'definition':definition,
            'label':record.get('label','Certified maximal subspace · representative 1')+' · time reverse',
            'notes':'The time-reversal-odd projector invariant changes sign, proving a distinct rotation class.',
            'formula':r'c_{ra}=(-1)^r\overline{c^{\mathrm{original}}_{N-r,a}}'}


def rotation_records():
    first=next(record for record in n25_records() if (record['n'],record['t'])==(25,3))
    yield time_reverse_record(first)
    for record in witness_records(ROTATION_PATH+'witnesses.json'):
        mapped={**record, 'id': record['id'].replace('isolated-', 'inequivalent-', 1),
                'label': 'Certified inequivalent maximal subspace',
                'notes': 'Its six-qubit reduced projector purity differs from that of the other certified maximal representative.'}
        if record['n']==25:
            mapped['label']='Certified maximal subspace · representative 2'
        yield mapped
        if record['n']==25:
            yield time_reverse_record(mapped)
    for record in witness_records(ROTATION_PATH+'n25-witnesses.json'):
        index=record['definition']['parameters']['representativeIndex']
        mapped={**record,'id':f'rotation-class-n25-t3-{index:02d}',
                'label':f'Certified maximal subspace · representative {index}',
                'notes':'The whole-subspace six-qubit reduced purity identifies this pair of time-reversed rotation classes.'}
        yield mapped
        yield time_reverse_record(mapped)


def rotation_proof_record(math):
    n25_count=rotation_class_count()
    return {'id':ROTATION_PROOF,'title':'Inequivalent maximal AC subspaces',
            'summary':'Certified families and isolated rotation classes occur at the same maximum dimension.',
            'formulaLatex':r'I_h(P)=\operatorname{Tr}\!\left[(\operatorname{Tr}_{N-h}(P/k))^2\right]',
            'bodyHtml':'<p>The reduced purity of the normalized projector distinguishes rotation classes. The rational equations give local analytic families at '+math(r'(N,t)=(21,2),(21,3),(25,4),(26,3),(26,4)')+'. At '+math(r'(25,3)')+' distinct reduced purities and a time-reversal-odd invariant certify at least '+str(n25_count)+' isolated rotation classes.</p><p>Near the displayed certificates, the quotient by collective rotations has dimension six at '+math(r'(26,3)')+' and one at '+math(r'(26,4)')+'.</p>',
            'references':[{'label':'Proof, exact family prescription and reproduction instructions','url':ROTATION_PATH+'README.md'},
                          {'label':'Additional exact bases at N=25','url':ROTATION_PATH+'n25-witnesses.json'},
                          {'label':'Exact bases for the first comparisons','url':ROTATION_PATH+'witnesses.json'},
                          {'label':'Certified invariant values and derivatives','url':ROTATION_PATH+'verification.json'}]}


def open_search_proof_record():
    return {'id':OPEN_SEARCH_PROOF,'title':'Follow-up searches at 21–24 and 26 qubits',
            'summary':'The numerical searches tested every open upper endpoint at the selected orders.',
            'bodyHtml':'<p>The numerical survey lists the tested dimensions and the smallest cross-reduction errors. Subsequent certificates settle (21,4), (22,3), (22,4) and (26,5).</p>',
            'references':[{'label':'Search methods, residuals and rigorous intervals','url':OPEN_SEARCH_PATH+'OPEN-CASES.md'},
                          {'label':'Trial bases and counts','url':OPEN_SEARCH_PATH+'open-cases.json'}]}



def n26_proof_record(math):
    return {
        'id': N26_PROOF,
        'title': 'Twenty-six qubits at orders two through five',
        'summary': 'Certified bases give exact maxima at orders three and four. The four-copy proof settles order five. Order two remains open.',
        'formulaLatex': r'K(26,3)=3,\qquad K(26,4)=2',
        'bodyHtml': '<p>The certified roots of 144 and 100 quadratic equations define the two orthonormal Dicke bases. The rational verifier checks every ordered cross reduction and the contraction inequalities. The auxiliary-spin bound '+math(r'6k\le 22')+' gives the order-three maximum. At order four the spin-tensor bound gives '+math(r'9k\le 27')+' and the channel eigenvalues exclude equality. Its quadratic discriminant is '+math(r'12\,702\,400')+', which lies strictly between consecutive squares.</p><p>At order two the rigorous interval is [5,6]. At order five an exact line attains the upper bound from the four-copy exclusion.</p>',
        'references': [
            {'label':'Numerical survey, proofs and exact certificates','url':N26_PATH+'README.md'},
            {'label':'Earlier follow-up searches','url':N26_PATH+'follow-up.json'},
            {'label':'Rational algebraic bases','url':N26_PATH+'witnesses.json'},
            {'label':'Order-three upper bound','url':'research/t3-spin5half-inertia/index.html'},
            {'label':'Order-four tensor-packing equality obstruction','url':'research/general-bounds/index.html#equality'},
        ],
    }


def n25_proof_record(math):
    return {
        'id': N25_PROOF,
        'title': 'Twenty-five qubits: exact maxima at orders three and four',
        'summary': 'Exact algebraic bases attain dimension three at order three and dimension two at order four.',
        'formulaLatex': r'K(25,3)=3,\qquad K(25,4)=2',
        'bodyHtml': '<p>The certified roots of 144 and 45 real quadratic equations define the two Dicke bases. The order-four basis consists of one vector and its spin time reverse. The verifier expands every ordered cross reduction and checks the rational contraction inequalities.</p><p>The auxiliary-spin bounds '+math(r'6k\le25-4')+' and '+math(r'7k\le25-5')+' give matching upper bounds.</p>',
        'references': [
            {'label':'Proof and reproduction instructions','url':N25_PATH+'README.md'},
            {'label':'Rational algebraic bases','url':N25_PATH+'witnesses.json'},
            {'label':'Order-three numerical search','url':N25_PATH+'n25-t3-k3.json'},
            {'label':'Order-four numerical search','url':N25_PATH+'n25-t4-k2.json'},
            {'label':'Order-three upper bound','url':'research/t3-spin5half-inertia/index.html'},
            {'label':'Order-four upper bound','url':'research/n18-t4/index.html'},
        ],
    }


def bounds():
    verifier = runpy.run_path(str(HERE / 'verify_planes.py'))
    return verifier['verify_planes']()


def proof_record(math):
    return {'id':PROOF,'title':'Exact subspace maxima from spin packing and MacWilliams weights',
      'summary':'Algebraic bases attain 31 dimension maxima. Four match the existing auxiliary-spin bounds, and 27 have MacWilliams and time-reversal certificates.',
      'formulaLatex':r'K(21,2)=4,\quad K(25,2)=5,\quad K(21,3)=2,\quad K(24,3)=3',
      'bodyHtml':'<p>The rational witness certificates isolate a unique root and establish all ordered cross reductions directly in the Dicke basis. The four lower-order maxima use the auxiliary-spin packing bounds shown in the individual entries.</p><p>For a hypothetical AC plane, let '+math(r'q_b,B_b')+' be its normalized projector weights and compressed weights. The MacWilliams transform '+math(r'B=Mq')+' combines with '+math(r'S=M\operatorname{diag}((-1)^b)q\ge0')+' from spin time reversal. In each of the 27 high-order cases, an integer combination of the vanishing conditions and nonnegative weights has a strictly negative maximum over the simplex '+math(r'q_0=2/(N+1),\ q_1=\cdots=q_t=0,\ \sum_b q_b=1')+'. Thus a plane is impossible. A certified line attains dimension one.</p>',
      'references':[{'label':'Derivation and reproduction instructions','url':PATH+'README.md'},
                    {'label':'Exact algebraic bases','url':PATH+'witnesses.json'},
                    {'label':'Integer plane exclusions','url':PATH+'planes.json'},
                    {'label':'Exact witness verifier','url':PATH+'verify_witnesses.py'},
                    {'label':'Exact bound verifier','url':PATH+'verify_planes.py'},
                    {'label':'van Meer et al. · Appendix B.3, Eq. (77)','url':SOURCE}]}
