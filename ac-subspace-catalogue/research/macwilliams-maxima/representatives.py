"""Read verified algebraic witnesses and evaluate their isolating-box centres."""
import json
from math import comb, isqrt, sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PATH = 'research/macwilliams-maxima/'
SOURCE = 'https://arxiv.org/pdf/2612.19024v1#page=24'
PROOF = 'macwilliams-and-packing-maxima'
EXISTENCE = 'macwilliams-algebraic-witnesses'
EXACT_MAXIMA = {
    (21,2):4, (21,3):2, (24,3):3, (25,2):5,
    (31,6):1, (32,6):1, (40,7):1, (41,7):1, (42,8):1,
    **{(n,t):1 for t,lo,hi in (
        (8,49,51), (9,60,64), (10,71,74), (11,84,89), (12,97,100),
    ) for n in range(lo,hi+1)},
}


def records():
    verifier = runpy.run_path(str(HERE / 'verify_witnesses.py'))
    all_records = json.loads((HERE / 'witnesses.json').read_text())
    for item in all_records:
        n, t, k = verifier['check'](item)
        entries, _, scale = verifier['amplitudes'](n,k,item['parity'],item['timeReversal'])
        rows = [[[0.0,0.0] for _ in range(n+1)] for _ in range(k)]
        for (r,a,part),(i,sign) in entries.items():
            value = sign*item['center'][i]/item['denominator']
            rows[a][r][part] = value*sqrt(comb(n,r))/scale[r]
        key = f'n{n}-k{k}-t{t}'
        yield {'id': 'isolated-' + key, 'n':n, 't':t, 'k':k, 'rows':rows,
               'seed':item.get('seed'), 'certificate':PATH+'witnesses.json',
               'definition':{'certificate':PATH+'witnesses.json',
                             'parameters':{'n':n,'t':t,'k':k},
                             'radius':item['radius'],
                             'method':'Unique root of the rational quadratic equations in the listed isolating box.'},
               'formula':r'c_{ra}=\frac{\sqrt{\binom{N}{r}}}{\lfloor\sqrt{\binom{N}{r}}\rfloor}(x_{ra}+i y_{ra})'}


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
