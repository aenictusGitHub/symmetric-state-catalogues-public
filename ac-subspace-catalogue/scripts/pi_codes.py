"""Deletion-code bounds and rank-two exclusions from arXiv:2612.19024v1."""
from pathlib import Path
import runpy

HERE=Path(__file__).resolve().parents[1]/'research/pi-codes'
SOURCE={**{"id":"pi-codes-2612","title":"Optimal bounds on permutation-invariant quantum error-correcting codes","authors":"Thomas van Meer, Vladyslav Visnevskyi, Liam J. Bond, Jiří Minář, Maris Ozols and Arghavan Safavi-Naini","year":2026,"url":"https://arxiv.org/abs/2612.19024v1"},
        'notes':'Preprint arXiv:2612.19024v1. Corollary 3.1 and Theorem 4.1 give general bounds. The catalogue applies the transform of Eq. (77) to AC planes at (25, 5) and (42, 7).'}


def certified_pairs():
    pi=runpy.run_path(str(HERE/'verify.py'))
    pairs=set()
    for cert in pi['CERTIFICATES']:
        pi['verify'](*cert)
        assert cert[2]==2
        pairs.add(cert[:2])
    assert pairs=={(25,5),(42,7)}
    return pairs


def bounds(n,t,pairs):
    a=(t+1)*(t+2)
    return dict(casimirUpper=(a-1)//(a-n) if n<a else None,
                singletonUpper=(n-t+1)//(t+1),
                macWilliamsUpper=1 if (n,t) in pairs else None)


def proof_records(math):
    return [
      {'id':'pi-casimir','title':'Deletion correction and the strict Casimir bound',
       'summary':'A t-AC subspace of symmetric qubits corrects t deletions. Its t-body marginal is the normalized symmetric identity. A general deletion code need only have a fixed marginal, so its existence alone does not provide an AC construction.',
       'formulaLatex':r'N>\frac{k-1}{k}(t+1)(t+2),\qquad k(t+1)\le N-t+1',
       'bodyHtml':'<p>Polarization gives '+math(r'\operatorname{Tr}_{N-t}(|u_i\rangle\langle u_j|)=\delta_{ij}I_{\mathrm{sym},t}/(t+1)')+' in an orthonormal basis. This implies the deletion criterion of Lemma 4.1. The symmetric Singleton bound of Theorem 4.1 recovers the Schmidt dimension count.</p><p>For '+math(r'k\ge2')+', apply Corollary 3.1 with local dimension two. Put '+math(r'A=(t+1)(t+2)')+'. When '+math(r'N<A')+', strictness gives '+math(r'k(A-N)\le A-1')+', hence '+math(r'k\le\lfloor(A-1)/(A-N)\rfloor')+'. In particular, '+math(r'2N\le A')+' excludes every plane. When '+math(r'N\ge A')+', the Casimir inequality alone gives no dimension cap. It never excludes a single pure state.</p>',
       'references':[{'label':'van Meer et al. · Corollary 3.1, Eq. (21)','url':'https://arxiv.org/pdf/2612.19024v1#page=8'},
                     {'label':'Deletion criterion and symmetric Singleton bound · Eqs. (22)–(23)','url':'https://arxiv.org/pdf/2612.19024v1#page=9'}]},
      {'id':'pi-macwilliams','title':'Exact dimension one at (25, 5) and (42, 7)',
       'summary':'In each case an exact AC state spans a line. The two certificates derived here exclude all two-dimensional subspaces, including those with arbitrary complex amplitudes.',
       'formulaLatex':r'K(25,5)=K(42,7)=1',
       'bodyHtml':'<p>Let '+math('P')+' project onto a hypothetical AC plane and let '+math(r'T_{am}')+' be orthonormal spin tensors. Set '+math(r'q_a=\tfrac12\sum_m|\operatorname{Tr}(P T_{am})|^2')+' and '+math(r'B_a=\tfrac12\sum_m\|P T_{am}P\|_{\mathrm{HS}}^2')+'. Both vanish at ranks 1 to t. At all ranks Cauchy–Schwarz gives '+math(r'2B_a-q_a\ge0')+'.</p><p>The MacWilliams transform in Eq. (77) expresses B in terms of q. Our integer combinations of these inequalities and the vanishing conditions give a negative constant plus strictly negative multiples of the remaining nonnegative weights. The constants are '+math('-226/169')+' for 25 qubits and '+math('-2019/1849')+' for 42. This is impossible. Any larger subspace would contain a plane.</p>',
       'references':[{'label':'Proof and both integer certificates · PDF','url':'research/pi-codes/proof.pdf'},
                     {'label':'Exact verification in Python','url':'research/pi-codes/verify.py'},
                     {'label':'Verify the attaining states','url':'research/pi-codes/verify_lines.py'},
                     {'label':'van Meer et al. · Appendix B.3, Eq. (77)','url':'https://arxiv.org/pdf/2612.19024v1#page=24'}]}]
