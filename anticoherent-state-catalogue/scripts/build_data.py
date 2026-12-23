"""Assemble the pure anticoherent-state catalogue and its source evidence."""
from pathlib import Path
import json,csv,re,html,hashlib
from collections import Counter

ROOT=Path(__file__).resolve().parents[1]
def read(path):return json.loads((ROOT/path).read_text())
witnesses=read('research/states.json')
measurement_geometry=read('../ac-subspace-catalogue/research/measurement-incompatibility/states.json')
witnesses['states'].extend(measurement_geometry['states'])
cross_witnesses=read('research/cross-catalogue/exact-states.json')
witnesses['states'].extend(cross_witnesses['states'])
witnesses['states'].extend(read('research/exact-orders/states.json')['states'])
witnesses['states'].extend(read('research/library42/exact-lower-states.json')['states'])
witnesses['states'].extend(read('research/library42/states.json')['states'])
witnesses['states'].extend(read('research/n21-n22/states.json')['states'])
witnesses['states'].extend(read('research/n24-n26/states.json')['states'])
witnesses['states'].extend(read('research/n23-n25/states.json')['states'])
witnesses['states'].extend(read('research/n27-n30/states.json')['states'])
next_batch=read('research/n27-n30/proofs.json')
next_batch_bounds={row['n']:row for row in next_batch['upperBounds']}
restrictions=read('research/restrictions.json')
sector=read('research/sector-source-metadata.json')
sources=[s for s in sector['sources'] if s.get('pdf') and s.get('id')!='mixed-ac-2026']
coverage={row['filename']:row['restrictionContribution'] for row in restrictions['sourceCoverage']}
for source in sources:
    source['notes']=coverage.get(source['filename'],'Reviewed as background for the pure anticoherence catalogue.')
    if source['filename']=='PhysRevResearch4_013178(2022).pdf':
        source['notes']='The multipole characterization is used here. Two Table IV rows on p.17 require the corrections documented above: the nine-qubit order is 2, and the ten-qubit printed coefficients are misnormalized.'
sources.append({'id':'acliege-julia','title':'ACLiege: explicit states and anticoherent subspaces','filename':'ACLiege.jl','pdf':'references/ACLiege.jl','authors':'John Martin; credits in the source include M. Grassl','year':2026,'notes':'Supplied Julia source, read without executing it. Sixteen pure-state formulas and ten subspace bases were independently checked exactly. Decimal-only and malformed records are distinguished in the audit.'})
sources.append({'id':'liege-library','title':'Liège library of spin anticoherent states: verified library import','pdf':'./research/library42/index.html','authors':'Liège AC-state library','year':2026,'notes':'Saved numerical representatives from the original library were independently checked at 100-digit precision. Numerical agreement does not prove exact existence or maximum order. Downloadable components retain 85 digits.'})
sources.append(measurement_geometry['source'])
by_id={s['id']:s for s in sources}
def refs(items):
    result=[]
    for ref in items:
        r=dict(ref)
        if r.get('sourceId') in by_id:r['file']=by_id[r['sourceId']]['filename']
        result.append(r)
    return result

def math_body(text):
    """Store inline LaTeX in the viewer's existing offline KaTeX markup."""
    return re.sub(r'\\\((.*?)\\\)',lambda m:'<span class="math" data-tex="'+html.escape(m.group(1),quote=True)+'" data-display="false">'+html.escape(m.group(1))+'</span>',text)

proof_bodies={
 'schmidt-rank':r'<p>The two complementary reductions have the same nonzero Schmidt spectrum. Anticoherence requires \(\rho_t=I_{t+1}/(t+1)\), of rank \(t+1\). The complement is supported on \(\operatorname{Sym}^{n-t}(\mathbb C^2)\), of dimension \(n-t+1\). Hence \(t+1\le n-t+1\).</p>',
 'odd-complement-rank':r'<p>If \(\rho_t=I_{t+1}/(t+1)\), its complement \(\rho_{t+1}\) has \(t+1\) equal nonzero eigenvalues in a symmetric space of dimension \(t+2\). Thus \(\rho_{t+1}=(I_{t+2}-|\phi\rangle\langle\phi|)/(t+1)\) for a normalized symmetric \((t+1)\)-qubit vector \(|\phi\rangle\).</p><p>Trace one qubit, using \(\operatorname{Tr}_1 I_{\mathrm{sym}}^{(t+1)}=\frac{t+2}{t+1}I_{\mathrm{sym}}^{(t)}\). Comparing with \(\rho_t\) yields \(\rho_t^\phi=I_{t+1}/(t+1)\). But \(\rho_t^\phi\) has rank at most two because \(|\phi\rangle\) has a single-qubit complement. This contradicts \(t+1\ge3\).</p>',
 'tensor-gram-even':r'<p>Put \(q=\lfloor t/2\rfloor\). For Hilbert–Schmidt orthonormal tensors \(A,B\) of ranks at most \(q\), the product \(A^\dagger B\) has ranks at most \(2q\le t\). Anticoherence therefore gives \(\langle\psi|A^\dagger B|\psi\rangle=\operatorname{Tr}(A^\dagger B)/(n+1)\).</p><p>The \((q+1)^2\) vectors \(A|\psi\rangle\) consequently have a positive diagonal Gram matrix, so they are linearly independent in the \((n+1)\)-dimensional spin space.</p>',
 'n8-t4-certificate':r'<p>Here \(p_J\) is the total-spin-\(J\) probability of two copies, and \(a_L\) is the nonnegative squared length of rank-\(L\) spin multipoles. Fourth-order anticoherence sets \(a_1,\ldots,a_4\) to zero, forcing \(p_0=-4/27\), a contradiction. The coefficient identity is checked with exact rational arithmetic.</p>',
 'n10-t5-certificate':r'<p>Fifth-order anticoherence sets \(a_1,\ldots,a_5\) to zero, forcing \(p_6=-27/187\). A probability cannot be negative. The coefficient identity is checked with exact rational arithmetic.</p>'
}
proof_bodies['n10-t4-cubic']=r'<p>For every pure spin-five vector, an exact identity expresses \(\lVert\psi\rVert^6\) as a rational linear combination of twenty cubic scalar contractions of its spin multipoles. Every term contains a multipole of rank \(1\le L\le4\). Fourth-order anticoherence would make the entire right-hand side zero, contradicting \(\lVert\psi\rVert^6=1\).</p><p>Two independent exact calculations establish the identity: one on the symmetric three-copy space, and one by expanding all polynomial coefficients in arbitrary complex amplitudes. No symmetry ansatz or numerical tolerance is used in the final certificate.</p><p><a href="./research/reported-exclusions/index.html#n10">Read the complete identity and proof ↗</a> · <a href="./research/reported-exclusions/n10-t4/certificate.json">Exact certificate</a> · <a href="./research/reported-exclusions/n10-t4/verify.py">Independent verifier</a></p>'
proof_bodies['n9-t3-four-copy']=r'<p>Average four copies of a hypothetical third-order anticoherent state over collective rotations. The resulting operator \(X\) is positive, has \(\operatorname{Tr}X=1\), and obeys exact linear contraction equations from its vanishing rank-one, rank-two and rank-three multipoles.</p><p>In an explicit angular-momentum basis, eighty-five independent rational equations leave a three-dimensional space of candidates. Four diagonal coordinates obey a strictly positive linear relation summing to zero. Positivity forces all four coordinates to vanish; they determine the remaining three parameters, hence \(X=0\). This contradicts \(\operatorname{Tr}X=1\).</p><p>The derivation handles arbitrary complex amplitudes. Independent exact verifiers reconstruct the equations and check the positive relation and rank calculations.</p><p><a href="./research/reported-exclusions/index.html#n9">Read the complete four-copy proof ↗</a> · <a href="./research/reported-exclusions/n9-t3/certificate.json">Exact certificate</a> · <a href="./research/reported-exclusions/n9-t3/verify.py">Independent verifier</a></p>'
proof_bodies['n11-t4-cubic']=r'<p>A pure fourth-order anticoherent eleven-qubit state would produce a positive, rotation-invariant three-copy operator \(X\) with \(\operatorname{Tr}X=1\). Its low-rank multipoles impose twenty-seven necessary equations on twenty-seven real block coordinates. Their integer matrix \(A\) satisfies \(\det A\equiv3\pmod{37}\), so it is invertible. The equations force \(X=0\), a contradiction. Taking real parts of positive blocks handles arbitrary complex states.</p><p>A second exact certificate expresses \(\lVert\psi\rVert^6\) as a sum of twenty-six cubic multipole invariants. Every term contains a rank between one and four, so fourth-order anticoherence would force \(1=0\). Its full polynomial expansion is verified coefficientwise with rational arithmetic.</p><p>This proves that the maximal order at \(n=11\) is three. Combined with the smaller-size exclusions and a twelve-qubit witness, it also proves that twelve is the first qubit number admitting a pure fourth-order anticoherent state.</p><p><a href="./research/reported-exclusions/index.html#n11">Read both proofs and their exact certificates ↗</a> · <a href="./research/reported-exclusions/n11-t4/formula.tex">LaTeX proof</a> · <a href="./research/reported-exclusions/n11-t4/verify.py">Polynomial verifier</a></p>'
proofs=[]
selected={'schmidt-rank','odd-complement-rank','tensor-gram-even'}
for r in restrictions['rigorousRestrictions']:
    if r['id'] not in selected:continue
    formula={'schmidt-rank':r'2t\le n','odd-complement-rank':r'n=2t+1,\ t\ge2\quad\Longrightarrow\quad\text{no pure }t\text{-AC state}', 'tensor-gram-even':r'\left(\lfloor t/2\rfloor+1\right)^2\le n+1'}[r['id']]
    proofs.append({'id':r['id'],'title':{'schmidt-rank':'Schmidt-rank obstruction','odd-complement-rank':'Odd-size complement obstruction','tensor-gram-even':'Spin-tensor Gram obstruction'}[r['id']], 'summary':r['statement'],'formulaLatex':formula,'bodyHtml':'<p>'+r['proof']+'</p>','references':refs(r.get('references',[])),'kind':r['kind']})
proofs.extend([
 {'id':'n8-t4-certificate','title':'Eight qubits cannot be fourth-order AC','summary':'An exact two-copy identity would give a negative total-spin probability if all multipoles through rank four vanished.','formulaLatex':r'p_0=-\frac4{27}-a_1+\frac{11}{21}a_2+\frac{11}{14}a_3+\frac{143}{126}a_4', 'bodyHtml':'<p>Here p_J is the total-spin-J probability of two copies, and a_L is the nonnegative squared length of rank-L spin multipoles. Fourth-order anticoherence sets a₁,…,a₄ to zero, forcing p₀ = −4/27, a contradiction. The coefficient identity is checked with exact rational arithmetic.</p>','references':[{'file':'Purity_inequalities_symmetric-draft.pdf','page':3,'location':'Multipole/purity convention; this exclusion identity is an independent catalogue calculation'}],'kind':'exact catalogue certificate'},
 {'id':'n10-t5-certificate','title':'Ten qubits cannot be fifth-order AC','summary':'A second exact two-copy identity rules out fifth-order anticoherence.','formulaLatex':r'p_6=-\frac{27}{187}-\frac{519}{170}a_1-\frac{143}{170}a_2+\frac{754}{255}a_3+\frac{52}{17}a_4+\frac{520}{561}a_5', 'bodyHtml':'<p>Fifth-order anticoherence sets a₁,…,a₅ to zero, forcing p₆ = −27/187. A probability cannot be negative. The coefficient identity is checked with exact rational arithmetic.</p>','references':[{'file':'Purity_inequalities_symmetric-draft.pdf','page':3,'location':'Multipole/purity convention; this exclusion identity is an independent catalogue calculation'}],'kind':'exact catalogue certificate'}
])
proofs.append({'id':'n10-t4-cubic','title':'Ten qubits cannot be fourth-order AC','summary':'An exact degree-six polynomial identity proves the previously reported exclusion for every pure symmetric ten-qubit state.','formulaLatex':r'\lVert\psi\rVert^6=\sum_{\ell,m,k}b_{\ell m k}W_{\ell m k}(\psi)\quad\xrightarrow{\,4\text{-AC}\,}\quad1=0','references':[{'file':'Quantum4_285(2020).pdf','page':11,'location':'Sec. 4.4.4 reports absence; the exact proof is independently derived in this catalogue.'}],'kind':'exact catalogue certificate'})
proofs.append({'id':'n9-t3-four-copy','title':'Nine qubits cannot be third-order AC','summary':'An exact four-copy positivity certificate proves the previously reported exclusion for every pure symmetric nine-qubit state.','formulaLatex':r'X\succeq0,\quad\operatorname{Tr}X=1,\quad\mathcal C_{1,2,3}(X)=0\quad\Longrightarrow\quad X=0','references':[{'file':'Quantum4_285(2020).pdf','page':11,'location':'Sec. 4.4.3 reports absence; the exact proof is independently derived in this catalogue.'}],'kind':'exact catalogue certificate'})
proofs.append({'id':'n11-t4-cubic','title':'Eleven qubits cannot be fourth-order AC','summary':'Two exact three-copy certificates exclude fourth-order anticoherence for arbitrary complex pure symmetric eleven-qubit states.','formulaLatex':r'A\mathbf b=0,\qquad\det A\equiv3\pmod{37}\quad\Longrightarrow\quad X=0','references':[{'file':'PRA96_032304(2017).pdf','page':9,'location':'Earlier numerical survey; the exact exclusion is independently derived in this catalogue.'}],'kind':'exact catalogue certificate'})
for proof in proofs:
    proof['bodyHtml']=math_body(proof_bodies[proof['id']])
proofs[0]['summary']='The anticoherent reduction must have full rank in its symmetric subspace; the complementary subsystem must be large enough to accommodate the same Schmidt spectrum.'
next(p for p in proofs if p['id']=='odd-complement-rank')['summary']='A one-dimensional complementary kernel would itself have an impossible Schmidt rank.'
proof_order=['schmidt-rank','odd-complement-rank','tensor-gram-even','n8-t4-certificate','n9-t3-four-copy','n10-t4-cubic','n10-t5-certificate','n11-t4-cubic']
proofs.sort(key=lambda p:proof_order.index(p['id']))
proofs.extend([
 {'id':'n13-t4-four-copy','title':'Thirteen qubits cannot be fourth-order AC','summary':'An exact four-copy invariant-moment certificate forces the trace of a hypothetical normalized state moment to vanish.','formulaLatex':r'\mathcal A\mathbf b=0\quad\Longrightarrow\quad\operatorname{Tr}X=0\ne1',
  'bodyHtml':math_body(r'<p>Average four copies of a hypothetical fourth-order AC state over collective rotations. The resulting invariant operator \(X\) is positive and has \(\operatorname{Tr}X=1\). Vanishing multipoles of ranks one through four impose exact linear contraction equations.</p><p>There are 320 independent constraints on 331 real multiplicity coordinates. Their eleven-dimensional kernel is annihilated by the physical trace functional, as established with exact rational arithmetic. The constraints therefore force \(\operatorname{Tr}X=0\), a contradiction. The proof covers arbitrary complex states; no restricted support, symmetry ansatz or numerical infeasibility claim is used.</p><p>Every higher AC order is excluded by nesting. The existing exact third-order thirteen-qubit representative consequently has globally maximum AC order three.</p>'),
  'references':[{'title':'Complete four-copy proof and exact certificates','url':'../ac-subspace-catalogue/research/n13-t4/index.html'}],'kind':'exact cross-catalogue theorem'},
 {'id':'rectangular-tensor-pure','title':'Rectangular spin-tensor obstruction at every order','summary':'Orthogonal rectangular spin-tensor images strengthen the necessary qubit count, excluding (N,t)=(15,6),(16,7),(17,7),(18,7).','formulaLatex':r'n\ge(r+1)^2\quad(t=2r),\qquad n\ge(r+1)(r+2)\quad(t=2r+1)',
  'bodyHtml':math_body(r'<p>For a pure \(t\)-AC state, choose Hilbert–Schmidt orthonormal tensor maps from spin \(n/2\) to spin \((n-h)/2\), with ranks at most \(t/2\). Every pairwise product has rank at most \(t\), so the tensor images have a positive diagonal Gram matrix. Counting the available output dimensions for all shifts \(h\) gives the displayed conditions.</p><p>At sixth order the minimum permitted size is sixteen; at seventh order it is twenty. These necessary conditions apply to arbitrary complex states. They do not establish existence at equality.</p>'),
  'references':[{'title':'General bound and proof in the AC-subspace catalogue','url':'../ac-subspace-catalogue/research/general-bounds/index.html'},{'title':'Complete LaTeX proof','url':'../ac-subspace-catalogue/research/general-bounds/proof.tex'}],'kind':'exact cross-catalogue theorem'},
 {'id':'n16-t6-rectangular-equality','title':'Sixteen qubits cannot be sixth-order AC','summary':'At equality the rectangular tensor channel forces an additional vanishing multipole and contradicts the seventh-order dimension count.','formulaLatex':r'K(16,6)=0',
  'bodyHtml':math_body(r'<p>Fifteen rank-one, rank-two and rank-three tensor images of a hypothetical sixth-order AC state would fill the spin-seven output space, so their covariant channel sends its projector to \(I_{15}/17\). The rank-seven channel multiplier is exactly \(5\sqrt{69}/8398\ne0\); rank seven must therefore vanish too.</p><p>The state would be seventh-order AC, requiring twenty orthogonal tensor images in dimension sixteen. This is impossible. Higher orders are excluded by nesting. Exact physical tensors and an independent Clebsch–Gordan calculation verify the multiplier.</p>'),
  'references':[{'title':'Full proof and exact channel checks','url':'../ac-subspace-catalogue/research/exact-maxima-patterns/index.html#equality'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/exact-maxima-patterns/even-tight-independent-verification.json'}],'kind':'exact cross-catalogue theorem'},
 {'id':'n20-t7-rectangular-equality','title':'Twenty qubits cannot be seventh-order AC','summary':'Saturation of the seventh-order tensor count would force eighth-order AC, whose minimum qubit count is twenty-five.','formulaLatex':r'K(20,7)=0',
  'bodyHtml':math_body(r'<p>The twenty rectangular tensor images of a hypothetical seventh-order AC state would fill their twenty-dimensional output space. The associated covariant channel must have scalar output. Its rank-eight multiplier is nonzero, so the input rank-eight multipoles vanish as well.</p><p>Eighth-order AC requires \(n\ge25\), contradicting \(n=20\). This is an exact equality obstruction, not a numerical search failure.</p>'),
  'references':[{'title':'General equality obstruction and exact multipliers','url':'../ac-subspace-catalogue/research/general-bounds/index.html#equality'},{'title':'Exact odd-order saturation verification','url':'../ac-subspace-catalogue/research/general-bounds/odd-saturation-verification.json'}],'kind':'exact cross-catalogue theorem'}
])
proofs.append({'id':'n14-t5-three-copy','title':'Fourteen qubits cannot be fifth-order AC','summary':'An exact three-copy positivity certificate excludes fifth-order anticoherence for arbitrary complex pure fourteen-qubit states.','formulaLatex':r'K(14,t)=0\quad(t\ge5),\qquad t_{\max}(14)=4',
 'bodyHtml':math_body(r'<p>Average three copies of a hypothetical fifth-order AC state over collective rotations. The positive invariant moment has trace one and is supported on the 680-dimensional space \(\operatorname{Sym}^3(V_7)\).</p><p>Its low-rank contraction equations have exact rank 45 on 47 real invariant coordinates. On the entire kernel, the exact physical identity is \(265256992\operatorname{Tr}X+26961161975p_4+118909381500p_{16}=0\), where \(p_J\) is the total-spin probability of the three-copy moment. Unit trace and nonnegative probabilities contradict this equality.</p><p>The supplied exact verifier reconstructs the equations and checks the ranks, kernel and positive relation. The proof applies to arbitrary complex amplitudes. Together with the fourth-order radical witness it proves that the maximum pure-state AC order is four.</p>'),
 'references':[{'title':'Full proof and exact certificate','url':'../ac-subspace-catalogue/research/n14-t5/index.html'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/n14-t5/independent-verification.json'}],'kind':'exact cross-catalogue theorem'})
proofs.append({'id':'n15-t4-ppt','title':'Fifteen qubits cannot be fourth-order AC','summary':'An exact four-copy certificate uses positivity of the moment and its partial transpose to exclude every pure fourth-order AC state.','formulaLatex':r'K(15,t)=0\quad(t\ge4),\qquad t_{\max}(15)=3',
 'bodyHtml':math_body(r'<p>A fourth-order AC state would give a positive trace-one rotationally averaged four-copy moment \(X\) on \(\operatorname{Sym}^4(V_{15/2})\). Its vanishing low multipoles give 525 necessary contraction equations on 579 real invariant coordinates.</p><p>This moment is a mixture of product projectors across the first copy and the remaining three, so its partial transpose is positive too. After spin flip, its positive invariant blocks are \(Y_L\). An exact rational combination of the equations gives \(0=\operatorname{Tr}X+\sum_J\operatorname{Tr}(C_JB_J)+\sum_L\operatorname{Tr}(Q_LY_L)\), where \(B_J\) denotes the certificate’s dyadically rescaled input coefficient matrices, \(Y_L\) its positive output matrix compressions, and all dual blocks are strictly positive definite. The right side is at least one, a contradiction.</p><p>All 150 input and 522 output positivity pivots are checked with exact rational arithmetic. An independent verifier reconstructs the physical equations and partial-transpose map. This covers arbitrary complex states. The existing exact third-order state therefore has globally maximum AC order three.</p>'),
 'references':[{'title':'Full proof and rational certificate','url':'../ac-subspace-catalogue/research/n15-t4/index.html'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/n15-t4/independent-verification.json'}],'kind':'exact cross-catalogue theorem'})
proofs.extend([
 {'id':'n17-t5-ppt','title':'Seventeen qubits cannot be fifth-order AC','summary':'An exact three-copy partial-transpose positivity certificate excludes every pure fifth-order AC state.','formulaLatex':r'K(17,t)=0\quad(t\ge5),\qquad t_{\max}(17)=4',
  'bodyHtml':math_body(r'<p>A hypothetical fifth-order AC state would give a positive trace-one rotationally averaged three-copy moment \(X\) on \(\operatorname{Sym}^3(V_{17/2})\). Its vanishing low multipoles give 62 necessary contraction equations on 72 real invariant coordinates. As a mixture of product projectors, its partial transpose is positive too.</p><p>After spin flip, let \(Y_L\) denote its positive output compressions and \(x_J\) the certificate’s dyadically rescaled input coefficient matrices. An exact rational combination gives \(0=\operatorname{Tr}X+\sum_J\operatorname{Tr}(C_Jx_J)+\sum_L\operatorname{Tr}(Q_LY_L)\), with all dual matrices strictly positive definite. The right side is at least one, a contradiction.</p><p>Independent reconstruction verifies every physical equation and all 171 positive rational LDL pivots. The proof covers arbitrary complex amplitudes. The existing exact fourth-order radical state therefore has globally maximum AC order four.</p>'),
  'references':[{'title':'Full proof and exact rational certificate','url':'../ac-subspace-catalogue/research/n17-t5/index.html'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/n17-t5/independent-verification.json'}],'kind':'exact cross-catalogue theorem'},
 {'id':'n17-t6-complement','title':'A rank-one complement excludes sixth order at seventeen qubits','summary':'A hypothetical state would produce a pure sixth-order AC complement on fifteen qubits, contradicting the rectangular tensor count.','formulaLatex':r'K((r+1)^2+1,2r)=0\quad(r\ge1),\qquad K(17,6)=0',
  'bodyHtml':math_body(r'<p>The fifteen Hilbert–Schmidt orthonormal rectangular tensors of ranks one through three from spin \(17/2\) to \(15/2\) give orthogonal images with Gram matrix \(I_{15}/18\). Their scaled projector has a one-dimensional complement in dimension sixteen.</p><p>The complete tensor multiplets make this channel covariant, so the complementary pure state inherits the vanishing multipoles through rank six. It would be a pure sixth-order AC state on fifteen qubits. The same tensor count would then require fifteen orthogonal vectors in fourteen dimensions, which is impossible.</p><p>The general argument excludes \(N=(r+1)^2+1\) at order \(2r\) for every integer \(r\ge1\). This short analytical proof is independent of the stronger fifth-order exclusion.</p>'),
  'references':[{'title':'Short proof and general family','url':'../ac-subspace-catalogue/research/n17-t6/index.html'},{'title':'Exact tensor verification','url':'../ac-subspace-catalogue/research/n17-t6/verification.json'}],'kind':'exact cross-catalogue theorem'}
])
proofs.append({'id':'n18-t6-three-copy','title':'Eighteen qubits cannot be sixth-order AC','summary':'An exact positive three-copy trace–probability identity excludes every pure sixth-order AC state.','formulaLatex':r'K(18,t)=0\quad(t\ge6),\qquad t_{\max}(18)=5',
 'bodyHtml':math_body(r'<p>A hypothetical sixth-order AC state would give a positive trace-one rotationally averaged moment \(X\) on \(\operatorname{Sym}^3(V_9)\), of dimension 1330. Eighty independent exact equations on 84 invariant coordinates leave a four-dimensional kernel.</p><p>Throughout that kernel, \(\alpha\operatorname{Tr}X+\beta_1p_1+\beta_3p_3+\beta_4p_4+\beta_6p_6=0\), where \(p_J\) is the physical total-spin probability and all five coefficients are explicit strictly positive integers. Trace one and nonnegative probabilities contradict this identity.</p><p>An independent exact verifier reconstructs every equation, the full kernel and all 25 probabilities from every magnetic descendant. The proof covers arbitrary complex states. The existing Julia-source fifth-order state therefore has globally maximum AC order five.</p>'),
 'references':[{'title':'Full identity, proof and integer certificate','url':'../ac-subspace-catalogue/research/n18-t6/index.html'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/n18-t6/independent-verification.json'},{'title':'Fifth-order witness and optimal subspace dimension','url':'../ac-subspace-catalogue/research/n18-t5/index.html'}],'kind':'exact cross-catalogue theorem'})
proofs.append({'id':'n19-t6-three-copy','title':'Nineteen qubits cannot be sixth-order AC','summary':'An exact positive three-copy trace–probability identity excludes every pure sixth-order AC state.','formulaLatex':r'K(19,t)=0\quad(t\ge6)',
 'bodyHtml':math_body(r'<p>A hypothetical sixth-order AC state gives a positive trace-one rotationally averaged three-copy moment \(X\) on \(\operatorname{Sym}^3(V_{19/2})\), of dimension 1540. Eighty-eight independent exact contraction equations on 94 real invariant coordinates leave a six-dimensional kernel.</p><p>On this entire kernel, \(\alpha\operatorname{Tr}X+\sum_J\beta_Jp_J=0\), where \(J\in\{3/2,5/2,15/2,17/2,19/2,39/2\}\), and every coefficient is an explicit strictly positive integer. Trace one and nonnegative probabilities contradict this identity.</p><p>The independent verifier reconstructs the complete representation, selected equations, full kernel and every physical probability using exact arithmetic. This excludes arbitrary complex states and all higher orders.</p>'),
 'references':[{'title':'Full identity, proof and certificate','url':'../ac-subspace-catalogue/research/n19-t6/index.html'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/n19-t6/independent-verification.json'}],'kind':'exact cross-catalogue theorem'})
proofs.append({'id':'n19-t5-four-copy','title':'Nineteen qubits cannot be fifth-order AC','summary':'An exact four-copy matrix-positivity certificate excludes every pure fifth-order AC state.','formulaLatex':r'K(19,t)=0\quad(t\ge5),\qquad t_{\max}(19)=4',
 'bodyHtml':math_body(r'<p>A hypothetical fifth-order AC state gives a positive trace-one rotationally averaged moment \(X\) on \(\operatorname{Sym}^4(V_{19/2})\), of dimension 8855. Its 37 spin sectors supply 1522 real symmetric multiplicity coordinates. The vanishing low multipoles imply 1380 selected physical contraction equations.</p><p>An exact rational combination gives \(0=\operatorname{Tr}X+\sum_J\operatorname{Tr}(C_Jx_J)\), where \(x_J\succeq0\) are the certificate’s rescaled moment matrices and every \(C_J\succ0\). The right side is at least one, which is impossible. The independent verifier reconstructs every equation and all physical trace factors, and checks 277 strictly positive rational factorization pivots.</p><p>The proof covers arbitrary complex amplitudes. Together with the five-component radical fourth-order state, it proves that the maximum pure AC order at nineteen qubits is four. Every higher order is excluded by nesting.</p>'),
 'references':[{'title':'Full proof and rational certificate','url':'../ac-subspace-catalogue/research/n19-t5/index.html'},{'title':'Independent exact verification','url':'../ac-subspace-catalogue/research/n19-t5/independent-verification.json'},{'title':'Exact fourth-order witness','url':'../ac-subspace-catalogue/research/n19-t4/index.html'}],'kind':'exact cross-catalogue theorem'})
proofs.append({'id': 'n20-t6-three-copy', 'title': 'Twenty qubits cannot be sixth-order AC', 'summary': 'An exact three-copy matrix-positivity certificate excludes every pure sixth-order AC state.', 'formulaLatex': 'K(20,t)=0\\quad(t\\ge6),\\qquad t_{\\max}(20)=5', 'bodyHtml': '<p>A hypothetical sixth-order state supplies a positive trace-one invariant three-copy moment <span data-tex="X"></span> on <span data-tex="\\operatorname{Sym}^3(V_{10})"></span>, of dimension 1771. Its 29 spin sectors give 108 real symmetric multiplicity coordinates. Vanishing multipoles impose 95 selected physical contraction equations.</p><p>An exact rational combination gives <span data-tex="0=\\operatorname{Tr}X+\\sum_J\\operatorname{Tr}(C_Jx_J)"></span>, where <span data-tex="x_J\\succeq0"></span> are the rescaled physical moment matrices and every <span data-tex="C_J\\succ0"></span>. The right side is at least one, a contradiction. The independent verifier reconstructs the full representation, every selected equation and trace, and all 61 positive rational factorization pivots.</p><p>This covers arbitrary complex states. The existing exact fifth-order Julia-source witness therefore has globally maximum pure AC order five; all higher orders are excluded by nesting.</p>', 'references': [{'title': 'Proof and exact certificate', 'url': '../ac-subspace-catalogue/research/n20-t6/index.html'}, {'title': 'Complete LaTeX proof', 'url': '../ac-subspace-catalogue/research/n20-t6/proof.tex'}, {'title': 'Independent exact verification', 'url': '../ac-subspace-catalogue/research/n20-t6/independent-verification.json'}], 'kind': 'exact cross-catalogue theorem'})
proofs.extend([
 {'id':'n23-t6-four-copy','title':'Twenty-three qubits: maximum pure AC order is five','summary':'Certified algebraic fifth-order attainment and an exact four-copy sixth-order exclusion prove the maximum.','formulaLatex':r't_{\max}(23)=5',
  'bodyHtml':math_body(r'<p>A rational contraction certificate defines a unique exact algebraic state satisfying \(\rho_5=I_6/6\). Its decimal components are approximations to that exactly defined root.</p><p>Independently, a hypothetical sixth-order state produces a positive, trace-one four-copy moment. Its vanishing low multipoles impose exact equations. A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of the vanishing equations and nonnegative matrix traces, a contradiction.</p><p>The existence and exclusion certificates are independently verified with exact arithmetic. They prove that the globally maximum pure AC order is five, without restricting the support or symmetry of competing states.</p>'),
  'references':[{'title':'Exact existence and maximum-order proof','url':'./research/n23-n25/index.html#n23'},{'title':'Certified algebraic existence','url':'./research/n23-n25/n23-t5/proof.tex'},{'title':'Universal sixth-order exclusion','url':'./research/n23-n25/n23-t6/proof.tex'},{'title':'Independent exact exclusion verification','url':'./research/n23-n25/n23-t6/independent-verification.json'}],'kind':'exact catalogue theorem'},
 {'id':'n25-t7-ppt','title':'Twenty-five qubits cannot be seventh-order AC','summary':'An exact three-copy partial-transpose positivity certificate excludes every pure seventh-order AC state.','formulaLatex':r't_{\max}(25)\le6',
  'bodyHtml':math_body(r'<p>A hypothetical seventh-order state produces a positive, trace-one three-copy moment and a positive partial time reversal. Its vanishing low multipoles impose exact contraction equations. A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of those vanishing equations and nonnegative matrix traces, a contradiction.</p><p>The independent verifier reconstructs every selected physical equation and the partial-transpose map, and verifies the rational positive certificate matrices. The proof covers arbitrary complex symmetric states.</p><p>A new radical fifth-order state has \(\rho_5=I_6/6\). The stronger four-copy sixth-order exclusion proves \(t_{\max}(25)=5\). This seventh-order certificate is retained as an auxiliary result.</p>'),
  'references':[{'title':'Radical attaining state and proved maximum','url':'./research/n23-n25/index.html#n25'},{'title':'Complete upper-bound proof','url':'./research/n23-n25/n25-t7/proof.tex'},{'title':'Independent exact exclusion verification','url':'./research/n23-n25/n25-t7/independent-verification.json'}],'kind':'exact catalogue theorem'},
 {'id':'n27-t8-three-copy','title':'Twenty-seven qubits cannot be eighth-order AC','summary':'An exact three-copy matrix-positivity certificate excludes every pure eighth-order AC state.','formulaLatex':r't_{\max}(27)\le7',
  'bodyHtml':math_body(r'<p>A hypothetical eighth-order state gives a positive, trace-one rotationally averaged three-copy moment. Vanishing low multipoles imply exact contraction equations. A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of those vanishing equations and nonnegative matrix traces, a contradiction.</p><p>The independent exact verifier reconstructs the physical representation, every selected equation and trace factor, and all positive certificate matrices. The argument covers arbitrary complex states. It supplies an upper bound; it does not prove that the reported fifth-order library state is optimal.</p>'),
  'references':[{'title':'Proof and exact certificate','url':'./research/n27-t8/index.html'},{'title':'Independent exact verification','url':'./research/n27-t8/reports/independent-verification.json'}],'kind':'exact catalogue certificate'},
 {'id':'n24-t8-rectangular','title':'Twenty-four qubits: maximum pure AC order is seven','summary':'An exact octahedral seventh-order state attains the maximum; rectangular tensor images exclude eighth order.','formulaLatex':r't_{\max}(24)=7',
  'bodyHtml':math_body(r'<p>An eighth-order AC state would send the Hilbert–Schmidt orthonormal rectangular spin tensors of ranks one through four, from spin twelve to spin eleven, to mutually orthogonal nonzero vectors. There are \(3+5+7+9=24\) such images, but the output space has dimension \(23\), a contradiction.</p><p>An explicit seven-component radical state has \(\rho_7=I_8/8\), verified exactly. Thus the globally maximum pure AC order at twenty-four qubits is seven. Every higher order is excluded by nesting.</p>'),
  'references':[{'title':'Analytical state and complete maximum-order proof','url':'./research/n24-n26/index.html#n24'},{'title':'Complete LaTeX proof','url':'./research/n24-n26/n24-t7/proof.tex'},{'title':'Independent exact state verification','url':'./research/n24-n26/n24-t7/independent-verification.json'}],'kind':'exact catalogue theorem'},
 {'id':'n26-t7-ppt','title':'Twenty-six qubits: maximum pure AC order is six','summary':'A certified algebraic sixth-order state attains the maximum; an exact three-copy partial-transpose certificate excludes seventh order.','formulaLatex':r't_{\max}(26)=6',
  'bodyHtml':math_body(r'<p>A hypothetical seventh-order state produces a positive, trace-one rotation-averaged three-copy moment and a positive partial time reversal. Vanishing low multipoles impose exact contraction equations. A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of those vanishing equations and nonnegative matrix traces, a contradiction. The independent verifier reconstructs the physical equations and the complete partial-transpose map.</p><p>Sixth-order existence is proved separately by a rational contraction certificate for the reduced-state equations. It defines a unique exact algebraic state in an isolating box. This is an exact existence proof, rather than a closed-form radical expression or a claim that saved decimal amplitudes are exact. Together these results prove that the maximum pure AC order is six.</p>'),
  'references':[{'title':'Exact existence and exclusion proofs','url':'./research/n24-n26/index.html#n26'},{'title':'Algebraic existence proof','url':'./research/n24-n26/n26-t6/proof.tex'},{'title':'Independent exact existence verification','url':'./research/n24-n26/n26-t6/independent-verification.json'},{'title':'Seventh-order exclusion proof','url':'./research/n24-n26/n26-t7/proof.tex'},{'title':'Independent exact exclusion verification','url':'./research/n24-n26/n26-t7/independent-verification.json'}],'kind':'exact catalogue theorem'},
 {'id':'n22-t6-four-copy','title':'Twenty-two qubits: maximum pure AC order is five','summary':'An exact four-copy matrix-positivity certificate excludes every pure sixth-order AC state; an analytical fifth-order state attains the maximum.','formulaLatex':r't_{\max}(22)=5',
  'bodyHtml':math_body(r'<p>A hypothetical sixth-order state gives a positive, trace-one rotationally averaged four-copy moment \(X\). Vanishing multipoles through rank six imply exact linear contraction equations. A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of those vanishing equations and nonnegative matrix traces, a contradiction.</p><p>An independent exact verifier reconstructs the physical representation, every selected equation and trace factor, and all positive certificate matrices. The argument covers arbitrary complex states and requires no support or symmetry restriction.</p><p>The new five-component radical state has \(\rho_5=I_6/6\), so the globally maximum AC order at twenty-two qubits is five. Every higher order is excluded by nesting.</p>'),
  'references':[{'title':'Analytical attaining state and complete proof','url':'./research/n21-n22/index.html#n22'},{'title':'Complete LaTeX exclusion proof','url':'./research/n21-n22/n22-t6/proof.tex'},{'title':'Exact four-copy certificate','url':'./research/n21-n22/n22-t6/certificate.json'},{'title':'Independent exact verification','url':'./research/n21-n22/n22-t6/independent-verification.json'}],'kind':'exact catalogue certificate'},
 {'id':'n21-t6-ppt','title':'Twenty-one qubits cannot be sixth-order AC','summary':'An exact three-copy partial-transpose positivity certificate excludes every pure sixth-order AC state.','formulaLatex':r't_{\max}(21)\le5',
  'bodyHtml':math_body(r'<p>A hypothetical sixth-order state gives a positive, trace-one rotationally averaged three-copy moment \(X\). Since this moment is an average of tensor powers of pure-state projectors, its partial transpose is also positive. Vanishing multipoles through rank six impose exact linear equations.</p><p>A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of those vanishing equations and nonnegative matrix traces. This contradicts \(\operatorname{Tr}X=1\). An independent exact verifier reconstructs the physical equations and the partial-transpose map, and verifies the positive certificate matrices. The proof covers arbitrary complex states.</p><p>The stronger six-copy fifth-order exclusion proves \(t_{\max}(21)=4\). This three-copy sixth-order certificate is retained as an auxiliary result.</p>'),
  'references':[{'title':'Exact states and proved maximum orders','url':'./research/n21-n22/index.html'},{'title':'Complete proof','url':'./research/n21-n22/n21-t6/proof.tex'},{'title':'Exact certificate','url':'./research/n21-n22/n21-t6/certificate.json'},{'title':'Independent verification','url':'./research/n21-n22/n21-t6/independent-verification.json'}],'kind':'exact catalogue certificate'},
 {'id':'n22-t7-three-copy','title':'Twenty-two qubits cannot be seventh-order AC','summary':'An exact three-copy matrix-positivity certificate excludes every pure seventh-order AC state.','formulaLatex':r't_{\max}(22)\le6',
  'bodyHtml':math_body(r'<p>A hypothetical seventh-order state gives a positive, trace-one rotationally averaged three-copy moment \(X\). Vanishing multipoles through rank seven imply exact contraction equations. A rational separating identity expresses \(-\operatorname{Tr}X\) as a sum of those vanishing equations and nonnegative matrix traces, a contradiction.</p><p>An independent verifier reconstructs the physical equations, trace factors and complete invariant representation, and checks the positive certificate matrices with exact arithmetic. The argument covers arbitrary complex states.</p><p>This is an additional seventh-order exclusion. The stronger four-copy sixth-order exclusion proves that the maximum pure AC order at twenty-two qubits is five.</p>'),
  'references':[{'title':'Exact states and proved maximum orders','url':'./research/n21-n22/index.html'},{'title':'Complete proof','url':'./research/n21-n22/n22-t7/proof.tex'},{'title':'Exact certificate','url':'./research/n21-n22/n22-t7/certificate.json'},{'title':'Independent verification','url':'./research/n21-n22/n22-t7/independent-verification.json'}],'kind':'exact catalogue certificate'}
])
proofs.extend([{'id': 'n21-t5-six-copy', 'title': 'Twenty-one qubits: maximum pure AC order is four', 'summary': 'A rigorous six-copy positivity certificate excludes every fifth-order state; an exact fourth-order radical state attains the maximum.', 'formulaLatex': 't_{\\max}(21)=4', 'bodyHtml': '<p>A hypothetical fifth-order state gives a positive, trace-one rotationally averaged six-copy moment. Vanishing multipoles through rank five impose linear contraction equations.</p><p>A strictly positive combination of these equations is certified using exact factorial Clebsch–Gordan sums and outward-rounded interval arithmetic. Rigorous projection and polar-normalization bounds control the complete symmetric representation. The positive certificate matrices contradict trace one.</p><p>The proof covers arbitrary complex symmetric states. The independently checked fourth-order radical state attains the maximum, and every higher order is excluded by nesting.</p>', 'references': [{'title': 'Analytical attaining state and maximum-order proof', 'url': './research/n21-n22/index.html#n21'}, {'title': 'Complete LaTeX proof', 'url': './research/n21-n22/n21-t5/proof.tex'}, {'title': 'Independent validated verification', 'url': './research/n21-n22/n21-t5/independent-verification.json'}, {'title': 'Complete certificate and verifier bundle', 'url': './research/n21-n22/n21-t5/certificate-bundle.zip'}], 'kind': 'validated catalogue theorem'}, {'id': 'n25-t6-four-copy-ppt', 'title': 'Twenty-five qubits: maximum pure AC order is five', 'summary': 'An exact four-copy partial-transpose certificate excludes every sixth-order state; an exact fifth-order radical state attains the maximum.', 'formulaLatex': 't_{\\max}(25)=5', 'bodyHtml': '<p>A hypothetical sixth-order state gives a positive, trace-one four-copy moment with positive partial transposes across the one–three and two–two splits. Vanishing multipoles through rank six impose exact contraction equations.</p><p>A rational separating identity expresses the negative trace as a sum of those vanishing equations and nonnegative matrix and vector expectations. The independently reconstructed physical representation, both partial-transpose maps and all positive certificate factors give a contradiction.</p><p>This excludes arbitrary complex symmetric states without a support or constellation-symmetry restriction. The exact fifth-order radical state attains the maximum; every higher order is excluded by nesting.</p>', 'references': [{'title': 'Exact attaining state and maximum-order proof', 'url': './research/n23-n25/index.html#n25'}, {'title': 'Complete LaTeX proof', 'url': './research/n23-n25/n25-t6/proof.tex'}, {'title': 'Exact rational separating identity', 'url': './research/n23-n25/n25-t6/source-identity.json'}, {'title': 'Independent exact verification', 'url': './research/n23-n25/n25-t6/independent-verification.json'}, {'title': 'Complete certificate and verifier bundle', 'url': './research/n23-n25/n25-t6/certificate-bundle.zip'}], 'kind': 'exact catalogue theorem'}])
proofs.extend(next_batch['proofs'])
# The Casimir identity of a pure state is one of the forbidden spin channels.
# Check every dual before using it as a stronger exclusion than the size tests.
import runpy
casimir_dir=ROOT/'research/casimir'
check_dual=runpy.run_path(str(casimir_dir/'verify.py'))['verify']
casimir_bounds={}
for record in read('research/casimir/certificates.json')['records']:
    check_dual(record)
    casimir_bounds[record['n']]=record['upper']
assert sorted(casimir_bounds)==list(range(31,101))
sources.append({**{"id":"pi-codes-2612","title":"Optimal bounds on permutation-invariant quantum error-correcting codes","authors":"Thomas van Meer, Vladyslav Visnevskyi, Liam J. Bond, Jiří Minář, Maris Ozols and Arghavan Safavi-Naini","year":2026,"url":"https://arxiv.org/abs/2612.19024v1"},
 'notes':'Preprint arXiv:2612.19024v1. Lemma A.4 gives the pure-state Casimir identity. The catalogue extends this test to all forbidden spin channels and supplies independent rational certificates.'})
proofs.append({
 'id':'casimir-two-copy','title':'Two-copy spin constraints for 31 to 100 qubits',
 'summary':'For two identical copies, exchange symmetry permits only total spins N, N−2, … . An exact linear combination of the multipole conditions is strictly negative in every allowed channel.',
 'formulaLatex':r'p_J=\|\Pi_J\psi^{\otimes 2}\|^2,\quad p_J=0\ \text{if }N-J\text{ is odd}',
 'bodyHtml':math_body(r'<p>For a pure symmetric state, the Casimir identity of van Meer et al. is the condition \(p_{N-1}=0\). Imposing every forbidden channel, together with nonnegativity of the remaining spin probabilities and squared multipole norms, gives a stronger test.</p><p>For each qubit count we supply a rational certificate excluding the first order above the stated bound. Any higher order would also satisfy the excluded conditions. Feasibility at the preceding order only concerns these linear constraints. An actual state requires a separate witness.</p>'),
 'references':[{'title':'Upper bounds by qubit number, proof and certificates','url':'./research/casimir/index.html'},
               {'title':'van Meer et al. · Lemma A.4, Eq. (63)','url':'https://arxiv.org/pdf/2612.19024v1#page=19'}]})
packing_path = '../ac-subspace-catalogue/research/packing-complements/'
packing = runpy.run_path(str(ROOT / packing_path / 'verify.py'))
packing_bounds = {n:t-1 for n,t in packing['pure_bounds']()}
proofs.append({
    'id':'packing-complement',
    'title':'Pure-state bounds from rectangular packing complements',
    'summary':'A rational inequality excludes the indicated order and all higher orders at each listed qubit number.',
    'formulaLatex':r'Q_{\perp}=I_{\mathrm{sym},N-h}-\sum_{i=0}^{\lfloor(t-h)/2\rfloor}Q_i',
    'bodyHtml':math_body(r'<p>For a hypothetical pure AC state the rectangular spin tensors send the state to mutually orthogonal vectors. Their spin sectors have projectors \(Q_i\). Applying the weight transform of van Meer et al. to the unused orthogonal complement \(Q_{\perp}\) and its overlaps with the occupied sectors gives additional nonnegative linear forms in the original spin weights. The certificate combines them into a strictly negative expression for every admissible distribution, a contradiction.</p>'),
    'references':[{'title':'Proof and excluded orders','url':packing_path+'README.md'},
                  {'title':'Rational certificates','url':packing_path+'pure.json'},
                  {'title':'Exact bound verifier','url':packing_path+'verify.py'},
                  {'title':'van Meer et al. · Appendix B.3, Eq. (77)','url':'https://arxiv.org/pdf/2612.19024v1#page=24'}]})
triple_path = './research/three-copy-pure/'
triple = runpy.run_path(str(ROOT / triple_path / 'verify.py'))
triple_bounds = {n:t-1 for n,t in triple['bounds']()}
assert triple_bounds == {31:7, 32:7, 36:8}
def triple_certificate(n):
    t = triple_bounds[n]+1
    return {'title':f'Three-copy certificate for N={n}, t={t}', 'url':triple_path+f'n{n}-t{t}.json'}
proofs.append({
    'id':'three-copy-pure',
    'title':'Three-copy bounds at 31, 32 and 36 qubits',
    'summary':'A positive partial transpose and the vanishing spin moments exclude order eight at 31 and 32 qubits and order nine at 36 qubits.',
    'formulaLatex':r't_{\max}(31)\le7,\qquad t_{\max}(32)=7,\qquad t_{\max}(36)=8',
    'bodyHtml':math_body(r'<p>For a hypothetical pure state, rotational averaging of three copies of its projector produces a trace-one positive matrix with positive partial transpose. The low-rank spin moments impose linear identities. In the total-spin decomposition, the certificate combines those identities with a positive test on the partial transpose to force the trace to vanish.</p><p>The algebraic states at 32 and 36 qubits attain the resulting upper bounds. At 31 qubits the exact sixth-order witness leaves order seven unresolved.</p>'),
    'references':[{'title':'Proof of the three-copy bounds','url':triple_path+'README.md'},
                  *[triple_certificate(n) for n in sorted(triple_bounds)],
                  {'title':'Verification report','url':triple_path+'verification.json'},
                  {'title':'Certificate verifier','url':triple_path+'verify.py'}]})
proof_by_id={p['id']:p for p in proofs}
MAX_N=read('research/library42/config.json')['maxQubits']
MAX_ORDER=next(t for t in range(1,MAX_N+2) if ((t//2+1)**2 if t%2==0 else (t//2+1)*(t//2+2))>MAX_N)
core=list(range(1,MAX_N+1));states=witnesses['states'];extended=[];entries=[]

new_root = ROOT.parent/'ac-subspace-catalogue/research/macwilliams-maxima'
new_results = runpy.run_path(str(new_root/'representatives.py'))
new_path = '../ac-subspace-catalogue/'+new_results['PATH']
strict_orders = runpy.run_path(str(ROOT/'scripts/verify_high_order.py'))['strict_orders']
strict_lines = dict(strict_orders(new_root))
proof_id = new_results['EXISTENCE']
proof = {
    'id':proof_id,
    'title':'Exact algebraic witnesses from the Liège library',
    'summary':'A rational contraction certifies existence through the indicated order for the listed algebraic states.',
    'formulaLatex':r'\rho_t=I_{\mathrm{sym},t}/(t+1)',
    'bodyHtml':math_body(r'<p>Each witness is the unique root of a rational quadratic system in an explicit isolating box. Rational interpolation or exact row reduction proves every Dicke reduction identity. For the 55 high-order witnesses, interval arithmetic also bounds a specified entry of \(\rho_{t+1}-I/(t+2)\) away from zero throughout the box. This proves the individual order. A global maximum requires an independent exclusion.</p>'),
    'references':[{'title':'Proof and reproduction instructions','url':new_path+'README.md'},
                  {'title':'Rational witness data','url':new_path+'witnesses.json'},
                  {'title':'High-order rational witness data','url':new_path+'high-order.json'},
                  {'title':'Exact witness verifier','url':new_path+'verify_witnesses.py'},
                  {'title':'Strict order verifier','url':'./scripts/verify_high_order.py'}],
    'kind':'exact algebraic existence',
}
proofs.append(proof)
proof_by_id[proof_id] = proof
for state in new_results['records']():
    if state['k']!=1:
        continue
    n,t=state['n'],state['t']
    state_id=f"algebraic-n{n}-t{t}-liege"
    coefficients=state['rows'][0]
    seed=next(st for st in states if st['id']==state['seed'])
    geometry={}
    close_to_seed = all(abs(a-b)<1e-12 for pair,original in zip(coefficients,seed['coefficients'])
                        for a,b in zip(pair,original))
    if n>42 and close_to_seed and seed.get('majoranaPoints'):
        # A reoriented symmetry-adapted state needs fresh Majorana roots.
        geometry={'majoranaPoints':seed['majoranaPoints'],'partition':seed['partition']}
    certificate='../ac-subspace-catalogue/'+state['certificate']
    definition=dict(state['definition'],certificate=certificate)
    states.append({
        'id':state_id,'n':n,'achievedOrder':t,'witnessesOrders':list(range(1,t+1)),
        'label':f'Certified algebraic witness through AC order {t}',
        'status':'proven-existence',
        'stateLatex':r'|\psi\rangle=\sum_{r=0}^{'+str(n)+r'}c_{r1}|D_{'+str(n)+r'}^{(r)}\rangle,\quad '+state['formula'],
        'support':[r for r,z in enumerate(coefficients) if any(z)],
        'coefficients':coefficients,
        **geometry,
        'implicitAlgebraicDefinition':definition,
        'coefficientConvention':'Normalized Dicke basis. The coefficient parameters are given by the isolating box.',
        'normalization':'Verified exactly by the Gram equations.',
        'references':[{'title':'Exact witness and verifier','url':new_path+'README.md'},
                      {'title':'Rational coordinate box','url':certificate},
                      {'title':'Liège numerical starting state','url':f'./index.html#n={n}&t={t}&state={state["seed"]}'}],
        'provenance':'Exact algebraic construction from a Liège library starting state.',
        'notes':'The displayed Dicke coefficients approximate the centre of the isolating box.',
        'verification':{'exactAC':True,'exactNormalization':True,'method':'Rational contraction and exact Dicke partial trace identities.',
                        'reductions':[{'t':q,'identityVerified':True,'frobeniusDistanceSquared':'0','purity':f'1/{q+1}'} for q in range(1,t+1)]},
    })

    if certificate.endswith('/high-order.json'):
        witness = states[-1]
        verification = witness['verification']
        verification['reductions'].append({'t':t+1, 'identityVerified':False})
        verification['nextOrderInterval'] = strict_lines[n,t]
        witness['references'].append({'title':'Strict order verifier','url':'./scripts/verify_high_order.py'})

# Preserve the public site's Dicke formula formatting when rebuilding.
simplifier=ROOT.parent/'scripts/simplify_state_formulas.py'
if simplifier.exists():
    simplify_formula=runpy.run_path(str(simplifier))['simplify_state_formula']
    for state in states:
        if state.get('stateLatex'):state['stateLatex']=simplify_formula(state['stateLatex'])
for n in core+extended:
 for t in range(1,min(n,MAX_ORDER)+1):
    candidates=sorted([s for s in states if s['n']==n and s['achievedOrder']>=t],key=lambda s:(s.get('status')=='numerical',s['achievedOrder']!=t,s['achievedOrder'],s['id']))
    proof=None
    if 2*t>n:proof='schmidt-rank'
    elif (t//2+1)**2>n+1:proof='tensor-gram-even'
    elif n%2==1 and n>=5 and t>=(n-1)//2:proof='odd-complement-rank'
    elif n==8 and t>=4:proof='n8-t4-certificate'
    elif n==9 and t>=3:proof='n9-t3-four-copy'
    elif n==10 and t>=4:proof='n10-t4-cubic'
    elif n==11 and t>=4:proof='n11-t4-cubic'
    elif n==13 and t>=4:proof='n13-t4-four-copy'
    elif n==14 and t>=5:proof='n14-t5-three-copy'
    elif n==15 and t>=4:proof='n15-t4-ppt'
    elif n==20 and t>=6:proof='n20-t6-three-copy'
    elif n==21 and t>=5:proof='n21-t5-six-copy'
    elif n==22 and t>=6:proof='n22-t6-four-copy'
    elif n==23 and t>=6:proof='n23-t6-four-copy'
    elif n==24 and t>=8:proof='n24-t8-rectangular'
    elif n==25 and t>=6:proof='n25-t6-four-copy-ppt'
    elif n==26 and t>=7:proof='n26-t7-ppt'
    elif n in next_batch_bounds and t>=next_batch_bounds[n]['excludedOrder']:proof=next_batch_bounds[n]['proofId']
    elif n==27 and t>=8:proof='n27-t8-three-copy'
    elif n==19 and t>=6:proof='n19-t6-three-copy'
    elif n==19 and t>=5:proof='n19-t5-four-copy'
    elif n==18 and t>=6:proof='n18-t6-three-copy'
    elif n==17 and t>=6:proof='n17-t6-complement'
    elif n==17 and t>=5:proof='n17-t5-ppt'
    elif n==16 and t>=6:proof='n16-t6-rectangular-equality'
    elif n==20 and t>=7:proof='n20-t7-rectangular-equality'
    elif (t%2==0 and n<(t//2+1)**2) or (t%2==1 and n<(t//2+1)*(t//2+2)):proof='rectangular-tensor-pure'
    elif n in triple_bounds and t>triple_bounds[n]:proof='three-copy-pure'
    elif n in packing_bounds and t>packing_bounds[n]:proof='packing-complement'
    elif n in casimir_bounds and t>casimir_bounds[n]:proof='casimir-two-copy'
    entry={'id':f'n{n}-t{t}','n':n,'t':t,'stateIds':[s['id'] for s in candidates]}
    exact_candidates=[s for s in candidates if s.get('status')!='numerical']
    if exact_candidates:
        assert not proof,(n,t,proof)
        entry.update(status='exists',notes='Exact existence is certified. The default representative matches the requested order when available; higher-order alternatives are explicitly labelled.',references=exact_candidates[0]['references'])
    elif candidates:
        assert not proof,(n,t,proof)
        entry.update(status='numerical',notes='The saved library state agrees numerically with this AC order. No exact existence proof or optimality claim is made. If its reported order is higher than this cell, it serves as a higher-order witness only.',references=candidates[0]['references'])
    elif proof:
        entry.update(status='impossible',proofId=proof,notes=proof_by_id[proof]['summary'],references=proof_by_id[proof]['references'])
    elif (n,t) in [(9,3),(10,4)]:
        claim=next(r for r in restrictions['reportedExclusionsWithoutLocatedProof'] if r['N']==n and r['t']==t)
        entry.update(status='reported_absent',notes='The cited paper states nonexistence. A general exclusion proof was not identified or verified in this catalogue; this is kept separate from proved impossibility.',references=refs(claim['references']))
    else:
        entry.update(status='unknown',notes='Neither an exact witness nor a general exclusion proof is established by this catalogue for this cell. This is an evidence gap here, not a claim that the problem is open.',references=[])
        if (n,t)==(29,6):
            entry['notes']='An exact fifth-order state exists and every seventh-order pure state is excluded. Sixth-order existence remains unresolved in this catalogue.'
            entry['references']=[{'title':'Exact fifth-order state and rigorous bounds','url':f'./research/n27-n30/index.html#n{n}'},{'title':'Universal seventh-order exclusion','url':f'./research/n27-n30/n{n}-t7/proof.tex'},{'title':'Scoped numerical research report','url':'./research/n27-n30/order6-search-report.json'}]
        if (n,t)==(11,4):
            claim=next(r for r in restrictions['reportedExclusionsWithoutLocatedProof'] if r['N']==n and r['t']==t)
            entry['notes']+=' The numerical survey explicitly distinguishes failed convergence from nonexistence.';entry['references']=refs(claim['references'])
    if proof=='three-copy-pure':
        entry['orderUpperBound']=triple_bounds[n]
        entry['notes']=f'The three-copy certificate gives t ≤ {triple_bounds[n]} for {n} qubits.'
    if proof in ('casimir-two-copy', 'packing-complement'):
        bound = min(packing_bounds.get(n,n), casimir_bounds.get(n,n))
        entry['orderUpperBound']=bound
        source = 'packing complement' if n in packing_bounds else 'two-copy'
        entry['notes']=f'The {source} certificate gives t ≤ {bound} for {n} qubits.'
    entries.append(entry)

for state in states:
    if state.get('status')=='numerical':
        state['verification']['globalMaximumOrderProven']=False
        continue
    next_entry=next((e for e in entries if e['n']==state['n'] and e['t']==state['achievedOrder']+1),None)
    state['verification']['globalMaximumOrderProven']=bool(next_entry and next_entry['status']=='impossible')
    if state['verification']['globalMaximumOrderProven']:
        state['verification']['maximumOrderProofId']=next_entry['proofId']
        if next_entry['proofId']=='three-copy-pure':
            state['notes']+=f" This witness attains the maximum. A three-copy positivity certificate excludes order {next_entry['t']}."
            state['references'].extend([{'title':'Proof of the maximum AC order','url':triple_path+'README.md'},
                                        triple_certificate(state['n'])])
        if state['n']==27:state['notes']='This exact radical state has globally maximum AC order five. An independently validated six-copy partial-transpose positivity certificate excludes every sixth-order pure symmetric state, for arbitrary complex amplitudes.'
        if state['n']==28:state['notes']='This exact algebraic state has globally maximum AC order six. A rigorous four-copy positivity certificate excludes every seventh-order pure symmetric state, for arbitrary complex amplitudes. Its components are defined by a certified isolated polynomial root; the displayed decimals and Majorana coordinates render that exact state.'
        if state['n']==30:state['notes']='This explicit octahedral radical state has globally maximum AC order seven. An independently reconstructed exact rational three-copy positivity certificate excludes every eighth-order pure symmetric state, for arbitrary complex amplitudes.'
        if state['n']==21:state['notes']='This exact radical state has globally maximum AC order four. A rigorously validated six-copy positivity certificate excludes every fifth-order pure symmetric state, for arbitrary complex amplitudes.'
        if state['n']==25:state['notes']='This exact radical state has globally maximum AC order five. An independently reconstructed exact four-copy partial-transpose positivity certificate excludes every sixth-order pure symmetric state, for arbitrary complex amplitudes.'
        if state['n']==15:state['notes']='This exact third-order formula from the supplied Julia source has globally maximum AC order three. An exact four-copy partial-transpose positivity certificate excludes every fourth-order state, for arbitrary complex amplitudes.'
        if state['n']==20:state['notes']='This exact fifth-order state from the supplied Julia source has globally maximum AC order five: an independently reconstructed three-copy matrix-positivity certificate excludes every sixth-order pure state with arbitrary complex amplitudes.'
        if state['n']==19:state['notes']='This exact five-component radical state has globally maximum AC order four. A four-copy matrix-positivity certificate excludes every pure fifth-order state with arbitrary complex amplitudes. A separate three-copy probability identity excludes sixth order independently.'
        if state['n']==18:state['notes']='This exact fifth-order state from the supplied Julia source has globally maximum AC order five. An independently reconstructed three-copy positive trace–probability certificate excludes every pure sixth-order state, for arbitrary complex amplitudes.'
        if state['n']==18:
            state['notes']+=' Its fourth-order one-dimensional span is also optimal: a separate auxiliary-spin-three proof gives K(18,4)=1.'
            state['references'].append({'title':'Fourth-order subspace maximum: short analytical proof','url':'../ac-subspace-catalogue/research/n18-t4/index.html'})
        if state['n']==17:state['notes']='This exact fourth-order radical state has globally maximum AC order four: an independently verified three-copy partial-transpose positivity certificate excludes every pure fifth-order state. A complex-conjugate representative is also given in the source catalogue.'
        if state['n']==14:state['notes']='This exact fourth-order state has globally maximum AC order four: every fifth-order state is excluded by an exact three-copy positivity certificate. A complex-conjugate representative is also given in the source catalogue.'


# A proposed maximum is a statement about the qubit number, independent of
# whether one displayed representative is exact or numerical. Use primary web
# records, not degeneracy-specific or superseded lower-order source examples.
def proposal_sources(state):
    result=[]
    if re.fullmatch(r'acs\.\d+\.\d+',state.get('sourceRecordId','')):result.append('website')
    if state['id'].startswith('acliege-') or any((r.get('file') or r.get('filename'))=='ACLiege.jl' for r in state.get('references',[])):result.append('julia')
    return result

row_maximum_orders=[]
for n in core:
    candidates=[st for st in states if st['n']==n and proposal_sources(st)]
    if not candidates:continue
    proposed=max(st['achievedOrder'] for st in candidates)
    highest=max(st['achievedOrder'] for st in states if st['n']==n)
    if proposed<highest:continue  # A superseded source proposal is not a current maximum.
    source_states=[st for st in candidates if st['achievedOrder']==proposed]
    exact_attainment=any(st['n']==n and st['achievedOrder']>=proposed and st.get('status')!='numerical' for st in states)
    next_entry=next((e for e in entries if e['n']==n and e['t']==proposed+1),None)
    upper_bound=bool(next_entry and next_entry['status']=='impossible')
    proven=exact_attainment and upper_bound
    maximum={'n':n,'order':proposed,'status':'proven' if proven else 'conjectured','scope':'maximum AC order at this qubit number','sourceKinds':sorted({kind for st in source_states for kind in proposal_sources(st)}),'sourceStateIds':[st['id'] for st in source_states],'exactAttainmentProven':exact_attainment,'upperBoundProven':upper_bound}
    if upper_bound:maximum['upperBoundProofId']=next_entry['proofId']
    row_maximum_orders.append(maximum)
    for entry in entries:
        if entry['n']==n and entry['t']==proposed:
            entry['maximumACOrder']=dict(maximum)
            entry['maximumOrderStatus']=maximum['status']
    for state in states:
        if state['n']==n and state['achievedOrder']==proposed:
            state['maximumACOrder']={key:value for key,value in maximum.items() if key!='sourceStateIds'}
            state['maximumACOrder']['isPrimaryLibraryRepresentative']=state['id'] in maximum['sourceStateIds']


caveats=[
 'Conj. max marks the highest currently proposed AC order in the Julia or primary website library at that qubit number. Lower-order library states are not proposed global maxima. Proved max requires both an exact attaining state and a proved exclusion of the next order; coefficient evidence remains separately exact or numerical.',
 'The table asks for at least the selected order. Exact representatives of the requested order are preferred; when only a higher-order witness is available, its own order is shown explicitly. The numerical Liège representatives remain available alongside the certified ones.',
 'Full anticoherence requires every multipole rank 1,…,t to vanish. Cancelling only even multipoles, or attaining an even-sector lower bound, does not suffice.',
 'The symmetric t-body identity has dimension t+1, not 2^t. These states are distinct from absolutely maximally entangled qubit states.',
 'PRResearch 4, 013178 (2022), PDF p.17 Table IV labels a nine-qubit state order 3 although its rank-three multipole and reduced matrix are nonzero. Its verified order is 2.',
 'The same 2022 table prints ten-qubit coefficients with squared norm 43/55. Replacing the two endpoint amplitudes 1/√11 by 1/√5 gives a normalized third-order state; this is an independently checked correction, not a published erratum.',
 'Blank cells in the 2017 numerical survey mean failed convergence. Restricted cyclic-construction thresholds in the 2015 paper are not universal existence thresholds.',
 'The eleven-qubit third-order representative with radical complex amplitudes is independently derived and exactly checked here; it is not attributed to the rounded numerical vector in the 2017 appendix.'
]
data={'schemaVersion':'1.0','title':'Pure anticoherent symmetric states','compiledDate':'2026-12-20','scope':f'Pure symmetric states for every qubit number n=1–{MAX_N} and AC orders t=1–{MAX_ORDER}. Every existence cell has an exact witness. The original numerical library states remain available in the representative list. Orders above {MAX_ORDER} are excluded throughout this range by the displayed general bounds.','coreNumbers':core,'extendedNumbers':extended,'orders':list(range(1,MAX_ORDER+1)),'entries':entries,'states':states,'rowMaximumOrders':row_maximum_orders,'sources':sources,'proofs':proofs,'sourceCaveats':caveats,'definition':witnesses['definition'],'definitionReferences':witnesses['definitionReferences'],'constructions':[
 {'title':'Order one at every size','text':'For every n ≥ 2, the GHZ / spin-cat state is first-order anticoherent.','formulaLatex':r'|\psi_n\rangle=\frac{|D_n^{(0)}\rangle+|D_n^{(n)}\rangle}{\sqrt2}'},
 {'title':'Order three for every even n ≥ 8','text':'The support gaps remove all off-diagonal moments through rank three; symmetric weights give the required diagonal moments.','formulaLatex':r'|\psi_n\rangle=\sqrt{\frac{n+2}{6n}}\bigl(|D_n^{(0)}\rangle+|D_n^{(n)}\rangle\bigr)+\sqrt{\frac{2(n-1)}{3n}}|D_n^{(n/2)}\rangle','references':[{'file':'PRA92_052333(2015).pdf','page':9,'location':'Eq. (48)'}]},
 {'title':'Every fixed order eventually occurs','text':'The constructive quadrature argument proves existence for sufficiently large n at every fixed t. Its restricted search thresholds are not minimal universal thresholds.','references':[{'file':'PRA92_052333(2015).pdf','page':10,'location':'Sec. VI; proof continues on PDF p.11'}]}
 ],'validation':{'exactWitnessCount':sum(s.get('status')!='numerical' for s in states),'numericalWitnessCount':sum(s.get('status')=='numerical' for s in states),'coreEntryCount':len(entries),'entryCount':len(entries),'coreStatusCounts':dict(Counter(e['status'] for e in entries)),'method':'Exact constructions use symbolic reduced-state checks or rational contraction certificates for their algebraic defining equations. Two- through six-copy positivity certificates use exact rational arithmetic or validated outward-rounded interval bounds with independent verification. Cross-catalogue rectangular-tensor theorems and the sixteen-qubit equality obstruction are included. The numerical library entries are independently checked at 100-digit precision from saved 85-digit components.'}}

# Compare published record strengths at fixed cardinality. This metadata is
# separate from all AC witnesses, exclusions, and proposed-maximum records.
design_benchmark=read('research/spherical-designs/benchmark.json')
design_by_n={row['n']:row for row in design_benchmark['rows']}
assert len(design_by_n)==len(design_benchmark['rows'])
assert set(core)<=set(design_by_n)
maximum_by_n={row['n']:row for row in row_maximum_orders}
comparison_rows=[]
for n in core:
    if n==1:
        assert next(e for e in entries if e['n']==1 and e['t']==1)['status']=='impossible'
        maximum={'order':0,'status':'proven','exactAttainmentProven':True}
    else:maximum=maximum_by_n[n]
    candidate=max((st['achievedOrder'] for st in states if st['n']==n),default=0)
    assert maximum['order']==candidate,(n,maximum['order'],candidate)
    lower=max((e['t'] for e in entries if e['n']==n and e['status']=='exists'),default=0)
    upper=min(e['t']-1 for e in entries if e['n']==n and e['status']=='impossible')
    if maximum['status']=='proven':assert lower==upper==candidate
    design=design_by_n[n]
    comparison_rows.append({'n':n,'acOrder':candidate,
        'acMaximumStatus':maximum['status'],
        'acExactAttainmentProven':maximum['exactAttainmentProven'],
        'acRigorousLower':lower,'acRigorousUpper':upper,
        'designOrder':design['order'],
        'designConstructionEvidenceCode':design['constructionEvidenceCode'],
        'designConstructionEvidence':design['constructionEvidence'],
        'ordersMatch':candidate==design['order'],
        'difference':design['order']-candidate})
data['sphericalDesignComparison']={
    'source':design_benchmark['source'],'rows':comparison_rows,
    'mismatchNumbers':[row['n'] for row in comparison_rows if not row['ordersMatch']],
    'scope':'published-record comparison; no equality/inequality theorem inferred; not the design strength of a selected Majorana constellation'}
for e in entries:
 assert all(any(s['id']==id for s in states) for id in e['stateIds'])
for source in sources:
    if source.get('pdf'):assert (ROOT/source['pdf']).is_file(),source
    else:assert source['url'].startswith('https://'),source
(ROOT/'data/catalogue.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
(ROOT/'data/catalogue.js').write_text('window.AC_CATALOGUE='+json.dumps(data,ensure_ascii=False,separators=(',',':'))+';\n')
index=ROOT/'index.html'
index.write_text(re.sub(r'src="data/catalogue\.js(?:\?v=[^"]*)?"','src="data/catalogue.js?v='+hashlib.sha256((ROOT/'data/catalogue.js').read_bytes()).hexdigest()[:12]+'"',index.read_text()))
index.write_text(re.sub(r'src="app\.js(?:\?v=[^"]*)?"','src="app.js?v='+hashlib.sha256((ROOT/'app.js').read_bytes()).hexdigest()[:12]+'"',index.read_text()))
with (ROOT/'data/catalogue.csv').open('w',newline='') as stream:
 writer=csv.DictWriter(stream,fieldnames=['n','t','status','maximumOrderStatus','proofId','notes'],extrasaction='ignore');writer.writeheader();writer.writerows(entries)
print('Built',len(entries),'entries;',data['validation']['exactWitnessCount'],'exact and',data['validation']['numericalWitnessCount'],'numerical representatives. Status counts:',data['validation']['coreStatusCounts'])
