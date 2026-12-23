#!/usr/bin/env python3
"""Build the offline subspace catalogue from checked source snapshots.
No Julia is executed. Exact witnesses and numerical reports remain distinct.
"""
from pathlib import Path
import json,math,hashlib,html,csv,copy,importlib.util,re,runpy
import numpy as np
import sympy as s
from majorana_coordinates import coordinates
ROOT=Path(__file__).resolve().parents[1]
bound_spec=importlib.util.spec_from_file_location('general_ac_bounds',ROOT/'research/general-bounds/bounds.py')
general_bounds=importlib.util.module_from_spec(bound_spec);bound_spec.loader.exec_module(general_bounds)
def read(p):return json.loads((ROOT/p).read_text())
paper=read('research/paper/findings.json');julia=read('research/acliege/pure-state-audit.json');radical=read('research/acliege/radical-subspaces/bases.json');numeric=read('research/acliege/numerical-subspaces.json');pure=read('research/pure-catalogue.json');pure_points=read('research/pure-majorana.json')['records']
cache_path=ROOT/'research/geometry-cache.json';cache=json.loads(cache_path.read_text()) if cache_path.is_file() else {}

def plain_math(tex):return '<span data-tex="'+html.escape(tex,quote=True)+'"></span>'
def dicke_term(n,r,c):
 coefficient=s.sympify(c);ket=r'|D_{'+str(n)+r'}^{('+str(r)+r')}\rangle'
 sign='-' if coefficient.could_extract_minus_sign() else ''
 if sign:coefficient=-coefficient
 if coefficient==1:return sign+ket
 tex=s.latex(coefficient)
 # Only a sum needs outer grouping; SymPy already groups factors and fractions.
 if coefficient.is_Add:tex=r'\left('+tex+r'\right)'
 return sign+tex+ket
def join_state_terms(terms):
 return ''.join(('' if i==0 or term.startswith('-') else '+')+term for i,term in enumerate(terms))
def formula(n,cs):
 return join_state_terms([dicke_term(n,r,c) for r,c in enumerate(cs) if str(c)!='0'])
def ref(page,eq=None):return {'label':'PRA 111, 022435 (2025) · p. '+str(page)+((' · '+eq if eq.startswith('Figure') else ' · Eq. '+eq) if eq else ''),'url':'references/PRA111_022435(2025).pdf#page='+str(page)}
def juliaref(st):return {'label':st.get('sourceFunction','ACLiege.jl')+' · line '+str(st.get('sourceLine',st.get('source',{}).get('line',''))),'url':'references/ACLiege.jl'}
def reduced(c,n,t):
 return np.array([[complex(*c[a+b])*math.sqrt(math.comb(t,a)*math.comb(n-t,b)/math.comb(n,a+b)) for b in range(n-t+1)] for a in range(t+1)])
def numerical_check(rows,n,t):
 B=np.array([[complex(*z) for z in c] for c in rows]);g=B@B.conj().T;ms=[reduced(c,n,t) for c in rows]
 return {'orthogonalityError':float(np.linalg.norm(g-np.eye(len(rows)))),'crossReductionError':float(max(np.linalg.norm(a@b.conj().T-g[i,j]*np.eye(t+1)/(t+1)) for i,a in enumerate(ms) for j,b in enumerate(ms)))}
def basis_record(st,i,coeff,exact=None,known=None):
 bid=st['id']+'-basis-'+str(i+1);n=st['n'];out={'id':bid,'n':n,'label':st['label']+' · basis vector '+str(i+1),'coefficients':coeff,'evidence':('Exact basis vector of an exactly verified subspace.' if exact else 'Numerical basis vector; the full span is checked numerically.')+' Its constellation and symmetry group describe this vector, not the whole subspace.'}
 if exact:out['exactCoefficients']=exact;out['stateLatex']=r'|u_{'+str(i+1)+r'}\rangle='+formula(n,exact)
 key=hashlib.sha256(json.dumps([n,exact if exact else coeff],sort_keys=True).encode()).hexdigest()
 if known:geo=known
 elif key in cache:geo=cache[key]
 else:
  inp={'id':bid,'n':n,'coefficients':coeff}
  if exact:inp['exactCoefficients']=exact
  geo=coordinates(inp);cache[key]=geo;cache_path.write_text(json.dumps(cache,indent=2)+"\n")
 out['points']=geo['points'];out['geometryVerification']=geo['diagnostics'];return out
spaces=[]
def add(id,n,t,k,label,rows,exact,refs,notes='',verification=None,derivation=None,known=None):
 st={'id':id,'n':n,'t':t,'dimension':k,'label':label,'evidence':'exact' if exact else 'numerical','references':refs,'notes':notes}
 st['verification']={'exact':bool(exact),'method':'Exact orthonormality and every ordered cross reduced matrix.' if exact else 'Numerical full-span check; no exact existence certificate.',**numerical_check(rows,n,t),**(verification or {})}
 st['basis']=[basis_record(st,i,c,exact[i] if exact else None,known[i] if known else None) for i,c in enumerate(rows)]
 if derivation:st['derivation']=derivation
 if id=='radical-n12-k2-t2':
  st['derivationLatex']=r'v=\frac{7\sqrt{285}+2i\sqrt{269515}}{1045},\quad w=-\overline v'
  st['basis'][0]['stateLatex']=r'\begin{aligned}|u_1\rangle&=\sqrt{\frac{19}{32}}|D_{12}^{(3)}\rangle+\frac14|D_{12}^{(7)}\rangle\\&\quad+\sqrt{\frac{11}{32}}v|D_{12}^{(11)}\rangle\end{aligned}'
  st['basis'][1]['stateLatex']=r'\begin{aligned}|u_2\rangle&=\sqrt{\frac{11}{32}}|D_{12}^{(1)}\rangle+\frac w4|D_{12}^{(5)}\rangle\\&\quad+\sqrt{\frac{19}{32}}\overline v|D_{12}^{(9)}\rangle\end{aligned}'
 if id=='radical-n13-k2-t3':
  st['derivationLatex']=r'q=\frac{\sqrt7+2i}{\sqrt{11}},\qquad |q|=1'
  st['basis'][0]['stateLatex']=r'\begin{aligned}16|u_1\rangle&=\sqrt{35}|D_{13}^{(0)}\rangle+\sqrt{91}q|D_{13}^{(4)}\rangle\\&\quad+\sqrt{65}q|D_{13}^{(8)}\rangle+\sqrt{65}|D_{13}^{(12)}\rangle\end{aligned}'
  st['basis'][1]['stateLatex']=r'\begin{aligned}16|u_2\rangle&=\sqrt{65}|D_{13}^{(1)}\rangle-\sqrt{65}q|D_{13}^{(5)}\rangle\\&\quad+\sqrt{91}q|D_{13}^{(9)}\rangle-\sqrt{35}|D_{13}^{(13)}\rangle\end{aligned}'
 if id=='radical-n18-k2-t3':
  st['derivationLatex']=r'\begin{aligned}q&=\frac{-73\sqrt{39}+i\sqrt{400569}}{780},\\ e&=\frac{-577\sqrt{858}-i\sqrt{8812518}}{17160}\end{aligned}'
  st['basis'][0]['stateLatex']=r'\begin{aligned}4\sqrt3|u_1\rangle&=\sqrt7|D_{18}^{(0)}\rangle+\sqrt{17}q|D_{18}^{(6)}\rangle\\&\quad+\sqrt{17}q|D_{18}^{(12)}\rangle+\sqrt7|D_{18}^{(18)}\rangle\end{aligned}'
  st['basis'][1]['stateLatex']=r'\begin{aligned}2\sqrt3|u_2\rangle&=\sqrt5|D_{18}^{(3)}\rangle+\sqrt2e|D_{18}^{(9)}\rangle\\&\quad+\sqrt5|D_{18}^{(15)}\rangle\end{aligned}' 
 spaces.append(st)
 print(id,n,t,k,st['evidence'],flush=True)

for st in radical['subspaces']:
 add(st['id'],st['n'],st['order'],st['dimension'],f"Radical reconstruction from Julia · n={st['n']}",[v['coefficients'] for v in st['basis']],[v['exactCoefficients'] for v in st['basis']],[juliaref(st['derivation']),{'label':'Exact full-span verification','url':'research/acliege/radical-subspaces/verification.json'}],notes='Independent exact reconstruction using the source support pattern. Equality to the original decimal subspace is not asserted.',derivation=st['derivation'])
for st in julia['subspaces']:
 add(st['id'],st['n'],st['order'],st['dimension'],st['sourceFunction']+' · exact Julia basis',[v['coefficients'] for v in st['basis']],[v['exactCoefficients'] for v in st['basis']],[juliaref(st)],notes='Exact formula transcribed from the Julia file; all cross terms independently verified.')
for st in paper['exactWitnesses']:
 r=st.get('reference',{});refs=[ref(r.get('pdfPage',8),r.get('equation'))]
 add(st['id'],st['n'],st.get('verifiedAchievedOrder',st['order']),st['dimension'],st['label'],st['basis'],st['exactBasis'],refs,notes=('Verified extension of the paper construction; the dimension follows the support conditions, including the center-vector restriction.' if st['kind']!='paper-exact' else 'Published exact construction; independently checked including all cross terms.'))
# The pure catalogue now extends beyond the historical snapshot.
line35=read('research/pi-codes/line35.json')
assert line35['n']==35 and line35['achievedOrder']==5
c=[s.sympify(x) for x in line35['exactCoefficients']]
A=s.Matrix(6,31,lambda a,b:c[a+b]*s.sqrt(s.binomial(5,a)*s.binomial(30,b)/s.binomial(35,a+b)))
assert A*A.H==s.eye(6)/6
add('line-'+line35['id'],35,5,1,'Exact fifth-order line on six Dicke levels',
    [line35['coefficients']],[line35['exactCoefficients']],
    [{'label':'Pure state and exact construction','url':'../anticoherent-state-catalogue/index.html#n=35&t=5&state='+line35['id']}],
    notes='The six occupied Dicke levels differ by at least six. Their weights give a maximally mixed five-qubit reduction on the symmetric sector.',
    known=[line35['geometry']])
terms=line35['stateLatex'].split(' + ')
spaces[-1]['basis'][0]['stateLatex']=r'\begin{aligned}|u_1\rangle&='+r'\\&\quad+'.join('+'.join(terms[i:i+2]) for i in range(0,6,2))+r'\end{aligned}'

for st in pure['states']:
 if st['id'] in {'certified-n14-t4','certified-n17-t4'}:continue  # Dedicated exact representatives are imported below.
 if st.get('implicitAlgebraicDefinition'):
  sid='line-'+st['id'];geo=pure_points[st['id']]
  spaces.append({'id':sid,'n':st['n'],'t':st['achievedOrder'],'dimension':1,'label':'Certified algebraic AC line','evidence':'exact',
   'references':[{'label':'Certified algebraic state and exact existence proof','url':st['references'][0]['url'].replace('./research/','../anticoherent-state-catalogue/research/')}],
   'notes':'The line is defined by the unique algebraic root in the exact certificate. Decimal components approximate that root; they are not a closed-form radical basis.',
   'verification':{'exact':True,'method':st['verification']['method'],**numerical_check([st['coefficients']],st['n'],st['achievedOrder'])},
   'basis':[{'id':sid+'-basis-1','n':st['n'],'label':'Certified algebraic basis vector','coefficients':st['coefficients'],'support':st['support'],
    'implicitAlgebraicDefinition':st['implicitAlgebraicDefinition'],'stateLatex':st['stateLatex'],'points':geo['points'],'geometryVerification':geo['diagnostics'],
    'evidence':'Exact algebraic basis vector defined by a rational contraction certificate. Coordinates approximate the isolating-box centre.'}]})
  print(sid,st['n'],st['achievedOrder'],1,'exact algebraic',flush=True)
  continue
 add('radical-n19-k1-t4' if st['id']=='certified-n19-t4' else 'line-'+st['id'],st['n'],st['achievedOrder'],1,'One-dimensional span: '+st['label'],[st['coefficients']],[st['exactCoefficients']],[{'label':'Pure-state catalogue · '+st['label'],'url':'../anticoherent-state-catalogue/index.html#n='+str(st['n'])+'&t='+str(st['achievedOrder'])+'&state='+st['id']}],notes='A pure t-AC state is a one-dimensional t-AC subspace.',known=[pure_points[st['id']]])
for st in spaces:
 if st['id'] in {'line-radical-n21-t4','line-radical-n22-t5'}:
  source=next(p for p in pure['states'] if 'line-'+p['id']==st['id'])
  st['basis'][0]['stateLatex']=source['stateLatex']
  st['references'].append({'label':'Exact construction and independent verification','url':'../anticoherent-state-catalogue/research/n21-n22/index.html'})
 if st['id']=='radical-n19-k1-t4':
  source=read('research/n19-t4/basis.json');st['label']=source['label'];st['notes']=source['notes'];st['references']+=source['references'];st['derivationLatex']=source['derivationLatex'];st['exactCertificate']='research/n19-t4/basis.json'
  st['basis'][0]['stateLatex']=source['basis'][0]['stateLatex'];st['basis'][0]['coefficientDefinitionLatex']=source['basis'][0]['coefficientDefinitionLatex']
analytical_ids=set();analytical_numbers=set(range(1,25))|{st['n'] for st in spaces}
new_numbers={31,32,40,41}
analytical_numbers |= new_numbers
first_order_constructor=runpy.run_path(str(ROOT/'research/analytical-constructions/construct_t1.py'))
for n in sorted(new_numbers):
 constructor=first_order_constructor['central_odd' if n%6 in (1,3) else 'reflection_pairs']
 st=constructor(n)
 add(st['id'],n,1,st['dimension'],st['label'],[v['coefficients'] for v in st['basis']],
     [v['exactCoefficients'] for v in st['basis']],
     [{'label':'Analytical construction and exact proof','url':'research/analytical-constructions/index.html'}])
 analytical_ids.add(st['id'])
for family in ['t1','t2']:
 for st in read('research/analytical-constructions/'+family+'-bases.json')['subspaces']:
  if st['n'] not in analytical_numbers:continue
  achieved=st.get('order',st.get('t'))
  previous=max([v['dimension'] for v in spaces if v['n']==st['n'] and v['t']>=achieved and v['evidence']=='exact'],default=0)
  if st['dimension']<=previous:continue
  known=None
  if st['id']=='mod4-reflection-n16-d3-t2':
   geometry=read('research/analytical-constructions/n16-geometry.json')['records']
   known=[geometry[st['id']+'-basis-'+str(i+1)] for i in range(st['dimension'])]
   assert all(g['sourceExactCoefficients']==v['exactCoefficients'] for g,v in zip(known,st['basis']))
  add(st['id'],st['n'],achieved,st['dimension'],st.get('label',f"Analytical second-order construction · n={st['n']}"),[v['coefficients'] for v in st['basis']],[v['exactCoefficients'] for v in st['basis']],[{'label':'Analytical constructions and proofs','url':'research/analytical-constructions/index.html'},{'label':'Exact whole-subspace verification','url':'research/analytical-constructions/'+family+'-verification.json'}],notes=st.get('provenance','Independent exact analytical construction.'),known=known)
  if st.get('derivationLatex'):spaces[-1]['derivationLatex']=st['derivationLatex']
  for saved,source in zip(spaces[-1]['basis'],st['basis']):
   if source.get('stateLatex'):saved['stateLatex']=source['stateLatex']
  if st['id']=='cyclic-radical-n7-k3-t1':
   spaces[-1]['derivationLatex']=r'q=\frac{-8+i\sqrt{41}}{\sqrt{105}},\qquad |q|=1'
   spaces[-1]['basis'][0]['stateLatex']=r'|u_1\rangle=\frac q2|D_7^{(0)}\rangle-\frac1{\sqrt3}|D_7^{(3)}\rangle+\sqrt{\frac5{12}}|D_7^{(6)}\rangle'
   spaces[-1]['basis'][1]['stateLatex']=r'|u_2\rangle=\sqrt{\frac5{12}}|D_7^{(1)}\rangle-\frac1{\sqrt3}|D_7^{(4)}\rangle+\frac q2|D_7^{(7)}\rangle'
   spaces[-1]['basis'][2]['stateLatex']=r'|u_3\rangle=\frac{|D_7^{(2)}\rangle+|D_7^{(5)}\rangle}{\sqrt2}'
  analytical_ids.add(st['id'])
algebraic_k3_ids=set()
algebraic_geometry=read('research/algebraic-k3/geometry.json')['records']
for n in [14,15,17]:
 folder='research/algebraic-k3/n'+str(n)
 st=read(folder+'/basis.json')
 if 'subspaces' in st:st=st['subspaces'][0]
 known=[algebraic_geometry[st['id']+'-basis-'+str(i+1)] for i in range(3)]
 assert all(g['sourceExactCoefficients']==v['exactCoefficients'] for g,v in zip(known,st['basis']))
 if st.get('exactnessKind')=='isolated-algebraic-root':
  assert all(g['sourceParameterIntervals']==st['algebraicDefinition']['parameterIntervals'] for g in known)
 refs=[{'label':'Analytical basis and existence proof','url':'research/algebraic-k3/index.html#n'+str(n)},
       {'label':'Exact basis and parameter definitions','url':folder+'/basis.json'},
       {'label':'Exact whole-subspace certificate','url':folder+'/verification.json'}]
 method='Exact rational root-existence certificate and every symbolic cross-reduction identity.' if st.get('exactnessKind')=='isolated-algebraic-root' else 'Exact radical identities for the orthonormal basis and every cross reduction.'
 provenance=st.get('provenance','Analytical construction verified on the full subspace.')
 notes=provenance.get('method','Independent analytical construction verified on the full subspace.') if isinstance(provenance,dict) else provenance
 add(st['id'],n,2,3,st['label'],[v['coefficients'] for v in st['basis']],[v['exactCoefficients'] for v in st['basis']],refs,notes=notes,verification={'method':method},known=known)
 saved=spaces[-1];saved['exactnessKind']=st.get('exactnessKind','radicals');saved['exactCertificate']=folder+'/basis.json'
 saved['provenance']=provenance
 for key in ['algebraicDefinition','derivationLatex','parameterDefinitions','parameterLatex','parameters','parameterRelations','rotationFormulas']:
  if key in st:saved[key]=st[key]
 for dst,src in zip(saved['basis'],st['basis']):
  for key in ['stateLatex','coefficientLatex']:
   if key in src:dst['coefficientDefinitionLatex' if key=='coefficientLatex' and isinstance(src[key],str) else key]=src[key]
 algebraic_k3_ids.add(st['id'])
molien=read('research/molien/bases.json')
molien_ids=set()
constructive=runpy.run_path(str(ROOT/'research/constructive_bounds.py'))
extra_molien=list(constructive['octahedral']())
molien['subspaces'].extend(extra_molien)
# Retain the tetrahedral plane associated with the measurement geometry,
# as well as constructions that improve at least one lower bound.
geometry_update=read('research/measurement-incompatibility/states.json')
tetrahedral_plane=geometry_update['plane']
measurement_note='research/measurement-incompatibility/index.html'
pure_state_url='../anticoherent-state-catalogue/index.html'
measurement_geometry_path=ROOT.parent/'anticoherent-state-catalogue/data/majorana.json'
measurement_geometry=json.loads(measurement_geometry_path.read_text())['records']
hexagonal_bipyramid=geometry_update['states'][0]
cuboctahedron=geometry_update['states'][1]
eight=next(st for st in spaces if st['id']=='acliege-Π_8_3_1')
eight['references'].append({'label':'Hexagonal bipyramid · sum of the first two basis vectors',
                           'url':pure_state_url+'#n=8&t=1&state='+hexagonal_bipyramid['id']})
eight['references'].append({'label':'Four-setting measurement geometry','url':measurement_note+'#hexagonal-bipyramid'})
for st in sorted(molien['subspaces'],key=lambda st:(st['n'],-st['t'],-st['dimension'],-st['guaranteedOrder'],st['character']!='trivial',st['id'])):
 n,t,k=st['n'],st['t'],st['dimension']
 is_measurement_plane=st['id']==tetrahedral_plane['id']
 if not is_measurement_plane and not any(k>max([v['dimension'] for v in spaces if v['n']==n and v['t']>=order and v['evidence']=='exact'],default=0) for order in range(1,t+1)):
  continue
 refs=[{'label':'Molien constructions, analytical bases and proof','url':'research/molien/index.html'},
       {'label':'Exact polynomial and normalized Dicke bases','url':'research/molien/bases.json'},
       {'label':'Independent full-subspace verification','url':'research/molien/independent-verification.json'}]
 if st in extra_molien:
  refs=refs[:1]+[{'label':'Exact basis construction','url':'research/constructive_bounds.py'},
                 {'label':'Independent full-subspace verification','url':'research/catalogue-independent-audit.json'}]
 if is_measurement_plane:
  basis=[[s.sympify(c) for c in row] for row in tetrahedral_plane['exactCoefficients']]
  refs.extend([
      {'label':'Cuboctahedron · exact 3-AC witness',
       'url':pure_state_url+'#n=12&t=3&state='+cuboctahedron['id']},
      {'label':'Six-measurement uniqueness proof','url':measurement_note+'#six-settings'},
      {'label':'The tetrahedral plane and its two icosahedral rays','url':measurement_note+'#cuboctahedron'},
      {'label':geometry_update['source']['shortTitle'],'url':geometry_update['source']['url']},
      {'label':'Exact checks of the displayed basis','url':'research/measurement-incompatibility/verify.py'},
  ])
  add(st['id'],n,t,k,'Tetrahedral 2-AC plane · cuboctahedron and doubled octahedron',
      [[[float(c),0.0] for c in row] for row in basis],tetrahedral_plane['exactCoefficients'],refs,
      notes='The invariant forms H₁₂ and F₆² span this maximum-dimensional 2-AC plane. Both displayed vectors are exactly 3-AC. Two real rays in this plane reach order five.',
      known=[measurement_geometry[cuboctahedron['id']],None])
  spaces[-1]['molienConstruction']={key:st[key] for key in ['group','character','guaranteedOrder','verifiedAchievedOrder']}
  for vector,name in zip(spaces[-1]['basis'],tetrahedral_plane['basisNames']):
   vector['label']=name
  molien_ids.add(st['id'])
  continue
 add(st['id'],n,t,k,st.get('label',st.get('name',st['group'])+' · Molien construction'),
     [v['coefficients'] for v in st['basis']],[v['exactCoefficients'] for v in st['basis']],refs,
     notes='An exact single-character symmetry subspace. Every normalized superposition is anticoherent to the stated order. Its dimension is a constructive lower bound; global optimality follows only if it matches the separate upper bound.',
     verification={'method':'Exact polynomial construction, weighted orthonormalization and every ordered cross-reduction identity; independently verified.'})
 saved=spaces[-1]
 saved['molienConstruction']={key:st[key] for key in ['group','character','guaranteedOrder','verifiedAchievedOrder','familyId'] if key in st}
 for index,(dest,source) in enumerate(zip(saved['basis'],st['basis']),1):
  for key in ['polynomialCoefficients','normSquared']:
   if key in source:dest[key]=source[key]
  # Keep each displayed line short while preserving the exact coefficient list.
  terms=[]
  for r,c in enumerate(source['exactCoefficients']):
   if c!='0':terms.append(dicke_term(n,r,c))
  lines=[join_state_terms(terms[i:i+2]) for i in range(0,len(terms),2)]
  wrapped=lines[0]+''.join(r'\\&\quad'+('' if line.startswith('-') else '+')+line for line in lines[1:])
  dest['stateLatex']=r'\begin{aligned}|u_{'+str(index)+r'}\rangle&='+wrapped+r'\end{aligned}'
 molien_ids.add(st['id'])
# Preserve the earlier Molien representatives when a new certified code improves them.
n20_space=read('research/n20-t2/basis.json')
n20_geometry=read('research/n20-t2/geometry.json')['records']
n20_verification=read('research/n20-t2/verification.json')
assert n20_verification['passed'] and n20_verification['complexCrossEntriesExactlyVerified']==144
n20_known=[n20_geometry[n20_space['id']+'-basis-'+str(i+1)] for i in range(4)]
assert all(g['sourceExactCoefficients']==v['exactCoefficients'] and g['sourceParameterIntervals']==n20_space['algebraicDefinition']['parameterIntervals'] for g,v in zip(n20_known,n20_space['basis']))
add(n20_space['id'],20,2,4,n20_space['label'],[v['coefficients'] for v in n20_space['basis']],
    [v['exactCoefficients'] for v in n20_space['basis']],
    [{'label':'Exact algebraic basis and optimality proof','url':'research/n20-t2/index.html'},
     {'label':'Complete coefficient expressions and parameter intervals','url':'research/n20-t2/basis.json'},
     {'label':'Independent rational existence verification','url':'research/n20-t2/independent-verification.json'}],
    notes='Exact algebraic construction from a refinement of the supplied Julia parity-supported example. A rational contraction certificate proves existence; equality to the original decimal span is not asserted.',verification={'method':'Exact rational contraction proves an isolated algebraic root satisfying every normalization and first- and second-order cross condition.'},known=n20_known)
spaces[-1].update(exactnessKind='isolated-algebraic-root',exactCertificate='research/n20-t2/certificate.json',algebraicDefinition=n20_space['algebraicDefinition'],derivationLatex=n20_space['derivationLatex'])
for dest,source in zip(spaces[-1]['basis'],n20_space['basis']):
 for key in ['stateLatex','coefficientDefinitionLatex']:
  if source.get(key):dest[key]=source[key]
# Keep the source numerical representative alongside its analytical reconstruction.
n14_t4=read('research/n14-t4/basis.json')
n14_geometry=read('research/n14-t4/geometry.json')['records']
n14_known=n14_geometry['radical-n14-k1-t4-basis-1']
assert n14_known['sourceExactCoefficients']==n14_t4['basis'][0]['exactCoefficients']
assert read('research/n14-t4/verification.json')['passed']
assert read('research/n14-t4/independent-verification.json')['passed']
add(n14_t4['id'],14,4,1,n14_t4['label'],
    [v['coefficients'] for v in n14_t4['basis']],
    [v['exactCoefficients'] for v in n14_t4['basis']],
    [{'label':'Analytical state, derivation and optimal dimension','url':'research/n14-t4/index.html'},
     {'label':'Exact Dicke coefficients','url':'research/n14-t4/basis.json'},
     {'label':'Independent exact fourth-order verification','url':'research/n14-t4/independent-verification.json'},
     {'label':'ACLiege.jl · source numerical state at line 138','url':'references/ACLiege.jl'}],
    notes='Exact radical reconstruction of the five-component numerical example, in a rotated and rephased convention. Its four-qubit reduction is exactly I/5. This state has AC order exactly four; it does not exclude other fifth-order states at N=14.',known=[n14_known])
spaces[-1]['derivationLatex']=n14_t4['derivationLatex']
spaces[-1]['basis'][0]['stateLatex']=n14_t4['basis'][0]['stateLatex']
spaces[-1]['basis'][0]['coefficientDefinitionLatex']=n14_t4['basis'][0]['coefficientDefinitionLatex']
spaces[-1]['exactCertificate']='research/n14-t4/basis.json'
n14_conjugate=[str(s.conjugate(s.sympify(v))) for v in n14_t4['basis'][0]['exactCoefficients']]
n14_conjugate_numeric=[[v[0],-v[1]] for v in n14_t4['basis'][0]['coefficients']]
n14_conjugate_known=n14_geometry['radical-n14-k1-t4-conjugate-basis-1']
assert n14_conjugate_known['sourceExactCoefficients']==n14_conjugate
add('radical-n14-k1-t4-conjugate',14,4,1,'Complex-conjugate analytical fourth-order state',
    [n14_conjugate_numeric],[n14_conjugate],copy.deepcopy(spaces[-1]['references']),
    notes='The complex-conjugate radical state is also exactly fourth-order AC. The two branches are inequivalent under collective rotations, as proved in the linked derivation. Each defines a separate one-dimensional AC subspace; their span is not claimed to be AC.',known=[n14_conjugate_known])
spaces[-1]['derivationLatex']=n14_t4['derivationLatex']
spaces[-1]['basis'][0]['stateLatex']=r'\begin{aligned}|\psi_-\rangle&=\overline A\bigl(|D_{14}^{(1)}\rangle+|D_{14}^{(13)}\rangle\bigr)\\&\quad+B\bigl(|D_{14}^{(4)}\rangle+|D_{14}^{(10)}\rangle\bigr)+\overline C|D_{14}^{(7)}\rangle\end{aligned}'
spaces[-1]['basis'][0]['coefficientDefinitionLatex']=n14_t4['basis'][0]['coefficientDefinitionLatex']
spaces[-1]['exactCertificate']='research/n14-t4/basis.json'
# Exact reconstructions at third and fourth order, with separate source records.
for folder in ['n16-t3','n17-t4','n17-t3','n18-t2','n19-t2','n19-t3','n20-t3']:
 source=read('research/'+folder+'/basis.json')
 assert read('research/'+folder+'/verification.json')['passed']
 assert read('research/'+folder+'/independent-verification.json')['passed']
 geometry=read('research/'+folder+'/geometry.json')['records']
 ids=[source['id']]+([source['id']+'-conjugate'] if folder=='n17-t4' else [])
 for sid in ids:
  conjugate=sid.endswith('-conjugate')
  exact=[[str(s.conjugate(s.sympify(v))) for v in b['exactCoefficients']] if conjugate else b['exactCoefficients'] for b in source['basis']]
  rows=[[[a,-b if conjugate else b] for a,b in v['coefficients']] for v in source['basis']]
  known=[geometry[sid+'-basis-'+str(i+1)] for i in range(source['dimension'])]
  assert all(g['sourceExactCoefficients']==x for g,x in zip(known,exact))
  refs=[{'label':'Analytical basis and optimality proof','url':'research/'+folder+'/index.html'},
        {'label':'Exact Dicke coefficients','url':'research/'+folder+'/basis.json'},
        {'label':'Independent exact verification','url':'research/'+folder+'/independent-verification.json'},
        {'label':'Supplied Julia source','url':'references/ACLiege.jl'}]
  if folder in ['n19-t3','n20-t3']:refs=refs[:-1]
  add(sid,source['n'],source['t'],source['dimension'],
      'Complex-conjugate analytical fourth-order state' if conjugate else source['label'],
      rows,exact,refs,notes=source['provenance']+(' The conjugate is a separate one-dimensional representative; its joint span with the first branch is not AC.' if conjugate else ''),known=known)
  spaces[-1]['derivationLatex']=source['derivationLatex']
  spaces[-1]['exactCertificate']='research/'+folder+'/basis.json'
  if folder in ['n17-t3','n18-t2','n19-t2','n19-t3','n20-t3']:
   for key in ['exactnessKind','algebraicDefinition','parameterLatex','parameters','construction','family','sourceComparison']:
    if key in source:spaces[-1][key]=copy.deepcopy(source[key])
  if source.get('exactnessKind')=='isolated-algebraic-root':
   spaces[-1]['exactCertificate']='research/'+folder+'/certificate.json'
   spaces[-1]['verification']['method']='Exact rational contraction proves a unique algebraic root; every ordered cross-reduction polynomial is independently verified to vanish at that root.'
  for dest,src in zip(spaces[-1]['basis'],source['basis']):
   for key in ['stateLatex','coefficientDefinitionLatex']:
    if src.get(key):dest[key]=src[key]
   if source.get('exactnessKind')=='isolated-algebraic-root':
    dest['coefficientLatex']=[s.latex(s.sympify(v)) for v in src['exactCoefficients']]
  if conjugate:
   spaces[-1]['basis'][0]['stateLatex']=r'\begin{aligned}|\psi_-\rangle&=\overline A\bigl(|D_{17}^{(1)}\rangle+|D_{17}^{(16)}\rangle\bigr)\\&\quad+B\bigl(|D_{17}^{(4)}\rangle+|D_{17}^{(13)}\rangle\bigr)\\&\quad+\overline C\bigl(|D_{17}^{(7)}\rangle+|D_{17}^{(10)}\rangle\bigr).\end{aligned}'
# General second-order constructions, added after the earlier representatives.
general_t2_ids=set()
new_t2=[(st,'research/t2-general/separated-geometry/geometry.json','research/t2-general/separated-bases.json')
        for st in read('research/t2-general/separated-bases.json')['subspaces']]
new_t2.append((read('research/t2-general/adjacent-triples.json'),'research/t2-general/adjacent-geometry/geometry.json','research/t2-general/adjacent-triples.json'))
new_t2.append((read('research/t2-general/n24-k5/basis.json'),'research/t2-general/n24-k5/geometry.json','research/t2-general/n24-k5/basis.json'))
for source,geometry_path,basis_path in new_t2:
 geometry=read(geometry_path)['records']
 known=[geometry[source['id']+'-basis-'+str(i+1)] for i in range(source['dimension'])]
 assert all(g['sourceExactCoefficients']==v['exactCoefficients'] for g,v in zip(known,source['basis']))
 algebraic=source.get('exactnessKind')=='isolated-algebraic-root'
 if algebraic:
  assert read('research/t2-general/n24-k5/independent-verification.json')['passed']
  assert all(g['sourceParameterIntervals']==source['algebraicDefinition']['parameterIntervals'] for g in known)
 page='research/t2-general/n24-k5/index.html' if algebraic else 'research/t2-general/index.html'
 refs=[{'label':'Construction prescription and proof','url':page},
       {'label':'Exact analytical basis','url':basis_path},
       {'label':'Independent exact verification','url':'research/t2-general/n24-k5/independent-verification.json' if algebraic else 'research/catalogue-independent-audit.json'}]
 add(source['id'],source['n'],source['t'],source['dimension'],source['label'],
     [v['coefficients'] for v in source['basis']],[v['exactCoefficients'] for v in source['basis']],refs,
     notes=source.get('provenance','An exact adjacent-support construction with radical phases cancelling every ordered cross condition. Its dimension is a lower bound, not a proved maximum.'),known=known)
 dest=spaces[-1]
 for key in ['exactnessKind','algebraicDefinition','parameterLatex','derivationLatex','parameters']:
  if key in source:dest[key]=copy.deepcopy(source[key])
 dest['exactCertificate']='research/t2-general/n24-k5/certificate.json' if algebraic else basis_path
 if algebraic:dest['verification']['method']='Exact rational contraction proves a unique algebraic root; independent Dicke splitting verifies all 225 ordered cross-reduction entries.'
 for dst,src in zip(dest['basis'],source['basis']):
  for key in ['stateLatex','coefficientDefinitionLatex']:
   if key in src:dst[key]=src[key]
  if algebraic:dst['coefficientLatex']=[s.latex(s.sympify(v)) for v in src['exactCoefficients']]
 general_t2_ids.add(source['id'])
for st in constructive['triangles']():
 refs=[{'label':'Adjacent triples and phase cancellation','url':'research/t2-general/index.html'},
       {'label':'Exact weights and phase construction','url':'research/constructive_bounds.py'},
       {'label':'Independent exact cross-reduction verification','url':'research/catalogue-independent-audit.json'}]
 add(st['id'],st['n'],2,st['dimension'],st['label'],[v['coefficients'] for v in st['basis']],
     [v['exactCoefficients'] for v in st['basis']],refs,
     notes='Each triple has the prescribed first and second moments. One pair of triples has separation two. Three phases cancel its off-diagonal second moment.')
 for i,v in enumerate(spaces[-1]['basis'],1):
  terms=[dicke_term(st['n'],r,c) for r,c in enumerate(v['exactCoefficients']) if c!='0']
  if any('I' in c for c in v['exactCoefficients']):
   v['stateLatex']=r'\begin{aligned}|u_{'+str(i)+r'}\rangle&='+terms[0]+''.join(r'\\&\quad+'+term for term in terms[1:])+r'\end{aligned}'
 general_t2_ids.add(st['id'])
# Prescribed moments: simpler real radical representatives at existing sizes.
moment_ids=set()
for source in read('research/moment-partitions/search-exact-examples.json')['subspaces']:
 refs=[{'label':'Prescribed moment partitions and analytical constructions','url':'research/moment-partitions/index.html'},
       {'label':'Exact radical Dicke bases','url':'research/moment-partitions/search-exact-examples.json'},
       {'label':'Exact full-span verification','url':'research/moment-partitions/search-exact-verification.json'}]
 add(source['id'],source['n'],2,source['dimension'],source['label'],
     [v['coefficients'] for v in source['basis']],[v['exactCoefficients'] for v in source['basis']],refs,
     notes='A simpler real radical representative. The established dimension bounds are unchanged.',derivation=source['derivation'])
 spaces[-1]['exactCertificate']='research/moment-partitions/search-exact-examples.json'
 for dst,src in zip(spaces[-1]['basis'],source['basis']):dst['stateLatex']=src['stateLatex']
 moment_ids.add(source['id'])
# Two exact phase parameters on the twelve-qubit moment-compression basis.
phase_family_dir='research/n12-t2-family'
phase_certificate=read(phase_family_dir+'/certificate.json')
phase_representative=phase_certificate['representative']
phase_family_id='two-phase-n12-k2-t2'
phase_family_refs=[
 {'label':'Full family, maximality and non-equivalence proof','url':phase_family_dir+'/index.html'},
 {'label':'Exact certificate','url':phase_family_dir+'/certificate.json'},
 {'label':'Symbolic verifier','url':phase_family_dir+'/verify.py'},
]
phase_basis=phase_representative['exactCoefficients']
phase_rows=[[[float(z.real),float(z.imag)] for z in map(lambda c:complex(s.sympify(c)),row)]
            for row in phase_basis]
add(phase_family_id,phase_certificate['n'],phase_certificate['t'],phase_certificate['dimension'],
    'Two-parameter family of maximal planes',phase_rows,phase_basis,phase_family_refs,
    notes='The invariant spectrum of the time-reversal overlap gives an open two-parameter set of inequivalent planes. The tetrahedral plane is a non-isolated member.',
    verification={'method':'All ordered two-qubit cross reductions are verified symbolically for arbitrary unit phases.'})
phase_space=spaces[-1]
phase_space['exactCertificate']=phase_family_dir+'/certificate.json'
phase_space['phaseFamily']={
 'parametersLatex':r'|p|=|q|=1,\quad D_r=|D_{12}^{(r)}\rangle',
 'basisLatex':r'\begin{aligned}'
   r'54u&=\sqrt{462}(qD_0+D_{12})\\'
   r'&\quad+2\sqrt{105}(pD_3+D_9)+24\sqrt2 D_6,\\'
   r'18v&=\sqrt{30}(qD_0-D_{12})\\'
   r'&\quad-2\sqrt{33}(pD_3-D_9).'
   r'\end{aligned}',
 'exactFamilyCoefficients':phase_certificate['exactFamilyCoefficients'],
 'representativeLatex':r'(p,q)=(1,i)',
 'tetrahedralMemberLatex':r'(p,q)=(-1,1)',
}
for label, vector in zip(('First vector at (p, q) = (1, i)', 'Second vector at (p, q) = (1, i)'), phase_space['basis']):
 vector['label']=label
for st in spaces:
 if st['id'] in {tetrahedral_plane['id'],'moment-compression-n12-k2-t2'}:
  st['references'].append({'label':'Two-parameter family and proof of inequivalent planes','url':phase_family_dir+'/index.html'})
# Children of variable, analytically parametrized first-order parity parents.
nested_t2_ids=set()
for n,k in [(35,5),(42,6)]:
 folder=f'research/t2-nesting-bounds/n{n}-k{k}'
 source=read(folder+'/basis.json');report=read(folder+'/independent-verification.json')
 assert report['passed']
 geometry=read(folder+'/geometry.json')['records']
 known=[geometry[source['id']+'-basis-'+str(i+1)] for i in range(k)]
 assert all(g['sourceExactCoefficients']==v['exactCoefficients'] and g['sourceParameterIntervals']==source['algebraicDefinition']['parameterIntervals'] for g,v in zip(known,source['basis']))
 refs=[{'label':'Nested construction and exact existence proof','url':'research/t2-nesting-bounds/index.html'},
       {'label':'Exact algebraic Dicke basis','url':folder+'/basis.json'},
       {'label':'Independent full-span verification','url':folder+'/independent-verification.json'}]
 add(source['id'],n,2,k,source['label'],[v['coefficients'] for v in source['basis']],
     [v['exactCoefficients'] for v in source['basis']],refs,
     notes='An isolated algebraic root in a rational box defines this exact basis. The full complex span is certified second-order AC; its dimension is a lower bound and maximality remains open.',
     verification={'method':f'Exact rational contraction and independent verification of all {9*k*k} ordered two-qubit cross-reduction entries.'},known=known)
 dest=spaces[-1]
 for key in ['exactnessKind','algebraicDefinition','derivationLatex']:
  dest[key]=copy.deepcopy(source[key])
 dest['exactCertificate']=folder+'/certificate.json'
 for a,(dst,src) in enumerate(zip(dest['basis'],source['basis']),1):
  dst['stateLatex']=r'|u_{'+str(a)+r'}\rangle=\sum_{\substack{0\le r\le '+str(n)+r'\\r\equiv0\pmod2}}c_{'+str(a)+r',r}|D_{'+str(n)+r'}^{(r)}\rangle'
  dst['coefficientLatex']=[s.latex(s.sympify(v)) for v in src['exactCoefficients']]
 nested_t2_ids.add(source['id'])
for st in numeric:
 if not st['accepted']:continue
 # Preserve the supplied sparse vectors; normalize each without changing its span.
 rows=[]
 for c in st['sourceBasis']:
  v=np.array([complex(*z) for z in c]);v/=np.linalg.norm(v);rows.append([[float(z.real),float(z.imag)] for z in v])
 add(st['id'],st['n'],st['t'],st['dimension'],st['sourceFunction']+' · numerical Julia basis',rows,None,[juliaref(st)],notes='Source vectors normalized individually. Orthogonality and full-span errors are reported; these decimals do not supply a rigorous lower bound.',verification={'acceptanceThreshold':1e-7,'sourceVectorCount':st['sourceVectorCount']})
for st in julia['numericalStates']:
 add('line-'+st['id'],st['n'],st['achievedOrder'],1,'Numerical line: '+st['label'],[st['coefficients']],None,[juliaref(st)],notes='The reported order is checked numerically; no exact existence certificate is asserted.')
for st in paper['numericalWitnesses']:
 add(st['id'],st['n'],st['order'],st['dimension'],st['label'],st['basis'],None,[ref(st['reference']['pdfPage'],'E3–E4')],notes='Rounded printed vectors are normalized individually; exact orthonormality and anticoherence are not claimed.')
# The numerical survey stores candidates separately from exact lower-bound witnesses.
survey=read('research/n21-24-numerical/bases.json')
survey_check=read('research/n21-24-numerical/independent-verification.json')
assert survey_check['passed'] and survey_check['basisFileSHA256']==hashlib.sha256((ROOT/'research/n21-24-numerical/bases.json').read_bytes()).hexdigest()
survey_by_id={r['id']:r for r in survey_check['candidates']}
for st in survey['candidates']:
 check=survey_by_id[st['id']];assert check['passed'] and check['maxCrossReductionFrobenius']<1e-10
 rows=[v['coefficients'] for v in st['basis']]
 refs=[{'label':'Numerical survey: dimensions, residuals and failed searches','url':f"research/n21-24-numerical/index.html#n{st['n']}"},
       {'label':'Saved numerical Dicke bases','url':'research/n21-24-numerical/bases.json'},
       {'label':'Independent 80-digit cross-reduction check','url':'research/n21-24-numerical/independent-verification.json'},
       {'label':'Search provenance and restart records','url':'research/n21-24-numerical/'+st['groupSummary']}]
 add(st['id'],st['n'],st['t'],st['dimension'],st['label'],rows,None,refs,
     notes='High-accuracy numerical candidate from the N=21–24 survey. All ordered cross reductions are independently checked from the saved decimal components. This does not provide an exact existence certificate or prove global optimality.',
     verification={'acceptanceThreshold':1e-10,'independentPrecisionDigits':80,'independentCrossReductionError':check['maxCrossReductionFrobenius'],'method':'Independent normalized-Dicke splitting at 80 decimal digits for every ordered cross reduction through the stated order.'})
 spaces[-1]['numericalSurveySource']='research/n21-24-numerical/'+st['groupSummary']
new_results=runpy.run_path(str(ROOT/'research/macwilliams-maxima/representatives.py'))
new_proof=new_results['PROOF']
n25_maxima=new_results['N25_MAXIMA']
n25_proof=new_results['N25_PROOF']
n26_maxima=new_results['N26_MAXIMA']
n26_proof=new_results['N26_PROOF']
rotation_cases=new_results['ROTATION_CASES']
open_search_cases={(r['n'],r['t']) for r in read(new_results['OPEN_SEARCH_PATH']+'open-cases.json')}
maxima={**new_results['EXACT_MAXIMA'],**n25_maxima,**n26_maxima}
maximum_proofs={cell:new_proof for cell in new_results['EXACT_MAXIMA']}
maximum_proofs.update({cell:n25_proof for cell in n25_maxima})
maximum_proofs.update({cell:n26_proof for cell in n26_maxima})
new_plane_exclusions=new_results['bounds']()
new_basis_ids=set()
companion_geometry=ROOT.parent/'anticoherent-state-catalogue/data/majorana.json'
extended_geometry=json.loads(companion_geometry.read_text())['records'] if companion_geometry.is_file() else {}
for st in [*new_results['records'](),*new_results['n25_records'](),*new_results['n26_records'](),*new_results['rotation_records']()]:
 n,t,k=st['n'],st['t'],st['k']
 known=None
 if k==1:
  geometry=extended_geometry.get(f'algebraic-n{n}-t{t}-liege')
  if geometry:known=[geometry]
 label=st.get('label','Certified algebraic '+('AC line' if k==1 else 'Dicke basis'))
 add(st['id'],n,t,k,label,st['rows'],None,
     [{'label':'Rational isolating-box certificate and proof','url':st['certificate']},
      {'label':'Proof and reproduction instructions','url':str(Path(st['certificate']).with_name('README.md'))}],
     notes=st.get('notes','The linked rational system defines an exact algebraic basis. The displayed amplitudes and constellations render the centre of its isolating box.'),
     known=known)
 saved=spaces[-1]
 saved.update(evidence='exact',exactnessKind='isolated-algebraic-root',exactCertificate=st['certificate'],
              algebraicDefinition=st['definition'],derivationLatex=st['formula'])
 verification_method=('Exact rational contraction for the original basis, with spin time reversal preserving every cross-reduction identity.'
                      if st['definition'].get('spinTimeReversal') else
                      'Exact rational contraction and every ordered Dicke cross reduction.')
 saved['verification'].update(exact=True,method=verification_method)
 for i,b in enumerate(saved['basis'],start=1):
  b['stateLatex']=r'|u_{'+str(i)+r'}\rangle=\sum_{r=0}^{'+str(n)+r'}c_{r,'+str(i)+r'}|D_{'+str(n)+r'}^{(r)}\rangle'
  b.update(implicitAlgebraicDefinition=st['definition'],evidence='Numerical rendering of a certified algebraic basis vector.')
 new_basis_ids.add(st['id'])
for st in runpy.run_path(str(ROOT/'research/macwilliams-maxima/additional_lines.py'))['records']():
 add(st['id'],st['n'],st['t'],1,st['label'],st['rows'],st['exact'],st['references'],
     notes=st['notes'],known=[extended_geometry[st['seed']]])
 saved=spaces[-1]
 saved.update(evidence='exact',exactCertificate=st['certificate'],algebraicDefinition=st['definition'])
 saved['verification'].update(exact=True,method=st['method'])
 saved['basis'][0]['stateLatex']=st['formula']
 if not st['exact']:
  saved['exactnessKind']='isolated-algebraic-root'
  saved['basis'][0].update(implicitAlgebraicDefinition=st['definition'],evidence='Numerical rendering of a certified algebraic state.')
cache_path.write_text(json.dumps(cache,indent=2)+'\n')

proofs=[{'id':'cross-condition','title':'Certifying a whole AC subspace','summary':'Every ordered pair of basis vectors must obey the cross reduced-state identity. Testing the individual vectors alone is insufficient.','formulaLatex':r'\operatorname{Tr}_{N-t}(|u_a\rangle\langle u_b|)=\delta_{ab}\frac{I_{\mathrm{Sym}^t}}{t+1}', 'bodyHtml':'<p>For an orthonormal basis, expanding an arbitrary normalized superposition proves the condition sufficient. Polarization of the diagonal reduced-state identity proves it necessary. Equivalently, '+plain_math(r'B^\dagger T_{LM}B=0')+' for every rank '+plain_math(r'1\le L\le t')+'.</p>','references':[ref(3,'10–12')]}]
for b in paper['bounds']:
 proofs.append({'id':b['id'],'title':'Complementary Schmidt-space bound' if b['id']=='paper-schmidt-bound' else 'Spin-tensor Gram dimension bound','summary':b['proof'],'formulaLatex':b['formulaLatex'].replace('\\\\','\\'),'bodyHtml':'<p>'+html.escape(b.get('attribution','Published in Eq. (52); the complementary Schmidt-space argument applies to every t-AC subspace.'))+'</p>','references':[ref(9,'52')] if b['id']=='paper-schmidt-bound' else [ref(3,'10–12')]})
proofs.extend([
 {'id':'n17-third-order-maximum','title':'Seventeen qubits: an analytical third-order AC plane','summary':'A two-parameter radical construction gives an exact two-dimensional third-order subspace and reconstructs the numerical Julia example within its precision.', 'formulaLatex':r'K(17,3)=2', 'bodyHtml':'<p>The two basis vectors occupy Dicke residues zero and one modulo four. Rational probabilities and a closed quadrilateral of complex phases give every ordered identity '+plain_math(r'R_3(|u_a\rangle\langle u_b|)=\delta_{ab}I_4/4')+'. The catalogue displays a simple exact member of the analytical family; a separate rational-parameter choice reconstructs the supplied numerical plane to its reported precision.</p><p>The general rectangular-tensor bound '+plain_math(r'6k\le17')+' excludes dimension three. Hence the analytical plane has optimal dimension.</p>', 'references':[{'label':'Radical basis, analytical family and proof','url':'research/n17-t3/index.html'},{'label':'Exact coefficient expressions','url':'research/n17-t3/basis.json'},{'label':'Independent physical-spin verification','url':'research/n17-t3/independent-verification.json'}]},
 {'id':'n18-second-order-maximum','title':'Eighteen qubits: an analytical second-order four-dimensional subspace','summary':'Four explicit radical Dicke vectors obey all ordered cross reductions and attain the dimension-four upper bound.', 'formulaLatex':r'K(18,2)=4', 'bodyHtml':'<p>After a collective rotation and a change of basis within the reported numerical span, the construction separates into even and odd reflection vectors on Dicke residue zero modulo three and a reflected pair on residues one and two. Their exact radical coefficients satisfy '+plain_math(r'R_2(|u_a\rangle\langle u_b|)=\delta_{ab}I_3/3')+'.</p><p>The auxiliary-spin bound '+plain_math(r'4k\le N-2=16')+' proves that dimension four is maximal. The reconstruction is compared numerically with the supplied Julia plane; exact existence follows from the symbolic identities.</p>', 'references':[{'label':'Explicit radical basis and optimality proof','url':'research/n18-t2/index.html'},{'label':'Exact coefficient expressions','url':'research/n18-t2/basis.json'},{'label':'Independent full-span verification','url':'research/n18-t2/independent-verification.json'}]},
 {'id':'n19-second-order-maximum','title':'Nineteen qubits: an exact algebraic second-order four-dimensional subspace','summary':'An isolated root of eighteen rational quadratic equations defines four analytical basis vectors. A rational contraction certificate proves existence and every cross condition.', 'formulaLatex':r'K(19,2)=4', 'bodyHtml':'<p>Two sparse vectors and their coefficient reversals occupy the four Dicke residues modulo four. Eighteen real algebraic parameters are uniquely specified by rational quadratic equations and an explicit rational isolation box. An exact contraction certificate proves a zero in that box. An independent verifier reconstructs all 144 ordered two-qubit cross entries and proves that they vanish at the certified root.</p><p>This is an exact algebraic definition; a short expression using radicals is not claimed. The upper bound '+plain_math(r'4k\le N-2=17')+' excludes dimension five, proving the certified dimension four optimal.</p>', 'references':[{'label':'Algebraic basis, root definition and proof','url':'research/n19-t2/index.html'},{'label':'Exact coefficient expressions and parameter intervals','url':'research/n19-t2/basis.json'},{'label':'Independent rational existence and cross-reduction verification','url':'research/n19-t2/independent-verification.json'}]},
 {'id':'n16-third-order-maximum','title':'Sixteen qubits: an analytical third-order AC plane','summary':'Two explicit radical Dicke vectors satisfy every ordered cross-reduction identity. They attain the dimension-two upper bound.', 'formulaLatex':r'K(16,3)=2', 'bodyHtml':'<p>The basis uses Dicke indices '+plain_math(r'0,4,8,12,16')+' and '+plain_math(r'2,6,10,14')+'. Exact radical phases cancel every off-diagonal cross condition, giving '+plain_math(r'R_3(|u_a\rangle\langle u_b|)=\delta_{ab}I_4/4')+'. Therefore every normalized superposition in the two-dimensional span is third-order AC.</p><p>The rectangular-tensor upper bound '+plain_math(r'6k\le16')+' excludes dimension three. The analytical construction proves the matching lower bound. It reconstructs the supplied numerical Julia example up to a common rotation and individual basis phases within the stated numerical accuracy.</p>', 'references':[{'label':'Explicit radical basis and complete proof','url':'research/n16-t3/index.html'},{'label':'LaTeX proof','url':'research/n16-t3/proof.tex'},{'label':'Independent full-span verification','url':'research/n16-t3/independent-verification.json'}]},
 {'id':'n17-fourth-order-maximum','title':'Seventeen qubits: analytical fourth-order states and a saturation obstruction','summary':'Six explicit radical Dicke coefficients give fourth-order AC states. A hypothetical dimension-two code would lift to a pure 32-qubit state of AC order 15, contradicting tensor-Gram counting.', 'formulaLatex':r'K(17,4)=1', 'bodyHtml':'<p>The analytical state and its conjugate have '+plain_math(r'\rho_4=I_5/5')+' and proper rotational symmetry '+plain_math(r'D_3')+'. They are distinct one-dimensional representatives, and differ from the generic numerical Julia example.</p><p>Dimension two would saturate '+plain_math(r'9k=N+1=18')+'. The exact rank-two tensor channel then forces the code projector to have only scalar and rank-16 multipoles. The Schmidt-partner operator '+plain_math(r'Q=2\operatorname{Tr}_1P')+' is a rank-four projector on the 17-dimensional symmetric space of sixteen qubits, again with only scalar and rank-16 multipoles.</p><p>Writing '+plain_math(r'Q=4I_{17}/17+Y_{16}')+', time-reversed vectorization of '+plain_math(r'Y_{16}')+' produces a pure symmetric 32-qubit state with maximally mixed 15-qubit reduction. Its 64 orthogonal spin-tensor images cannot fit in dimension 33. This excludes every complex dimension-two fourth-order AC subspace, without a symmetry assumption.</p>', 'references':[{'label':'Analytical states and complete exclusion proof','url':'research/n17-t4/index.html'},{'label':'LaTeX proof','url':'research/n17-t4/proof.tex'},{'label':'Independent exact state and bound verification','url':'research/n17-t4/independent-verification.json'}]},
 {'id':'n14-fourth-order-maximum','title':'Fourteen qubits: analytical fourth-order AC states','summary':'Five explicit radical Dicke coefficients reconstruct the numerical Julia example. This state and its rotation-inequivalent conjugate have four-qubit reduction I/5, proving that the maximum fourth-order AC-subspace dimension is one.', 'formulaLatex':r'K(14,4)=1', 'bodyHtml':'<p>In a rotated convention the only nonzero coefficients are '+plain_math(r'c_1=c_{13}=A,\ c_4=c_{10}=B,\ c_7=C')+'. The analytical expressions and exact checks are given in the linked derivation. Complex conjugation supplies a second, rotation-inequivalent branch. Both have proper rotational symmetry group '+plain_math(r'D_3')+'.</p><p>Direct normalized-Dicke splitting gives '+plain_math(r'\rho_4=I_5/5')+'. The spin-tensor Gram bound gives '+plain_math(r'9k\le15')+', so each one-dimensional span is optimal. The fifth reduction has purity '+plain_math(r'\operatorname{Tr}(\rho_5^2)=15209/90750>1/6')+': these states have AC order exactly four. Existence of a different fifth-order state at fourteen qubits remains open in the catalogue.</p>', 'references':[{'label':'Radical expressions and complete derivation','url':'research/n14-t4/index.html'},{'label':'Exact coefficients','url':'research/n14-t4/basis.json'},{'label':'LaTeX proof','url':'research/n14-t4/proof.tex'},{'label':'Independent exact verification','url':'research/n14-t4/independent-verification.json'}]},
 {'id':'n20-second-order-maximum','title':'Twenty qubits: the second-order maximum is four','summary':'A rational contraction certificate proves existence of a four-dimensional second-order AC subspace. The earlier auxiliary spin-3/2 upper bound excludes dimension five.', 'formulaLatex':r'k_{\max}(20,2)=4', 'bodyHtml':'<p>The four basis vectors have fixed even or odd Dicke support. With coefficients '+plain_math(r'c_{a,r}=\sqrt{\binom{20}{r}}(x_{a,r}+iy_{a,r})')+', the full normalization and first- and second-order compression conditions become 72 real quadratic equations with integer coefficients.</p><p>Twelve coordinates are fixed rationally; the other 72 are defined as the unique root in an explicit rational box. Exact integer bounds prove that the preconditioned Newton map is a strict contraction and maps the box into itself. The independent verifier reconstructs every physical moment equation and checks that the resulting span satisfies all ordered two-qubit cross reductions.</p><p>This is an exact algebraic existence certificate, with decimal coefficients supplied for visualization. A short radical formula is not asserted. The bound '+plain_math(r'4k\le20-2')+' gives '+plain_math(r'k\le4')+', so the certified construction is optimal.</p>', 'references':[{'label':'Basis, rational root certificate and complete proof','url':'research/n20-t2/index.html'},{'label':'Explicit algebraic Dicke coefficients','url':'research/n20-t2/basis.json'},{'label':'LaTeX proof','url':'research/n20-t2/proof.tex'},{'label':'Independent existence verification','url':'research/n20-t2/independent-verification.json'}]},
 {'id':'second-order-spin2-inertia','title':'A stronger second-order bound from auxiliary spin two','summary':'A quadratic spin coupling gives 5k≤N+5 for every N≥4 and AC order at least two. Together with 4k≤N−2 for N≥8, it improves the asymptotic upper bound from N/4 to N/5.', 'formulaLatex':r'k_{\max}(N,t)\le\min\!\left\{\left\lfloor\frac{N-2}{4}\right\rfloor,\left\lfloor\frac{N+5}{5}\right\rfloor\right\}\quad(N\ge8,\ t\ge2)', 'bodyHtml':'<p>Let '+plain_math(r'j=N/2')+' and couple to auxiliary spin '+plain_math(r'2')+'. The second-order AC identities give zero compression of '+plain_math(r'W=X^2+(j+3)X-2j(j+1)I')+', where '+plain_math(r'X=\mathbf J\cdot\mathbf S')+', on '+plain_math(r'\mathcal C\otimes\mathbb C^5')+'.</p><p>For '+plain_math(r'j\ge2')+', the five eigenvalues, in increasing total-spin order, are '+plain_math(r'-2(j+1),\ -2j(j+1),\ -j(2j+5),\ -5j-2,\ 4j(j+1)')+'. Only the highest-spin sector is positive, and it has dimension '+plain_math(r'N+5')+'. Injective projection of the code-ancilla space into that sector therefore proves '+plain_math(r'5k\le N+5')+'.</p><p>The earlier fourth-denominator bound cannot be sharp for all sizes: at '+plain_math(r'N=34')+' it permits dimension eight, whereas this bound gives seven. When this bound was introduced, '+plain_math(r'(N,t)=(42,2)')+' improves from '+plain_math(r'4\le K\le10')+' to '+plain_math(r'4\le K\le9')+'. General attainment of the combined bound is not proved.</p>', 'references':[{'label':'General second-order proof and sharpness status','url':'research/t2-spin2-inertia/index.html'},{'label':'LaTeX proof','url':'research/t2-spin2-inertia/proof.tex'},{'label':'Independent exact verification','url':'research/t2-spin2-inertia/independent-verification.json'},{'label':'Earlier auxiliary spin-3/2 bound','url':'research/ancilla-inertia/index.html'}]},
 {'id':'first-order-optimality','title':'First-order maximum for every qubit number','summary':'An auxiliary spin-1 inertia bound gives 3k≤N+3. The analytical reflection and central blocks attain floor(N/3)+1 for every N≥4, proving the entire first-order sequence.', 'formulaLatex':r'k_{\max}(N,1)=\left\lfloor\frac N3\right\rfloor+1\qquad(N\ge4)', 'bodyHtml':'<p>For a first-order AC projector '+plain_math(r'P')+', polarization gives '+plain_math(r'PJ_aP=0')+' for all three spin components. Couple spin '+plain_math(r'j=N/2')+' to an auxiliary spin '+plain_math(r'1')+' and set '+plain_math(r'W=\mathbf J\cdot\mathbf S')+'. Its compression to '+plain_math(r'\mathcal C\otimes\mathbb C^3')+' is zero.</p><p>The eigenvalues of '+plain_math(r'W')+' are '+plain_math(r'j,-1,-(j+1)')+', with multiplicities '+plain_math(r'N+3,N+1,N-1')+'. There is no zero eigenspace. Projection of the '+plain_math(r'3k')+'-dimensional code-ancilla space into the positive eigenspace is injective: a nonzero vector in the kernel would have strictly negative expectation. Thus '+plain_math(r'3k\le N+3')+'.</p><p>The existing analytical construction supplies the matching lower bound for every '+plain_math(r'N\ge4')+'. The small cases are '+plain_math(r'k_{\max}(1,1)=0')+' and '+plain_math(r'k_{\max}(2,1)=k_{\max}(3,1)=1')+'. This proof covers arbitrary complex subspaces.</p>', 'references':[{'label':'General proof, spectrum and all eleven settled entries','url':'research/t1-optimality/index.html'},{'label':'Standalone LaTeX proof','url':'research/t1-optimality/proof.tex'},{'label':'Matching analytical bases for every size','url':'research/analytical-constructions/index.html'},{'label':'Independent exact verification','url':'research/t1-optimality/independent-verification.json'}]},
 {'id': 'ancilla-inertia-bound', 'title': 'Auxiliary-spin inertia bound for second-order AC subspaces', 'summary': 'Coupling to spin 3/2 gives 4k≤N−2 for every N≥8. The bound also applies to every higher AC order.', 'formulaLatex': 'k_{\\max}(N,t)\\le\\left\\lfloor\\frac{N-2}{4}\\right\\rfloor\\qquad(N\\ge8,\\ t\\ge2)', 'bodyHtml': '<p>With <span data-tex="X=\\mathbf J\\cdot\\mathbf S"></span> and auxiliary spin <span data-tex="3/2"></span>, the operator <span data-tex="W_N=X^2-\\frac{N-4}{2}X-\\frac{5N(N+2)}{16}I"></span> has zero compression on <span data-tex="\\mathcal C\\otimes\\mathbb C^4"></span> for every second-order AC subspace. Its only positive eigenspace is total spin <span data-tex="(N-3)/2"></span>, of dimension <span data-tex="N-2"></span>; all other eigenvalues are strictly negative when <span data-tex="N\\ge8"></span>. Injectivity of projection into this positive eigenspace proves the bound.</p><p>This establishes the maxima <span data-tex="k_{\\max}(13,2)=2"></span> and <span data-tex="k_{\\max}(16,2)=k_{\\max}(17,2)=3"></span> using the existing exact witnesses. No numerical infeasibility or unproved equality classification is used.</p>', 'references': [{'label': 'General proof, spectrum and every improved entry', 'url': 'research/ancilla-inertia/index.html'}, {'label': 'General LaTeX proof', 'url': 'research/ancilla-inertia/proof.tex'}, {'label': 'Independent exact verification', 'url': 'research/ancilla-inertia/independent-verification.json'}]},
 {'id':'n13-sparse-state-exclusion','title':'Thirteen qubits: any dimension-three second-order code must avoid all two-component Dicke states','summary':'An exact conditional certificate excludes every three-dimensional second-order AC subspace containing a state with at most two Dicke components along any axis. It is retained as an earlier conditional argument; the separate auxiliary-spin proof now settles the unrestricted maximum.','formulaLatex':r'\dim\mathcal C=3,\ t=2\quad\Longrightarrow\quad U^{\otimes13}u\notin\mathcal C\quad\forall U\in SU(2),\qquad u=\frac{\sqrt{10}D_0+\sqrt{26}D_9}{6}','bodyHtml':'<p>If the code contains '+plain_math(r'u')+', its other two basis vectors must lie in a seven-dimensional orthogonal kernel of the rank-at-most-two tensor images of '+plain_math(r'u')+'. Their exterior product lies in a 21-dimensional space. Averaging over the ninefold axial rotation gives 48 real invariant coordinates. Forty independent exact contraction equations leave an eight-dimensional kernel, annihilated by a strictly positive integer identity on all 21 block diagonals. Positivity gives a contradiction.</p><p>For a two-component second-order AC state, zero mean and the required variance imply '+plain_math(r'ab=65/4')+' for its positive and negative magnetic labels. The only allowed half-integer pair is '+plain_math(r'\{a,b\}=\{13/2,5/2\}')+'. Therefore every such state is a collective rotation of '+plain_math(r'u')+'. The proof covers arbitrary complex codes containing such a state; it does not prove that every code must contain one.</p>','references':[{'label':'Conditional exclusion and its precise scope','url':'research/n13-t2/index.html#sparse-state-exclusion'},{'label':'Complete conditional proof in LaTeX','url':'research/n13-t2/containing-u/proof.tex'},{'label':'Exact positive certificate','url':'research/n13-t2/containing-u/certificate.json'},{'label':'Independent physical verification','url':'research/n13-t2/containing-u/verification.json'}]},
 {'id':'n13-first-order-wedge','title':'Thirteen qubits: first-order maximum dimension is five','summary':'An exact exterior-power certificate excludes dimension six. The analytical central-block construction attains dimension five.','formulaLatex':r'k_{\max}(13,1)=5','bodyHtml':'<p>A hypothetical six-dimensional first-order AC subspace gives a normalized exterior vector in '+plain_math(r'\Lambda^6 V_{13/2}')+'. Its rotational average is positive and obeys the full first-leg spin-contraction equations.</p><p>The complete 3003-dimensional exterior representation has 735 real invariant block coordinates. There are 716 independent exact contraction equations, leaving a nineteen-dimensional kernel. A strictly positive integer combination of all 151 block diagonals vanishes on this kernel. Positivity therefore forces the entire operator to vanish, contradicting trace one.</p><p>Two exact verifiers reconstruct the physical equations and check the certificate. The proof applies to arbitrary complex subspaces. The existing five-dimensional analytical basis attains the upper bound.</p>','references':[{'label':'Complete proof and exact five-dimensional basis','url':'research/n13-t1/index.html'},{'label':'LaTeX proof','url':'research/n13-t1/proof.tex'},{'label':'Positive integer certificate','url':'research/n13-t1/certificate.json'},{'label':'Independent physical-word verification','url':'research/n13-t1/independent-verification.json'}]},
 {'id':'n13-phase-family','title':'Thirteen qubits: an analytical family of second-order subspaces','summary':'A continuous family of inequivalent two-dimensional AC subspaces is verified symbolically. Every member attains the proved maximum dimension two.','formulaLatex':r'\mathcal C_\phi=\operatorname{span}\!\left\{\frac{\sqrt{10}D_0+\sqrt{26}D_9}{6},\frac{\sqrt{26}D_4+e^{i\phi}\sqrt{10}D_{13}}{6}\right\}','bodyHtml':'<p>Here '+plain_math(r'D_r=|D_{13}^{(r)}\rangle')+' and '+plain_math(r'\phi\in\mathbb R')+'. All 36 ordered two-qubit cross-reduction entries are verified for arbitrary phase. The rank-at-most-two tensor images span the full fourteen-dimensional space, so no third vector can be added to any member.</p><p>The invariant '+plain_math(r'\operatorname{Tr}(P_\phi\Theta P_\phi\Theta^{-1})=2-\frac{65}{81}(1+\cos\phi)')+' proves collective-rotation inequivalence for distinct '+plain_math(r'\phi\in[0,\pi]')+'. The separate auxiliary-spin inertia proof gives the matching global upper bound, so every member is optimal.</p>','references':[{'label':'Family, nonextension proof and remaining gap','url':'research/n13-t2/index.html#phase-family'},{'label':'Symbolic phase-family verification','url':'research/n13-t2/family-verification.json'},{'label':'Reproduce the symbolic check','url':'research/n13-t2/verify_family.py'}]},
 {'id':'rectangular-tensor-bound','title':'General dimension bound for every qubit number and AC order','summary':'Orthogonal images under rectangular spin tensors give a bound for every N and t, containing the Schmidt and tensor-Gram bounds and strengthening odd orders.','formulaLatex':r'k\,m_h(m_h+h)\le N-h+1,\quad m_h=\left\lfloor\frac{t-h}{2}\right\rfloor+1,\quad0\le h\le t','bodyHtml':'<p>Choose Hilbert–Schmidt orthonormal tensor maps from '+plain_math(r'\mathrm{Sym}^{N}(\mathbb C^2)')+' to '+plain_math(r'\mathrm{Sym}^{N-h}(\mathbb C^2)')+' with ranks '+plain_math(r'h/2,h/2+1,\ldots\le t/2')+'. Every pairwise product has tensor rank at most '+plain_math(r't')+', so the whole-subspace AC condition makes all images of all basis vectors orthogonal. Counting these nonzero vectors gives the displayed inequality.</p><p>Optimizing over '+plain_math(r'h')+' yields '+plain_math(r'k(r+1)(r+2)\le N')+' at odd order '+plain_math(r't=2r+1')+'. At even order '+plain_math(r't=2r\ge2')+', it yields '+plain_math(r'k(r+1)^2\le N+1')+' together with the necessary existence condition '+plain_math(r'N\ge(r+1)^2')+'. In particular, third order requires '+plain_math(r'6k\le N')+' and fifth order '+plain_math(r'12k\le N')+'.</p><p>The proof applies to arbitrary complex subspaces and every admissible size. Finite verification checks supplement the general argument.</p>','references':[{'label':'General formulas, full proof and all improved entries','url':'research/general-bounds/index.html'},{'label':'Complete LaTeX proof','url':'research/general-bounds/proof.tex'},{'label':'Independent rectangular-tensor verification','url':'research/general-bounds/rectangular-verification.json'}]},
 {'id':'tensor-packing-saturation','title':'General equality obstructions for tensor dimension bounds','summary':'At equality the tensor images fill the output space. Exact covariant-channel multipliers then restrict the projector to specific spin ranks and can exclude saturation.','formulaLatex':r'kD=\dim\mathcal H_{\rm out}\quad\Longrightarrow\quad P_L=0\ \text{whenever}\ L>t\ \text{and}\ \lambda_L\ne0','bodyHtml':'<p>The channel multipliers are finite exact sums of Wigner '+plain_math(r'6j')+' symbols. For even order, equality is impossible if no nonscalar rank above '+plain_math(r't')+' has zero multiplier. At odd order, the only additional invisible rank is '+plain_math(r'N')+'. A projector with only scalar and rank-'+plain_math(r'N')+' components would lift to a pure symmetric '+plain_math(r'2N')+'-qubit state of order '+plain_math(r'N-1')+', excluded by the general dimension bound for every '+plain_math(r'N\ge7')+'. Thus a zero multiplier at an allowed lower rank is also necessary.</p><p>At third order, saturation '+plain_math(r'6k=N\ge12')+' requires an integer '+plain_math(r'4\le L\le N-1')+' with '+plain_math(r'2L(L+1)=(N-1)(N+2)')+'. At a pure odd-order equality, the next multipole must also have zero channel multiplier; otherwise the state has higher AC order and violates the even-order bound. This excludes '+plain_math(r'N=20,t=7')+'. A permitted root is only a necessary condition, not an existence proof.</p>','references':[{'label':'General equality proof and arithmetic tests','url':'research/general-bounds/index.html#equality'},{'label':'Exact channel verification and positive controls','url':'research/general-bounds/odd-saturation-verification.json'},{'label':'Independent third-order spectral proof','url':'research/general-bounds/t3-saturation-verification.json'}]},
 {'id':'n11-first-order-wedge','title':'Eleven qubits: first-order maximum dimension is four','summary':'An exact exterior-power certificate excludes every five-dimensional first-order AC subspace. The existing four-dimensional Julia basis attains the maximum.','formulaLatex':r'k_{\max}(11,1)=4','bodyHtml':'<p>A hypothetical orthonormal basis '+plain_math(r'u_1,\ldots,u_5')+' gives '+plain_math(r'w=u_1\wedge\cdots\wedge u_5\in\Lambda^5V_{11/2}')+'. The full compressed-spin conditions imply '+plain_math(r'\operatorname{Tr}_1[(J_z\otimes I^{\otimes4})X]=0')+' for the positive, trace-one rotational average '+plain_math(r'X')+' of '+plain_math(r'|w\rangle\langle w|')+'.</p><p>The complete 792-dimensional exterior representation has 111 real invariant block coordinates. One hundred independent exact contraction equations leave an eleven-dimensional kernel. A strictly positive integer combination of all 49 block diagonals vanishes on this kernel. Positivity then forces every block to vanish, contradicting trace one.</p><p>Two separate exact verifiers reconstruct the physical equations and the integer certificate. The exclusion applies to arbitrary complex subspaces. The existing Julia basis has all 64 ordered one-qubit cross-reduction entries checked exactly, proving dimension four is attained.</p>','references':[{'label':'Complete proof and exact four-dimensional basis','url':'research/n11-t1/index.html'},{'label':'LaTeX proof','url':'research/n11-t1/proof.tex'},{'label':'Positive integer certificate','url':'research/n11-t1/certificate.json'},{'label':'Portable exact verification','url':'research/n11-t1/verification.json'},{'label':'Independent physical-word verification','url':'research/n11-t1/independent-verification.json'}]},
 {'id': 'n13-second-order-inertia', 'title': 'Thirteen qubits: second-order maximum dimension is two', 'summary': 'A spin-3/2 auxiliary system gives an elementary spectral proof excluding all three-dimensional second-order AC subspaces. The exact two-dimensional family attains the bound.', 'formulaLatex': '4k\\le11\\quad\\Longrightarrow\\quad k_{\\max}(13,2)=2', 'bodyHtml': '<p>Put <span data-tex="X=\\sum_a J_a\\otimes S_a"></span>, where <span data-tex="J_a"></span> acts in spin <span data-tex="13/2"></span> and <span data-tex="S_a"></span> in spin <span data-tex="3/2"></span>. The whole-subspace second-order conditions imply zero compression of <span data-tex="W=X^2-\\frac92X-\\frac{975}{16}I"></span> to <span data-tex="\\mathcal C\\otimes\\mathbb C^4"></span>.</p><p>The eigenvalues on total spins <span data-tex="5,6,7,8"></span> are <span data-tex="465/4,-39/4,-263/4,-39/4"></span>, with multiplicities <span data-tex="11,13,15,17"></span>. Thus the Hermitian form has eleven positive and forty-five negative directions, and no zero directions. Projection of any subspace with zero compression into the positive eigenspace is injective; hence <span data-tex="4\\dim\\mathcal C\\le11"></span>. This excludes dimension three for arbitrary complex subspaces, without a symmetry or support assumption.</p><p>The exact two-dimensional sparse family supplies the matching lower bound.</p>', 'references': [{'label': 'Complete proof and optimal analytical family', 'url': 'research/n13-t2/index.html'}, {'label': 'Standalone LaTeX proof', 'url': 'research/n13-t2/inertia/proof.tex'}, {'label': 'Exact physical-spin verification', 'url': 'research/n13-t2/inertia/verification.json'}]},
 {'id':'n9-second-order-wedge','title':'Nine qubits: second-order maximum dimension is one','summary':'An exact four-copy certificate excludes every two-dimensional second-order AC subspace. The antisymmetric vector of a basis preserves all cross conditions; positivity then contradicts its normalized moment.','formulaLatex':r'k_{\max}(9,2)=1','bodyHtml':'<p>For a putative orthonormal pair '+plain_math(r'u,v')+', put '+plain_math(r'w=(u\otimes v-v\otimes u)/\sqrt2')+'. The whole-subspace conditions imply '+plain_math(r'\operatorname{Tr}_1[(T_{L0}\otimes I)|w\rangle\langle w|]=0')+' for tensor ranks '+plain_math(r'L=1,2')+'. Twirling '+plain_math(r'|w\otimes w\rangle\langle w\otimes w|')+' gives a positive, trace-one operator supported on the 825-dimensional Young-symmetry space '+plain_math(r'S_{(2,2)}(V_{9/2})')+'.</p><p>In a complete exact angular-momentum basis, 156 independent rational equations constrain 169 real invariant coordinates. A strictly positive integer combination of all 57 diagonal entries of the multiplicity blocks is identically zero. Positivity therefore makes every block vanish, contradicting trace one. The certificate and a separate physical-word reconstruction use exact arithmetic.</p><p>An existing exact second-order pure state supplies dimension one. No reality, Dicke-support or constellation-symmetry assumption is imposed on the excluded subspace.</p>','references':[{'label':'Complete four-copy proof and exact witness','url':'research/n9-t2/index.html'},{'label':'Positive integer certificate','url':'research/n9-t2/certificate.json'},{'label':'Portable exact verification','url':'research/n9-t2/verification.json'},{'label':'Independent physical-word audit','url':'research/n9-t2/independent-verification.json'}]},
 {'id':'first-order-saturation-obstruction','title':'First-order saturation is impossible at every even N≥8','summary':'A subspace saturating k=N/2 would lift to a pure symmetric 2N-qubit state of AC order N−1. An exact recoupling identity excludes this at N=8; tensor-Gram dimension counting excludes all larger even sizes.','formulaLatex':r'k_{\max}(N,1)\le\frac N2-1\quad(N\ge8\text{ even})','bodyHtml':'<p>Equality in the spin-Casimir estimate forces '+plain_math(r'P=\frac{N}{2(N+1)}I+X')+', where '+plain_math(r'X')+' has only tensor rank '+plain_math(r'N')+'. Time-reversed vectorization of '+plain_math(r'X')+' produces a pure symmetric '+plain_math(r'2N')+'-qubit state with '+plain_math(r'(N-1)')+'-qubit reduction '+plain_math(r'I/N')+'.</p><p>For '+plain_math(r'N=8')+', exact two-copy recoupling of this hypothetical seventh-order AC state gives '+plain_math(r'0=100+136p_0+115a_9')+'. Here '+plain_math(r'p_0')+' is a total-spin probability and '+plain_math(r'a_9')+' a squared multipole norm, both nonnegative. For even '+plain_math(r'N\ge10')+', the lifted state would require '+plain_math(r'(N/2)^2\le2N+1')+', which is impossible.</p><p>Existing exact bases make the new bound sharp at '+plain_math(r'N=8,10,12')+', with dimensions '+plain_math(r'3,4,5')+' respectively.</p>','references':[{'label':'Complete vectorization proof and eight-qubit classification','url':'research/n8/index.html#first-order'},{'label':'Exact positive identity and conventions','url':'research/n8/t1/certificate.json'},{'label':'Exact vectorization and recoupling verification','url':'research/n8/t1/verification.json'},{'label':'Independent direct tensor audit','url':'research/n8/t1/independent-verification.json'}]},
 {'id':'n8-second-order-complement','title':'Eight qubits: second- and third-order maximum dimension is one','summary':'A hypothetical dimension-two second-order subspace leaves a rank-one complement to its four spin-error images. Its exact multipole identities force a negative squared norm.','formulaLatex':r'k_{\max}(8,2)=k_{\max}(8,3)=1','bodyHtml':'<p>For a putative rank-two projector '+plain_math(r'P')+', the operator '+plain_math(r'Q=I-P-\frac3{20}\sum_aJ_aPJ_a')+' is a rank-one projector orthogonal to '+plain_math(r'P')+'. It is second-order AC. Recovering '+plain_math(r'P')+' from the multipoles of '+plain_math(r'Q')+' and imposing '+plain_math(r'\operatorname{Tr}(PQ)=0')+' and '+plain_math(r'\operatorname{Tr}(P^2)=2')+' gives</p><div data-tex="0=5831+217971a_5" data-display="true"></div><p>The squared rank-five multipole norm '+plain_math(r'a_5\ge0')+' makes this impossible. The existing exact third-order AC state attains dimension one at both orders. The exclusion applies to arbitrary complex subspaces.</p>','references':[{'label':'Complete complement argument and exact lower witness','url':'research/n8/index.html#second-order'},{'label':'Rational certificate','url':'research/n8/t2/certificate.json'},{'label':'Exact independent recoupling verification','url':'research/n8/t2/verification.json'}]},
 {'id':'three-dimensional-second-order','title':'Exact three-dimensional second-order subspaces at N=14, 15 and 17','summary':'A radical tetrahedral construction at fourteen qubits and uniquely isolated algebraic solutions at fifteen and seventeen qubits supply exact dimension-three witnesses. The dimension-three upper bounds at N=14, N=15 and N=17 are attained.','formulaLatex':r'k_{\max}(14,2)=k_{\max}(15,2)=k_{\max}(17,2)=3', 'bodyHtml':'<p>The fourteen-qubit coefficients are nested square roots. The fifteen- and seventeen-qubit coefficients are defined by rational polynomial systems and exact rational isolating boxes. A contraction proof establishes a unique real algebraic root in each box, and every cross reduced-state identity is an exact consequence of its defining equations.</p><p>These are exact algebraic existence certificates. The decimal components are previews of the certified roots; simple radical formulas are not asserted for the two implicit constructions.</p>','references':[{'label':'Bases, equations and complete existence proofs','url':'research/algebraic-k3/index.html'},{'label':'Fourteen-qubit verification','url':'research/algebraic-k3/n14/verification.json'},{'label':'Fifteen-qubit verification','url':'research/algebraic-k3/n15/verification.json'},{'label':'Independent rational root-certificate audit','url':'research/algebraic-k3/independent-certificate-audit.json'},{'label':'Seventeen-qubit verification','url':'research/algebraic-k3/n17/verification.json'}]},
 {'id':'first-order-analytic-family','title':'Optimal analytical first-order subspaces for every N≥4','summary':'Reflection pairs and central blocks give explicit exact bases of dimension floor(N/3)+1 for every N≥4. This attains all positive first-order values plotted in the paper, with the established N=2 and N=3 examples handling the small sizes.','formulaLatex':r'k_{\max}(N,1)\ge\left\lfloor\frac N3\right\rfloor+1\quad(N\ge4)', 'bodyHtml':'<p>Each reflection pair has zero compressed spin operators. Separate the pairs by unused magnetic levels to eliminate cross terms. Three- and four-dimensional central blocks fill the remaining odd-size cases, with unit phases fixed by explicit radical formulas.</p><p>The auxiliary spin-1 upper bound now proves these analytical subspaces optimal for every N≥4. See the general first-order optimality proof.</p>','references':[{'label':'General construction, exact bases and proof','url':'research/analytical-constructions/index.html'},{'label':'Independent verification of all first-order bases','url':'research/analytical-constructions/t1-verification.json'},ref(8,'Figure 2')]},
 {'id':'gram-saturation-obstruction','title':'When the spin-error dimension bound cannot be saturated','summary':'If four times the code dimension fills the Hilbert space, the Casimir map forces a specific tensor rank to survive. If no such integer rank exists, equality is impossible.','formulaLatex':r'4k=N+1\quad\Longrightarrow\quad 3L(L+1)=2N(N+2)\text{ for some }1\le L\le N', 'bodyHtml':'<p>For a second-order AC projector '+plain_math(r'P')+', equality in the orthogonal spin-error bound gives '+plain_math(r'I=P+\Phi(P)/c')+', where '+plain_math(r'\Phi(P)=\sum_aJ_aPJ_a')+' and '+plain_math(r'c=j(j+1)/3')+'. Its rank-'+plain_math(r'L')+' tensor component obeys '+plain_math(r'[4-3L(L+1)/(2j(j+1))]P_L=0')+'. If no allowed rank cancels this coefficient, '+plain_math(r'P=I/4')+', contradicting idempotence.</p><p>At eleven qubits this excludes dimension three. The new exact dimension-two basis therefore proves '+plain_math(r'k_{\max}(11,2)=2')+'.</p>','references':[{'label':'Complete argument and eleven-qubit basis','url':'research/analytical-constructions/index.html'},{'label':'Exact saturation checks','url':'research/analytical-constructions/gram-saturation-verification.json'}]},
 {'id':'radical-reconstructions','title':'Exact radical reconstructions from the Julia supports','summary':'Exact two-dimensional subspaces at (N,t)=(12,2),(13,3),(18,3), obtained from rational diagonal moments and algebraic phase constraints.','formulaLatex':r'(N,k,t)=(12,2,2),\ (13,2,3),\ (18,2,3)', 'bodyHtml':'<p>The support gaps remove most off-diagonal terms. Rational moment equations fix the probabilities; the remaining cross equations reduce to unit-circle phase equations. Every resulting matrix entry is checked exactly. These are exact constructions with the source support patterns, not claims of exact equality to the original numerical subspaces.</p><p>For thirteen qubits, '+plain_math(r'k\le\lfloor(13-3+1)/4\rfloor=2')+' proves maximality. The twelve-qubit second-order construction is also maximal, by the rank-one complement exclusion below. At eighteen qubits the general third-order equality obstruction excludes dimension three; the exact dimension-two basis therefore proves maximality.</p>','references':[{'label':'Radical coefficients and derivations','url':'research/acliege/radical-subspaces/bases.json'},{'label':'Independent verification','url':'research/paper/radical-independent-verification.json'}]},
 {'id':'n12-t2-complement','title':'Twelve qubits: maximal second-order dimension is two','summary':'A hypothetical three-dimensional subspace would have a pure one-dimensional complement to its four mutually orthogonal spin-error spaces. An exact recoupling identity makes that complement impossible.','formulaLatex':r'k_{\max}(12,2)=2', 'bodyHtml':'<p>Let '+plain_math(r'P')+' project onto a putative three-dimensional second-order AC subspace. The twelve orthonormal vectors obtained from its basis by '+plain_math(r'I,J_x/\sqrt{14},J_y/\sqrt{14},J_z/\sqrt{14}')+' leave a rank-one projector '+plain_math(r'Q=I-P-\frac1{14}\sum_aJ_aPJ_a')+'. It is itself second-order AC and obeys '+plain_math(r'PQ=0')+'.</p><p>Exact spin-tensor recoupling then forces</p><div data-tex="0=9015+1031316a_3+3936270p_0+20020p_2+728365p_6" data-display="true"></div><p>Here '+plain_math(r'a_3')+' is a squared multipole norm of the complementary pure state, and '+plain_math(r'p_J')+' are total-spin probabilities of two copies. Every term is nonnegative and the constant is positive: a contradiction. The argument covers arbitrary complex subspaces. The displayed exact dimension-two basis therefore attains the maximum.</p>','references':[{'label':'Complete proof and conventions','url':'research/n12-t2/index.html'},{'label':'Exact rational certificate','url':'research/n12-t2/certificate.json'},{'label':'Independent tensor verification','url':'research/n12-t2/independent-verification.json'}]},
 {'id':'n10-t2-maximum','title':'Ten qubits: maximal second-order dimension is two','summary':'The paper supplies a two-dimensional exact basis. The tensor-Gram bound excludes a third vector.','formulaLatex':r'4k\le 11\quad\Longrightarrow\quad k\le2', 'bodyHtml':'<p>Combining the exact Eq. E2 basis with the Gram inequality settles this maximum. The paper’s Schmidt bound alone gives three.</p>','references':[ref(12,'E2')]}
])
pure_proofs={p['id']:p for p in pure['proofs']};pure_entries={(e['n'],e['t']):e for e in pure['entries']}
for pid,p in pure_proofs.items():
 proofs.append({'id':'pure-'+pid,'title':p['title'],'summary':p['summary'],'formulaLatex':p.get('formulaLatex',''),'bodyHtml':'<p>If no pure state at this size has the required order, no positive-dimensional subspace can have it.</p>','references':[{'label':'Exact pure-state exclusion and certificate','url':'../anticoherent-state-catalogue/index.html#proof-'+pid}]})
proofs.append({'id':'molien-constructions','title':'Molien series give analytical AC subspaces',
 'summary':'Exact single-character spaces of the binary polyhedral groups provide polynomial bases. Their full spans obey the AC conditions, and higher AC orders are checked separately.',
 'formulaLatex':r'\mathcal C_{G,\chi}(N)=\{\psi:U_N(g)\psi=\chi(g)\psi\ \forall g\in G\},\qquad k_{\max}(N,t_G)\ge\dim\mathcal C_{G,\chi}(N)',
 'bodyHtml':'<p>Averaging each spin tensor of rank '+plain_math(r'1,\ldots,t_G')+' over the rotation group gives zero. The common character phase cancels in every matrix element between two vectors in the same character space, proving the cross conditions for the whole subspace. Different characters are kept separate.</p><p>Molien coefficients count independent homogeneous invariant or relative-invariant polynomials. The exported bases are orthonormalized with the exact Dicke inner product, and every ordered reduced cross matrix is checked independently. A constructed dimension does not assert a global maximum.</p>',
 'references':[{'label':'Polynomial generators, analytical bases and all improvements','url':'research/molien/index.html'},
 {'label':'Exact normalized Dicke coefficients','url':'research/molien/bases.json'},
 {'label':'Independent verification','url':'research/molien/independent-verification.json'},
 {'label':'Pereira and Paul-Paddock: invariant-polynomial constructions','url':'https://arxiv.org/html/1610.05841v2#S3'}]})
proofs.extend([
 {'id':'general-second-order-constructions','title':'General analytical prescriptions for second-order AC subspaces',
  'summary':'Three-component radical vectors give dimension floor((N+3)/9) for every N≥6. Prescribed moment weights and quadrilateral phases improve the four-component family to floor((N−1)/8) for every N≥17. These are lower bounds, not general maximality claims.',
  'formulaLatex':r'K(N,2)\ge\max\!\left\{\left\lfloor\frac{N+3}{9}\right\rfloor,\left\lfloor\frac{N-1}{8}\right\rfloor\right\}\qquad(N\ge6)',
  'bodyHtml':'<p>Choose three separated Dicke indices per vector, with rational probabilities solving normalization, zero first magnetic moment and second moment '+plain_math(r'N(N+2)/12')+'. A gap of at least three between all occupied indices removes every rank-one and rank-two cross term. The explicit formulas and positivity proof work for every '+plain_math(r'N\ge6')+'.</p><p>The improved four-band prescription uses four coefficients per vector. A rational correction preserves the prescribed first two moments while enabling a quadrilateral of phases to close for each adjacent pair. Exact polynomial coefficient positivity proves '+plain_math(r'K(N,2)\ge\lfloor(N-1)/8\rfloor')+' for every '+plain_math(r'N\ge17')+'. Below seventeen this term is dominated by the separated-triple bound, proving the combined inequality throughout '+plain_math(r'N\ge6')+'. All coefficients are given by arithmetic and square roots, with no numerical root search.</p><p>The new formula improves the previous general four-band term by one whenever '+plain_math(r'N\not\equiv0\pmod8')+'. Stronger size-specific witnesses remain in use. The existing catalogue intervals are unchanged. A separate moment partition supplies a simpler real radical representative of dimension three at '+plain_math(r'N=22')+'.</p>',
  'references':[{'label':'General prescriptions, analytical formulas and proofs','url':'research/t2-general/index.html'},
                {'label':'All-N separated-triple proof in LaTeX','url':'research/t2-general/separated-triples-proof.tex'},
                {'label':'Improved prescribed-moment family and proof','url':'research/moment-partitions/index.html'},
                {'label':'All-N four-band proof in LaTeX','url':'research/moment-partitions/families-fourband-proof.tex'},
                {'label':'Independent all-N four-band audit','url':'research/moment-partitions/search-independent-family-audit.json'},
                {'label':'Independent exact cross-reduction verification','url':'research/t2-general/separated-independent-verification.json'}]},
 {'id':'n24-second-order-maximum','title':'Twenty-four qubits: an exact five-dimensional second-order AC subspace',
  'summary':'A cyclic construction with unitary reflection reduces to 23 integer quadratic equations. A rational isolation certificate supplies a five-dimensional AC subspace, attaining the upper bound.',
  'formulaLatex':r'K(24,2)=5',
  'bodyHtml':'<p>Use one basis vector on each Dicke residue modulo five. Reflection pairs the first and fifth vectors and the second and fourth vectors; the middle vector is reflection symmetric. Twenty-three real algebraic parameters are uniquely specified by integer quadratic equations and a rational box of radius '+plain_math(r'10^{-60}')+'.</p><p>Exact rational contraction proves the root exists. An independent verifier derives every one of the '+plain_math(r'5^2\times3^2=225')+' ordered two-qubit cross entries from the exported Dicke coefficient expressions and proves '+plain_math(r'R_2(|u_a\rangle\langle u_b|)=\delta_{ab}I_3/3')+'. The bound '+plain_math(r'5k\le29')+' excludes dimension six, proving optimality. A short radical expression is not asserted.</p>',
  'references':[{'label':'Algebraic basis and complete existence proof','url':'research/t2-general/n24-k5/index.html'},
                {'label':'Exact parameter definitions and coefficient expressions','url':'research/t2-general/n24-k5/basis.json'},
                {'label':'Independent rational existence and full cross-reduction verification','url':'research/t2-general/n24-k5/independent-verification.json'}]}
])
proofs.append({'id':'prescribed-moment-constructions','title':'Prescribed moment partitions and overlapping compressions',
 'summary':'A convex partition at a fixed moment point produces exact AC2 bases when all used Dicke indices have gaps at least three. Overlapping joint compressions extend this method. Simpler real radical representatives are supplied at N=12 and N=22.',
 'formulaLatex':r'\sum_{r\in R_a}p_{a,r}(m_r,m_r^2)=(0,N(N+2)/12),\qquad m_r=N/2-r',
 'bodyHtml':'<p>For disjoint support blocks, positive probabilities with these prescribed moments give orthonormal vectors with amplitudes '+plain_math(r'\sqrt{p_{a,r}}')+'. Global Dicke gaps of at least three annihilate every rank-one and rank-two shift, including the cross terms. The common convex-intersection point must be the specified AC moment point; an arbitrary Tverberg intersection is insufficient.</p><p>At twelve qubits a reflection-even and reflection-odd pair on five shared Dicke levels gives a simpler dimension-two basis. At twenty-two qubits two exact two-point distributions and one three-point distribution give a real dimension-three basis. Every ordered two-qubit cross reduction is checked symbolically. The unrestricted maximum is already two at twelve qubits; maximality remains open at twenty-two.</p><p>The globally separated-support strategy, even with overlapping basis vectors, obeys '+plain_math(r'k\le\lceil N/9\rceil')+'. This is a bound on that construction class, not on arbitrary AC2 subspaces. The improved four-band family exceeds its asymptotic density by allowing shifts and cancelling their cross terms with phases.</p>',
 'references':[{'label':'Convex construction, examples and exact proofs','url':'research/moment-partitions/index.html'},
               {'label':'Exact radical coefficients','url':'research/moment-partitions/search-exact-examples.json'},
               {'label':'Every two-qubit cross entry verified','url':'research/moment-partitions/search-exact-verification.json'}]})
proofs.append({'id':'nested-parity-second-order-constructions','title':'Improved lower bounds from nested first-order parents',
 'summary':'Exact algebraic constructions give dimension five at N=35 and dimension six at N=42. A refined radical four-band family gives floor(N/8)−1 for every N≥40.',
 'formulaLatex':r'5\le K(35,2)\le8,\qquad6\le K(42,2)\le9',
 'bodyHtml':'<p>Inside a fixed Dicke-parity sector, the transverse spin compressions vanish automatically. First-order AC parents are neutral subspaces for the diagonal magnetic form and admit an analytical isometry parametrization. Varying these parents gives the two certified second-order children.</p><p>Rational polynomial systems with 125 and 180 unknown coordinates, respectively, define isolated algebraic bases. Exact contraction certificates prove existence, and independent Dicke splitting verifies all 225 and 324 ordered two-qubit cross entries. These are rigorous lower bounds; the displayed upper bounds are unchanged.</p><p>A separate four-band refinement yields '+plain_math(r'K(N,2)\ge\lfloor N/8\rfloor-1')+' for all '+plain_math(r'N\ge40')+'. Its probabilities and phase closures are certified by exact polynomial coefficient inequalities covering every size.</p>',
 'references':[{'label':'Nested families, all-N proof and new examples','url':'research/t2-nesting-bounds/index.html'},
 {'label':'N=35 independent certificate','url':'research/t2-nesting-bounds/n35-k5/independent-verification.json'},
 {'label':'N=42 independent certificate','url':'research/t2-nesting-bounds/n42-k6/independent-verification.json'}]})
proofs.extend([
 {'id':'third-order-spin3-inertia','title':'Third-order upper bound from auxiliary spin three','summary':'A cubic spin coupling proves 7k≤N+7 for every N≥6 and AC order at least three. This strengthens the asymptotic rectangular-tensor bound.','formulaLatex':r'K(N,t)\le\left\lfloor\frac{N+7}{7}\right\rfloor\qquad(N\ge6,\ t\ge3)',
  'bodyHtml':'<p>Set '+plain_math(r'j=N/2,\ X=\mathbf J\cdot\mathbf S')+' with auxiliary spin three. The cubic '+plain_math(r'W=(X+2j+5)(X+j+6)(X-2j+3)-15(2j^2+3j+6)I')+' has zero compression on the whole code times the seven-dimensional auxiliary space. Its only positive sector has total spin '+plain_math(r'j+3')+' and dimension '+plain_math(r'N+7')+'. Injective projection into that sector proves the bound.</p><p>At '+plain_math(r'N=55')+' this gives '+plain_math(r'K(55,3)\le8')+', improving the previous general upper bound nine. No displayed cell improves from this inequality alone. Attainment is not asserted.</p>',
  'references':[{'label':'Patterns across all exact maxima','url':'research/exact-maxima-patterns/index.html#bounds'},{'label':'Complete third-order proof','url':'research/exact-maxima-patterns/spin3-proof.tex'},{'label':'Exact spectrum and physical-spin checks','url':'research/exact-maxima-patterns/spin3-verification.json'}]},
 {'id':'fourth-order-spin9half-inertia','title':'Fourth-order upper bound from auxiliary spin 9/2','summary':'A quartic spin coupling proves 10k≤N+10 for every N≥9 and AC order at least four.','formulaLatex':r'K(N,t)\le\left\lfloor\frac{N+10}{10}\right\rfloor\qquad(N\ge9,\ t\ge4)',
  'bodyHtml':'<p>With auxiliary spin '+plain_math(r'9/2')+', choose a quartic in '+plain_math(r'X=\mathbf J\cdot\mathbf S')+' whose roots are the total-spin sectors '+plain_math(r'j-9/2,j-3/2,j-1/2,j+7/2')+'. Subtracting its normalized physical trace gives zero compression on the code times the ten-dimensional auxiliary space. Every lower sector is strictly negative and only total spin '+plain_math(r'j+9/2')+' is positive. Its dimension is '+plain_math(r'N+10')+'.</p><p>The resulting bound improves the previous general upper bound at '+plain_math(r'N=99')+' from eleven to ten. Its extension to higher orders and its attainment are separate open questions.</p>',
  'references':[{'label':'Bounds, denominator pattern and proof','url':'research/exact-maxima-patterns/index.html#bounds'},{'label':'Complete fourth-order proof','url':'research/exact-maxima-patterns/spin4-proof.tex'},{'label':'Exact spectrum and physical-spin checks','url':'research/exact-maxima-patterns/spin4-verification.json'}]},
 {'id':'n16-sixth-order-exclusion','title':'Sixteen qubits cannot be sixth-order anticoherent','summary':'Equality in the two-qubit rectangular-tensor bound forces an additional vanishing multipole and contradicts the seventh-order dimension bound.','formulaLatex':r'K(16,6)=0',
  'bodyHtml':'<p>A hypothetical sixth-order AC state gives fifteen orthogonal images under rank-one, rank-two and rank-three tensors from spin eight to spin seven. They fill the fifteen-dimensional output, so the associated covariant channel sends its projector to '+plain_math(r'I_{15}/17')+'.</p><p>The rank-seven channel multiplier is exactly '+plain_math(r'5\sqrt{69}/8398\ne0')+'. Thus rank seven must also vanish, making the state seventh-order AC. That would require twenty orthogonal tensor images in dimension sixteen, a contradiction. The calculation uses exact physical tensors and does not assume a spherical-design constellation.</p>',
  'references':[{'label':'Even-order equality obstruction','url':'research/exact-maxima-patterns/index.html#equality'},{'label':'Full proof and tensor normalization','url':'research/exact-maxima-patterns/even-tight-obstruction.tex'},{'label':'Independent Clebsch–Gordan audit','url':'research/exact-maxima-patterns/even-tight-independent-verification.json'}]},
 {'id':'exact-maxima-projector-bridges','title':'Exact links between optimal subspaces and polyhedral pure states','summary':'The reduced projector of the optimal seven-qubit AC2 code has the optimal six-qubit AC1 code as its kernel. Centered-projector vectorization produces the twelve-qubit icosahedral AC5 state.','formulaLatex':r'P_6=I_7-2\operatorname{Tr}_1(P_7)',
  'bodyHtml':'<p>For the displayed catalogue representatives, '+plain_math(r'P_7')+' has rank two and '+plain_math(r'P_6')+' has rank three. Their centered projectors have only the highest tensor rank. Time-reversed vectorization yields '+plain_math(r'(-\sqrt7|D_{12}^{(1)}\rangle+\sqrt{11}|D_{12}^{(6)}\rangle+\sqrt7|D_{12}^{(11)}\rangle)/5')+', whose five-qubit reduction is exactly '+plain_math(r'I_6/6')+'. A parallel construction links the optimal four-qubit AC1 plane to an eight-qubit AC3 state.</p><p>These are exact identities between specific representatives. They do not classify all optimal subspaces or assert that every reduced-state kernel is anticoherent.</p>',
  'references':[{'label':'Projector construction and exact examples','url':'research/exact-maxima-patterns/index.html#bridges'},{'label':'General sufficient condition and proof','url':'research/exact-maxima-patterns/bridge-proof.tex'},{'label':'Exact projector and cross-reduction verification','url':'research/exact-maxima-patterns/bridge-verification.json'}]}
])
proofs.append({'id':'n13-fourth-order-exclusion','title':'Thirteen qubits: maximum pure AC order is three','summary':'An exact four-copy trace identity excludes every pure fourth-order AC state on thirteen qubits. All higher orders are therefore excluded too.','formulaLatex':r'K(13,t)=0\quad(t\ge4),\qquad t_{\max}(13)=3',
 'bodyHtml':'<p>For a hypothetical normalized fourth-order AC state, average four identical copies of its projector over collective rotations. The resulting invariant operator '+plain_math(r'X')+' lies on the '+plain_math(r'2380')+'-dimensional space '+plain_math(r'\operatorname{Sym}^4(V_{13/2})')+' and satisfies '+plain_math(r'\operatorname{Tr}X=1')+'.</p><p>Vanishing multipoles of ranks one through four impose linear contraction equations. In exact rational multiplicity coordinates, '+plain_math(r'320')+' independent equations act on '+plain_math(r'331')+' real variables. Their '+plain_math(r'11')+'-dimensional kernel is annihilated by the physical trace functional. Hence every solution has '+plain_math(r'\operatorname{Tr}X=0')+', a contradiction.</p><p>A standalone integer/rational verifier reconstructs the operators, selected equations, modular rank, complete kernel and physical trace. This applies to arbitrary complex states and makes no symmetry or support assumption. The existing exact third-order state proves that the maximum pure-state order is three.</p>',
 'references':[{'label':'Complete proof and catalogue cross-check','url':'research/n13-t4/index.html'},{'label':'LaTeX proof','url':'research/n13-t4/proof.tex'},{'label':'Exact four-copy certificate','url':'research/n13-t4/certificate.json'},{'label':'Independent exact verification','url':'research/n13-t4/independent-verification.json'}]})
proofs.append({'id':'n14-third-order-maximum','title':'Fourteen qubits: maximum third-order subspace dimension is one','summary':'An exact four-copy positive-definite certificate excludes every two-dimensional third-order AC subspace. An explicit state attains dimension one.','formulaLatex':r'K(14,3)=1',
 'bodyHtml':'<p>If '+plain_math(r'u,v')+' spanned a third-order AC plane, the normalized exterior product '+plain_math(r'w=u\wedge v')+' would have vanishing first-factor contractions with every spin tensor of ranks one through three. The twirled moment of '+plain_math(r'w\otimes w')+' lies in the '+plain_math(r'4200')+'-dimensional Young subspace '+plain_math(r'\mathbb S_{(2,2)}V_7')+' and has trace one.</p><p>A rational combination of '+plain_math(r'939')+' necessary contraction equations gives a strictly positive-definite functional on every nonzero positive invariant moment. Exact rational LDL decompositions verify all '+plain_math(r'190')+' positive pivots across '+plain_math(r'25')+' multiplicity blocks. The equations require that same functional to vanish, a contradiction. An independent physical-word verifier reconstructs the complete representation and every selected equation. Arbitrary complex planes are covered.</p><p>The normalized vector '+plain_math(r'(2|D_{14}^{(0)}\rangle+\sqrt{13}|D_{14}^{(7)}\rangle+2|D_{14}^{(14)}\rangle)/\sqrt{21}')+' has isotropic spin moments through order three and supplies the matching lower bound.</p>',
 'references':[{'label':'Exact proof and short lower-bound witness','url':'research/n14-t3/index.html'},{'label':'Complete LaTeX proof','url':'research/n14-t3/proof.tex'},{'label':'Rational positive-definite certificate','url':'research/n14-t3/certificate.json'},{'label':'Independent physical-word verification','url':'research/n14-t3/independent-verification.json'}]})
proofs.append({'id':'n14-fifth-order-exclusion','title':'Fourteen qubits: maximum pure AC order is four','summary':'An exact three-copy positivity certificate excludes every pure fifth-order AC state on fourteen qubits.','formulaLatex':r'K(14,t)=0\quad(t\ge5),\qquad t_{\max}(14)=4',
 'bodyHtml':'<p>A normalized fifth-order AC state would give a positive, trace-one rotation-invariant operator on '+plain_math(r'\operatorname{Sym}^3(V_7)')+', of dimension '+plain_math(r'680')+'. Its vanishing multipoles give '+plain_math(r'45')+' independent exact equations on '+plain_math(r'47')+' real invariant coordinates.</p><p>On the complete kernel, the physical trace and two total-spin probabilities obey the exact identity '+plain_math(r'265256992\operatorname{Tr}X+26961161975p_4+118909381500p_{16}=0')+'. The trace is one and both probabilities are nonnegative, so this is impossible. An independent verifier reconstructs the integer equations, the complete kernel, the physical trace and the probabilities. The proof covers arbitrary complex states.</p><p>The existing exact fourth-order radical state attains pure-state order four. A separate exact four-copy certificate also proves that the maximum third-order subspace dimension is one.</p>',
 'references':[{'label':'Proof and reproducible certificate','url':'research/n14-t5/index.html'},{'label':'LaTeX proof','url':'research/n14-t5/proof.tex'},{'label':'Exact three-copy certificate','url':'research/n14-t5/certificate.json'},{'label':'Independent exact verification','url':'research/n14-t5/independent-verification.json'}]})
proofs.extend([
 {'id':'n15-third-order-maximum','title':'Fifteen qubits: maximum third-order subspace dimension is one','summary':'An exact four-copy positive-definite certificate excludes every two-dimensional third-order AC subspace. An explicit state attains dimension one.','formulaLatex':r'K(15,3)=1',
  'bodyHtml':'<p>A hypothetical complex AC3 plane with orthonormal basis '+plain_math(r'u,v')+' gives the normalized exterior product '+plain_math(r'w=u\wedge v')+'. The twirled projector of '+plain_math(r'w\otimes w')+' is positive, has trace one, and lies in the '+plain_math(r'5440')+'-dimensional Young space '+plain_math(r'\mathbb S_{(2,2)}V_{15/2}')+'.</p><p>The certificate supplies a rational combination of '+plain_math(r'1197')+' necessary contraction equations which is strictly positive on every nonzero positive invariant moment. Exact rational LDL factorizations certify all '+plain_math(r'230')+' positive pivots across '+plain_math(r'27')+' multiplicity blocks. The equations require this same functional to vanish, a contradiction. An independent standard-library verifier reconstructs the representation and each physical equation.</p><p>The matching lower witness is '+plain_math(r'[3(|D_{15}^{(0)}\rangle+|D_{15}^{(15)}\rangle)+\sqrt{35}(|D_{15}^{(4)}\rangle+|D_{15}^{(11)}\rangle)]/\sqrt{88}')+'. Its separated support removes all off-diagonal tensor components through rank three; the diagonal moments are exactly isotropic.</p>',
  'references':[{'label':'Complete proof and explicit lower witness','url':'research/n15-t3/index.html'},{'label':'LaTeX proof','url':'research/n15-t3/proof.tex'},{'label':'Exact rational certificate','url':'research/n15-t3/certificate.json'},{'label':'Independent physical-word verification','url':'research/n15-t3/independent-verification.json'}]},
 {'id':'n15-second-order-saturation','title':'Fifteen qubits: second-order dimension three is optimal','summary':'The existing exact algebraic basis attains dimension three; saturation of the spin-error bound excludes dimension four.','formulaLatex':r'K(15,2)=3',
  'bodyHtml':'<p>The existing exact algebraic basis supplies dimension three. At order two, the four orthogonal spin-error images give '+plain_math(r'4k\le16')+'. Equality would force '+plain_math(r'P+\frac4{85}\sum_aJ_aPJ_a=I_{16}')+'. The rank-'+plain_math(r'L')+' component of the left side has multiplier '+plain_math(r'4-2L(L+1)/85')+'. No integer '+plain_math(r'1\le L\le15')+' makes it zero, since that would require '+plain_math(r'L(L+1)=170')+'. Thus '+plain_math(r'P=I_{16}/4')+', which is not a projector. Dimension four is impossible.</p>',
  'references':[{'label':'Short saturation proof','url':'research/n15-t3/index.html#second-order'},{'label':'Exact algebraic basis and isolation intervals','url':'research/algebraic-k3/n15/basis.json'},{'label':'Exact full-span verification','url':'research/algebraic-k3/n15/verification.json'}]}
])
proofs.append({'id':'n15-fourth-order-exclusion','title':'Fifteen qubits: maximum pure AC order is three','summary':'An exact four-copy partial-transpose positivity certificate excludes every pure fourth-order AC state on fifteen qubits.','formulaLatex':r'K(15,t)=0\quad(t\ge4),\qquad t_{\max}(15)=3',
 'bodyHtml':'<p>A hypothetical fourth-order AC state gives a positive trace-one moment '+plain_math(r'X')+' on '+plain_math(r'\operatorname{Sym}^4(V_{15/2})')+', of dimension 3876. Its multipoles impose 525 necessary contraction equations on 579 real invariant coordinates.</p><p>The moment is a mixture of four-copy product projectors, so its partial transpose is also positive. Conjugating by spin flip produces a positive invariant operator '+plain_math(r'Y')+' on '+plain_math(r'V_{15/2}\otimes\operatorname{Sym}^3(V_{15/2})')+'. An exact rational combination of the contraction equations yields '+plain_math(r'0=\operatorname{Tr}X+\sum_J\operatorname{Tr}(C_JB_J)+\sum_L\operatorname{Tr}(Q_LY_L)')+', with the certificate’s dyadically rescaled input matrices, positive output compressions, and strictly positive-definite dual blocks. All 150 input and 522 output LDL pivots are positive rational numbers. The right side is at least one, a contradiction.</p><p>The independent verifier reconstructs the physical equations and partial-transpose map. Arbitrary complex amplitudes are covered. The existing third-order state attains the maximum pure AC order three; every higher order is excluded by nesting.</p>',
 'references':[{'label':'Full proof and all three N=15 results','url':'research/n15-t4/index.html'},{'label':'LaTeX proof','url':'research/n15-t4/proof.tex'},{'label':'Exact rational certificate','url':'research/n15-t4/certificate.json'},{'label':'Independent exact verification','url':'research/n15-t4/independent-verification.json'}]})
proofs.extend([
 {'id':'n17-fifth-order-exclusion','title':'Seventeen qubits: maximum pure AC order is four','summary':'An exact three-copy partial-transpose positivity certificate excludes every pure fifth-order AC state on seventeen qubits.','formulaLatex':r'K(17,t)=0\quad(t\ge5),\qquad t_{\max}(17)=4',
  'bodyHtml':'<p>A hypothetical fifth-order AC state gives a positive trace-one moment '+plain_math(r'X')+' on '+plain_math(r'\operatorname{Sym}^3(V_{17/2})')+', of dimension 1140. Its vanishing low multipoles impose 62 necessary contraction equations on 72 real invariant coordinates.</p><p>The moment is a mixture of product projectors, so its partial transpose across one copy is positive too. After spin flip, exact rational matrix compressions give 26 positive output matrices. Let '+plain_math(r'x_J')+' denote the 24 dyadically rescaled input coefficient matrices and '+plain_math(r'Y_L')+' the positive output compressions. An exact rational combination of the equations yields '+plain_math(r'0=\operatorname{Tr}X+\sum_J\operatorname{Tr}(C_Jx_J)+\sum_L\operatorname{Tr}(Q_LY_L)')+', with strictly positive-definite dual matrices. All 45 input and 126 output LDL pivots are positive rational numbers. The right side is at least one, a contradiction.</p><p>An independent verifier reconstructs every physical equation and the partial-transpose functional. Arbitrary complex amplitudes are covered. The existing exact fourth-order radical state supplies the matching pure-state order; every higher order is excluded by nesting.</p>',
  'references':[{'label':'Proof and AC-state catalogue comparison','url':'research/n17-t5/index.html'},{'label':'LaTeX proof','url':'research/n17-t5/proof.tex'},{'label':'Exact rational certificate','url':'research/n17-t5/certificate.json'},{'label':'Independent exact verification','url':'research/n17-t5/independent-verification.json'}]},
 {'id':'n17-sixth-order-complement','title':'Rank-one complement excludes sixth order at seventeen qubits','summary':'Fifteen orthogonal rectangular tensor images leave a pure complement which would be sixth-order AC on fifteen qubits, contradicting dimension counting.','formulaLatex':r'K((r+1)^2+1,2r)=0\quad(r\ge1),\qquad K(17,6)=0',
  'bodyHtml':'<p>Take all fifteen Hilbert–Schmidt orthonormal rectangular spin tensors of ranks one through three from '+plain_math(r'V_{17/2}')+' to '+plain_math(r'V_{15/2}')+'. Sixth-order AC makes their image Gram matrix '+plain_math(r'I_{15}/18')+'. The scaled channel output is therefore a rank-fifteen projector in dimension sixteen.</p><p>Its rank-one complement is a pure state on fifteen qubits. Covariance preserves vanishing tensor ranks one through six, so this complementary state is also sixth-order AC. Applying the same tensor construction would require fifteen orthogonal vectors in dimension fourteen, a contradiction.</p><p>For general '+plain_math(r'r\ge1')+', ranks one through '+plain_math(r'r')+' similarly exclude '+plain_math(r'N=(r+1)^2+1')+' at order '+plain_math(r'2r')+'. This analytical proof is independent of the fifth-order certificate; exact Clebsch–Gordan calculations check the seventeen-qubit conventions.</p>',
  'references':[{'label':'Short proof and general exclusion family','url':'research/n17-t6/index.html'},{'label':'Complete analytical proof','url':'research/n17-t6/proof.tex'},{'label':'Exact tensor and channel verification','url':'research/n17-t6/verification.json'}]}
])
proofs.extend([
 {'id':'n18-fifth-order-maximum','title':'Eighteen qubits: maximum fifth-order subspace dimension is one','summary':'The existing four-component radical AC5 state attains dimension one, and the rectangular tensor bound excludes dimension two.','formulaLatex':r'K(18,5)=1',
  'bodyHtml':'<p>The exact state from the AC-state catalogue and supplied Julia source is '+plain_math(r'[\sqrt{14}(|D_{18}^{(0)}\rangle+|D_{18}^{(18)}\rangle)+i\sqrt{51}(|D_{18}^{(5)}\rangle+|D_{18}^{(13)}\rangle)]/\sqrt{130}')+'. Its probabilities give '+plain_math(r'\langle J_z^2\rangle=30')+' and '+plain_math(r'\langle J_z^4\rangle=1614')+', with all odd diagonal moments zero. Support gaps remove shifts one through four; the two shift-five coherences cancel because of their opposite phases.</p><p>The independent verifier checks all 90 reduced-matrix entries through order five exactly. For a general fifth-order AC subspace, rectangular tensor ranks '+plain_math(r'1/2,3/2,5/2')+' from spin nine to spin '+plain_math(r'17/2')+' supply twelve orthogonal images per basis vector. Thus '+plain_math(r'12k\le18')+', giving '+plain_math(r'k\le1')+'. This applies to arbitrary complex subspaces.</p>',
  'references':[{'label':'Exact witness and dimension proof','url':'research/n18-t5/index.html'},{'label':'Complete LaTeX proof','url':'research/n18-t5/proof.tex'},{'label':'Independent exact reduced-state verification','url':'research/n18-t5/verification.json'}]},
 {'id':'n18-sixth-order-exclusion','title':'Eighteen qubits: maximum pure AC order is five','summary':'An exact positive relation between a three-copy trace and four total-spin probabilities excludes every pure sixth-order AC state.','formulaLatex':r'K(18,t)=0\quad(t\ge6),\qquad t_{\max}(18)=5',
  'bodyHtml':'<p>A hypothetical sixth-order AC state gives a positive trace-one invariant moment '+plain_math(r'X')+' on '+plain_math(r'\operatorname{Sym}^3(V_9)')+', of dimension 1330. Eighty independent exact contraction equations on 84 real invariant coordinates leave a four-dimensional kernel.</p><p>On the complete kernel the physical trace and total-spin probabilities obey '+plain_math(r'\alpha\operatorname{Tr}X+\beta_1p_1+\beta_3p_3+\beta_4p_4+\beta_6p_6=0')+', with explicit strictly positive integer coefficients in the linked certificate. The trace is one and every probability is nonnegative, so this is impossible.</p><p>The independent verifier reconstructs the complete representation, every selected equation, both exact ranks, the full kernel and all 25 physical probabilities from every magnetic descendant. The result covers arbitrary complex states. The existing exact fifth-order representative has globally maximum order five; all higher orders are excluded by nesting.</p>',
  'references':[{'label':'Positive trace–probability identity and proof','url':'research/n18-t6/index.html'},{'label':'LaTeX proof','url':'research/n18-t6/proof.tex'},{'label':'Exact integer certificate','url':'research/n18-t6/certificate.json'},{'label':'Independent physical-word verification','url':'research/n18-t6/independent-verification.json'}]}
])
proofs.append({'id':'n19-sixth-order-exclusion','title':'Nineteen qubits cannot be sixth-order AC','summary':'An exact positive three-copy trace–probability identity excludes every pure sixth-order AC state.','formulaLatex':r'K(19,t)=0\quad(t\ge6)',
 'bodyHtml':'<p>A hypothetical sixth-order AC state gives a positive trace-one rotationally averaged moment '+plain_math(r'X')+' on '+plain_math(r'\operatorname{Sym}^3(V_{19/2})')+', of dimension 1540. Eighty-eight independent exact contraction equations on 94 real invariant coordinates leave a six-dimensional kernel.</p><p>On this complete kernel, a strictly positive integer combination of the physical trace and total-spin probabilities at '+plain_math(r'J=3/2,5/2,15/2,17/2,19/2,39/2')+' vanishes. Since '+plain_math(r'\operatorname{Tr}X=1')+' and every probability is nonnegative, this is impossible.</p><p>The independent verifier reconstructs the representation, each selected contraction equation, the exact full kernel and the probabilities from all magnetic descendants. The proof covers arbitrary complex amplitudes. All higher orders are excluded by nesting.</p>',
 'references':[{'label':'Exact identity and proof','url':'research/n19-t6/index.html'},{'label':'Complete LaTeX proof','url':'research/n19-t6/proof.tex'},{'label':'Exact integer certificate','url':'research/n19-t6/certificate.json'},{'label':'Independent physical reconstruction','url':'research/n19-t6/independent-verification.json'}]})
proofs.append({'id':'n19-fourth-order-witness','title':'An analytical fourth-order state on nineteen qubits','summary':'Five radical Dicke coefficients give an exact AC4 line, upgrading the numerical existence report to a rigorous lower bound.','formulaLatex':r'K(19,4)\ge1',
 'bodyHtml':'<p>The support '+plain_math(r'\{0,6,10,14,18\}')+' has exact probabilities '+plain_math(r'(97/800,1083/2560,133/12800,741/2560,399/2560)')+'. These reproduce the uniform Dicke moments through degree four. Gaps remove coherences of shifts one, two and three; an exact triangle of phases cancels the remaining shift-four coherence.</p><p>All reduced-matrix entries through order four are independently checked in square-free radical arithmetic. The fifth-order reduction of this particular state is not maximally mixed. The construction provides a fourth-order line; it does not establish optimal fourth-order subspace dimension.</p>',
 'references':[{'label':'Explicit radical state and proof','url':'research/n19-t4/index.html'},{'label':'Exact coefficients','url':'research/n19-t4/basis.json'},{'label':'Independent exact verification','url':'research/n19-t4/verification.json'}]})
proofs.append({'id':'n19-fifth-order-exclusion','title':'Nineteen qubits: maximum pure AC order is four','summary':'An exact four-copy matrix-positivity certificate excludes every pure fifth-order AC state.','formulaLatex':r'K(19,t)=0\quad(t\ge5),\qquad t_{\max}(19)=4',
 'bodyHtml':'<p>A hypothetical fifth-order state gives a positive trace-one rotationally averaged four-copy moment '+plain_math(r'X')+' on '+plain_math(r'\operatorname{Sym}^4(V_{19/2})')+', of dimension 8855. Its 37 spin sectors give 1522 real symmetric multiplicity coordinates. Vanishing low multipoles imply 1380 selected necessary contraction equations.</p><p>An exact rational combination of these equations has the form '+plain_math(r'0=\operatorname{Tr}X+\sum_J\operatorname{Tr}(C_Jx_J)')+', where the rescaled physical multiplicity matrices '+plain_math(r'x_J')+' are positive semidefinite and all 37 certificate matrices '+plain_math(r'C_J')+' are strictly positive definite. The right side is at least one, a contradiction.</p><p>The independent verifier rebuilds every physical equation and the trace, and checks all 277 positive rational factorization pivots. The argument covers arbitrary complex states and uses no partial-transpose assumption. The new exact fourth-order state therefore has globally maximum AC order four.</p>',
 'references':[{'label':'Four-copy exclusion and catalogue comparison','url':'research/n19-t5/index.html'},{'label':'Complete LaTeX proof','url':'research/n19-t5/proof.tex'},{'label':'Exact rational certificate','url':'research/n19-t5/certificate.json'},{'label':'Independent physical verification','url':'research/n19-t5/independent-verification.json'},{'label':'Analytical fourth-order witness','url':'research/n19-t4/index.html'}]})
proofs.extend([
 {'id':'fourth-order-spin3-inertia','title':'Fourth-order upper bound from the lowest auxiliary-spin sector','summary':'An auxiliary spin-three quartic proves 7k≤N−5 for every N≥16 and AC order at least four.','formulaLatex':r'K(N,t)\le\left\lfloor\frac{N-5}{7}\right\rfloor\qquad(N\ge16,\ t\ge4)',
  'bodyHtml':'<p>Put '+plain_math(r'j=N/2')+' and couple the physical spin to an auxiliary spin three, with '+plain_math(r'X=\mathbf J\cdot\mathbf S')+'. The quartic '+plain_math(r'F_j(X)=(X+2j+5)(X+6)(X-j+5)(X-3j)')+' has normalized trace '+plain_math(r'c_j=2j(4j^3-36j^2+47j-75)')+'. It is positive for '+plain_math(r'j\ge8')+', since setting '+plain_math(r'h=j-8')+' gives '+plain_math(r'c_j=2j(4h^3+60h^2+239h+45)>0')+'.</p><p>The centered operator '+plain_math(r'W=F_j(X)-c_jI')+' is positive only in the lowest total-spin sector '+plain_math(r'L=j-3')+', of dimension '+plain_math(r'N-5')+', and strictly negative in all other sectors. AC4 makes its compression to '+plain_math(r'\mathcal C\otimes V_3')+' zero. Projection into the positive sector is injective on this '+plain_math(r'7k')+'-dimensional space, proving '+plain_math(r'7k\le N-5')+'. The proof applies to arbitrary complex subspaces.</p>',
  'references':[{'label':'General theorem and eighteen-qubit application','url':'research/n18-t4/index.html'},{'label':'Complete analytical proof','url':'research/n18-t4/proof.tex'},{'label':'Exact general identity and physical matrices','url':'research/n18-t4/upper-verification.json'},{'label':'Independent physical verification','url':'research/n18-t4/independent-verification.json'}]},
 {'id':'n18-fourth-order-maximum','title':'Eighteen qubits: maximum fourth-order subspace dimension is one','summary':'A short auxiliary-spin quartic excludes every AC4 plane, and the existing exact AC5 line attains dimension one.','formulaLatex':r'K(18,4)=1',
  'bodyHtml':'<p>For physical spin nine and auxiliary spin three, set '+plain_math(r'W=X^4-2X^3-653X^2-1146X+8640I')+', where '+plain_math(r'X=\mathbf J\cdot\mathbf S')+'. The physical partial trace vanishes exactly. Its eigenvalues on total spins '+plain_math(r'L=6,\ldots,12')+' are '+plain_math(r'319320,-6264,-63720,-6264,-6264,-111600,-6264')+'. Only the spin-six sector is positive, with dimension thirteen.</p><p>A fourth-order AC subspace of dimension '+plain_math(r'k')+' therefore satisfies '+plain_math(r'7k\le13')+', hence '+plain_math(r'k\le1')+'. The exact existing witness '+plain_math(r'[\sqrt{14}(|D_{18}^{(0)}\rangle+|D_{18}^{(18)}\rangle)+i\sqrt{51}(|D_{18}^{(5)}\rangle+|D_{18}^{(13)}\rangle)]/\sqrt{130}')+' has '+plain_math(r'\rho_4=I_5/5')+' and attains the bound. Its higher fifth-order anticoherence is already certified separately.</p><p>Independent exact checks reconstruct the physical spin matrices, spectrum, partial trace, and witness reduction. No numerical infeasibility claim or support restriction enters the upper proof.</p>',
  'references':[{'label':'Short proof and attaining state','url':'research/n18-t4/index.html'},{'label':'Complete LaTeX proof','url':'research/n18-t4/proof.tex'},{'label':'Independent exact upper verification','url':'research/n18-t4/independent-verification.json'},{'label':'Exact lower-bound verification','url':'research/n18-t4/witness-verification.json'}]}
])
proofs.extend([{'id': 'third-order-spin5half-inertia', 'title': 'Third-order bound from auxiliary spin five-halves', 'summary': 'A cubic spin coupling proves 6k≤N−4 for every N≥19 and AC order at least three.', 'formulaLatex': '6K(N,t)\\le N-4\\qquad(N\\ge19,\\ t\\ge3)', 'bodyHtml': '<p>Set <span data-tex="j=N/2"></span> and <span data-tex="X=\\mathbf J\\cdot\\mathbf S"></span> with auxiliary spin <span data-tex="5/2"></span>. The cubic <span data-tex="F_j(X)=-(2X+3j+8)(2X-3j+5)(2X-5j)"></span> has normalized trace <span data-tex="c_j=20j(j-9)(2j-1)/3&gt;0"></span> on this domain.</p><p>The centered operator <span data-tex="W=F_j(X)-c_jI"></span> has zero physical partial trace and is positive only in total spin <span data-tex="j-5/2"></span>, of dimension <span data-tex="N-4"></span>. Every other sector is strictly negative. Third-order AC makes its compression to <span data-tex="\\mathcal C\\otimes V_{5/2}"></span> vanish. Projection into the positive sector is injective on this <span data-tex="6k"></span>-dimensional space, proving the bound for arbitrary complex subspaces.</p>', 'references': [{'label': 'Analytical theorem and exact physical checks', 'url': 'research/t3-spin5half-inertia/index.html'}, {'label': 'Full LaTeX proof', 'url': 'research/t3-spin5half-inertia/proof.tex'}, {'label': 'Independent physical verification', 'url': 'research/t3-spin5half-inertia/independent-verification.json'}]}, {'id': 'n20-sixth-order-exclusion', 'title': 'Twenty qubits: maximum pure AC order is five', 'summary': 'An exact three-copy matrix-positivity certificate excludes every pure sixth-order AC state.', 'formulaLatex': 'K(20,t)=0\\quad(t\\ge6),\\qquad t_{\\max}(20)=5', 'bodyHtml': '<p>A hypothetical sixth-order state supplies a positive trace-one invariant three-copy moment <span data-tex="X"></span> on <span data-tex="\\operatorname{Sym}^3(V_{10})"></span>, of dimension 1771. Its 29 spin sectors give 108 real symmetric multiplicity coordinates. Vanishing multipoles impose 95 selected physical contraction equations.</p><p>An exact rational combination gives <span data-tex="0=\\operatorname{Tr}X+\\sum_J\\operatorname{Tr}(C_Jx_J)"></span>, where <span data-tex="x_J\\succeq0"></span> are the rescaled physical moment matrices and every <span data-tex="C_J\\succ0"></span>. The right side is at least one, a contradiction. The independent verifier reconstructs the full representation, every selected equation and trace, and all 61 positive rational factorization pivots.</p><p>This covers arbitrary complex states. The existing exact fifth-order Julia-source witness therefore has globally maximum pure AC order five; all higher orders are excluded by nesting.</p>', 'references': [{'label': 'Proof and exact certificate', 'url': 'research/n20-t6/index.html'}, {'label': 'Complete LaTeX proof', 'url': 'research/n20-t6/proof.tex'}, {'label': 'Independent exact verification', 'url': 'research/n20-t6/independent-verification.json'}]}])
numbers=sorted(set(range(1,25))|{st['n'] for st in spaces});orders=list(range(1,14));# Independently audited size-specific fourth-order exclusions.
for n in [19,20]:
 report=read(f"research/n{n}-t4/exclusion/independent-verification.json")
 assert report["passed"]
proofs.extend([{'id': 'n19-third-order-maximum', 'title': '19 qubits: third-order maximum is two', 'summary': 'An explicit radical plane meets the auxiliary-spin upper bound.', 'formulaLatex': 'K(19,3)=2', 'bodyHtml': '<p>The two analytical basis vectors obey <span data-tex="R_3(|u_a\\rangle\\langle u_b|)=\\delta_{ab}I_4/4"></span>. Every complex superposition is therefore third-order AC. Rational diagonal moments and exact phase closure give radical coefficients, with all 64 ordered reduced entries independently verified.</p><p>The general auxiliary-spin-five-halves theorem gives <span data-tex="6k\\le 15"></span>, hence dimension at most two. This proves optimality without restricting the symmetry or Dicke support of competing subspaces.</p>', 'references': [{'label': 'Analytical basis and proof', 'url': 'research/n19-t3/index.html'}, {'label': 'Exact Dicke coefficients', 'url': 'research/n19-t3/basis.json'}, {'label': 'Independent full-span verification', 'url': 'research/n19-t3/independent-verification.json'}, {'label': 'General upper-bound theorem', 'url': 'research/t3-spin5half-inertia/index.html'}]}, {'id': 'n19-fourth-order-maximum', 'title': '19 qubits: fourth-order maximum is one', 'summary': 'An exact four-copy matrix-positivity certificate excludes every fourth-order AC plane.', 'formulaLatex': 'K(19,4)=1', 'bodyHtml': '<p>For an orthonormal AC4 plane with wedge vector <span data-tex="w"></span>, the rotation-averaged projector of <span data-tex="w\\otimes w"></span> is a positive trace-one moment on <span data-tex="\\mathbb S_{(2,2)}V_{19/2}"></span>, of dimension 13300. The compressed tensor equations impose 3535 selected physical equations on 4121 invariant real symmetric coordinates.</p><p>An independently reconstructed exact rational combination is <span data-tex="0=\\sum_J\\operatorname{Tr}(Z_J B_J)"></span>, with <span data-tex="B_J\\succeq0"></span> and <span data-tex="Z_J\\succ0"></span> in all 35 blocks. All 448 rational factorization pivots are strictly positive. Thus the entire moment must vanish, contradicting trace one. The argument covers arbitrary complex planes; every larger subspace would contain a plane.</p><p>The existing exact fourth-order state attains a fourth-order line.</p>', 'references': [{'label': 'Exact exclusion and attainment', 'url': 'research/n19-t4/index.html'}, {'label': 'Complete four-copy proof', 'url': 'research/n19-t4/exclusion/proof.tex'}, {'label': 'Exact rational certificate', 'url': 'research/n19-t4/exclusion/certificate.json'}, {'label': 'Independent physical verification', 'url': 'research/n19-t4/exclusion/independent-verification.json'}]}, {'id': 'n20-third-order-maximum', 'title': '20 qubits: third-order maximum is two', 'summary': 'An explicit radical plane meets the auxiliary-spin upper bound.', 'formulaLatex': 'K(20,3)=2', 'bodyHtml': '<p>The two analytical basis vectors obey <span data-tex="R_3(|u_a\\rangle\\langle u_b|)=\\delta_{ab}I_4/4"></span>. Every complex superposition is therefore third-order AC. Rational diagonal moments and exact phase closure give radical coefficients, with all 64 ordered reduced entries independently verified.</p><p>The general auxiliary-spin-five-halves theorem gives <span data-tex="6k\\le 16"></span>, hence dimension at most two. This proves optimality without restricting the symmetry or Dicke support of competing subspaces.</p>', 'references': [{'label': 'Analytical basis and proof', 'url': 'research/n20-t3/index.html'}, {'label': 'Exact Dicke coefficients', 'url': 'research/n20-t3/basis.json'}, {'label': 'Independent full-span verification', 'url': 'research/n20-t3/independent-verification.json'}, {'label': 'General upper-bound theorem', 'url': 'research/t3-spin5half-inertia/index.html'}]}, {'id': 'n20-fourth-order-maximum', 'title': '20 qubits: fourth-order maximum is one', 'summary': 'An exact four-copy matrix-positivity certificate excludes every fourth-order AC plane.', 'formulaLatex': 'K(20,4)=1', 'bodyHtml': '<p>For an orthonormal AC4 plane with wedge vector <span data-tex="w"></span>, the rotation-averaged projector of <span data-tex="w\\otimes w"></span> is a positive trace-one moment on <span data-tex="\\mathbb S_{(2,2)}V_{20/2}"></span>, of dimension 16170. The compressed tensor equations impose 4253 selected physical equations on 5208 invariant real symmetric coordinates.</p><p>An independently reconstructed exact rational combination is <span data-tex="0=\\sum_J\\operatorname{Tr}(Z_J B_J)"></span>, with <span data-tex="B_J\\succeq0"></span> and <span data-tex="Z_J\\succ0"></span> in all 37 blocks. All 518 rational factorization pivots are strictly positive. Thus the entire moment must vanish, contradicting trace one. The argument covers arbitrary complex planes; every larger subspace would contain a plane.</p><p>The existing exact fifth-order state attains a fourth-order line.</p>', 'references': [{'label': 'Exact exclusion and attainment', 'url': 'research/n20-t4/index.html'}, {'label': 'Complete four-copy proof', 'url': 'research/n20-t4/exclusion/proof.tex'}, {'label': 'Exact rational certificate', 'url': 'research/n20-t4/exclusion/certificate.json'}, {'label': 'Independent physical verification', 'url': 'research/n20-t4/exclusion/independent-verification.json'}]}])
import pi_codes
pi_pairs=pi_codes.certified_pairs()
proofs.extend(pi_codes.proof_records(plain_math))
proofs.append(new_results['proof_record'](plain_math))
proofs.append(new_results['n25_proof_record'](plain_math))
proofs.append(new_results['n26_proof_record'](plain_math))
proofs.append(new_results['rotation_proof_record'](plain_math))
proofs.append(new_results['open_search_proof_record']())
n21_t4_proof_id='n21-fourth-order-maximum'
n21_t4=read('research/n21-t4/verification.json')
assert n21_t4['passed'] and n21_t4['exactWitnessVerified'] and n21_t4['strictPositiveBlocks']==39
assert hashlib.sha256((ROOT/'research/n21-t4/certificate.json').read_bytes()).hexdigest()==n21_t4['certificateSHA256']
proofs.append({'id':n21_t4_proof_id,'title':'Twenty-one qubits: fourth-order maximum is one',
 'summary':'A four-copy positivity certificate excludes every complex fourth-order AC plane. An exact Dicke state attains dimension one.',
 'formulaLatex':r'K(21,4)=1',
 'bodyHtml':'<p>The bivector of a hypothetical plane supplies a positive four-copy moment on the Young component '+plain_math(r'\mathbb S_{(2,2)}V')+'. The vanishing tensor contractions and the exterior-four projection give a dual operator. Interval arithmetic certifies all 39 spin blocks strictly positive, contradicting normalization. The six-component radical witness attains dimension one.</p>',
 'references':[{'label':'Proof and reproduction instructions','url':'research/n21-t4/README.md'},
               {'label':'Exact dyadic dual coefficients','url':'research/n21-t4/certificate.json'},
               {'label':'Interval verification of all spin blocks','url':'research/n21-t4/verification.json'}]})

n22_t3_proof_id='n22-third-order-maximum'
n22_t3=read('research/n22-t3/verification.json')
assert n22_t3['passed'] and n22_t3['exactWitnessVerified'] and n22_t3['strictPositiveBlocks']==60
assert hashlib.sha256((ROOT/'research/n22-t3/dual.npz').read_bytes()).hexdigest()==n22_t3['certificateSHA256']
proofs.append({'id':n22_t3_proof_id,'title':'Twenty-two qubits at third order',
 'summary':'A six-copy certificate excludes dimension three. An exact algebraic plane attains the maximum.',
 'formulaLatex':r'K(22,3)=2',
 'bodyHtml':'<p>A rational isolation argument proves the existence of the two-dimensional witness, including all cross terms. For any three-dimensional complex competitor, the Young component of shape '+plain_math('(2,2,2)')+' on six copies would carry a positive rotation average of trace one. The vanishing tensor contractions force a linear identity with a strictly positive dual operator. Interval arithmetic verifies all 60 spin blocks, giving a contradiction.</p>',
 'references':[{'label':'Six-copy proof and reproduction instructions','url':'research/n22-t3/README.md'},
               {'label':'Dyadic certificate and basis seeds (65 MiB)','url':'research/n22-t3/dual.npz'},
               {'label':'Interval verifier and exact attainment check','url':'research/n22-t3/verify.py'},
               {'label':'Verification of all 60 blocks','url':'research/n22-t3/verification.json'},
               {'label':'Rational isolation of the attaining plane','url':'research/macwilliams-maxima/witnesses.json'}]})
proofs.append({'id':'n22-second-order-spectrum','title':'A necessary spectrum for five dimensions at second order',
 'summary':'Any five-dimensional second-order AC projector would have a full-rank 19-qubit marginal with two prescribed spectral endpoints.',
 'formulaLatex':r'\frac{11}{84} I_{20}\preceq\operatorname{Tr}_{3}P\preceq\frac{7}{20} I_{20}',
 'bodyHtml':'<p>Here '+plain_math('P')+' is an unnormalized rank-five projector. Its 19-qubit marginal must have the lower endpoint six or seven times and the upper endpoint eight or nine times. Coupling to the 18-qubit marginal gives '+plain_math(r'20819/14700\le \operatorname{tr}[(\operatorname{Tr}_3 P)^2]\le 1217/840')+'. These constraints leave the existence of dimension five open.</p>',
 'references':[{'label':'Proof and support restrictions','url':'research/n22-open-cases/README.md'},
               {'label':'Exact spectral check','url':'research/n22-open-cases/spectrum.py'}]})

n22_t4_proof_id='n22-fourth-order-maximum'
n22_t4=read('research/n22-t4/verification.json')
assert n22_t4['passed'] and n22_t4['exactWitnessVerified'] and n22_t4['strictPositiveBlocks']==54
assert hashlib.sha256((ROOT/'research/n22-t4/dual.npz').read_bytes()).hexdigest()==n22_t4['certificateSHA256']
proofs.append({'id':n22_t4_proof_id,'title':'Twenty-two qubits at fourth order',
 'summary':'A five-copy positivity certificate excludes every complex fourth-order AC plane. A radical state attains dimension one.',
 'formulaLatex':r'K(22,4)=1',
 'bodyHtml':'<p>The five occupied Dicke levels are spaced by five. Their probabilities give the four-qubit marginal '+plain_math(r'I_5/5')+' on the symmetric subspace.</p><p>For a hypothetical plane with projector '+plain_math('P')+', the rotation average of the restriction of '+plain_math(r'P^{\otimes 5}')+' to the Young component of shape '+plain_math('(3,2)')+' is positive and has trace two. Vanishing tensor contractions between both branching paths force a weighted sum of traces to vanish. Interval arithmetic proves strict positivity of all 54 dual blocks, a contradiction. Every larger subspace would contain a plane.</p>',
 'references':[{'label':'Five-copy proof and reproduction instructions','url':'research/n22-t4/README.md'},
               {'label':'Dyadic certificate and basis seeds','url':'research/n22-t4/dual.npz'},
               {'label':'Interval verifier and exact attainment check','url':'research/n22-t4/verify.py'},
               {'label':'Verification of all 54 blocks','url':'research/n22-t4/verification.json'}]})

extension=runpy.run_path(str(ROOT/'research/extended_maxima.py'))
extra_planes=extension['plane_proofs']()
extra_maxima=extension['maxima'](extra_planes)
extra_zeros=extension['zero_bounds']()
assert not set(extra_maxima).intersection(maxima)
maxima.update({pair:1 for pair in extra_maxima})
maximum_proofs.update(extra_maxima)
proofs.extend(extension['proofs']())
proofs.append(dict(id='phase-triangle',title='A single phase triangle at order two',
 summary='The construction gives dimension four for 31 and 32 qubits, and dimension five for 40 and 41 qubits.',
 formulaLatex=r'w_0=\frac{V+bc}{2h^2},\qquad w_1=-\frac{V+ac}{h^2},\qquad w_2=\frac{V+ab}{2h^2}',
 bodyHtml='<p>Use one normalized vector per start '+plain_math('s')+', supported at '+plain_math(r's,s+h,s+2h')+'. Use '+plain_math(r'h=11,\ s\in\{0,3,5,8\}')+' for 31 and 32 qubits, and '+plain_math(r'h=14,\ s\in\{0,3,6,8,11\}')+' for 40 and 41. Put '+plain_math(r'j=N/2,\ V=j(j+1)/3,\ a=j-s,\ b=a-h,\ c=b-h')+'. The three positive weights above sum to one and give mean zero and variance '+plain_math('V')+'.</p><p>The only shift of one or two between occupied levels is the gap of two between one pair of triples. Start with positive square roots. The three contributions to the off-diagonal matrix element of '+plain_math(r'J_-^2')+' have lengths '+plain_math('A,B,C')+' obtained by multiplying the two amplitudes at each edge '+plain_math(r'r\to r+2')+' by '+plain_math(r'\sqrt{(r+1)(r+2)(N-r)(N-r-1)}')+'. On the triple with the larger start, use phases '+plain_math(r'1,z,-(A+Bz)/C')+' with '+plain_math(r'z=x+i\sqrt{1-x^2},\ x=(C^2-A^2-B^2)/(2AB)')+'. The supplied exact arithmetic checks '+plain_math(r'x^2<1')+' in all four cases. These phases have modulus one and cancel the shift. All other cross terms vanish by support.</p>',
 references=[{'label':'Exact construction','url':'research/constructive_bounds.py'},{'label':'Independent verification','url':'research/catalogue-independent-audit.json'}]))
entries=[]
for n in numbers:
 for t in orders:
  if t>n or ((n,t) not in maxima and (n,t) not in extra_zeros and (n not in extension['TABLE'] or t>8)):continue
  available=[st for st in spaces if st['n']==n and st['t']>=t]
  exact=[st for st in available if st['evidence']=='exact'];num=[st for st in available if st['evidence']=='numerical']
  lower=max([st['dimension'] for st in exact],default=0)
  upper=max(0,min((n-t+1)//(t+1),(n+1)//((t//2+1)**2)))
  pids=['cross-condition','paper-schmidt-bound','tensor-gram-bound']
  if t==1 and n>=8 and n%2==0:
   upper=min(upper,n//2-1);pids.append('first-order-saturation-obstruction')
  if n==8 and t>=2:
   upper=min(upper,1);pids.append('n8-second-order-complement')
  if n==9 and t==2:
   upper=min(upper,1);pids.append('n9-second-order-wedge')
  if n==11 and t==1:
   upper=min(upper,4);pids.append('n11-first-order-wedge')
  if n==13 and t==1:
   upper=min(upper,5);pids.append('n13-first-order-wedge')
  if t>=2 and (n+1)%4==0 and upper==(n+1)//4 and not any(3*L*(L+1)==2*n*(n+2) for L in range(1,n+1)):
   upper-=1;pids.append('gram-saturation-obstruction')
  pe=pure_entries.get((n,t));notes='The lower bound uses exact whole-subspace witnesses. Numerical examples are reported separately.'
  if t==1 and n>=8 and n%2==0:
   notes='The vectorization proof improves the upper bound for every even qubit number at least eight.'+(' The exact witness attains the improved upper bound, proving maximality.' if lower==upper else ' The exact witness supplies the lower bound; maximality remains open.')
  if n==8 and t in [2,3]:notes='The rank-one complement proof excludes every dimension-two second-order AC subspace. An exact third-order AC state attains dimension one at both orders.'
  if n==9 and t==2:notes='An exact four-copy positivity certificate excludes every dimension-two second-order AC subspace. The existing exact pure-state witness therefore proves the maximum is one.'
  if n==11 and t==1:notes='An exact exterior-power positivity certificate excludes every dimension-five first-order AC subspace. The existing exact four-dimensional Julia basis therefore attains the proved maximum.'
  if n==13 and t==1:notes='An exact exterior-power positivity certificate excludes every dimension-six first-order AC subspace. The analytical five-dimensional central-block basis attains the proved maximum.'
  if n==13 and t==2:
   pids.append('n13-second-order-inertia')
   pids.append('n13-phase-family')
   pids.append('n13-sparse-state-exclusion')
   notes='The auxiliary-spin inertia proof excludes every dimension-three second-order AC subspace. The exact two-dimensional analytical family attains the proved maximum.'
  if pe and pe['status']=='impossible':upper=0;pids.append('pure-'+pe['proofId'])
  if n==12 and t==2:
   upper=2;pids.append('n12-t2-complement')
   notes='The rank-one complement proof excludes every three-dimensional second-order AC subspace. The exact dimension-two radical basis attains the resulting upper bound.'
  general_bound=general_bounds.bound(n,t);pids.append('rectangular-tensor-bound')
  if general_bound['saturationExcluded']:pids.append('tensor-packing-saturation')
  if general_bound['upper']<upper:
   upper=general_bound['upper']
   notes+=' The general rectangular-tensor bound'+(' and its exact equality obstruction' if general_bound['saturationExcluded'] else '')+' improves the upper bound to '+str(upper)+'.'
   if lower==upper:notes+=' This settles the maximum.'
  assert lower<=upper,(n,t,lower,upper)
  report=max([st['dimension'] for st in num],default=0)
  figure=paper['figure2'];reported_refs=[];conjectured=None;conjecture_refs=[];conjecture_status=None
  if n>=8 and t>=2:
   upper=min(upper,(n-2)//4);pids.append('ancilla-inertia-bound')
  if n>=4 and t>=2:
   spin2_upper=(n+5)//5;pids.append('second-order-spin2-inertia')
   if spin2_upper<upper:notes+=' The auxiliary spin-2 inertia bound improves the upper bound to '+str(spin2_upper)+'.'
   upper=min(upper,spin2_upper)
  if n>=6 and t>=3:
   upper=min(upper,(n+7)//7);pids.append('third-order-spin3-inertia')
  if n>=9 and t>=4:
   upper=min(upper,(n+10)//10);pids.append('fourth-order-spin9half-inertia')
  if n>=19 and t>=3:
   upper=min(upper,(n-4)//6);pids.append('third-order-spin5half-inertia')
  if n>=16 and t>=4:
   upper=min(upper,(n-5)//7);pids.append('fourth-order-spin3-inertia')
  if n==18 and t==4:
   pids.insert(0,'n18-fourth-order-maximum')
   notes='The auxiliary spin-three quartic gives 7k≤13, excluding every fourth-order AC plane for arbitrary complex subspaces. The existing exact fifth-order state attains a fourth-order line, so the maximum dimension is one.'
  if n in [19,20] and t==3:
   pids.insert(0,f'n{n}-third-order-maximum')
   notes='An explicit radical two-vector basis satisfies every third-order cross-reduction identity exactly. The general bound 6k≤N−4 excludes dimension three, proving the maximum is two for arbitrary complex subspaces.'
  if n in [19,20] and t>=4:
   upper=min(upper,1);pids.insert(0,f'n{n}-fourth-order-maximum')
   if t==4:notes='An exact four-copy matrix-positivity certificate excludes every fourth-order AC plane, without a reality or symmetry assumption. The existing exact pure state attains dimension one, so the maximum is one.'
  if n==20 and t>=6:
   upper=0;pids.insert(0,'n20-sixth-order-exclusion')
   notes='No pure sixth-order AC state exists on twenty qubits. An exact three-copy matrix-positivity certificate is independently reconstructed from 95 physical equations with 61 positive rational pivots. It covers arbitrary complex amplitudes. The existing exact fifth-order state has globally maximum AC order five, and every higher order is excluded.'
  if n==19 and t>=5:
   upper=0;pids.insert(0,'n19-fifth-order-exclusion')
   notes='No pure fifth-order AC state exists on nineteen qubits. An exact four-copy matrix-positivity certificate, independently reconstructed from 1380 physical contraction equations with 277 strictly positive rational pivots, excludes arbitrary complex amplitudes. The exact fourth-order witness has globally maximum order four. Every higher order is excluded too.'
  if n==19 and t>=6:
   upper=0;pids.insert(0,'n19-sixth-order-exclusion')
   notes='No pure sixth-order AC state exists on nineteen qubits. An exact three-copy identity expresses zero as a strictly positive integer combination of the trace and six nonnegative total-spin probabilities, contradicting trace one. The independently reconstructed proof covers arbitrary complex states, and excludes every higher order too.'
  if n==18 and t==5:
   pids.insert(0,'n18-fifth-order-maximum')
   notes='The existing exact four-component state from the AC-state catalogue has rho_5=I_6/6. Twelve orthogonal rectangular tensor images per basis vector give 12k<=18, proving the maximum dimension is one. A separate exact sixth-order exclusion also proves that this state has globally maximum pure-state AC order five.'
  if n==18 and t>=6:
   upper=0;pids.insert(0,'n18-sixth-order-exclusion')
   notes='No pure sixth-order AC state exists on eighteen qubits. Eighty exact three-copy contraction equations leave four parameters; a strictly positive integer combination of the physical trace and total-spin probabilities p_1,p_3,p_4,p_6 vanishes on the entire kernel, contradicting trace one. Arbitrary complex states are covered. All higher orders are excluded too.'
  if n==17 and t>=5:
   upper=0;pids.insert(0,'n17-fifth-order-exclusion')
   notes='No pure fifth-order AC state exists on seventeen qubits. An exact three-copy partial-transpose positivity certificate, independently reconstructed in rational arithmetic, excludes arbitrary complex states. The existing analytical fourth-order state has globally maximum AC order four. Every higher order is excluded by nesting.'
  if n==17 and t>=6:
   pids.insert(0,'n17-sixth-order-complement')
   notes+=' Independently, the rank-one complement of fifteen rectangular tensor images would be an impossible pure sixth-order state on fifteen qubits.'
  if n==16 and t>=6:
   upper=0;pids.insert(0,'n16-sixth-order-exclusion')
   notes='No sixth-order AC pure state exists on sixteen qubits: equality in the two-qubit rectangular-tensor bound forces seventh-order AC and contradicts dimension counting. Every higher order is excluded as well.'
  if n==13 and t>=4:
   upper=0;pids.insert(0,'n13-fourth-order-exclusion')
   notes='An exact four-copy invariant-moment certificate excludes every pure fourth-order AC state on thirteen qubits: its necessary equations force trace zero, contradicting normalization. Every higher order is excluded as well. The maximum pure-state AC order at thirteen qubits is three.'
  if n==15 and t>=3:
   upper=min(upper,1);pids.insert(0,'n15-third-order-maximum')
   if t==3:notes='An exact four-copy positive-definite certificate excludes every dimension-two third-order AC subspace. A rational combination of necessary equations has 27 strictly positive-definite blocks, checked with 230 exact rational LDL pivots. The explicit four-component Dicke state attains dimension one. Arbitrary complex subspaces are covered.'
  if n==15 and t==2:pids.insert(0,'n15-second-order-saturation')
  if n==15 and t>=4:
   upper=0;pids.insert(0,'n15-fourth-order-exclusion')
   notes='No pure fourth-order AC state exists on fifteen qubits. An exact four-copy certificate combines the contraction equations with positivity of both the moment and its partial transpose. Its rational dual matrices are strictly positive definite, contradicting trace one. All higher orders are excluded as well; the maximum pure-state AC order is three.'
  if n==14 and t>=3:
   upper=min(upper,1);pids.insert(0,'n14-third-order-maximum')
   if t==3:notes='An exact four-copy certificate excludes every dimension-two third-order AC subspace: a rational combination of necessary equations is strictly positive on every nonzero positive invariant moment, contradicting trace one. An explicit three-component Dicke state attains dimension one. The proof applies to arbitrary complex subspaces.'
  if n==14 and t>=5:
   upper=0;pids.insert(0,'n14-fifth-order-exclusion')
   notes='An exact three-copy positivity certificate excludes every pure fifth-order AC state on fourteen qubits. Forty-five independent equations leave two parameters; a strictly positive relation among three multiplicity diagonals forces both to vanish, contradicting trace one. Every higher order is excluded as well. The maximum pure-state AC order is four.'
  if (n,t) in [(4,1),(6,1),(7,2),(8,3),(12,5)]:pids.append('exact-maxima-projector-bridges')
  if n>=2:
   upper=min(upper,min(n+3,2*n)//3)
  if t==1:pids.insert(0,'first-order-optimality')
  if t==1 and n>=4:
   assert lower==upper==n//3+1,(n,lower,upper)
   notes='The auxiliary spin-1 inertia bound gives 3k≤N+3 for every first-order AC subspace. The exact analytical construction of dimension floor(N/3)+1 attains this bound for every N≥4, proving the maximum.'
  if n in figure['n'] and t in [1,2]:
   conjectured=figure['t'+str(t)][figure['n'].index(n)]
   report=max(report,conjectured);reported_refs=[ref(8,'Figure 2')];conjecture_refs=[ref(8,'Figure 2')]
   conjecture_status='superseded' if lower>conjectured else 'confirmed' if lower==upper==conjectured else 'attained' if lower==conjectured else 'open'
  if t==1 and any(st['id'] in analytical_ids for st in exact):pids.append('first-order-analytic-family')
  if any(st['id'] in algebraic_k3_ids for st in exact):pids.append('three-dimensional-second-order')
  if t==2 and n in [14,15]:notes='An exact dimension-three construction attains the upper bound, proving the maximum is three.'
  if t==2 and n in [16,17]:notes='An exact dimension-three construction attains the auxiliary-spin inertia upper bound, proving the maximum is three.'
  if n==20 and t<=2:
   pids.append('n20-second-order-maximum')
   if t==2:notes='An exact rational contraction certificate supplies a four-dimensional second-order AC subspace, with every cross condition included. The auxiliary spin-3/2 bound excludes dimension five, proving that four is the maximum.'
  if n==13 and t==3:pids.append('radical-reconstructions')
  if n==14 and t<=4:
   pids.append('n14-fourth-order-maximum')
   if t==4:notes='An exact five-component radical state has four-qubit reduction I/5. The tensor-Gram bound 9k≤15 excludes dimension two, proving that the maximum is one. The source numerical representative is retained.'
  if n==16 and t<=3:
   pids.append('n16-third-order-maximum')
   if t==3:notes='The explicit radical two-vector basis satisfies all ordered three-qubit cross reductions exactly. The rectangular-tensor bound 6k≤16 excludes dimension three, proving the maximum is two.'
  if n==17 and t<=3:
   pids.append('n17-third-order-maximum')
   if t==3:notes='An explicit radical two-vector basis satisfies all ordered three-qubit cross reductions exactly. It belongs to an analytical family that reconstructs the reported numerical plane. The bound 6k≤17 proves that the maximum dimension is two.'
  if n in [18,19] and t<=2:
   pids.append('n'+str(n)+'-second-order-maximum')
   if t==2:notes=('Four explicit radical Dicke vectors' if n==18 else 'Four exact algebraic Dicke vectors defined by a certified isolated root')+' satisfy every ordered two-qubit cross reduction. The auxiliary-spin bound 4k≤N−2 excludes dimension five, proving the maximum is four. The original numerical representative is retained.'
  if n==17 and t>=4:
   upper=min(upper,1);pids.append('n17-fourth-order-maximum')
   if t==4:notes='A six-component radical state supplies an exact fourth-order witness. Saturation by a dimension-two code would produce a forbidden pure 32-qubit state of AC order 15; the maximum dimension is therefore one. The source numerical representative is retained.'
  if n==10 and t==2:pids.append('n10-t2-maximum')
  if any(st['id'] in {'radical-n12-k2-t2','radical-n13-k2-t3','radical-n18-k2-t3'} for st in exact) and 'radical-reconstructions' not in pids:pids.append('radical-reconstructions')
  if any(st['id'] in molien_ids for st in exact):
   pids.append('molien-constructions')
   prior=max([st['dimension'] for st in exact if st['id'] not in molien_ids],default=0)
   if lower>prior:
    notes+=' An exactly verified Molien construction raises the rigorous lower bound from '+str(prior)+' to '+str(lower)+'.'
  if any(st['id'] in general_t2_ids for st in exact):
   pids.append('general-second-order-constructions')
   if t==2 and n in [22,35,42]:notes='An explicit radical basis from the general construction prescriptions raises the rigorous lower bound to '+str(lower)+'. The separate upper bound is '+str(upper)+'; maximality remains open.'
  if any(st['id'] in moment_ids for st in exact):pids.append('prescribed-moment-constructions')
  if n==24 and t<=2:
   pids.append('n24-second-order-maximum')
   if t==2:notes='An exact five-dimensional cyclic construction attains the upper bound. Its 23 algebraic parameters have a rational isolation certificate, and all 225 ordered cross-reduction entries are independently verified. Thus the maximum is five.'
  if any(st['id'] in nested_t2_ids for st in exact):
   pids.append('nested-parity-second-order-constructions')
   if t==2:notes='An exact algebraic child of a variable first-order parity parent raises the rigorous lower bound to '+str(lower)+'. Independent rational verification includes every ordered two-qubit cross reduction. The upper bound remains '+str(upper)+'; maximality is open.'
  code_bounds=pi_codes.bounds(n,t,pi_pairs)
  if code_bounds['casimirUpper'] is not None:
   upper=min(upper,code_bounds['casimirUpper'])
   pids.append('pi-casimir')
  if code_bounds['macWilliamsUpper'] is not None:
   assert lower==1
   upper=min(upper,code_bounds['macWilliamsUpper'])
   pids.insert(0,'pi-macwilliams')
   notes='An exact state spans a line. A rational MacWilliams certificate excludes every AC plane.'
  if n==35 and 3<=t<=5:
   notes='An exact state of order at least five spans a line at this order. The maximum remains open.'
  plane_threshold=min((order for size,order in new_plane_exclusions if size==n),default=None)
  if plane_threshold is not None and t>=plane_threshold:
   upper=min(upper,1)
   pids.insert(0,new_proof)
   code_bounds['shadowMacWilliamsUpper']=1
   if upper==1:notes='Exact MacWilliams and time-reversal inequalities exclude every AC plane.'
  if n==21 and t>=4:
   upper=min(upper,1)
   if t==4:
    pids.insert(0,n21_t4_proof_id)
    notes='The exact radical state attains dimension one. A four-copy certificate excludes every fourth-order AC plane by strict positivity in all 39 spin blocks.'
  if (n,t)==(22,2):
   pids.append('n22-second-order-spectrum')
  if (n,t)==(22,3):
   assert lower==2
   upper=2
   pids.insert(0,n22_t3_proof_id)
   notes='An exact algebraic plane attains dimension two. A six-copy certificate excludes all third-order AC subspaces of dimension three, with strict positivity in 60 spin blocks.'
  if (n,t)==(22,4):
   assert lower==1
   upper=1
   pids.insert(0,n22_t4_proof_id)
   notes='The exact fifth-order state spans a fourth-order AC line. A five-copy certificate excludes all fourth-order AC planes, with strict positivity in 54 spin blocks.'
  if (n,t) in extra_planes:
   upper=min(upper,1)
   code_bounds['planeExclusion']=extra_planes[n,t]
  if (n,t) in maxima:
   assert lower==upper==maxima[n,t],(n,t,lower,upper)
   proof_id=maximum_proofs[n,t]
   pids=[proof_id]+[pid for pid in pids if pid!=proof_id]
   if (n,t) in extra_maxima:
    notes=extension['NOTES'][proof_id]
   elif (n,t)==(26,4):
    notes='An exact algebraic basis attains dimension two. The tensor-packing equality obstruction excludes dimension three.'
   elif n<=26:
    notes='An exact algebraic basis attains the auxiliary-spin upper bound.'
   else:
    notes='An exact algebraic line attains the dimension-one upper bound proved by MacWilliams and time-reversal inequalities.'
  elif any(st['id'] in new_basis_ids and st['dimension']==lower for st in exact):
   if new_proof not in pids:pids.append(new_proof)
   if lower<upper:notes=f'An exact algebraic basis proves dimension at least {lower}. The rigorous upper bound is {upper}.'
  assert lower<=upper,(n,t,lower,upper)
  if (n,t) in extra_zeros:
   assert lower==0
   upper=0
   pids.insert(0,'three-copy-pure')
   notes='A three-copy certificate excludes every pure state of this order. Hence no nonzero AC subspace exists.'
  if t==2 and any(st['id'].startswith('triangle-') for st in exact):
   notes=f'An exact phase-triangle basis gives dimension {lower}. The upper bound is {upper}.'
   pids.insert(0,'phase-triangle')
  if n==26 and t==2:
   pids.append(n26_proof)
   notes=f'An exact witness attains dimension {lower}. The numerical searches at dimension {upper} did not reach the acceptance threshold.'
  if (n,t) in rotation_cases:pids.append(new_results['ROTATION_PROOF'])
  if (n,t) in open_search_cases and lower<upper:pids.append(new_results['OPEN_SEARCH_PROOF'])
  assert report<=upper or upper==0 and report==0,(n,t,report,upper)
  entries.append({'id':f'n{n}-t{t}','n':n,'t':t,'lower':lower,'upper':upper,'reportedDimension':report or None,'conjecturedDimension':conjectured,'conjectureStatus':conjecture_status,'conjectureReferences':conjecture_refs,'status':'impossible' if upper==0 else 'proven' if lower==upper else 'range','subspaceIds':[st['id'] for st in sorted(available,key=lambda st:(st['evidence']!='exact',-st['dimension'],not st['id'].startswith('radical-'),-st['t'],st['id'].startswith(('inequivalent-','rotation-class-')) or st['id'].endswith('-time-reverse'),st['id']))],'notes':notes,'proofIds':pids,'piCodeBound':code_bounds,'generalBound':general_bound,'ancillaInertiaUpper':(n-2)//4 if n>=8 and t>=2 else None,'firstOrderInertiaUpper':min(n+3,2*n)//3 if n>=2 else 0,'spin2InertiaUpper':(n+5)//5 if n>=4 and t>=2 else None,'spin3InertiaUpper':(n+7)//7 if n>=6 and t>=3 else None,'spin9HalfInertiaUpper':(n+10)//10 if n>=9 and t>=4 else None,'fourthOrderSpin3InertiaUpper':(n-5)//7 if n>=16 and t>=4 else None,'thirdOrderSpin5HalfInertiaUpper':(n-4)//6 if n>=19 and t>=3 else None,'reportedReferences':reported_refs})
for entry in entries:
 if entry['n'] not in [21,22,23,24] or entry['id'] in ('n21-t4','n22-t3','n22-t4'):continue
 targets=[x for x in survey['targets'] if x['n']==entry['n'] and x['t']==entry['t']]
 best=max(entry['lower'],entry['reportedDimension'] or 0)
 failed=[x for x in targets if not x['found'] and x['dimension']>best]
 entry['numericalSearch']={'surveyDate':survey['date'],'bestKnownDimension':best,'bestNumericalDimension':entry['reportedDimension'] or 0,
  'matchesRigorousUpper':best==entry['upper'],'targetCount':len(targets),'attemptCount':sum(x['attemptCount'] for x in targets),
  'failedLargerDimensions':sorted({x['dimension'] for x in failed}),'noCandidateFound':best==0 and bool(targets),
  'reportUrl':f"research/n21-24-numerical/index.html#n{entry['n']}",'targets':targets,
  'interpretation':'Search failures are not exclusions. A numerical candidate matching a rigorous upper bound still needs an exact existence certificate to prove equality.'}
proofs.append({
 'id':'n12-t2-phase-family',
 'title':'Twelve qubits · Two parameters of inequivalent maximal planes',
 'summary':'A five-level Dicke construction gives a family of maximal 2-AC planes. The tetrahedral plane belongs to the family and is non-isolated.',
 'formulaLatex':r'K(12,2)=2,\qquad \operatorname{tr}(P P_\Theta)\big|_{(p,q)=(1,i)}=\frac{47834}{59049}',
 'bodyHtml':'<p>The support gaps make every two-qubit cross reduction invariant under the two row phases. A time-reversal invariant has trace 2 on the tetrahedral plane and '+plain_math(r'47834/59049')+' on the displayed phase choice. The two eigenvalues have independent derivatives there, proving local inequivalence throughout an open two-parameter set.</p>',
 'references':phase_family_refs,
})
proofs.append({
 'id':'measurement-incompatibility','title':'Cuboctahedron and the six-measurement optimum',
 'summary':'The active cut-polytope facets force the optimal six axes to be the axes of a cuboctahedron. The corresponding Majorana state is part of the twelve-qubit tetrahedral plane.',
 'formulaLatex':r'\gamma(2,6)=\frac{\sqrt{10}}6',
 'bodyHtml':'<p>The six-setting extremizer is unique up to collective rotations, permutations and outcome relabelling. The proof uses the tight-frame equality of Nechita and Laurent and the normal cone at their contracted cut matrix.</p>',
 'references':[{'label':'Proof of uniqueness','url':measurement_note+'#six-settings'},
               {'label':'Nechita and Laurent · arXiv:2612.36545v1','url':geometry_update['source']['url']}],
})
for entry in entries:
 if (entry['n'],entry['t']) in {(8,1),(12,2)}:
  entry['proofIds'].append('measurement-incompatibility')
 if (entry['n'],entry['t'])==(12,2):
  entry['subspaceIds'].remove(tetrahedral_plane['id'])
  entry['subspaceIds'].insert(0,tetrahedral_plane['id'])
  entry['subspaceIds'].remove(phase_family_id)
  entry['subspaceIds'].insert(1,phase_family_id)
  entry['proofIds'].append('n12-t2-phase-family')
  entry['relatedFamilyId']=phase_family_id
  entry['notes']='The maximum dimension is two. The tetrahedral plane belongs to a continuous family containing an open two-parameter set of inequivalent planes.'
ids={p['id'] for p in proofs};assert all(pid in ids for e in entries for pid in e['proofIds']),ids
caveats=[c['issue']+' '+c['handling'] for c in paper['sourceCaveats']]
caveats += [c['issue'] for c in julia['sourceCaveats']]
caveats += [f"{st['sourceFunction']} returns {st['shapeError']['actual']} components per vector instead of {st['shapeError']['expected']}; it is excluded from the displayed witnesses." for st in numeric if 'shapeError' in st]
caveats=[c.replace('At j3,','At j = 3,').replace('At j10, κ4','At j = 10, κ = 4').replace('literal k2=5/3','literal k₂ = 5/3').replace('has14','has 14').replace('requires13','requires 13').replace('Eq13','Eq. 13').replace('Eq14','Eq. 14').replace('Eq47','Eq. 47').replace('Eq48','Eq. 48') for c in caveats]
caveats += ['Numerical cross-reduction errors are matrix Frobenius norms. They need not equal the purity-based errors mentioned in the Julia comments.','A Majorana constellation and its symmetry label belong to an individual basis vector. They are not invariants of the subspace or of a change of basis.']
data={'schemaVersion':1,'compiledDate':'2026-12-21','title':'Anticoherent subspaces','scope':'Qubit numbers N=1–26 and selected larger cases through N=100. Orders t=1–13. Rigorous dimension intervals use exact witnesses and proved upper bounds. The paper’s proposed maxima are labelled as conjectures; numerical reports do not establish existence or maximality.','numbers':numbers,'orders':orders,'entries':entries,'subspaces':spaces,'proofs':proofs,'sources':[{'id':'pra2025',**paper['source'],'authors':', '.join(paper['source']['authors']),'localSource':'references/PRA111_022435(2025).pdf','localUrl':'references/PRA111_022435(2025).pdf','notes':'Definitions, existence examples, numerical survey and general constructions; source cautions documented below.'},{'id':'acliege','title':'ACLiege: explicit states and AC subspaces','authors':'John Martin; contributor attributions retained in the source','year':2026,'url':'references/ACLiege.jl','localUrl':'references/ACLiege.jl','notes':'Supplied Julia file, parsed as restricted mathematical expressions without executing Julia.'}],'sourceCaveats':caveats,'validation':{'exactSubspaces':sum(st['evidence']=='exact' for st in spaces),'numericalSubspaces':sum(st['evidence']=='numerical' for st in spaces),'entries':len(entries),'exactMaxima':sum(e['status']=='proven' for e in entries),'provedEmpty':sum(e['status']=='impossible' for e in entries),'ranges':sum(e['status']=='range' for e in entries)}}
data['sources'].append({'id':'molien2017','title':'Anticoherent Subspaces','authors':'Rajesh Pereira and Connor Paul-Paddock','year':2017,'url':'https://arxiv.org/abs/1610.05841','notes':'Section 3: invariant-polynomial constructions. The catalogue independently verifies all new bases and uses separate upper bounds for maximality.'})
data['sources'].append(pi_codes.SOURCE)
data['sources'].append(geometry_update['source'])
data['validation']['molienSubspaces']=len(molien_ids)
data['validation']['paperConjectures']=sum(e['conjecturedDimension'] is not None for e in entries)
data['validation']['conjectureStatuses']={status:sum(e['conjectureStatus']==status for e in entries) for status in ['confirmed','attained','open','superseded']}
(ROOT/'data/catalogue.json').write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n');(ROOT/'data/catalogue.js').write_text('window.AC_SUBSPACES='+json.dumps(data,separators=(',',':'),ensure_ascii=False)+';\n')
with (ROOT/'data/catalogue.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['n','t','lower','upper','reportedDimension','conjecturedDimension','conjectureStatus','status'],extrasaction='ignore');w.writeheader();w.writerows(entries)
print(json.dumps(data['validation'],indent=2))
# Refresh cached scripts whenever either the data or its display code changes.
page_path=ROOT/'index.html';page=page_path.read_text()
for asset in ['data/catalogue.js','app.js','dimension-plots.js','analytical-bounds.js','dimension-plots.css']:
 attr='href' if asset.endswith('.css') else 'src'
 version=hashlib.sha256((ROOT/asset).read_bytes()).hexdigest()[:12]
 page,count=re.subn(attr+'="'+re.escape(asset)+r'(?:\?[^\"]*)?"',f'{attr}="{asset}?v={version}"',page)
 assert count==1,asset
page_path.write_text(page)
