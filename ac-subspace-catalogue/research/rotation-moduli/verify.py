"""Verify local families of inequivalent AC subspaces using rational boxes and ball arithmetic."""
import json
from math import comb
from pathlib import Path
import runpy

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq

HERE = Path(__file__).resolve().parent
CATALOGUE = HERE.parents[1]
verify = runpy.run_path(str(CATALOGUE/'research/macwilliams-maxima/verify_witnesses.py'))


def jacobian(polys, x):
    matrix = arb_mat(len(polys),len(x))
    for row, poly in enumerate(polys):
        for (i,j), coefficient in poly.items():
            if i>=0:
                matrix[row,i]+=arb(coefficient)*x[j]
                matrix[row,j]+=arb(coefficient)*x[i]
    return matrix


def values(polys, x):
    result=arb_mat(len(polys),1)
    for row,poly in enumerate(polys):
        for (i,j),coefficient in poly.items():
            value=arb(coefficient)
            result[row,0]+=value if i<0 else value*x[i]*x[j]
    return result


def infinity_norm(matrix):
    row_sums=[sum(abs(matrix[i,j]) for j in range(matrix.ncols())) for i in range(matrix.nrows())]
    return max(total.upper() for total in row_sums)


def amplitudes(n, k, entries, x, scale):
    a=acb_mat(n+1,k)
    for (r,column,part),(i,sign) in entries.items():
        a[r,column]+=acb(0,1)**part*sign*x[i]/scale[r]
    return a


def purity(n, h, k, a, direction=None):
    """The h-qubit reduced purity of the mixed code state, or its derivative."""
    result=arb(0)
    for i in range(h+1):
        for j in range(i,h+1):
            entry=acb(0)
            tangent=acb(0)
            for s in range(n-h+1):
                weight=comb(n-h,s)
                for column in range(k):
                    left=a[s+i,column]
                    right=a[s+j,column].conjugate()
                    entry+=weight*left*right
                    if direction is not None:
                        tangent+=weight*(direction[s+i,column]*right+left*direction[s+j,column].conjugate())
            value=abs(entry)**2 if direction is None else 2*(entry.conjugate()*tangent).real
            result+=comb(h,i)*comb(h,j)*(1 if i==j else 2)*value
    return result/k**2


def box(record):
    entries, _, scale=verify['witness_amplitudes'](record)
    selected=set(record['variables'])
    centre=[fmpq(p,record['denominator']) for p in record['center']]
    radius=arb(record['radius'])
    x=[arb(c)+arb(0,radius) if i in selected else arb(c) for i,c in enumerate(centre)]
    return entries, scale, x


def certify(record, h, coordinate):
    n,t,k=verify['check'](record)
    entries,scale,x=box(record)
    polys=verify['equations'](n,t,k,entries,scale)
    selected=record['variables']
    if coordinate in selected:
        raise ArithmeticError('Expected a free coordinate')
    J=jacobian([polys[i] for i in record['equations']],x)
    left=arb_mat([[J[i,j] for j in selected] for i in range(J.nrows())])
    right=arb_mat([[-J[i,coordinate]] for i in range(J.nrows())])
    solution=left.solve(right)
    direction=[arb(0) for _ in x]
    direction[coordinate]=arb(1)
    for row,i in enumerate(selected):
        direction[i]=solution[row,0]
    a=amplitudes(n,k,entries,x,scale)
    derivative=purity(n,h,k,a,amplitudes(n,k,entries,direction,scale))
    if not (derivative>0 or derivative<0):
        raise ArithmeticError('The purity derivative interval must exclude zero')
    print(f'N={n}, t={t}, k={k}: reduced purity at h={h}, derivative in coordinate {coordinate} = {derivative}')
    return {'n':n,'t':t,'k':k,'h':h,'freeCoordinate':coordinate,'purityDerivative':str(derivative)}


def certify_chart(record,h,coordinate,selected_radius,parameter_radius):
    """Uniformly certify a slice of the graph and its strictly monotone purity."""
    n,t,k=(record[key] for key in ('n','t','k'))
    entries, _, scale=verify['witness_amplitudes'](record)
    all_polys=verify['equations'](n,t,k,entries,scale)
    polys=[all_polys[i] for i in record['equations']]
    selected=record['variables']
    if coordinate in selected:
        raise ArithmeticError('Expected a free coordinate')
    centre=[arb(fmpq(p,record['denominator'])) for p in record['center']]
    parameters=centre[:]
    parameters[coordinate]+=arb(0,arb(parameter_radius))
    x=parameters[:]
    for i in selected:
        x[i]+=arb(0,arb(selected_radius))
    J=jacobian(polys,x)
    size=len(selected)
    left=arb_mat([[J[i,j] for j in selected] for i in range(size)])
    right=arb_mat([[-J[i,coordinate]] for i in range(size)])
    den=record['inverseDenominator']
    R=arb_mat([[arb(fmpq(value,den)) for value in row] for row in record['inverse']])
    I=arb_mat([[arb(int(i==j)) for j in range(size)] for i in range(size)])
    contraction=infinity_norm(I-R*left)
    shift=infinity_norm(R*values(polys,parameters))
    if not contraction<1 or not shift+contraction*arb(selected_radius)<arb(selected_radius):
        raise ArithmeticError(f'The map must contract uniformly into the box ({contraction=}, {shift=})')
    tangent=left.solve(right)
    direction=[arb(0) for _ in x]
    direction[coordinate]=arb(1)
    for row,i in enumerate(selected):
        direction[i]=tangent[row,0]
    a=amplitudes(n,k,entries,x,scale)
    derivative=purity(n,h,k,a,amplitudes(n,k,entries,direction,scale))
    if not (derivative>0 or derivative<0):
        raise ArithmeticError(f'The purity derivative must exclude zero throughout the chart ({derivative=})')
    print(f'N={n}, t={t}: parameter radius {parameter_radius}, contraction {contraction}, purity derivative {derivative}')
    return {'selectedRadius':selected_radius,'parameterRadius':parameter_radius,
            'contractionUpperBound':str(contraction),'purityDerivative':str(derivative)}


def regular_quotient(record):
    n,t,k=(record[key] for key in ('n','t','k'))
    if (record.get('parity') is not None or record.get('timeReversal') or record.get('kramersPair')
            or len(record['equations'])!=(t+1)**2*k*k):
        raise ArithmeticError('Regularity needs a full-rank unrestricted certificate')
    if t<2:
        raise ArithmeticError('The rotational Gram formula requires t >= 2')
    rotation_gram=fmpq(k*n*(n+2),6)
    dimension=len(record['center'])-len(record['variables'])-k*k-3
    print(f'N={n}, t={t}, k={k}: rotation Gram {rotation_gram} I, local quotient dimension {dimension}')
    return {'rotationGramScalar':str(rotation_gram),'localQuotientDimension':dimension}


def compare(first, second, h):
    n,t,k=verify['check'](first)
    if verify['check'](second)!=(n,t,k):
        raise ArithmeticError('Incompatible subspaces')
    values=[]
    for record in (first,second):
        entries,scale,x=box(record)
        values.append(purity(n,h,k,amplitudes(n,k,entries,x,scale)))
    if not (values[0]>values[1] or values[0]<values[1]):
        raise ArithmeticError('Purity intervals must be disjoint')
    print(f'N={n}, t={t}, k={k}: distinct reduced purities at h={h}, {values[0]} and {values[1]}')
    return {'n':n,'t':t,'k':k,'h':h,'firstPurity':str(values[0]),'secondPurity':str(values[1])}


def projector_chirality(record):
    """Enclose the time-reversal-odd invariant i Tr([P_4,P_5] P_6)."""
    n,t,k=(record[key] for key in ('n','t','k'))
    entries,scale,x=box(record)
    a=amplitudes(n,k,entries,x,scale)
    for r in range(n+1):
        for column in range(k):
            a[r,column]*=arb(comb(n,r)).sqrt()
    projector=a*a.conjugate().transpose()
    j_plus=acb_mat(n+1,n+1)
    for r in range(1,n+1):
        j_plus[r-1,r]=arb(r*(n+1-r)).sqrt()
    j_minus=j_plus.transpose()
    components=[]
    for rank in (4,5,6):
        highest=acb_mat(n+1,n+1)
        for r in range(n+1-rank):
            value=acb(1)
            for i in range(rank):
                value*=j_plus[r+i,r+i+1]
            highest[r,r+rank]=value
        def hermitian_overlap(tensor):
            return sum(tensor[r,s].conjugate()*projector[r,s]
                       for r in range(n+1) for s in range(n+1))
        squared_norm=sum(abs(highest[r,s])**2 for r in range(n+1) for s in range(n+1))
        tensor=highest/squared_norm.sqrt()
        component=acb_mat(n+1,n+1)
        for order in range(rank,-1,-1):
            summand=tensor*hermitian_overlap(tensor)
            component+=summand+summand.conjugate().transpose() if order else summand
            if order:
                tensor=(j_minus*tensor-tensor*j_minus)/arb((rank+order)*(rank-order+1)).sqrt()
        components.append(component)
    X,Y,Z=components
    product=(X*Y-Y*X)*Z
    trace=sum(product[r,r] for r in range(n+1))
    if not trace.real.contains(0):
        raise ArithmeticError('Expected a purely imaginary trace')
    return -trace.imag


def verify_isolated_classes(baseline, second):
    additional=json.loads((HERE/'n25-witnesses.json').read_text())
    indices=[record['representativeIndex'] for record in additional]
    if indices!=list(range(3,len(additional)+3)):
        raise ArithmeticError('Unexpected class indices')
    verified=[]
    for index,record in enumerate([baseline,second,*additional],1):
        if verify['check'](record)!=(25,3,3):
            raise ArithmeticError('Expected a maximal third-order subspace on 25 qubits')
        entries,scale,x=box(record)
        invariant=purity(25,6,3,amplitudes(25,3,entries,x,scale))
        if not all(invariant>other or invariant<other for other,_ in verified):
            raise ArithmeticError('Two purity intervals overlap')
        orbit=regular_quotient(record)
        if orbit['localQuotientDimension']!=0:
            raise ArithmeticError('The verified orbit is not isolated')
        chirality=projector_chirality(record)
        if not (chirality>0 or chirality<0):
            raise ArithmeticError('Could not distinguish an orbit from its spin time reverse')
        report={'index':index,'sixQubitPurity':str(invariant),'timeReversalOddInvariant':str(chirality),**orbit}
        if 'numericalSeed' in record:
            report.update(numericalSeed=record['numericalSeed'],numericalStart=record['numericalStart'])
        verified.append((invariant,report))
        print(f'N=25, t=3: isolated class {index}, reduced purity {invariant}')
    return [report for _,report in verified]


def records(file):
    return {(r['n'],r['t']):r for r in json.loads(file.read_text())}


def verify_all():
    ctx.prec=260
    baseline={}
    for folder in ('macwilliams-maxima','n25-t3-t4','n26-numerical'):
        baseline.update(records(CATALOGUE/'research'/folder/'witnesses.json'))
    alternate=records(HERE/'witnesses.json')
    curves=[]
    targets={(21,2):(5,76),(21,3):(6,42),(25,4):(7,28),(26,3):(6,107),(26,4):(7,27)}
    for case,(h,coordinate) in targets.items():
        first=baseline[case]
        report=certify(first,h,coordinate)
        if case in ((26,3),(26,4)):
            report['chart']=certify_chart(first,h,coordinate,'1e-10','1e-15')
        if case in ((21,3),(26,3),(26,4)):
            report.update(regular_quotient(first))
        curves.append(report)
    pairs=[]
    for case,second in alternate.items():
        first=baseline[case]
        report=compare(first,second,6)
        if case==(25,3):
            report['firstLocalQuotient']=regular_quotient(first)
            report['secondLocalQuotient']=regular_quotient(second)
        pairs.append(report)
    isolated=verify_isolated_classes(baseline[25,3],alternate[25,3])
    return {'analyticCurves':curves,'separatedPairs':pairs,
            'isolatedN25Representatives':isolated,
            'isolatedN25ClassesLowerBound':2*len(isolated)}


if __name__=='__main__':
    import sys
    report=verify_all()
    if len(sys.argv)==2 and sys.argv[1]=='--write-report':
        (HERE/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
