#!/usr/bin/env python3
"""Verify source hashes, full-partition membership, and separation of evidence."""
from pathlib import Path
from collections import Counter
import hashlib
import importlib.util
import json
import csv
from decimal import Decimal
import zipfile

ROOT=Path(__file__).resolve().parent.parent
data=json.loads((ROOT/'data/catalogue.json').read_text())
folder=ROOT/'research/liege-library'
manifest=json.loads((folder/'manifest.json').read_text())
observations=json.loads((folder/'observations.json').read_text())
spec=importlib.util.spec_from_file_location('library_bounds',ROOT/'scripts/library_bounds.py')
bounds=importlib.util.module_from_spec(spec);spec.loader.exec_module(bounds)
checked_files=0
for row in manifest['records']:
    for kind in ('coordinate','Dicke'):
        p=row['provenance'].get(kind)
        if p is None:continue
        raw=folder/p['localfile']
        assert raw.is_file(), raw
        assert hashlib.sha256(raw.read_bytes()).hexdigest()==p['sha256'], raw
        checked_files+=1
assert checked_files==243
assert len(manifest['records'])==145 and len(observations['records'])==144
assert len(observations['missing'])==1 and not observations['errors']
assert all(r['claimNumericallySupported'] for r in observations['records'])
exact={s['id']:s for s in data['states']}
numerical={s['id']:s for s in data['numericalStates']}
expected_exact={s['id'] for s in json.loads((ROOT/'research/states-input.json').read_text())['states']}
expected_exact.add('gmax-n11-t3-certified')
expected_exact.update(s['id'] for s in json.loads((ROOT/'research/ac-order-constructions.json').read_text())['states'])
acliege=json.loads((ROOT/'research/acliege/exact-states.json').read_text())['states']
expected_exact.update(s['id'] for s in acliege)
expected_exact.add('dihedral-n27-t5')
ac=ROOT.parent/'anticoherent-state-catalogue'
ac_bytes=(ac/'data/catalogue.json').read_bytes()
pure=json.loads(ac_bytes)
pure_proofs={p['id'] for p in pure['proofs']}
excluded={}
for cell in pure['entries']:
    if cell['status']=='impossible':
        assert cell['proofId'] in pure_proofs
        excluded[cell['n'],cell['t']]=cell['proofId']
report=json.loads((ROOT/'research/pure-ac-ceilings.json').read_text())
assert report['pureCatalogueSHA256']==hashlib.sha256(ac_bytes).hexdigest()
changes={e['entryId']:e for e in report['changes']}
assert len(changes)==report['tightened']==len(report['changes'])
assert all(data['pureACCeilings'][key]==report[key] for key in data['pureACCeilings'])
if report['tightenedByCasimir']:
    casimir=ac/'research/casimir'
    assert (casimir/'index.html').is_file()
    cutoffs={r['n']:r['excludedOrder'] for r in json.loads((casimir/'certificates.json').read_text())['records']}
for witness in acliege+[next(s for s in pure['states'] if s['id']=='dihedral-n27-t5')]:
    stored=exact[witness['id']]
    for key in ('n','achievedOrder','partition','exactCoefficients'):
        assert stored[key]==witness[key]
assert set(exact)==expected_exact and len(numerical)==144 and not set(exact).intersection(numerical)
assert all(s['verification']['exactAC'] and s['verification']['exactMultiplicity'] for s in exact.values())
assert all(not s['verification']['exactAC'] for s in numerical.values())
refinement_folder=ROOT/'research/liege-refinement'
refinements=json.loads((refinement_folder/'refined.json').read_text())
by_refined_id={r['id']:r for r in refinements['records']}
audit=json.loads((refinement_folder/'audit/verification.json').read_text())
assert audit['summary']['passedRecords']==144 and audit['summary']['allRootsChecked']
assert not audit['failures']
assert hashlib.sha256((refinement_folder/'refined.json').read_bytes()).hexdigest()==audit['inputs']['refinedSHA256']
source_hash=hashlib.sha256((folder/'observations.json').read_bytes()).hexdigest()
if source_hash!=audit['inputs']['originalSHA256']:
    equivalence=audit['inputs']['packagedInputEquivalence']
    assert equivalence['allConsumedScientificFieldsIdentical'] and equivalence['records']==144
    assert source_hash==audit['inputs']['equivalentPackagedOriginalSHA256']==equivalence['packagedSourceSHA256']
for state in numerical.values():
    record=by_refined_id[state['numerical']['sourceRecordId']]
    ref=state['refinement']
    assert state['verification']['exactMultiplicity']
    assert state['coefficients']==[[float(a),float(b)] for a,b in record['refinedCoefficients']]
    assert Decimal(ref['afterResidual'])<Decimal('1e-60')
    assert Decimal(ref['afterResidual'])<=Decimal(ref['beforeResidual'])
    path=ROOT/ref['coefficientPath'].removeprefix('./')
    rows=[line.split() for line in path.read_text().splitlines() if line.strip() and not line.startswith('#')]
    assert rows==record['refinedCoefficients']
    assert sum(p['multiplicity'] for p in state['majoranaPoints'])==state['n']
    assert sorted((p['multiplicity'] for p in state['majoranaPoints']),reverse=True)==state['partition']
    assert (ROOT/ref['partitionCertificatePath'].removeprefix('./')).is_file()
with zipfile.ZipFile(refinement_folder/'refined-components.zip') as archive:
    assert archive.testzip() is None
    assert len([p for p in archive.namelist() if p.startswith('coefficients/') and p.endswith('.txt')])==144
    assert len([p for p in archive.namelist() if p.startswith('alternates/') and p.endswith('.txt')])==16
proofs={proof['id'] for proof in data['proofs']}
transferred=set()
for e in data['entries']:
    n=e['n'];part=tuple(e['partition'])
    assert sum(part)==n and list(part)==sorted(part,reverse=True)
    assert 0<=e['lower']<=e['upper']
    assert e['value']==(e['lower'] if e['lower']==e['upper'] else None)
    assert e['status']==('no_ac' if not e['upper'] else 'proven' if e['value'] else 'bounded')
    assert e['proofId'] in proofs and set(e['proofIds'])<=proofs
    pure_upper=min((t-1 for size,t in excluded if size==n), default=n)
    assert e['upper']<=pure_upper
    for key,pool in [('stateIds',exact),('numericalStateIds',numerical)]:
        for sid in e[key]:
            assert pool[sid]['n']==n and tuple(pool[sid]['partition'])==part,(e['id'],sid)
    reported=max([0]+[numerical[s]['achievedOrder'] for s in e['numericalStateIds']])
    assert e['reportedOrder']==(reported or None) and reported<=e['upper']
    if n>12:
        upper=bounds.rigorous_order_upper(n,part)
        assert e['coverage']=='source-library' and e['upper']==min(upper,pure_upper)
        if pure_upper < upper and n!=27:
            transferred.add(e['id'])
            ref=e['pureACCeiling']
            change=changes[e['id']]
            assert ref['partitionUpper']==change['previousUpper']==upper
            assert ref['excludedOrder']==pure_upper+1
            assert change['upper']==pure_upper and change['lower']==e['lower']
            assert change['status']==e['status'] and e['proofId']=='pure-ac-ceilings'
            pid=excluded[n,pure_upper+1]
            assert ref['pureProofId']==change['pureProofId']==pid
            assert e['upperReasons'][0]['order']==pure_upper+1
            assert ref['proofUrl']==change['proofUrl']
            if pid=='casimir-two-copy':
                assert cutoffs[n]==pure_upper+1
                assert ref['proofUrl']=='../anticoherent-state-catalogue/research/casimir/index.html'
            else:
                assert ref['proofUrl']=='../anticoherent-state-catalogue/index.html#proof-'+pid
        elif n==27:
            assert e['proofId']=='pure-ac-n27-maximum' and e['value']==5
            assert excluded[n,6]=='n27-t6-six-copy-ppt'
        lower=bounds.theorem_lower(n,part)
        if n%2==0 and part==(1,)*n and n>=8:lower=max(lower,3)
        if n==3*part[0]+1 and part==(part[0],)+(1,)*(n-part[0]):lower=max(lower,2)
        assert e['lower']==max([lower]+[exact[s]['achievedOrder'] for s in e['stateIds']])
        assert e['numericalStateIds']
    else:assert e['coverage']=='complete-core'
counts=Counter(e['status'] for e in data['entries'])
assert set(changes)==transferred
assert report['tightenedByCasimir']==sum(c['pureProofId']=='casimir-two-copy' for c in changes.values())
assert report['newExactMaxima']==sum(c['status']=='proven' for c in changes.values())
for status,key in [('proven','provenPartitions'),('bounded','boundedPartitions'),('no_ac','excludedPartitions')]:
    assert counts[status]==data['validation'][key]
js=(ROOT/'data/catalogue.js').read_text()
assert json.loads(js.removeprefix('window.MAJORANA_CATALOGUE=').removesuffix(';\n'))==data
with (ROOT/'data/catalogue.csv').open(newline='') as f:
    rows=list(csv.DictReader(f))
assert len(rows)==len(data['entries'])
for e,row in zip(data['entries'],rows):
    expected=dict(e, partition=','.join(map(str,e['partition'])))
    assert row=={k:str(expected[k]) if expected[k] is not None else '' for k in row}
html=(ROOT/'index.html').read_text()
for asset in ('data/catalogue.js','app.js'):
    assert asset+'?v='+hashlib.sha256((ROOT/asset).read_bytes()).hexdigest()[:12] in html
result={'sourceFilesHashVerified':checked_files,'indexedRecords':145,'numericallyAnalyzedRecords':144,
        'missingSourceFiles':['acs.12.2.3.txt'],'exactStates':len(exact),'numericalStates':len(numerical),
        'partitionRecords':len(data['entries']),'corePartitions':270,'sourceSupplementPartitions':117,
        'statusCounts':dict(counts),'numericalOrdersNotUsedAsRigorousLowerBounds':True,
        'pureACCeilings':data['pureACCeilings'],'allExportsAgree':True,
        'allStateMembershipsMatchFullPartition':True,
        'refinedPrimaryStates':144,'refinedAlternateStates':16,
        'savedCoefficientsMatchAuditedDecimals':True,'numericalACNotPromotedToExactProof':True,
        'fullPartitionsCertifiedForSavedNumericalVectors':True,
        'worstRefinedHSResidual':audit['summary']['maximumAfterHSResidual']}
(ROOT/'research/library-integration-verification.json').write_text(json.dumps(result,indent=2)+'\n')
validation_file=ROOT/'research/catalogue-validation.json'
validation=json.loads(validation_file.read_text())
# Keep dated historical browser and geometry checks distinct from this data audit.
validation.setdefault('historicalPresentationChecks', {
    'date':validation['date'], 'schemaVersion':validation['schemaVersion'],
    'sections':['static','browser','delivery','majoranaViewer']})
validation.update(date=data['compiledDate'],schemaVersion=data['schemaVersion'],catalogue=data['validation'])
validation['scientific'].update(
    libraryIntegration=result,
    corePartitionAudit=json.loads((ROOT/'research/partition-verification.json').read_text()),
    pureACCeilings={**data['pureACCeilings'], 'report':'research/pure-ac-ceilings.json',
                    'checks':'research/verify_library_integration.py'})
validation_file.write_text(json.dumps(validation,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,indent=2))
