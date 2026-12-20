"""Transfer proven pure-state exclusions to all full Majorana partitions.

Run this file after updating the companion catalogue. The full data builder
also calls update_catalogue. Only a proof of impossibility can tighten a cap.
"""
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
AC = '../anticoherent-state-catalogue/'
CASIMIR = 'casimir-two-copy'
TRANSFER = 'pure-ac-ceilings'


def first_exclusions(pure):
    proofs = {p['id'] for p in pure['proofs']}
    by_n = {}
    for cell in sorted(pure['entries'], key=lambda e: e['t']):
        n = cell['n']
        if cell['status'] == 'impossible':
            if cell.get('proofId') not in proofs:
                raise ValueError(f"Missing proof for {cell['id']}")
            by_n.setdefault(n, cell)
        elif n in by_n and cell['status'] == 'exists':
            raise ValueError(f"Exact witness contradicts {by_n[n]['id']}")
    return by_n


def proof_record(use_casimir):
    body = ('<p>Fix a multiplicity partition. A state of AC order at least s has a '
            'maximally mixed s-qubit reduction on the symmetric subspace. This follows '
            'by tracing out further qubits from any higher-order reduction. '
            'Consequently, a proof excluding order s for every pure symmetric state '
            'excludes all orders from s upwards for this partition.</p>'
            '<p>We keep the stronger of this bound and the partition-specific bound. '
            'Equality requires a separate existence proof for the same full partition. '
            'A numerical order or a conjectured maximum supplies neither bound.</p>')
    refs = [{'title': 'Exclusions and affected partitions', 'url': './research/pure-ac-ceilings.json'},
            {'title': 'Reproduce the transfer', 'url': './scripts/pure_ac_ceilings.py'}]
    if use_casimir:
        body += ('<p>For the two-copy exclusions, the pure-state catalogue extends the '
                 'rank-one Casimir identity of van Meer et al. with additional positivity '
                 'constraints and exact rational certificates. The article’s code bound '
                 'requires a nontrivial code and does not directly bound a single state.</p>')
        refs += [{'title': 'Two-copy argument and certificates',
                  'url': AC+'research/casimir/index.html'},
                 {'title': 'van Meer et al., Lemma A.4, Eq. (63)',
                  'url': 'https://arxiv.org/pdf/2612.19024v1#page=19'}]
    return {
        'id': TRANSFER,
        'title': 'Pure-state exclusions apply to every partition',
        'summary': 'If order s is impossible for all pure symmetric states, every full '
                   'partition has maximum order at most s − 1.',
        'formulaLatex': r't_{\max}(n,\lambda)\le t_{\max}(n)\le s-1',
        'bodyHtml': body,
        'references': refs,
    }


def apply_ceilings(data, pure):
    exclusions = first_exclusions(pure)
    changes = []
    for row in data['entries']:
        n, lower = row['n'], row['lower']
        cell = exclusions.get(n)
        old = row.get('pureACCeiling')
        # A previous refresh may already have applied this proof. Never silently
        # leave an orphaned exclusion in place or weaken a more specific result.
        if old and (not cell or cell['t'] > row['upper']+1):
            raise ValueError(f"Rebuild from the partition proofs for {row['id']}")
        previous = old['partitionUpper'] if old else row['upper']
        if not cell or cell['t'] > previous:
            continue
        s, source = cell['t'], cell['proofId']
        upper = s-1
        if upper < max(lower, row.get('reportedOrder') or 0):
            raise ValueError(f"Exclusion conflicts with an attached result for {row['id']}")
        sharp = lower == upper
        proof_url = AC+'index.html#proof-'+source
        if source == CASIMIR:
            proof_url = AC+'research/casimir/index.html'
        row['pureACCeiling'] = dict(partitionUpper=previous, excludedOrder=s,
                                    pureProofId=source, proofUrl=proof_url)
        row.update(upper=upper, value=lower if sharp else None,
                   status=('no_ac' if upper == 0 else 'proven') if sharp else 'bounded',
                   proofId=TRANSFER,
                   boundLatex=(rf't_{{\max}}({n},\lambda)={upper}' if sharp else
                               rf'{lower}\le t_{{\max}}({n},\lambda)\le {upper}'))
        row['proofIds'] = list(dict.fromkeys([TRANSFER]+row['proofIds']))
        row['upperReasons'] = [{
            'order': s, 'proofId': TRANSFER,
            'reason': f'Order {s} is impossible for every pure symmetric {n}-qubit '
                      'state. Tracing out qubits excludes every higher order as well.'
        }]
        row['notes'] = (
            'An exact witness with this full partition reaches the global pure-state upper bound.'
            if sharp else 'The upper bound applies to all multiplicity patterns. '
            'Attainment at this order remains open for the selected partition.')
        ref = {'title': f'Pure-state exclusion for {n} qubits at order {s}',
               'url': AC+f'index.html#n={n}&t={s}'}
        if old:
            old_url = AC+f"index.html#n={n}&t={old['excludedOrder']}"
            row['references'] = [r for r in row['references'] if r.get('url') != old_url]
        row['references'].append(ref)
        changes.append(dict(entryId=row['id'], n=n, lower=lower, previousUpper=previous,
                            upper=upper, status=row['status'], pureProofId=source,
                            pureCell=cell['id'], proofUrl=proof_url))

    casimir_count = sum(c['pureProofId'] == CASIMIR for c in changes)
    data['proofs'] = [proof_record(casimir_count)]+[p for p in data['proofs'] if p['id'] != TRANSFER]
    if casimir_count:
        article = next(s for s in pure['sources'] if s.get('id') == 'pi-codes-2612')
        data['sources'] = [s for s in data['sources'] if s.get('id') != article['id']]+[article]
    # The earlier five-witness audit records the interval at import time.
    # Its construction proof remains separate from the new upper-bound argument.
    audit = data['exactHigherSizeUpdate']
    audit['scope'] = 'Historical lower-bound update before the pure-state exclusions.'
    witnesses = {item['stateId'] for item in audit['improvements']}
    attained = {sid for row in data['entries'] if row.get('pureACCeiling') and row['status']=='proven'
                for sid in row['stateIds']}
    if not witnesses.issubset(attained):
        raise ValueError('Missing pure-state exclusions for the five analytic witnesses')
    witness_proof = next(p for p in data['proofs'] if p['id'] == 'acliege-exact-higher-orders')
    witness_proof['summary'] = ('All-simple constellations attain order three at 13 and 15 '
                                'qubits, and order five at 16, 18 and 20 qubits.')
    witness_proof['bodyHtml'] = re.sub(
        r'<p>For <span class="math" data-tex="n=13,15".*?</p>',
        '<p>These five witnesses reach the upper bounds from the independent pure-state '
        'exclusions. The next-order defect of a single witness alone would not prove maximality.</p>',
        witness_proof['bodyHtml'])
    counts = Counter(e['status'] for e in data['entries'])
    data['validation'].update(provenPartitions=counts['proven'], boundedPartitions=counts['bounded'],
                              excludedPartitions=counts['no_ac'],
                              exactPartitions=counts['proven']+counts['no_ac'])
    data['schemaVersion'] = '2.5'
    data['compiledDate'] = max('2026-12-20', pure['compiledDate'], data['compiledDate'])
    summary = {
        'partitionCount': len(data['entries']), 'tightened': len(changes),
        'tightenedByCasimir': casimir_count,
        'newExactMaxima': sum(c['status']=='proven' for c in changes),
        'changes': changes,
    }
    data['pureACCeilings'] = {k:v for k,v in summary.items() if k != 'changes'}
    return summary


def update_catalogue(data, root=ROOT):
    source = (root/AC/'data/catalogue.json').read_bytes()
    report = apply_ceilings(data, json.loads(source))
    report['pureCatalogueSHA256'] = hashlib.sha256(source).hexdigest()
    if report['tightenedByCasimir'] and not (root/AC/'research/casimir/index.html').is_file():
        raise FileNotFoundError('Missing two-copy proof page')
    (root/'research/pure-ac-ceilings.json').write_text(json.dumps(report,indent=2)+'\n')
    (root/'data/catalogue.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    js = root/'data/catalogue.js'
    js.write_text('window.MAJORANA_CATALOGUE='+json.dumps(data,ensure_ascii=False,separators=(',',':'))+';\n')
    with (root/'data/catalogue.csv').open('w',newline='') as f:
        fields = ['n','partition','status','value','lower','upper','reportedOrder','coverage','attainment','proofId']
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(dict(e,partition=','.join(map(str,e['partition']))) for e in data['entries'])
    page = root/'index.html'
    html = page.read_text()
    for asset in ('data/catalogue.js','app.js'):
        digest = hashlib.sha256((root/asset).read_bytes()).hexdigest()[:12]
        html = re.sub(re.escape(asset)+r'\?v=[0-9a-f]+', asset+'?v='+digest, html)
    page.write_text(html)
    print(data['pureACCeilings'])


if __name__ == '__main__':
    update_catalogue(json.loads((ROOT/'data/catalogue.json').read_text()))
