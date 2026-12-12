"""Prepare prediction-blind adjudication and score verified, frozen benchmark outputs."""

import csv
import argparse
import hashlib
import io
import json
import math
import zipfile
from collections import Counter
from pathlib import Path

from collect import jsonfile, tsv
from review import ENDPOINTS
from run import read_tsv


LABELS = {
    'modality_group': {'bulk_rna', 'cell_resolved_rna', 'small_or_noncoding_rna', 'other_specialized_rna', 'other_assay', 'unresolved'},
    'bulk_compatibility': {'compatible', 'incompatible', 'uncertain'},
    'bulk_suitability': {'suitable', 'potentially_suitable', 'insufficient_information', 'out_of_scope', 'uncertain'},
}
EXPOSURE = {'none', 'accession_seen', 'prior_tool_output_seen', 'unsure'}
REFERENCE_FIELDS = ['case_id', 'accession', 'endpoint', 'reference', 'reviewer_id', 'evidence_note', 'adjudication_status',
                    'reviewer_1_id', 'reviewer_1_label', 'reviewer_1_evidence', 'reviewer_1_exposure',
                    'reviewer_2_id', 'reviewer_2_label', 'reviewer_2_evidence', 'reviewer_2_exposure']
EVIDENCE = dict(zip(ENDPOINTS, ('modality_evidence', 'compatibility_evidence', 'suitability_evidence')))
AMBIGUOUS_REFERENCE = {'modality_group': 'unresolved', 'bulk_compatibility': 'uncertain'}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frozen_manifest(root):
    manifest = root / 'manifest.tsv'
    freeze = json.loads((root / 'audit/panel_freeze.json').read_text())
    if digest(manifest) != freeze['manifest_sha256']:
        raise ValueError('Manifest digest differs from the panel freeze')
    return read_tsv(manifest)


def key(row):
    return row['accession'], row['endpoint']


def one_per_key(rows, keys):
    indexed = {key(row): row for row in rows}
    if len(indexed) != len(rows) or indexed.keys() != keys:
        raise ValueError('Input has duplicate keys or does not cover exactly the expected accessions and endpoints')
    return indexed


def validate_reviews(path, cases):
    rows = read_tsv(path)
    indexed = {row['case_id']: row for row in rows}
    if len(indexed) != len(rows) or indexed.keys() != cases.keys():
        raise ValueError(f'{path.name} must have one row per frozen case')
    reviewers = set()
    for case_id, row in indexed.items():
        if row['accession'] != cases[case_id]:
            raise ValueError(f'{path.name}: accession differs from frozen manifest for {case_id}')
        if not row.get('reviewer_id', '').strip() or row.get('prior_exposure') not in EXPOSURE or not row.get('review_date', '').strip():
            raise ValueError(f'{path.name}: missing reviewer ID, date or exposure for {case_id}')
        for endpoint in ENDPOINTS:
            if row.get(endpoint) not in LABELS[endpoint] or not row.get(EVIDENCE[endpoint], '').strip():
                raise ValueError(f'{path.name}: missing or invalid {endpoint} or its evidence for {case_id}')
        reviewers.add(row['reviewer_id'].strip().casefold())
    if len(reviewers) != 1:
        raise ValueError(f'{path.name} must identify exactly one reviewer')
    return indexed, reviewers.pop()


def prepare(manifest, reviewer_1, reviewer_2):
    cases = {row['case_id']: row['accession'] for row in manifest}
    first, name_1 = validate_reviews(reviewer_1, cases)
    second, name_2 = validate_reviews(reviewer_2, cases)
    if name_1 == name_2:
        raise ValueError('The two worksheets must identify distinct reviewers')
    references = []
    for case_id, accession in cases.items():
        for endpoint in ENDPOINTS:
            first_row, second_row = first[case_id], second[case_id]
            first_label, second_label = first_row[endpoint], second_row[endpoint]
            agreed = first_label == second_label
            references.append(dict(case_id=case_id, accession=accession, endpoint=endpoint,
                reference=first_label if agreed else '', reviewer_id='' if not agreed else f'{first_row["reviewer_id"]} + {second_row["reviewer_id"]}',
                evidence_note=f'{first_row[EVIDENCE[endpoint]]} | {second_row[EVIDENCE[endpoint]]}' if agreed else '',
                adjudication_status='concordant' if agreed else 'pending',
                reviewer_1_id=first_row['reviewer_id'], reviewer_1_label=first_label,
                reviewer_1_evidence=first_row[EVIDENCE[endpoint]], reviewer_1_exposure=first_row['prior_exposure'],
                reviewer_2_id=second_row['reviewer_id'], reviewer_2_label=second_label,
                reviewer_2_evidence=second_row[EVIDENCE[endpoint]], reviewer_2_exposure=second_row['prior_exposure']))
    return references


def approved_references(prepared, path):
    approved = one_per_key(read_tsv(path), {key(row) for row in prepared})
    for expected in prepared:
        row = approved[key(expected)]
        if any(row.get(column) != expected[column] for column in REFERENCE_FIELDS if column.startswith('reviewer_1_') or column.startswith('reviewer_2_') or column == 'case_id'):
            raise ValueError(f'Original review evidence differs for {key(expected)}')
        if expected['adjudication_status'] == 'concordant':
            if any(row.get(column) != expected[column] for column in ('reference', 'reviewer_id', 'evidence_note', 'adjudication_status')):
                raise ValueError(f'Concordant review was modified for {key(expected)}')
        elif (row.get('adjudication_status') != 'adjudicated' or row.get('reference') not in LABELS[expected['endpoint']] or
              not row.get('reviewer_id', '').strip() or not row.get('evidence_note', '').strip()):
            raise ValueError(f'Pending or undocumented adjudication for {key(expected)}')
    return approved


def frozen_predictions(root, manifest):
    path = root / 'predictions'
    run = json.loads((path / 'run_summary.json').read_text())
    if run['manifest_sha256'] != digest(root / 'manifest.tsv'):
        raise ValueError('Prediction run used a different manifest')
    results = []
    for name, endpoints in [('scout.tsv', ENDPOINTS), ('structured_baseline.tsv', ENDPOINTS[:2])]:
        if digest(path / name) != run['prediction_files_sha256'][name]:
            raise ValueError(f'{name} differs from the frozen run')
        data = one_per_key(read_tsv(path / name), {(row['accession'], endpoint) for row in manifest for endpoint in endpoints})
        results.append({k: row['prediction'] for k, row in data.items()})
    return results


def wilson(correct, n):
    if not n:
        return None
    z = 1.959963984540054
    p = correct / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    radius = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / d
    return [round(max(0, center - radius) * 100, 2), round(min(1, center + radius) * 100, 2)]


def paired_summary(counts):
    n = sum(counts.values())
    scout = counts['both_correct'] + counts['scout_only']
    baseline = counts['both_correct'] + counts['baseline_only']
    return {'n': n, 'paired_counts': dict(counts), 'scout_correct': scout, 'baseline_correct': baseline,
            'scout_agreement_95_ci': wilson(scout, n), 'baseline_agreement_95_ci': wilson(baseline, n),
            'scout_minus_baseline_percentage_points': round(100 * (scout - baseline) / n, 2) if n else None}


def score(manifest, reference, scout, baseline):
    paired = {endpoint: {'all': Counter()} for endpoint in ENDPOINTS[:2]}
    coverage = {endpoint: Counter() for endpoint in ENDPOINTS[:2]}
    flow, outcomes, suit_matrix = Counter(), Counter(), Counter()
    audit_rows = []
    for item in manifest:
        accession, stratum = item['accession'], item['discovery_stratum']
        rows = {endpoint: reference[accession, endpoint] for endpoint in ENDPOINTS}
        exposure = any(row[column] != 'none' for row in rows.values() for column in ('reviewer_1_exposure', 'reviewer_2_exposure'))
        compatibility, suitability = (rows[endpoint]['reference'] for endpoint in ENDPOINTS[1:])
        if (compatibility == 'incompatible') != (suitability == 'out_of_scope') or (compatibility == 'uncertain' and suitability != 'uncertain'):
            raise ValueError(f'Contradictory compatibility and suitability references for {accession}')
        flow['frozen_cases'] += 1
        if exposure:
            flow['excluded_prior_exposure_or_unsure'] += 1
        elif compatibility == 'incompatible':
            flow['reference_incompatible'] += 1
        elif compatibility == 'uncertain':
            flow['reference_compatibility_uncertain'] += 1
        else:
            flow['reference_compatible'] += 1
            if suitability == 'uncertain':
                flow['compatible_suitability_reference_uncertain'] += 1
            else:
                flow['suitability_denominator'] += 1
                predicted = scout[accession, 'bulk_suitability']
                suit_matrix[suitability, predicted] += 1
                flow['suitability_agreements'] += int(predicted == suitability)
        for endpoint in ENDPOINTS[:2]:
            label = rows[endpoint]['reference']
            sp, bp = scout[accession, endpoint], baseline[accession, endpoint]
            verdict = ('excluded_prior_exposure_or_unsure' if exposure else 'unresolved_reference'
                       if label == AMBIGUOUS_REFERENCE[endpoint] else {
                           (True, True): 'both_correct', (True, False): 'scout_only',
                           (False, True): 'baseline_only', (False, False): 'neither_correct',
                       }[sp == label, bp == label])
            coverage[endpoint][verdict if verdict in {'excluded_prior_exposure_or_unsure', 'unresolved_reference'} else 'scored'] += 1
            if verdict not in {'excluded_prior_exposure_or_unsure', 'unresolved_reference'}:
                paired[endpoint]['all'][verdict] += 1
                paired[endpoint].setdefault(stratum, Counter())[verdict] += 1
            if sp != bp:
                outcomes[endpoint, verdict] += 1
                audit_rows.append(dict(case_id=item['case_id'], accession=accession, stratum=stratum, endpoint=endpoint,
                    scout=sp, baseline=bp, reference=label, outcome=verdict, evidence=rows[endpoint]['evidence_note']))
    return {'paired': {endpoint: {stratum: paired_summary(c) for stratum, c in groups.items()} for endpoint, groups in paired.items()},
            'paired_endpoint_coverage': {endpoint: dict(counts) for endpoint, counts in coverage.items()},
            'frozen_disagreement_outcomes': [dict(endpoint=k[0], outcome=k[1], cases=v) for k, v in sorted(outcomes.items())],
            'suitability_flow': dict(flow), 'suitability_95_ci': wilson(flow['suitability_agreements'], flow['suitability_denominator']),
            'suitability_matrix': [dict(reference=a, scout=b, cases=n) for (a, b), n in sorted(suit_matrix.items())]}, audit_rows


def readiness(root, manifest):
    scout, baseline = frozen_predictions(root, manifest)
    differences = {endpoint: {accession for (accession, ep), label in baseline.items()
                              if ep == endpoint and scout[accession, ep] != label} for endpoint in ENDPOINTS[:2]}
    strata = {row['accession']: row['discovery_stratum'] for row in manifest}
    blank = {}
    for bundle in sorted((root / 'reviewers').glob('reviewer_*.zip')):
        with zipfile.ZipFile(bundle) as archive:
            rows = csv.DictReader(io.StringIO(archive.read('review_worksheet.tsv').decode()), delimiter='\t')
            blank[bundle.name] = sum(bool(row['reviewer_id'].strip()) and all(row[endpoint].strip() for endpoint in ENDPOINTS) for row in rows)
    return {'frozen_cases': len(manifest), 'filled_rows_in_original_reviewer_packets': blank,
            'pending_rows_in_original_adjudication_template': sum(row['adjudication_status'] == 'pending'
                                                                  for row in read_tsv(root / 'adjudication_template.tsv')),
            'distinct_disputed_accessions': len(set.union(*differences.values())),
            'differences_by_endpoint_and_stratum': {endpoint: dict(Counter(strata[accession] for accession in ids)) for endpoint, ids in differences.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--reviewer-1', type=Path)
    parser.add_argument('--reviewer-2', type=Path)
    parser.add_argument('--adjudicated', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    manifest = frozen_manifest(args.root)
    if args.reviewer_1 is None and args.reviewer_2 is None and args.adjudicated is None:
        status = readiness(args.root, manifest)
        jsonfile(args.output / 'review_readiness.json', status)
        print(json.dumps(status, indent=2))
        return
    if args.reviewer_1 is None or args.reviewer_2 is None:
        parser.error('Both original, completed reviewer worksheets are required')
    prepared = prepare(manifest, args.reviewer_1, args.reviewer_2)
    if args.adjudicated is None:
        tsv(args.output / 'reference_for_adjudication.tsv', REFERENCE_FIELDS, prepared)
        print(f'{sum(row["adjudication_status"] == "pending" for row in prepared)} decisions require adjudication')
        return
    reference = approved_references(prepared, args.adjudicated)
    report, disagreements = score(manifest, reference, *frozen_predictions(args.root, manifest))
    jsonfile(args.output / 'adjudicated_scores.json', report)
    tsv(args.output / 'adjudicated_disagreements.tsv', ['case_id', 'accession', 'stratum', 'endpoint', 'scout', 'baseline', 'reference', 'outcome', 'evidence'], disagreements)


if __name__ == '__main__':
    main()
