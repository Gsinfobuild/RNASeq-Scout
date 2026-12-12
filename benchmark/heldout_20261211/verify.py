"""Check panel provenance, run completeness, and reviewer packet blinding."""

import argparse
import csv
import hashlib
import io
import json
import zipfile
from collections import Counter
from pathlib import Path

from collect import jsonfile
from review import REVIEW_FIELDS
from run import read_tsv


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(root):
    audit = root / 'audit'
    manifest_path = root / 'manifest.tsv'
    manifest = read_tsv(manifest_path)
    freeze = json.loads((audit / 'panel_freeze.json').read_text())
    summary = json.loads((root / 'predictions' / 'run_summary.json').read_text())
    accessions = {row['accession'] for row in manifest}
    cases = {row['case_id']: row['accession'] for row in manifest}
    counts = Counter(row['discovery_stratum'] for row in manifest)
    assert counts['bulk'] == 1000
    assert len(manifest) == len(accessions) == len(cases) == summary['n']
    assert len({row['bioproject'] for row in manifest}) == len({row['sra_study'] for row in manifest}) == len(manifest)
    assert digest(manifest_path) == freeze['manifest_sha256'] == summary['manifest_sha256']
    assert counts == freeze['counts']

    known = set((audit / 'prior_accessions.txt').read_text().splitlines())
    crosswalk = json.loads((audit / 'prior_crosswalk.json').read_text())
    known.update(crosswalk['projects'])
    known.update(crosswalk['studies'])
    residual = json.loads((audit / 'prior_crosswalk_residual.json').read_text())
    known.update(residual['projects'])
    known.update(residual['studies'])
    assert not any({row[key] for key in ('accession', 'bioproject', 'sra_study', 'biosample')} & known for row in manifest)

    common = {'modality_group', 'bulk_compatibility'}
    for name, endpoints in [('scout.tsv', common | {'bulk_suitability'}), ('structured_baseline.tsv', common)]:
        rows = read_tsv(root / 'predictions' / name)
        expected = {(accession, endpoint) for accession in accessions for endpoint in endpoints}
        assert len(rows) == len(expected)
        assert {(row['accession'], row['endpoint']) for row in rows} == expected
        assert all(row['prediction'] for row in rows)
    for name, expected in summary['prediction_files_sha256'].items():
        assert digest(root / 'predictions' / name) == expected

    packet_report = json.loads((audit / 'review_packets.json').read_text())
    for name, expected in packet_report['zip_sha256'].items():
        path = root / 'reviewers' / name
        assert digest(path) == expected
        with zipfile.ZipFile(path) as archive:
            assert archive.testzip() is None
            assert set(archive.namelist()) == {'REVIEWER_INSTRUCTIONS.md', 'review_worksheet.tsv'} | {f'evidence/{case}.txt' for case in cases}
            worksheet = list(csv.DictReader(io.StringIO(archive.read('review_worksheet.tsv').decode()), delimiter='\t'))
            assert len(worksheet) == len(cases)
            assert {row['case_id']: row['accession'] for row in worksheet} == cases
            assert all(not row[key] for row in worksheet for key in REVIEW_FIELDS[5:])
    adjudication = read_tsv(root / 'adjudication_template.tsv')
    assert len(adjudication) == 3 * len(cases)
    assert all(not row['reference'] and row['adjudication_status'] == 'pending' for row in adjudication)

    result = {'verified_cases': len(manifest), 'distinct_bioprojects': len(manifest), 'counts': dict(counts),
              'near_neighbors_with_generic_rna_seq_strategy': sum(row['discovery_stratum'] != 'bulk' and
                  row['library_strategy'].lower() == 'rna-seq' for row in manifest),
              'organisms': dict(Counter(row['organism'] for row in manifest)),
              'blind_packets_verified': len(packet_report['zip_sha256']),
              'prior_run_experiment_ids_resolved': residual['previously_resolved'] + residual['resolved'],
              'prior_run_experiment_ids_without_parent_link': len(residual['unresolved_accessions']),
              'adjudication_status': 'all pending', 'sha256': {path: digest(root / path) for path in
                  ('manifest.tsv', 'sources/sra_packages.xml.gz', 'sources/sra_summary.jsonl.gz',
                   'predictions/scout.tsv', 'predictions/structured_baseline.tsv')}}
    jsonfile(audit / 'verification.json', result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.root), indent=2))
