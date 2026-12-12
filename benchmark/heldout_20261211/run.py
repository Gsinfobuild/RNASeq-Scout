"""Run frozen RNASeqNavigator.inspect and a structured SRA field comparator."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

from collect import atomic, download, jsonfile, tsv


GEO_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
PREDICTION_FIELDS = ['accession', 'endpoint', 'prediction']
SCOUT_FIELDS = ['case_id', 'accession', 'inspection_success', 'retrieval_error', 'raw_modality', 'workflow_family',
                'compatibility_status', 'classification_confidence', 'raw_suitability', 'suitability_score',
                'selected_workflow', 'modality_rationale', 'suitability_rationale', 'geo_context_status',
                'evidence_json', 'warnings_json']
BASELINE_FIELDS = ['case_id', 'accession', 'library_strategy', 'library_source', 'library_selection', 'matched_rule']
SPECIALIZED = {'RIBO_SEQ', 'RIBOSOME_PROFILING', 'RIP_SEQ', 'CLIP_SEQ', 'ECLIP', 'CAGE', 'CAGE_SEQ', 'TSS_SEQ', 'ISO_SEQ'}
NON_RNA = {'AMPLICON', 'WGS', 'WGA', 'WXS', 'CHIP_SEQ', 'ATAC_SEQ', 'BISULFITE_SEQ', 'HI_C', 'MNASE_SEQ', 'DNASE_HYPERSENSITIVITY'}
SMALL_RNA = {'MIRNA_SEQ', 'NCRNA_SEQ', 'SMALL_RNA', 'SMALL_RNA_SEQ', 'PIRNA_SEQ'}


def read_tsv(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def read_jsonl(path):
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        return [json.loads(line) for line in stream]


def token(text):
    return re.sub(r'[^A-Z0-9]+', '_', text.upper()).strip('_')


def structured_baseline(fields):
    strategy, source, selection = map(token, fields)
    if strategy in SMALL_RNA:
        return 'small_or_noncoding_rna', 'incompatible', 'dedicated_small_or_noncoding_strategy'
    if strategy in SPECIALIZED:
        return 'other_specialized_rna', 'incompatible', 'dedicated_specialized_strategy'
    if strategy in NON_RNA:
        if strategy == 'AMPLICON' and source.startswith('TRANSCRIPTOMIC'):
            return 'other_specialized_rna', 'incompatible', 'transcriptomic_amplicon'
        return 'other_assay', 'incompatible', 'non_bulk_strategy'
    if strategy == 'RNA_SEQ':
        if source == 'TRANSCRIPTOMIC_SINGLE_CELL':
            return 'cell_resolved_rna', 'incompatible', 'explicit_single_cell_source'
        if source != 'TRANSCRIPTOMIC':
            return 'unresolved', 'uncertain', 'missing_or_conflicting_rna_source'
        if selection in {'HYBRID_SELECTION', 'HYBRID_CAPTURE', 'TARGETED_CAPTURE', 'TARGETED_ENRICHMENT'}:
            return 'other_specialized_rna', 'incompatible', 'targeted_rna_selection'
        if selection in {'SIZE_FRACTIONATION', 'SIZE_SELECTION'}:
            return 'unresolved', 'uncertain', 'ambiguous_size_selection'
        return 'bulk_rna', 'compatible', 'rna_seq_and_transcriptomic_source'
    return 'unresolved', 'uncertain', 'strategy_not_resolved'


def scout_group(modality):
    label = token(modality.modality)
    if label in {'SINGLE_CELL_RNA_SEQ', 'SINGLE_NUCLEUS_RNA_SEQ'}:
        return 'cell_resolved_rna'
    if label == 'RNA_SEQ' and modality.rna_seq_compatible is True:
        return 'bulk_rna'
    if any(phrase in label for phrase in ('SMALL_RNA', 'NON_CODING_RNA', 'MIRNA', 'PIRNA', 'NCRNA')):
        return 'small_or_noncoding_rna'
    if modality.workflow_family == 'specialized_rna':
        return 'other_specialized_rna'
    if modality.workflow_family == 'amplicon' and token(modality.library_source).startswith('TRANSCRIPTOMIC'):
        return 'other_specialized_rna'
    if modality.rna_seq_compatible is False and modality.compatibility_status == 'Not compatible':
        return 'other_assay'
    return 'unresolved'


def compatibility(modality):
    if modality.rna_seq_compatible is True:
        return 'compatible'
    if modality.compatibility_status in {'Specialized workflow', 'Not compatible'}:
        return 'incompatible'
    return 'uncertain'


def suitability(scout_suitability, compatible):
    if compatible != 'compatible':
        return 'out_of_scope' if compatible == 'incompatible' else 'uncertain'
    return {'Suitable': 'suitable', 'Potentially suitable': 'potentially_suitable',
            'Insufficient information': 'insufficient_information'}.get(scout_suitability.overall, 'uncertain')


def fields_from_summary(record):
    root = ET.fromstring(f'<ROOT>{record["ExpXml"]}</ROOT>')
    library = root.find('Library_descriptor')
    fields = [str(library.findtext(name, '')).strip() if library is not None else ''
              for name in ('LIBRARY_STRATEGY', 'LIBRARY_SOURCE', 'LIBRARY_SELECTION')]
    title = root.findtext('Summary/Title') or root.findtext('Title') or root.findtext('Experiment/Title') or ''
    return fields, title


def geo_snapshot(root, summaries, navigator):
    directory = root / 'sources' / 'geo_soft'
    cache = root / 'audit' / 'geo'
    status_path = cache / 'coverage.json'
    if status_path.exists():
        return json.loads(status_path.read_text(encoding='utf-8'))
    names = {match.group().upper() for record in summaries.values()
             if (match := re.search(r'\bGSM\d+\b', fields_from_summary(record)[1], re.I))}

    def collect(accession):
        path = directory / f'{accession}.soft.gz'
        kind = 'Series' if accession.startswith('GSE') else 'Sample'
        if path.exists():
            return accession, gzip.decompress(path.read_bytes()).decode(), ''
        try:
            data = download(GEO_URL, {'acc': accession, 'targ': 'self', 'view': 'full', 'form': 'text'}, timeout=14)
            raw = data.decode('utf-8-sig').strip()
            identities = re.findall(rf'^!{kind}_geo_accession\s*=\s*(\S+)', raw, re.M)
            if accession not in identities:
                return accession, '', 'GEO text did not identify the accession'
            atomic(path, gzip.compress(raw.encode(), mtime=0))
            return accession, raw, ''
        except (OSError, RuntimeError, UnicodeError) as exc:
            return accession, '', f'{type(exc).__name__}: {exc}'

    def collect_set(accessions):
        found, errors = {}, {}
        with ThreadPoolExecutor(max_workers=5) as pool:
            for index, (accession, raw, error) in enumerate(pool.map(collect, sorted(accessions)), 1):
                if error:
                    errors[accession] = error
                else:
                    found[accession] = raw
                if index % 100 == 0 or index == len(accessions):
                    print(f'GEO archive: {index}/{len(accessions)} attempted, {len(found)} saved', flush=True)
        return found, errors

    samples, sample_errors = collect_set(names)
    series_ids = set()
    for accession, sample in samples.items():
        try:
            geo = navigator.discovery.geo_parser.parse(sample)
            series = str(geo.study.accession).upper()
            if re.fullmatch(r'GSE\d+', series):
                series_ids.add(series)
        except (AttributeError, ValueError) as exc:
            sample_errors[accession] = f'GEO parser: {type(exc).__name__}: {exc}'
    series, series_errors = collect_set(series_ids)
    status = {'gsm_requested': len(names), 'gsm_archived': len(samples), 'gse_requested': len(series_ids),
              'gse_archived': len(series), 'errors': sample_errors | series_errors}
    jsonfile(status_path, status)
    return status


def package_digest(repo):
    digest = hashlib.sha256()
    for path in sorted((repo / 'rnaseq_nav').rglob('*.py')):
        digest.update(path.relative_to(repo).as_posix().encode() + b'\0')
        digest.update(path.read_bytes().replace(b'\r\n', b'\n') + b'\0')
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--scout', required=True, type=Path)
    args = parser.parse_args()
    root, repo = args.root.resolve(), args.scout.resolve()
    predictions = root / 'predictions'
    if (predictions / 'run_summary.json').exists():
        parser.error('The frozen run already exists')
    manifest_path = root / 'manifest.tsv'
    frozen = json.loads((root / 'audit' / 'panel_freeze.json').read_text(encoding='utf-8'))
    if hashlib.sha256(manifest_path.read_bytes()).hexdigest() != frozen['manifest_sha256']:
        parser.error('Manifest has changed since the panel freeze')
    package_sha256 = package_digest(repo)
    commit = subprocess.check_output(['git', '-C', str(repo), 'rev-parse', 'HEAD'], text=True).strip()
    production_diff = subprocess.check_output(['git', '-C', str(repo), 'status', '--porcelain', '--', 'rnaseq_nav'], text=True)
    if production_diff.strip():
        parser.error('Run the benchmark against a clean production package checkout')
    sys.path.insert(0, str(repo))
    from rnaseq_nav.evidence import source_enrichment
    from rnaseq_nav.navigator import RNASeqNavigator

    manifest = read_tsv(manifest_path)
    summaries = {row['accession']: row for row in read_jsonl(root / 'sources' / 'sra_summary.jsonl.gz')}
    navigator = RNASeqNavigator(email=os.environ.get('NCBI_EMAIL'))
    geo_status = geo_snapshot(root, summaries, navigator)

    def sra_from_snapshot(accession):
        return [summaries[accession]]

    def geo_from_snapshot(accession):
        path = root / 'sources' / 'geo_soft' / f'{accession}.soft.gz'
        if not path.exists():
            raise RuntimeError(f'No frozen GEO record for {accession}')
        return gzip.decompress(path.read_bytes()).decode()

    def publication_from_snapshot(accession, **_kwargs):
        return source_enrichment.SourceAwareEvidence(accession=accession, retrieval_status='Outside frozen endpoint acquisition')

    scout_preds, baseline_preds, scout_details, baseline_details = [], [], [], []
    counts = Counter()
    agreement = Counter()
    with (patch.object(navigator.discovery.client, 'fetch', side_effect=sra_from_snapshot),
          patch.object(navigator.discovery.geo_client, 'fetch', side_effect=geo_from_snapshot),
          patch.object(source_enrichment, 'enrich_source_evidence', side_effect=publication_from_snapshot)):
        for row in manifest:
            case_id, accession = (row[key] for key in ('case_id', 'accession'))
            source = summaries.get(accession)
            fields, _title = fields_from_summary(source) if source else (['', '', ''], '')
            base_modality, base_compatible, rule = structured_baseline(fields) if source else (
                'retrieval_failed', 'retrieval_failed', 'no_frozen_summary')
            baseline_details.append(dict(zip(BASELINE_FIELDS, [case_id, accession, *fields, rule])))
            result = navigator.inspect(accession)
            detail = dict.fromkeys(SCOUT_FIELDS, '')
            detail.update(case_id=case_id, accession=accession, inspection_success=result.success,
                          retrieval_error=result.error or '')
            insight = result.modality_insight
            if result.success and insight is not None and result.suitability_insight is not None:
                observed_suitability = result.suitability_insight
                scout_modality = scout_group(insight)
                scout_compatible = compatibility(insight)
                scout_suitability = suitability(observed_suitability, scout_compatible)
                contexts = getattr(result.metadata, 'assay_context_evidence', []) or []
                geo_state = ('verified' if any(item.get('relationship_verified') for item in contexts) else 'unverified') if contexts else (
                    'unavailable' if re.search(r'\bGSM\d+\b', _title, re.I) else 'not_linked_by_title')
                detail.update(raw_modality=insight.modality, workflow_family=insight.workflow_family,
                              compatibility_status=insight.compatibility_status,
                              classification_confidence=insight.classification_confidence, raw_suitability=observed_suitability.overall,
                              suitability_score=observed_suitability.score, selected_workflow=getattr(result.analysis_plan, 'workflow', ''),
                              modality_rationale=insight.rationale, suitability_rationale=observed_suitability.rationale,
                              geo_context_status=geo_state, evidence_json=json.dumps(insight.observed_evidence, ensure_ascii=False),
                              warnings_json=json.dumps([*insight.warnings, *result.retrieval_warnings], ensure_ascii=False))
                counts['Scout inspections succeeded'] += 1
            else:
                scout_modality = scout_compatible = scout_suitability = 'retrieval_failed'
                counts['Scout inspection failures'] += 1
            scout_details.append(detail)
            for endpoint, prediction in [('modality_group', scout_modality), ('bulk_compatibility', scout_compatible),
                                         ('bulk_suitability', scout_suitability)]:
                scout_preds.append(dict(zip(PREDICTION_FIELDS, [accession, endpoint, prediction])))
            for endpoint, prediction, scout in [('modality_group', base_modality, scout_modality),
                                                ('bulk_compatibility', base_compatible, scout_compatible)]:
                baseline_preds.append(dict(zip(PREDICTION_FIELDS, [accession, endpoint, prediction])))
                agreement[(row['discovery_stratum'], endpoint, 'agree' if prediction == scout else 'differ')] += 1

    tsv(predictions / 'scout.tsv', PREDICTION_FIELDS, scout_preds)
    tsv(predictions / 'structured_baseline.tsv', PREDICTION_FIELDS, baseline_preds)
    tsv(predictions / 'scout_details.tsv', SCOUT_FIELDS, scout_details)
    tsv(predictions / 'structured_details.tsv', BASELINE_FIELDS, baseline_details)
    tsv(predictions / 'paired_disagreement.tsv', ['stratum', 'endpoint', 'status', 'cases'],
        (dict(zip(('stratum', 'endpoint', 'status', 'cases'), (*key, count))) for key, count in sorted(agreement.items())))
    if package_digest(repo) != package_sha256:
        raise RuntimeError('Scout source changed during replay')
    files = {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(predictions.glob('*.tsv'))}
    jsonfile(predictions / 'run_summary.json', {'scout_commit': commit, 'package_sha256': package_sha256,
        'manifest_sha256': frozen['manifest_sha256'], 'n': len(manifest), 'sra_summaries': len(summaries),
        'geo': {k: v for k, v in geo_status.items() if k != 'errors'}, 'status_counts': counts,
        'prediction_files_sha256': files, 'scout_prediction_rows': len(scout_preds),
        'baseline_prediction_rows': len(baseline_preds),
        'shared_endpoint_disagreements': {endpoint: sum(count for (_, metric, status), count in agreement.items()
                                if metric == endpoint and status == 'differ') for endpoint in ('modality_group', 'bulk_compatibility')},
        'structured_fields': ['LIBRARY_STRATEGY', 'LIBRARY_SOURCE', 'LIBRARY_SELECTION']})
    print(f'Frozen replay completed for {len(manifest)} cases: {dict(counts)}', flush=True)


if __name__ == '__main__':
    main()
