"""Verify project separation, freeze the panel, and archive native SRA responses."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import threading
import time
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

from collect import ACCESSION, EXPERIMENT, PROJECT, SOURCE_EXCLUSION, STUDY, atomic, download, jsonfile, stable, tsv


EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
RUN_OR_EXPERIMENT = re.compile(r'[SED]R[RX]\d+$')
TARGETS = dict.fromkeys(('single_cell', 'single_nucleus', 'small_rna', 'targeted', 'ribosome', 'rna_ip', 'long_read'), 30)
TARGETS['bulk'] = 1000
MANIFEST_FIELDS = ('case_id', 'accession', 'bioproject', 'sra_study', 'biosample', 'tax_id', 'organism',
                   'discovery_stratum', 'screening_priority', 'ena_query', 'experiment_first_public', 'title',
                   'library_strategy', 'library_source', 'library_selection', 'library_layout', 'run_count')
START_LOCK = threading.Lock()
LAST_START = 0.0


def batch(values, size):
    for start in range(0, len(values), size):
        yield values[start:start + size]


def ncbi(cache, endpoint, key, **fields):
    global LAST_START
    path = cache / f'{endpoint}_{key}.gz'
    if path.exists():
        return gzip.decompress(path.read_bytes())
    with START_LOCK:
        time.sleep(max(0, 0.42 - (time.monotonic() - LAST_START)))
        LAST_START = time.monotonic()
    data = download(f'{EUTILS}/{endpoint}.fcgi', dict(fields, db='sra', tool='RNASeqScoutBenchmark',
                                                   email=os.environ['NCBI_EMAIL']), timeout=55)
    atomic(path, gzip.compress(data, mtime=0))
    return data


def packages(cache, accessions):
    key = hashlib.sha256(','.join(accessions).encode()).hexdigest()[:16]
    try:
        payload = ncbi(cache, 'efetch', key, retmode='xml', id=','.join(accessions))
    except RuntimeError as exc:
        if 'HTTP 400' in str(exc) and 'ID list is empty' in str(exc):
            return []
        raise
    root = ET.fromstring(payload)
    if root.tag != 'EXPERIMENT_PACKAGE_SET':
        raise ValueError(f'Unexpected SRA EFetch response: {root.tag}')
    return root.findall('EXPERIMENT_PACKAGE')


def text(node, *paths):
    return next((value for path in paths if (value := (node.findtext(path) or '').strip())), '')


def links(package):
    experiment = package.find('EXPERIMENT')
    if experiment is None:
        return '', '', ''
    study = package.find('STUDY')
    study_ref = experiment.find('STUDY_REF')
    study_id = next((node.get('accession', '') for node in (study_ref, study)
                     if node is not None and STUDY.fullmatch(node.get('accession', ''))), '')
    project = next((value for node in (study_ref, study) if node is not None
                    for link in node.iter('EXTERNAL_ID') if PROJECT.fullmatch(value := (link.text or '').strip())), '')
    if not project and study is not None:
        project = next((value for link in study.iter('ID') if PROJECT.fullmatch(value := (link.text or '').strip())), '')
    return experiment.get('accession', ''), project, study_id


def crosswalk(root):
    audit = root / 'audit'
    output = audit / 'prior_crosswalk.json'
    if output.exists():
        return json.loads(output.read_text(encoding='utf-8'))
    origin = (audit / 'prior_accessions.txt').read_text(encoding='utf-8').splitlines()
    requested = sorted(value for value in origin if RUN_OR_EXPERIMENT.fullmatch(value))
    project_ids, study_ids, resolved_ids = set(), set(), set()
    cache = audit / 'prior_ncbi'

    def link_batch(ids):
        matched, projects, studies = set(), set(), set()
        wanted = set(ids)
        for package in packages(cache, ids):
            accession, project, study = links(package)
            exact = wanted & ({accession} | {node.get('accession', '') for node in package.findall('RUN_SET/RUN')})
            if exact and (project or study):
                matched.update(exact)
                projects.update([project] if project else [])
                studies.update([study] if study else [])
        return matched, projects, studies

    with ThreadPoolExecutor(max_workers=4) as pool:
        for number, (matched, projects, studies) in enumerate(pool.map(link_batch, batch(requested, 100)), 1):
            resolved_ids.update(matched)
            project_ids.update(projects)
            study_ids.update(studies)
            if number % 10 == 0:
                print(f'Prior crosswalk: {number} batches, {len(resolved_ids)} IDs linked', flush=True)
    result = {'requested': len(requested), 'resolved': len(resolved_ids),
              'resolved_by_prefix': Counter(value[:3] for value in resolved_ids),
              'unresolved_by_prefix': Counter(value[:3] for value in set(requested) - resolved_ids),
              'unresolved_accessions': sorted(set(requested) - resolved_ids),
              'projects': sorted(project_ids), 'studies': sorted(study_ids)}
    jsonfile(output, result)
    print(f'Prior crosswalk: {result["resolved"]}/{result["requested"]} linked to {len(project_ids)} projects', flush=True)
    return result


def source_record(package):
    experiment, project, study = links(package)
    exp = package.find('EXPERIMENT')
    sample = package.find('SAMPLE')
    library = exp.find('DESIGN/LIBRARY_DESCRIPTOR')
    if library is None:
        return {}
    sample_ids = [] if sample is None else [str(node.text or '') for node in sample.findall('IDENTIFIERS/EXTERNAL_ID')]
    biosample = next((value for value in sample_ids if re.fullmatch(r'SAM(?:N|EA|D)\d+', value)), '')
    if not biosample:
        biosample = text(exp, 'DESIGN/SAMPLE_DESCRIPTOR/IDENTIFIERS/EXTERNAL_ID')
    return {'accession': experiment, 'bioproject': project, 'sra_study': study,
            'biosample': biosample, 'title': text(exp, 'TITLE'),
            'study_title': text(package, 'STUDY/DESCRIPTOR/STUDY_TITLE'),
            'study_abstract': text(package, 'STUDY/DESCRIPTOR/STUDY_ABSTRACT', 'STUDY/DESCRIPTOR/STUDY_DESCRIPTION'),
            'design_description': text(exp, 'DESIGN/DESIGN_DESCRIPTION'),
            'construction_protocol': text(library, 'LIBRARY_CONSTRUCTION_PROTOCOL'),
            'library_strategy': text(library, 'LIBRARY_STRATEGY'), 'library_source': text(library, 'LIBRARY_SOURCE'),
            'library_selection': text(library, 'LIBRARY_SELECTION'),
            'library_layout': next((child.tag for child in library.findall('LIBRARY_LAYOUT/*')), ''),
            'organism': text(package, 'SAMPLE/SAMPLE_NAME/SCIENTIFIC_NAME'), 'tax_id': text(package, 'SAMPLE/SAMPLE_NAME/TAXON_ID'),
            'sample_title': text(package, 'SAMPLE/TITLE'),
            'sample_attributes': [{'tag': text(item, 'TAG'), 'value': text(item, 'VALUE'), 'units': text(item, 'UNITS')}
                                  for item in package.findall('SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE')],
            'run_accessions': [run.get('accession', '') for run in package.findall('RUN_SET/RUN') if run.get('accession')],
            'study_references': [{'source': text(item, 'DB'), 'id': text(item, 'ID')}
                                 for item in package.findall('STUDY/STUDY_LINKS/STUDY_LINK/XREF_LINK')]}


def queue_by_species(candidates):
    seen = set()
    first, backup = [], []
    for candidate in candidates:
        key = candidate['study_accession']
        (backup if key in seen else first).append(candidate)
        seen.add(key)
    for pass_candidates in (first, backup):
        ranked = defaultdict(deque)
        for item in pass_candidates:
            ranked[item['tax_id']].append(item)
        taxa = sorted(ranked, key=stable)
        while ranked:
            for taxon in taxa:
                if taxon in ranked:
                    yield ranked[taxon].popleft()
                    if not ranked[taxon]:
                        del ranked[taxon]


def sample_panel(root, independent, targets):
    audit = root / 'audit'
    archive = root / 'sources'
    output = root / 'manifest.tsv'
    if output.exists():
        with output.open(encoding='utf-8', newline='') as stream:
            return list(csv.DictReader(stream, delimiter='\t'))
    reserved = set((audit / 'prior_accessions.txt').read_text(encoding='utf-8').splitlines())
    reserved.update(independent['projects'])
    reserved.update(independent['studies'])
    candidates = []
    for name in ('cache_candidates.jsonl.gz', 'candidates.jsonl.gz', 'neighbor_candidates.jsonl.gz'):
        path = audit / name
        if path.exists():
            with gzip.open(path, 'rt', encoding='utf-8') as stream:
                candidates.extend(json.loads(line) for line in stream)
    candidates = sorted(candidates, key=lambda row: (row['stratum'], row['priority'], stable(row['experiment_accession'])))
    candidates = list({(item['experiment_accession'], item['stratum']): item for item in reversed(candidates)}.values())[::-1]
    manifest, evidence, dropped, archive_rows = [], [], [], []
    source_counts = Counter()
    study_titles = set()
    for stratum, target in targets.items():
        queue = queue_by_species(row for row in candidates if row['stratum'] == stratum and
                                not {row['study_accession'], row['secondary_study_accession']} & reserved)
        for subset in batch(list(queue), 45):
            if source_counts[stratum] >= target:
                break
            subset = [row for row in subset if not {row['study_accession'], row['secondary_study_accession'],
                                                    row['experiment_accession']} & reserved]
            if not subset:
                continue
            ids = [row['experiment_accession'] for row in subset]
            by_accession = {links(node)[0]: node for node in packages(audit / 'panel_ncbi', ids)}
            for row in subset:
                if source_counts[stratum] >= target:
                    break
                accession = row['experiment_accession']
                package = by_accession.get(accession)
                if package is None:
                    dropped.append((stratum, accession, 'no_exact_sra_package'))
                    continue
                source = source_record(package)
                if not source or source['bioproject'] != row['study_accession'] or source['sra_study'] != row['secondary_study_accession']:
                    dropped.append((stratum, accession, 'project_or_study_unverified'))
                    continue
                if source['tax_id'] != row['tax_id'] or not source['run_accessions']:
                    dropped.append((stratum, accession, 'organism_conflict_or_no_public_run'))
                    continue
                sra_context = ' '.join(source[key] for key in ('title', 'study_title', 'study_abstract', 'design_description', 'construction_protocol'))
                ids = set(m.group().decode().upper() for m in ACCESSION.finditer(sra_context.encode()))
                ids.update((source['bioproject'], source['sra_study'], source['biosample'], accession, *source['run_accessions']))
                ids.discard('')
                if ids & reserved:
                    dropped.append((stratum, accession, 'prior_or_within_panel_identifier_overlap'))
                    continue
                if SOURCE_EXCLUSION.search(sra_context):
                    dropped.append((stratum, accession, 'outside_population_scope'))
                    continue
                title = ' '.join(re.findall(r'\w+', (source['study_title'] or row['study_title']).lower()))
                if len(title) >= 36 and title in study_titles:
                    dropped.append((stratum, accession, 'matching_study_title'))
                    continue
                if stratum == 'bulk' and (source['library_strategy'].lower() != 'rna-seq' or
                                         source['library_source'].lower() != 'transcriptomic'):
                    dropped.append((stratum, accession, 'sra_bulk_fields_inconsistent_with_candidate'))
                    continue
                case_id = 'RSV-' + stable(accession)[:12].upper()
                manifest.append({key: value for key, value in dict(source, case_id=case_id, discovery_stratum=stratum,
                    screening_priority=row['priority'], ena_query=row['discovery_query'],
                    experiment_first_public=row['first_public'], run_count=len(source['run_accessions'])).items() if key in MANIFEST_FIELDS})
                evidence.append(dict(source, case_id=case_id, ena_library_protocol=row['library_construction_protocol'],
                                     ena_study_title=row['study_title']))
                archive_rows.append(ET.tostring(package, encoding='utf-8'))
                source_counts[stratum] += 1
                reserved.update(ids)
                study_titles.add(title)
            if len(manifest) % 100 < len(subset) or source_counts[stratum] >= target:
                print(f'Source verified {stratum}: {source_counts[stratum]}/{target} ({len(manifest)} total)', flush=True)

    tsv(audit / 'rejected_after_source_lookup.tsv', ['stratum', 'accession', 'reason'],
        (dict(zip(('stratum', 'accession', 'reason'), row)) for row in dropped))
    missing = {key: (source_counts[key], target) for key, target in targets.items() if source_counts[key] != target}
    hard_cases = sum(count for stratum, count in source_counts.items() if stratum != 'bulk')
    hard_strata = sum(count >= 10 for stratum, count in source_counts.items() if stratum != 'bulk')
    if 'bulk' in missing or hard_cases < 120 or hard_strata < 5:
        jsonfile(audit / 'selection_shortfall.json', {'accepted': dict(source_counts), 'shortfalls': missing,
                                                     'rejected': Counter(row[2] for row in dropped)})
        raise ValueError(f'Panel targets unmet: {missing}')
    manifest.sort(key=lambda row: stable(row['accession']))
    assert len({row['bioproject'] for row in manifest}) == len(manifest)
    assert len({row['sra_study'] for row in manifest}) == len(manifest)
    assert len({row['case_id'] for row in manifest}) == len(manifest)
    atomic(archive / 'sra_packages.xml.gz', gzip.compress(b'<EXPERIMENT_PACKAGE_SET>\n' + b'\n'.join(archive_rows) + b'\n</EXPERIMENT_PACKAGE_SET>\n', mtime=0))
    atomic(archive / 'review_evidence.jsonl.gz', gzip.compress(b''.join((json.dumps(row, ensure_ascii=False) + '\n').encode()
                                                                       for row in evidence), mtime=0))
    tsv(output, MANIFEST_FIELDS, manifest)
    jsonfile(audit / 'panel_freeze.json', {'frozen_utc': datetime.now(timezone.utc).isoformat(), 'targets': targets,
        'counts': dict(source_counts), 'near_neighbor_quota_shortfalls': {key: value for key, value in missing.items() if key != 'bulk'},
        'manifest_sha256': hashlib.sha256(output.read_bytes()).hexdigest(),
        'project_overlap_with_prior': 0, 'within_panel_duplicate_projects': 0,
        'prior_crosswalk_unresolved': len(independent['unresolved_accessions']),
        'post_lookup_rejections': Counter(row[2] for row in dropped)})
    return manifest


def summaries(root, manifest):
    filename = root / 'sources' / 'sra_summary.jsonl.gz'
    if filename.exists():
        return
    cache = root / 'audit' / 'summaries_ncbi'

    def fetch(ids):
        key = hashlib.sha256(','.join(ids).encode()).hexdigest()[:16]
        result = json.loads(ncbi(cache, 'esearch', key, retmode='json', retmax=len(ids) * 3,
                                 term=' OR '.join(f'{item}[ACCN]' for item in ids)))
        uids = result['esearchresult']['idlist']
        output = {}
        if uids:
            docsum = ET.fromstring(ncbi(cache, 'esummary', key, retmode='xml', id=','.join(uids)))
            for child in docsum.findall('DocSum'):
                fields = {item.get('Name'): item.text or '' for item in child.findall('Item')}
                if not fields.get('ExpXml'):
                    continue
                node = ET.fromstring(f'<ROOT>{fields["ExpXml"]}</ROOT>')
                experiment = node.find('Experiment')
                accession = experiment.get('acc') if experiment is not None else None
                if accession in ids:
                    if accession in output:
                        raise ValueError(f'Multiple exact SRA summary records for {accession}')
                    output[accession] = {'accession': accession, 'uid': child.findtext('Id', ''),
                                         'ExpXml': fields['ExpXml'], 'Runs': fields.get('Runs', '')}
        return output

    requested = [row['accession'] for row in manifest]
    results = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for index, found in enumerate(pool.map(fetch, batch(requested, 50)), 1):
            results.update(found)
            if index % 5 == 0:
                print(f'NCBI summary snapshot: {len(results)}/{len(requested)} records', flush=True)
    for accession in set(requested) - results.keys():
        results.update(fetch([accession]))
    jsonfile(root / 'audit' / 'sra_summary_coverage.json', {'found': len(results), 'panel_size': len(requested),
             'missing': sorted(set(requested) - results.keys())})
    atomic(filename, gzip.compress(b''.join((json.dumps(results[accession], ensure_ascii=False) + '\n').encode()
                                            for accession in requested if accession in results), mtime=0))
    print(f'NCBI summary snapshot complete: {len(results)}/{len(requested)}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--prior-only', action='store_true')
    args = parser.parse_args()
    if not os.getenv('NCBI_EMAIL'):
        parser.error('Set NCBI_EMAIL before accessing NCBI E-utilities')
    independent = crosswalk(args.root)
    if not args.prior_only:
        manifest = sample_panel(args.root, independent, TARGETS)
        summaries(args.root, manifest)


if __name__ == '__main__':
    main()
