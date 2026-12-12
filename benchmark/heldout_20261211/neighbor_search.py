"""Search NCBI SRA for difficult assay types to supplement ENA discovery."""

import argparse
import os
import gzip
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from collect import PROJECT, STUDY, EXPERIMENT, SPECIES, atomic, candidate_class, jsonfile, stable
from fetch import batch, ncbi, packages, source_record, text


SEARCHES = {
    'single_cell': '("scRNA-seq"[Title] OR "single cell RNA"[Title] OR "single-cell"[Title]) AND "RNA-Seq"[Strategy]',
    'single_nucleus': '("snRNA-seq"[Title] OR "single nucleus"[Title] OR "single nuclei"[Title]) AND "RNA-Seq"[Strategy]',
    'small_rna': '("miRNA-Seq"[Strategy] OR "ncRNA-Seq"[Strategy] OR "small RNA"[Title] OR "piRNA-seq"[Title])',
    'targeted': '("AmpliSeq"[Title] OR "TempO-seq"[Title] OR "targeted RNA"[Title] OR "targeted transcriptomics"[Title])',
    'ribosome': '("Ribo-seq"[Title] OR "ribosome profiling"[Title] OR "ribosome footprints"[Title])',
    'rna_ip': '("CLIP-seq"[Title] OR "RIP-seq"[Title] OR "MeRIP-seq"[Title] OR "eCLIP"[Title])',
    'long_read': '("Iso-Seq"[Title] OR "direct RNA sequencing"[Title] OR "long-read RNA"[Title])',
}
ORGANISMS = ' OR '.join(f'txid{organism}[Organism:exp]' for organism in SPECIES)


def search(root, stratum, query):
    cache = root / 'audit' / 'neighbor_ncbi'
    # Sample several publication periods independently to spread selection across projects.
    all_ids = set()
    queries = []
    for year in (2022, 2023, 2024, 2025, 2026):
        expression = f'({query}) AND ({ORGANISMS}) AND ("{year}/01/01"[PDAT] : "{year}/12/11"[PDAT])'
        data = json.loads(ncbi(cache, 'esearch', f'{stratum}_{year}', term=expression, retmax=5000, retmode='json'))['esearchresult']
        # Choose the same UIDs regardless of ESearch response ordering.
        uids = sorted(set(data['idlist']), key=stable)[:220]
        all_ids.update(uids)
        queries.append({'term': expression, 'total_matches': data['count'], 'ids_returned': len(data['idlist']),
                        'uids_sampled': len(uids), 'query_translation': data.get('querytranslation', '')})
    return stratum, queries, sorted(all_ids, key=stable)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    if not os.getenv('NCBI_EMAIL'):
        parser.error('Set NCBI_EMAIL before using E-utilities')
    audit = args.root / 'audit'
    wanted = set((audit / 'prior_accessions.txt').read_text().splitlines())
    crosswalk = json.loads((audit / 'prior_crosswalk.json').read_text())
    wanted.update(crosswalk['projects'])
    wanted.update(crosswalk['studies'])
    with ThreadPoolExecutor(max_workers=4) as pool:
        queries = dict((name, (query, ids)) for name, query, ids in pool.map(
            lambda item: search(args.root, *item), SEARCHES.items()))
    all_ids = sorted(set().union(*(ids for _, ids in queries.values())), key=stable)
    print(f'NCBI hard-assay search selected {len(all_ids)} candidate UID records across seven assay strata', flush=True)
    results = {}

    def classify(ids):
        found = []
        for package in packages(audit / 'neighbor_ncbi', ids):
            source = source_record(package)
            if not source:
                continue
            accession, project, study = (source[key] for key in ('accession', 'bioproject', 'sra_study'))
            if not (EXPERIMENT.fullmatch(accession) and PROJECT.fullmatch(project) and STUDY.fullmatch(study)):
                continue
            if wanted.intersection({accession, project, study, source['biosample'], *source['run_accessions']}):
                continue
            if source['tax_id'] not in {str(value) for value in SPECIES}:
                continue
            platform = next((child.tag for child in package.findall('EXPERIMENT/PLATFORM/*')), '')
            title = ' '.join((source['title'], source['design_description']))
            case = {'experiment_accession': accession, 'study_accession': project, 'secondary_study_accession': study,
                    'sample_accession': source['biosample'], 'experiment_title': title, 'study_title': source['study_title'],
                    'library_strategy': source['library_strategy'], 'library_source': source['library_source'],
                    'library_selection': source['library_selection'], 'library_layout': source['library_layout'],
                    'instrument_platform': platform, 'scientific_name': source['organism'], 'tax_id': source['tax_id'],
                    'first_public': '', 'library_construction_protocol': source['construction_protocol']}
            outcome = candidate_class(case)
            if outcome and outcome[0] != 'bulk':
                stratum, priority = outcome
                found.append(dict(case, stratum=stratum, priority=priority, discovery_query=f'ncbi_{stratum}'))
        return found

    with ThreadPoolExecutor(max_workers=4) as pool:
        for number, approved in enumerate(pool.map(classify, batch(all_ids, 75)), 1):
            results.update((item['experiment_accession'], item) for item in approved)
            if number % 10 == 0:
                print(f'NCBI hard-assay candidate search read {number} batches, retained {len(results)} candidates', flush=True)
    output = sorted(results.values(), key=lambda row: (row['stratum'], row['priority'], stable(row['experiment_accession'])))
    counts = Counter(stratum for stratum, _ in {(item['stratum'], item['study_accession']) for item in output})
    atomic(audit / 'neighbor_candidates.jsonl.gz', gzip.compress(b''.join(
        (json.dumps(row, ensure_ascii=False) + '\n').encode() for row in output), mtime=0))
    jsonfile(audit / 'neighbor_discovery.json', {'queries': {key: query for key, (query, _) in queries.items()},
        'candidate_counts': counts, 'distinct_queried_uids': len(all_ids)})
    print(f'NCBI near-neighbor candidate projects: {dict(counts)}', flush=True)


if __name__ == '__main__':
    main()
