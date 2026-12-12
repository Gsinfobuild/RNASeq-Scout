"""Recover parent project links for historical IDs that direct EFetch missed."""

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from collect import jsonfile
from fetch import batch, links, ncbi, packages
from run import read_tsv


def resolve(root):
    audit = root / 'audit'
    primary = json.loads((audit / 'prior_crosswalk.json').read_text())
    cache = audit / 'prior_residual_ncbi'
    earlier_results = primary['unresolved_accessions']

    def recover(group):
        key = hashlib.sha256(','.join(group).encode()).hexdigest()[:16]
        query = ' OR '.join(f'{accession}[ACCN]' for accession in group)
        result = json.loads(ncbi(cache, 'esearch', key, retmode='json', retmax=len(group) * 3, term=query))
        uids = result['esearchresult']['idlist']
        hits, projects, studies = set(), set(), set()
        wanted = set(group)
        for package in packages(cache, uids) if uids else []:
            exp, project, study = links(package)
            exact = wanted & ({exp} | {node.get('accession', '') for node in package.findall('RUN_SET/RUN')})
            if exact and (project or study):
                hits.update(exact)
                if project:
                    projects.add(project)
                if study:
                    studies.add(study)
        return hits, projects, studies

    found, projects, studies = set(), set(), set()
    with ThreadPoolExecutor(max_workers=2) as pool:
        for number, (accessions, parents, sra_studies) in enumerate(pool.map(recover, batch(earlier_results, 65)), 1):
            found.update(accessions)
            projects.update(parents)
            studies.update(sra_studies)
            if number % 10 == 0:
                print(f'Exact prior lookup: {len(found)} additional links after {number} batches', flush=True)
    manifest_path = root / 'manifest.tsv'
    overlaps = []
    if manifest_path.exists():
        overlaps = [row['accession'] for row in read_tsv(manifest_path)
                    if row['bioproject'] in projects or row['sra_study'] in studies]
    result = {'requested': len(earlier_results), 'resolved': len(found),
              'previously_resolved': primary['resolved'], 'historical_total': primary['requested'],
              'unresolved_accessions': sorted(set(earlier_results) - found),
              'projects': sorted(projects), 'studies': sorted(studies), 'frozen_panel_overlaps': overlaps}
    jsonfile(audit / 'prior_crosswalk_residual.json', result)
    print(f'Exact prior lookup: {len(found)}/{len(earlier_results)} additional parent links, {len(overlaps)} panel overlaps', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    args = parser.parse_args()
    if resolve(args.root)['frozen_panel_overlaps']:
        raise SystemExit(1)
