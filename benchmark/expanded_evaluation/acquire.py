"""Select unused projects from the archived discovery waves. No predictions or annotations are inputs."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'benchmark/heldout_20261211'))
from collect import ACCESSION, EXPERIMENT, PROJECT, STUDY, SOURCE_EXCLUSION, SPECIES, atomic, jsonfile
from fetch import source_record, summaries


def key(text):
    return hashlib.sha256(('scout-expanded-v1|' + text).encode()).hexdigest()


def aliases(r):
    fields = ('title', 'study_title', 'sample_title', 'study_abstract', 'design_description', 'construction_protocol')
    text = ' '.join(str(r.get(k, '')) for k in fields)
    return ({r['accession'], r['bioproject'], r['sra_study'], r['biosample'], *r['run_accessions']}
            | {m[0].decode().upper() for m in ACCESSION.finditer(text.encode())}) - {''}


def study_title(r):
    return ' '.join(re.findall(r'\w+', r['study_title'].casefold()))


def select(benchmark, out):
    dest = out/'sources/review_evidence.jsonl.gz'
    if dest.exists():
        print('Using existing acquisition lock')
        return
    parent = benchmark/'expanded_6050'
    prior = benchmark/'heldout_20261211/audit'
    used = set((prior/'prior_accessions.txt').read_text().splitlines())
    for name in ('prior_crosswalk.json', 'prior_crosswalk_residual.json'):
        obj = json.loads((prior/name).read_text())
        used.update(obj['projects'] + obj['studies'])
    with gzip.open(parent/'sources/review_evidence.jsonl.gz', 'rt') as f:
        old = list(map(json.loads, f))
    titles = set()
    for r in old:
        used.update(aliases(r))
        titles.add(study_title(r))
    for p in (parent/'sources/geo_soft').glob('*.soft.gz'):
        used.add(p.name.split('.')[0])
    if len({r['bioproject'] for r in old}) != 6050:
        raise ValueError("Unexpected archive size")
    # Keep a single experiment per project by identifier hash, irrespective of assay or evidence richness.
    # Take the full discovery waves, including samples lacking an original high-priority search label.
    candidates, audit = {}, Counter()
    taxa = {str(t) for t in SPECIES}
    for i, path in enumerate(sorted((parent/'acquisition/packages').glob('efetch_*.gz'))):
        for package in ET.fromstring(gzip.decompress(path.read_bytes())).findall('EXPERIMENT_PACKAGE'):
            audit['packages'] += 1
            r = source_record(package)
            if not r or not (EXPERIMENT.fullmatch(r['accession']) and PROJECT.fullmatch(r['bioproject'])
                             and STUDY.fullmatch(r['sra_study']) and r['run_accessions'] and r['tax_id'] in taxa):
                audit['ineligible_ids_or_taxon'] += 1
                continue
            source = r['library_source'].upper()
            strategy = r['library_strategy'].upper().replace('-', '_')
            if ('TRANSCRIPTOMIC' not in source and strategy not in
                {'RNA_SEQ', 'MIRNA_SEQ', 'NCRNA_SEQ', 'SMRNA_SEQ', 'RIP_SEQ', 'RIBO_SEQ', 'CLIP_SEQ', 'ISO_SEQ'}):
                audit['outside_rna_frame'] += 1
                continue
            if r['bioproject'] in used or r['sra_study'] in used:
                audit['prior_project_or_study'] += 1
                continue
            text = ' '.join(r[k] for k in ('title','study_title','study_abstract','design_description','construction_protocol'))
            if SOURCE_EXCLUSION.search(text):
                audit['original_protocol_exclusion'] += 1
                continue
            if aliases(r) & used or (len(study_title(r)) >= 36 and study_title(r) in titles):
                audit['other_prior_overlap'] += 1
                continue
            account = candidates.get(r['bioproject'])
            if not account or key(r['accession']) < key(account['accession']):
                candidates[r['bioproject']] = r
        if i % 100 == 0:
            print(i, 'batches processed', len(candidates), 'projects so far', flush=True)
    selected = []
    for r in sorted(candidates.values(), key=lambda r:key(r['bioproject'])):
        name = study_title(r)
        if aliases(r) & used or (len(name) >= 36 and name in titles):
            audit['duplicate_across_candidates'] += 1
            continue
        used.update(aliases(r))
        titles.add(name)
        selected.append(r)
    if not selected:
        raise ValueError('Missing acquisition packages or no eligible experiments')
    audit.update(distinct_candidates=len(candidates), selected=len(selected))
    data = b''.join((json.dumps(r,ensure_ascii=False)+'\n').encode() for r in selected)
    atomic(dest, gzip.compress(data,mtime=0))
    jsonfile(out/'acquisition.json', {'counts':audit, 'selection':'v1, one experiment per project by identifier hash',
            'sha256':hashlib.sha256(dest.read_bytes()).hexdigest()})
    print('Selection:',dict(audit),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('benchmark', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--summaries', action='store_true')
    args = parser.parse_args()
    select(args.benchmark, args.out)
    if args.summaries:
        with gzip.open(args.out/'sources/review_evidence.jsonl.gz', 'rt') as f:
            rows = list(map(json.loads, f))
        summaries(args.out,rows)


if __name__ == '__main__':
    main()
