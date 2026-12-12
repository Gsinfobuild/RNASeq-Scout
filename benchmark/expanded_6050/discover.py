"""Discover additional SRA projects in fixed date slices and cache source packages."""

import argparse
import gzip
import json
import os
import re
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


def acquire(prior, output, wave):
    sys.path.insert(0, str(prior.resolve()))
    from collect import (ACCESSION, EXPERIMENT, PROJECT, SOURCE_EXCLUSION, SPECIES, STUDY,
                         atomic, candidate_class, jsonfile, stable)
    from fetch import batch, ncbi, packages, source_record

    out = output / 'acquisition'
    archive = prior / 'audit'
    old = set((archive / 'prior_accessions.txt').read_text().splitlines())
    for name in ('prior_crosswalk.json', 'prior_crosswalk_residual.json'):
        record = json.loads((archive / name).read_text())
        old.update(record['projects'] + record['studies'])
    target_markers = re.compile(r'\b(?:TCR|BCR|VDJ|V\(D\)J|immune repertoire|fusion panel|amplicon|AmpliSeq|TempO[- ]?Seq|targeted transcriptom|targeted RNA|RNA panel)\b', re.I)
    broad = '"RNA-Seq"[Strategy] AND "TRANSCRIPTOMIC"[Source] AND illumina[Platform]'
    species = ' OR '.join(f'txid{taxid}[Organism]' for taxid in SPECIES)
    near = {
        'cell': '("scRNA-seq"[Title] OR "single-cell RNA"[Title] OR "single cell transcriptome"[Title]) AND "RNA-Seq"[Strategy]',
        'nucleus': '("snRNA-seq"[Title] OR "single nucleus"[Title] OR "single nuclei"[Title]) AND "RNA-Seq"[Strategy]',
        'small': '"miRNA-Seq"[Strategy] OR "ncRNA-Seq"[Strategy] OR "small RNA"[Title] OR "piRNA-seq"[Title]',
        'targeted': '"AmpliSeq"[Title] OR "TempO-Seq"[Title] OR "targeted RNA"[Title] OR "RNA panel"[Title] OR (("AMPLICON"[Strategy] OR "Targeted-Capture"[Strategy]) AND "TRANSCRIPTOMIC"[Source])',
        'ribosome': '"Ribo-seq"[Title] OR "ribosome profiling"[Title] OR "ribosome footprints"[Title]',
        'ip': '"CLIP-seq"[Title] OR "RIP-seq"[Title] OR "MeRIP-seq"[Title] OR "eCLIP"[Title]',
        'long': '"Iso-Seq"[Title] OR "direct RNA sequencing"[Title] OR "long-read RNA"[Title]',
    }
    windows = {1:('2022','2023','2024','2025','2026'),
               2:('2017','2018','2019','2020','2021'),
               3:('2013','2014','2015','2016')}[wave]
    jobs = []
    for y in windows:
        end = f'{y}/12/11' if y == '2026' else f'{y}/12/31'
        for taxid in SPECIES:
            # Split the largest archives to limit the effect of high-volume projects.
            slices = [(f'{y}/01/01', f'{y}/06/30'), (f'{y}/07/01', end)] if taxid in (3702, 9606, 10090) else [(f'{y}/01/01', end)]
            for i, (lo, hi) in enumerate(slices):
                jobs.append((f'bulk-{taxid}-{y}-{i}', f'({broad}) AND txid{taxid}[Organism] AND ("{lo}"[PDAT]:"{hi}"[PDAT])', 340))
        for label, rule in near.items():
            most = 420 if label == 'targeted' else 160
            jobs.append((f'{label}-{y}', f'({rule}) AND ({species}) AND ("{y}/01/01"[PDAT]:"{end}"[PDAT])', most))

    def search(job):
        name, query, sample = job
        response = json.loads(ncbi(out/'search', 'esearch', name, retmode='json', retmax=6500, term=query))['esearchresult']
        values = sorted(set(response['idlist']), key=lambda uid: stable(f'expanded|{uid}'))[:sample]
        return name, values, dict(query=query, matches=int(response['count']), returned=len(response['idlist']), sampled=len(values))

    uid_sources = {}
    search_log = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        pending = {pool.submit(search, item): item for item in jobs}
        for future in as_completed(pending):
            try:
                name, values, log = future.result()
            except (OSError, ValueError, RuntimeError, KeyError) as e:
                name, query, _ = pending[future]
                search_log[name] = dict(query=query, error=str(e))
                continue
            search_log[name] = log
            for uid in values:
                uid_sources.setdefault(uid,set()).add(name)
    jsonfile(out/f'wave_{wave}_search.json', search_log)
    print(f'Wave {wave}: {len(search_log)} queries, {len(uid_sources)} unique sampled records', flush=True)

    def screen(pair):
        import xml.etree.ElementTree as ET
        number, group = pair
        found = []
        cache = out/'packages'
        for package in packages(cache, group):
            r = source_record(package)
            if not r:
                continue
            exp, project, study = [r[key] for key in ('accession','bioproject','sra_study')]
            if not (EXPERIMENT.fullmatch(exp) and PROJECT.fullmatch(project) and STUDY.fullmatch(study)) or not r['run_accessions']:
                continue
            if r['tax_id'] not in {str(x) for x in SPECIES}:
                continue
            context = ' '.join(r[k] for k in ('title','study_title','study_abstract','design_description','construction_protocol'))
            aliases = {exp,project,study,r['biosample'],*r['run_accessions']}
            aliases.update(m.group().decode().upper() for m in ACCESSION.finditer(context.encode()))
            if old.intersection(aliases) or SOURCE_EXCLUSION.search(context):
                continue
            design = f"{r['design_description']} {r['construction_protocol']}"
            c = dict(experiment_title=r['title'], study_title=r['study_title'], library_strategy=r['library_strategy'],
                     library_source=r['library_source'], library_selection=r['library_selection'],
                     library_construction_protocol=design,
                     instrument_platform=next((node.tag for node in package.findall('EXPERIMENT/PLATFORM/*')), ''))
            if r['library_strategy'].casefold() in {'amplicon', 'targeted-capture', 'targeted capture'} and (
                    r['library_source'].upper().startswith('TRANSCRIPTOMIC') and target_markers.search(f"{r['title']} {r['design_description']}")):
                label, rank = 'targeted', 1
            elif target_markers.search(r['title']) and r['library_strategy'].casefold()=='rna-seq' and re.search(r'\b(?:v\(d\)j|vdj|temp[o0][ -]?seq|ampliseq|tcr repertoire|bcr repertoire)\b',r['title'],re.I):
                label, rank = 'targeted', 0
            else:
                result = candidate_class(c)
                if result is None:
                    continue
                label, rank = result
            r['stratum'] = label
            r['priority'] = rank
            r['candidate_archive'] = f'wave_{wave}/chunk_{number:04d}'
            found.append((r, ET.tostring(package, encoding='unicode')))
        return found

    ordered = sorted(uid_sources)
    chunks = list(enumerate(batch(ordered,100)))
    saved = out/f'wave_{wave}'
    saved.mkdir(parents=True,exist_ok=True)
    distinct = set()
    errors = {}
    with ThreadPoolExecutor(max_workers=7) as pool:
        for offset in range(0,len(chunks),25):
            chunk_jobs = {pool.submit(screen, job):job for job in chunks[offset:offset+25]
                          if not (saved/f'chunk_{job[0]:04d}.jsonl.gz').exists()}
            for handle in as_completed(chunk_jobs):
                number, _ = chunk_jobs[handle]
                try:
                    captures = handle.result()
                except (ValueError, OSError, RuntimeError) as e:
                    errors[str(number)] = str(e)
                    continue
                atomic(saved/f'chunk_{number:04d}.jsonl.gz', gzip.compress(b''.join(
                       (json.dumps([r,xml],ensure_ascii=False)+'\n').encode() for r,xml in captures),mtime=0))
                distinct.update((r['stratum'],r['bioproject']) for r,xml in captures)
            print(f'Wave {wave}: {min(offset+25,len(chunks))}/{len(chunks)} source batches; new cached projects {dict(Counter(s for s,_ in distinct))}',flush=True)
    jsonfile(out/f'wave_{wave}_errors.json', errors)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prior',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--wave',type=int,choices=(1,2,3),required=True)
    a=parser.parse_args()
    if not os.environ.get('NCBI_EMAIL'):
        parser.error('Set NCBI_EMAIL before discovery')
    acquire(a.prior,a.output,a.wave)
