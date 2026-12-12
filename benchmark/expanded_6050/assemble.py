"""Add verified projects to the already-frozen 1,210-project panel."""

import argparse
import gzip
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path


def title_key(title):
    return ' '.join(re.findall(r'\w+', title.casefold()))


def round_robin(records, order):
    by_taxon = defaultdict(deque)
    for record in records:
        by_taxon[record['tax_id']].append(record)
    taxa = sorted(by_taxon, key=order)
    while by_taxon:
        for taxon in taxa:
            if taxon in by_taxon:
                yield by_taxon[taxon].popleft()
                if not by_taxon[taxon]:
                    del by_taxon[taxon]


def build(prior, output, counts_only):
    sys.path.insert(0, str(prior.resolve()))
    from collect import ACCESSION, atomic, jsonfile, stable, tsv
    from fetch import MANIFEST_FIELDS
    from run import read_tsv, read_jsonl

    manifest = output / 'manifest.tsv'
    if manifest.exists():
        print('Expanded manifest already frozen', flush=True)
        return
    original = read_tsv(prior/'manifest.tsv')
    original_evidence = read_jsonl(prior/'sources/review_evidence.jsonl.gz')
    assert len(original)==len(original_evidence)==1210
    old_ids = set((prior/'audit/prior_accessions.txt').read_text(encoding='utf-8').splitlines())
    for name in ('prior_crosswalk.json', 'prior_crosswalk_residual.json'):
        record=json.loads((prior/'audit'/name).read_text(encoding='utf-8'))
        old_ids.update(record['projects']+record['studies'])
    observed_titles = set()
    for record in original_evidence:
        old_ids.update((record['accession'],record['bioproject'],record['sra_study'],record['biosample'],*record['run_accessions']))
        old_ids.update(m.group().decode() for m in ACCESSION.finditer(record['title'].encode()))
        observed_titles.add(title_key(record['study_title']))
    old_ids.discard('')

    # Index source-verified candidates once and retain one representative per study and assay.
    queues = defaultdict(dict)
    chunks = sorted((output/'acquisition').glob('wave_*/chunk_*.jsonl.gz'))
    for path in chunks:
        with gzip.open(path,'rt',encoding='utf-8') as stream:
            for line in stream:
                row, _ = json.loads(line)
                ids = {row[k] for k in ('accession','bioproject','sra_study','biosample')} | set(row['run_accessions'])
                ids.update(m.group().decode().upper() for m in ACCESSION.finditer(row['title'].encode()))
                name=title_key(row['study_title'])
                if old_ids.intersection(ids) or (len(name)>=36 and name in observed_titles):
                    continue
                stratum, project = row['stratum'], row['bioproject']
                previous=queues[stratum].get(project)
                if previous is None or (row['priority'],stable(row['accession'])) < (previous['priority'],stable(previous['accession'])):
                    queues[stratum][project] = row
    counts = {name:len(rows) for name,rows in sorted(queues.items())}
    print(f'{len(chunks)} cached source batches. Distinct new projects before selection: {counts}',flush=True)
    if counts_only:
        return
    targets = {'single_cell':120,'single_nucleus':120,'small_rna':120,'targeted':120,'ribosome':120,'rna_ip':120,'long_read':120,'bulk':4000}
    preferred=sorted((lab for lab in targets if lab!='bulk'),key=lambda label:(counts.get(label,0),label))
    queues={name:round_robin(sorted(values.values(),key=lambda row:(row['priority'],stable(f"expansion|{row['accession']}"))),stable)
            for name,values in queues.items()}
    selected=[]
    chosen=Counter()
    def pick(stratum, count):
        for r in queues.get(stratum,()):
            if not count:
                return
            aliases={r['accession'],r['bioproject'],r['sra_study'],r['biosample'],*r['run_accessions']}
            aliases.update(m.group().decode().upper() for m in ACCESSION.finditer(r['title'].encode()))
            aliases.discard('')
            title=title_key(r['study_title'])
            if old_ids.intersection(aliases) or (len(title)>=36 and title in observed_titles):
                continue
            selected.append(r)
            chosen[stratum]+=1
            observed_titles.add(title)
            old_ids.update(aliases)
            count-=1
            if count==0:
                return
    for name in preferred:
        pick(name,targets[name])
    # Redistribute a shortage in a rare family among other actual near neighbors.
    while sum(chosen.values()) < 840:
        before=sum(chosen.values())
        for name in preferred:
            if sum(chosen.values())>=840:
                break
            pick(name,1)
        if sum(chosen.values())==before:
            break
    pick('bulk',4000)
    if len(selected)!=4840 or chosen['bulk']!=4000:
        jsonfile(output/'acquisition/selection_status.json',dict(available=counts,selected=dict(chosen),target=targets))
        raise ValueError(f'Insufficient eligible new projects for fivefold panel: {dict(chosen)}')
    expanded = [dict(row, cohort='original') for row in original]
    files=defaultdict(set)
    for record in selected:
        a=record['accession']; stratum=record['stratum']
        cohort='development' if int(stable(f'change-development|{record["bioproject"]}')[:8],16)%4==0 else 'reserved'
        entry={key:record[key] for key in MANIFEST_FIELDS if key in record}
        entry.update(case_id='RSX-'+stable(a)[:12].upper(),discovery_stratum=stratum,
                     screening_priority=record['priority'],ena_query='NCBI SRA archived EFetch',experiment_first_public='',
                     run_count=len(record['run_accessions']),cohort=cohort)
        expanded.append(entry)
        files[record['candidate_archive']].add(a)
    expanded.sort(key=lambda row: stable(f"expanded-manifest|{row['accession']}"))
    assert len(expanded)==len({r['bioproject'] for r in expanded})==len({r['sra_study'] for r in expanded})==len({r['accession'] for r in expanded})==6050

    # Preserve the archived packages for selected records without a second network fetch.
    sources = output/'sources'
    sources.mkdir(exist_ok=True)
    xml=bytearray(gzip.decompress((prior/'sources/sra_packages.xml.gz').read_bytes()).split(b'</EXPERIMENT_PACKAGE_SET>')[0])
    found=set()
    for path, wanted in sorted(files.items()):
        with gzip.open(output/'acquisition'/f'{path}.jsonl.gz','rt',encoding='utf-8') as stream:
            for line in stream:
                source,node=json.loads(line)
                accession=source['accession']
                if accession in wanted and accession not in found:
                    xml.extend(node.encode()+b'\n')
                    found.add(accession)
    assert len(found)==4840
    xml.extend(b'</EXPERIMENT_PACKAGE_SET>\n')
    atomic(sources/'sra_packages.xml.gz',gzip.compress(xml,mtime=0))
    case_ids={r['accession']:r['case_id'] for r in expanded}
    new_evidence=[dict(r,case_id=case_ids[r['accession']]) for r in selected]
    atomic(sources/'review_evidence.jsonl.gz',gzip.compress(b''.join((json.dumps(r,ensure_ascii=False)+'\n').encode()
                 for r in original_evidence+new_evidence),mtime=0))
    tsv(manifest,(*MANIFEST_FIELDS,'cohort'),expanded)
    by_cohort=Counter(r['cohort'] for r in expanded)
    report={'n':len(expanded),'original_n':len(original),'added_n':len(selected),'cohorts':dict(by_cohort),
            'strata':dict(Counter(r['discovery_stratum'] for r in expanded)), 'targets_added':targets,
            'frozen_manifest_sha256':hashlib.sha256(manifest.read_bytes()).hexdigest(),
            'historical_unresolved_prior_aliases':275,
            'new_source_decisions':'selection strata are provisional and were frozen before model scoring'}
    jsonfile(output/'panel_freeze.json',report)
    print(f'Expanded freeze: {report}',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('prior',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--counts-only',action='store_true')
    a=p.parse_args()
    build(a.prior,a.output,a.counts_only)
