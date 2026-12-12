"""Freeze repository inputs, then replay Scout with the same baseline and inputs."""

import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import threading
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from unittest.mock import patch


def flags():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prior',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--scout',type=Path,required=True)
    parser.add_argument('--run',choices=('prepare','original','fixed','refined','verified'),required=True)
    return parser.parse_args()


def payload_map(path):
    with gzip.open(path,'rt',encoding='utf-8') as stream:
        rows=[json.loads(line) for line in stream]
    return {row['accession']:row for row in rows}


def freeze_geo(output, prior, summaries, navigator):
    import requests
    from collect import atomic, jsonfile
    from run import fields_from_summary

    zone=output/'sources/geo_soft'
    zone.mkdir(parents=True,exist_ok=True)
    coverage=output/'geo_coverage.json'
    if coverage.exists():
        return json.loads(coverage.read_text(encoding='utf-8'))
    prior_geo=prior/'sources/geo_soft'
    client=navigator.discovery.geo_client
    seen={}
    errors={}
    locks=[threading.Lock() for _ in range(128)]
    thread=threading.local()
    def get(accession):
        path=zone/f'{accession}.soft.gz'
        with locks[hash(accession)%len(locks)]:
            if path.exists():
                return gzip.decompress(path.read_bytes()).decode()
            prior_path=prior_geo/path.name
            if prior_path.exists():
                data=prior_path.read_bytes()
                atomic(path,data)
                return gzip.decompress(data).decode()
            if not hasattr(thread,'http'):
                thread.http=requests.Session()
                thread.http.headers['User-Agent']=f"RNASeq-Scout benchmark (contact={os.environ['NCBI_EMAIL']})"
            for attempt in range(3):
                try:
                    resp=thread.http.get(client._build_url(accession),timeout=18)
                    resp.raise_for_status()
                    raw=resp.content.decode('utf-8-sig').strip()
                    kind='Sample' if accession.startswith('GSM') else 'Series'
                    if accession not in re.findall(rf'^!{kind}_geo_accession\s*=\s*(\S+)',raw,re.M):
                        raise ValueError('GEO did not return the requested accession')
                    atomic(path,gzip.compress(raw.encode(),mtime=0))
                    return raw
                except (requests.RequestException, ValueError) as e:
                    error=f'{type(e).__name__}: {e}'
                    time.sleep(0.5*(attempt+1))
            errors[accession]=error
            return ''

    names=sorted({m.group().upper() for row in summaries.values()
                  if (m:=re.search(r'\bGSM\d+\b',fields_from_summary(row)[1],re.I))})
    def pair(accession):
        sample=get(accession)
        if not sample:
            return accession,''
        values=re.findall(r'^!Sample_series_id\s*=\s*(GSE\d+)',sample,re.M)
        series=values[0] if values else ''
        if series:
            get(series)
        return accession,series

    with ThreadPoolExecutor(max_workers=12) as pool:
        for i,future in enumerate(as_completed([pool.submit(pair,item) for item in names]),1):
            key,series=future.result()
            seen[key]=series
            if i%200==0 or i==len(names):
                print(f'GEO snapshot: {i}/{len(names)} sample requests. Failed records {len(errors)}',flush=True)
    series_ids={series for series in seen.values() if series}
    result={'samples_requested':len(names),'samples_available':len(names)-sum(name.startswith('GSM') for name in errors),
            'series_requested':len(series_ids),'series_available':len(series_ids)-sum(name.startswith('GSE') for name in errors),
            'errors':errors}
    jsonfile(coverage,result)
    return result


def prepare(args,navigator,manifest):
    from collect import atomic, jsonfile
    from fetch import summaries
    prior,output=args.prior,args.output
    destination=output/'sources/sra_summary.jsonl.gz'
    if not destination.exists():
        add=[row for row in manifest if row['cohort']!='original']
        staging=output/'new_summary_cache'
        summaries(staging,add)
        old=payload_map(prior/'sources/sra_summary.jsonl.gz')
        new=payload_map(staging/'sources/sra_summary.jsonl.gz')
        if old.keys() & new.keys():
            raise ValueError('New and original summary IDs overlap')
        merged=old|new
        missed=sorted({row['accession'] for row in manifest}-merged.keys())
        jsonfile(output/'summary_coverage.json',{'panel':len(manifest),'archived':len(merged),'missing':missed})
        atomic(destination,gzip.compress(b''.join((json.dumps(row,ensure_ascii=False)+'\n').encode()
             for row in (merged[item['accession']] for item in manifest if item['accession'] in merged)),mtime=0))
    freeze_geo(output,prior,payload_map(destination),navigator)


def run(args,navigator,manifest):
    from collect import jsonfile, tsv
    from run import (compatibility, fields_from_summary, package_digest, scout_group, structured_baseline, suitability)
    from rnaseq_nav.evidence import source_enrichment

    output=args.output
    pred=output/'predictions'
    if (pred/f'{args.run}_run.json').exists():
        raise ValueError(f'{args.run} predictions already exist')
    frozen=json.loads((output/'panel_freeze.json').read_text(encoding='utf-8'))
    digest=hashlib.sha256((output/'manifest.tsv').read_bytes()).hexdigest()
    if frozen['frozen_manifest_sha256']!=digest:
        raise ValueError('Manifest digest changed')
    summaries=payload_map(output/'sources/sra_summary.jsonl.gz')
    geo=output/'sources/geo_soft'
    raw=[]; rules=[]; successes=0
    def geo_record(accession):
        path=geo/f'{accession}.soft.gz'
        if not path.exists():
            raise RuntimeError(f'No frozen GEO record for {accession}')
        return gzip.decompress(path.read_bytes()).decode()
    with (patch.object(navigator.discovery.client,'fetch',side_effect=lambda accession:[summaries[accession]]),
          patch.object(navigator.discovery.geo_client,'fetch',side_effect=geo_record),
          patch.object(source_enrichment,'enrich_source_evidence',side_effect=lambda accession,**kwargs:
             source_enrichment.SourceAwareEvidence(accession=accession,retrieval_status='Outside frozen endpoint acquisition'))):
        for row in manifest:
            accession=row['accession']
            keys={k:row[k] for k in ('case_id','accession','bioproject','cohort','discovery_stratum')}
            summary=summaries.get(accession)
            fields,_=fields_from_summary(summary) if summary else (['','',''],'')
            bm,bc,rule=structured_baseline(fields) if summary else ('retrieval_failed','retrieval_failed','no_frozen_summary')
            rules.append(dict(keys,modality_group=bm,bulk_compatibility=bc,rule=rule,strategy=fields[0],source=fields[1],selection=fields[2]))
            result=navigator.inspect(accession)
            modality=result.modality_insight
            design=result.design_insight
            assessment=result.suitability_insight
            ok=result.success and modality is not None and assessment is not None
            successes+=bool(ok)
            combined={'modality_group':'retrieval_failed','bulk_compatibility':'retrieval_failed', 'bulk_suitability':'retrieval_failed',
                      'raw_modality':'','suitability_label':'','replicate_information':'','modality_rationale':'','confidence':'',
                      'workflow':'', 'warnings':'','geo_verified':False}
            if ok:
                compatible=compatibility(modality)
                combined.update(modality_group=scout_group(modality),bulk_compatibility=compatible,
                  bulk_suitability=suitability(assessment,compatible),raw_modality=modality.modality,suitability_label=assessment.overall,
                  replicate_information=getattr(design,'replicate_information',''),modality_rationale=modality.rationale,
                  confidence=modality.classification_confidence,workflow=getattr(result.analysis_plan,'workflow',''),
                  warnings=json.dumps(result.retrieval_warnings+modality.warnings,ensure_ascii=False),
                  geo_verified=any(item.get('relationship_verified') for item in getattr(result.metadata,'assay_context_evidence',[]) or []))
            raw.append(dict(keys,inspection_success=bool(ok),error=result.error or '',**combined))
    tsv(pred/f'{args.run}_scout.tsv',list(raw[0]),raw)
    if args.run=='original':
        tsv(pred/'structured_baseline.tsv',list(rules[0]),rules)
    jsonfile(pred/f'{args.run}_run.json',{'n':len(raw),'inspection_successes':successes,'manifest_sha256':digest,
       'package_sha256':package_digest(args.scout),
       'commit':subprocess.check_output(['git','-C',str(args.scout),'rev-parse','HEAD'],text=True).strip(),
       'geo_coverage':json.loads((output/'geo_coverage.json').read_text(encoding='utf-8')),
       'bulk_compatibility':dict(Counter(r['bulk_compatibility'] for r in raw)),
       'suitability':dict(Counter(r['bulk_suitability'] for r in raw))})
    print(f'{args.run} replay: {successes}/{len(raw)} inspections succeeded',flush=True)


if __name__=='__main__':
    args=flags()
    sys.path[:0]=[str(args.scout.resolve()),str(args.prior.resolve())]
    from rnaseq_nav.navigator import RNASeqNavigator
    from run import read_tsv
    manifest=read_tsv(args.output/'manifest.tsv')
    navigator=RNASeqNavigator(email=os.environ.get('NCBI_EMAIL'))
    prepare(args,navigator,manifest) if args.run=='prepare' else run(args,navigator,manifest)
