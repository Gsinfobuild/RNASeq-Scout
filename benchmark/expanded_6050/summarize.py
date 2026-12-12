"""Compare frozen replays and preserve development-audit evidence separately."""

import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


def summarize(prior, root):
    sys.path.insert(0,str(prior.resolve()))
    from run import read_tsv
    from collect import jsonfile,tsv

    manifest=read_tsv(root/'manifest.tsv')
    if len(manifest)!=6050 or len({r['bioproject'] for r in manifest})!=6050:
        raise ValueError('The expanded panel is not 6,050 distinct BioProjects')
    keys={r['accession'] for r in manifest}
    data=root/'predictions'
    original,initial,refined,fixed,baseline=({r['accession']:r for r in read_tsv(data/file)} for file in (
        'original_scout.tsv','fixed_scout.tsv','refined_scout.tsv','verified_scout.tsv','structured_baseline.tsv'))
    if any(model.keys()!=keys for model in (original,initial,refined,fixed,baseline)):
        raise ValueError('Prediction rows do not cover the panel')
    old_reference={r['accession']:r for r in read_tsv(prior/'audit/preliminary_disagreements.tsv')
                   if r['preliminary_outcome']!='unresolved'}
    if len(old_reference)!=48:
        raise ValueError('Expected 48 assessable preliminary cases and one unresolved case')
    scope={r['accession'] for r in manifest if r['cohort']=='reserved'}
    models={'original':original,'initial_fix':initial,'refined_fix':refined,'fixed':fixed,'baseline':baseline}
    endpoints=('modality_group','bulk_compatibility')
    source_scores={}
    already_reviewed=set()
    for name,expected,role in (
        ('reserved',32,'Locked before scoring the initial fix; subsequently used for development'),
        ('fresh',16,'Locked before opening predictions and subsequently used to identify regressions'),
        ('verification',16,'Held apart from development; labels locked before opening predictions for these projects'),
    ):
        reviewed=root/f'{name}_source_review.tsv'
        review_lock=json.loads((root/f'{name}_source_review_lock.json').read_text(encoding='utf-8'))
        if hashlib.sha256(reviewed.read_bytes()).hexdigest()!=review_lock['sha256']:
            raise ValueError(f'{name} source decisions changed after the review lock')
        reviews=read_tsv(reviewed)
        selected={r['accession'] for r in read_tsv(root/f'{name}_source_sample.tsv')}
        if (len(reviews)!=expected or len(selected)!=expected or {r['accession'] for r in reviews}!=selected
            or not selected<=scope or selected & already_reviewed):
            raise ValueError(f'Invalid {name} source sample')
        already_reviewed.update(selected)
        reviewed_pairs=[]
        for row in reviews:
            accession=row['accession']
            for endpoint in endpoints:
                labels={model:predictions[accession][endpoint] for model,predictions in models.items()}
                reviewed_pairs.append(dict(accession=accession,bioproject=row['bioproject'],stratum=row['discovery_stratum'],
                    endpoint=endpoint,reference=row[endpoint],evidence_note=row['evidence_note'],source=row['source'],**labels))
        scores={}
        for endpoint in endpoints:
            assessable=[r for r in reviewed_pairs if r['endpoint']==endpoint and r['reference']!='unresolved']
            scores[endpoint]=dict(n=len(assessable),**{model:sum(r[model]==r['reference'] for r in assessable)
                                                     for model in models})
        source_scores[name]={'n_reviewed':len(reviews),'scope':review_lock['scope'],'role':role,'matches':scores}
        tsv(root/f'{name}_source_comparison.tsv',list(reviewed_pairs[0]),reviewed_pairs)

    by_group={}
    changes=[]
    audit=[]
    archived_replay_matches=Counter()
    old_predictions={(r['accession'],r['endpoint']):r['prediction'] for r in read_tsv(prior/'predictions/scout.tsv')}
    for row in manifest:
        accession,cohort,stratum=(row[k] for k in ('accession','cohort','discovery_stratum'))
        before,after,structured=original[accession],fixed[accession],baseline[accession]
        group=by_group.setdefault((cohort,stratum),Counter())
        group['n']+=1
        if before['inspection_success']!='True': group['original_failures']+=1
        if after['inspection_success']!='True': group['fixed_failures']+=1
        for endpoint in ('modality_group','bulk_compatibility','bulk_suitability'):
            if cohort=='original' and before[endpoint]==old_predictions[accession,endpoint]:
                archived_replay_matches[endpoint]+=1
            if endpoint in structured:
                group[f'original_baseline_{endpoint}_disagreements']+=int(before[endpoint]!=structured[endpoint])
                group[f'fixed_baseline_{endpoint}_disagreements']+=int(after[endpoint]!=structured[endpoint])
            group[f'{endpoint}_changed']+=int(before[endpoint]!=after[endpoint])
        group['raw_modality_changed']+=int(before['raw_modality']!=after['raw_modality'])
        for prefix,pred in [('original',before),('fixed',after),('baseline',structured)]:
            group[f'{prefix}_{pred["bulk_compatibility"]}']+=1
        for prefix,pred in [('original',before),('fixed',after)]:
            group[f'{prefix}_suitability_{pred["bulk_suitability"]}']+=1
        if before['bulk_suitability']=='suitable' and after['bulk_suitability']=='potentially_suitable' and before['bulk_compatibility']==after['bulk_compatibility']=='compatible':
            group['suitable_downgraded_with_same_compatibility']+=1
        if any(before[k]!=after[k] for k in ('raw_modality','bulk_compatibility','bulk_suitability')):
            changes.append(dict(accession=accession,bioproject=row['bioproject'],cohort=cohort,stratum=stratum,
                original_raw_modality=before['raw_modality'],fixed_raw_modality=after['raw_modality'],
                original_bulk_compatibility=before['bulk_compatibility'],fixed_bulk_compatibility=after['bulk_compatibility'],
                baseline_bulk_compatibility=structured['bulk_compatibility'],
                original_suitability=before['bulk_suitability'],fixed_suitability=after['bulk_suitability'],
                replicate_information=after['replicate_information'],
                original_rationale=before['modality_rationale'],fixed_rationale=after['modality_rationale']))
        if accession in old_reference:
            reference=old_reference[accession]
            audit.append(dict(accession=accession,stratum=stratum,
                reference_compatibility=reference['source_supported_bulk_compatibility'],
                reference_modality=reference['source_supported_modality'],
                original_compatibility=before['bulk_compatibility'],fixed_compatibility=after['bulk_compatibility'],
                baseline_compatibility=structured['bulk_compatibility'],
                original_modality=before['modality_group'],fixed_modality=after['modality_group'],
                baseline_modality=structured['modality_group'],evidence_note=reference['evidence_note']))
    primary={stratum:dict(values) for (cohort,stratum),values in by_group.items() if cohort=='reserved'}
    cohort_totals={cohort:dict(sum((v for (c,_),v in by_group.items() if c==cohort),Counter()))
                   for cohort in ('original','development','reserved')}
    if any(archived_replay_matches[k]!=1210 for k in ('modality_group','bulk_compatibility','bulk_suitability')):
        raise ValueError(f'Unchanged replay differs from original 1,210-case outputs: {archived_replay_matches}')
    prior_score={f'{model}_{ep}':sum(row[f'{model}_{ep}']==row[f'reference_{ep}'] for row in audit)
                 for model in ('original','fixed','baseline') for ep in ('compatibility','modality')}
    result={'benchmark_cases':len(keys),'distinct_projects':len(keys),'reused_original_cases':1210,
            'original_replay_matches_saved_predictions':dict(archived_replay_matches),
            'cohorts':cohort_totals,'reserved_by_stratum':primary,
            'preliminary_prior_audit':{'n':len(audit),'provenance':'prior post-run analyst audit used to inform fixes',**prior_score},
            'source_reviews':source_scores,
            'suitability_scoring':'No independently adjudicated suitability reference available for this expanded panel',
            'frozen_runs':{name:json.loads((data/f'{name}_run.json').read_text(encoding='utf-8'))
                           for name in ('original','fixed','refined','verified')}}
    jsonfile(root/'expanded_benchmark_summary.json',result)
    tsv(root/'changed_decisions.tsv',list(changes[0]),changes)
    tsv(root/'prior_preliminary_replay.tsv',list(audit[0]),audit)
    print(f'Expanded predictions verified: {len(keys)} accessions',flush=True)
    print(f'Prior preliminary audit (n={len(audit)}): {prior_score}',flush=True)
    print(f'Source check scores: { {name:score["matches"] for name,score in source_scores.items()} }',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('prior',type=Path)
    p.add_argument('root',type=Path)
    a=p.parse_args()
    summarize(a.prior,a.root)
