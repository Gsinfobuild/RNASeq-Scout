"""Secondary context experiments. Run only after the main evaluation."""
import argparse
from collections import Counter
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
import re

import replay
from freeze import sha
from reference import FIELDS, grade, normalized
from benchmark.expanded_evaluation.score import load, metric, unique
from source_panel import source, write_tsv


def freeze_context(cohort, inputs, panel, destination):
    primary, receipt = load(panel, inputs)
    if receipt["package_sha256"] != replay.package_digest(replay.ROOT):
        raise ValueError("Scout changed after main replay")
    masked = cohort == "archive"
    geo = inputs / ("sources" if masked else "linked") / "geo_soft"
    raw = replay.read_records(inputs/"sources/review_evidence.jsonl.gz")
    eligible = [r for r in primary if not r["identity_discrepancy"] and (
        bool(r["gsm"]) if masked else r["compatibility"]=="compatible"
        and re.search(r"\bGSM\d+\b",raw[r["accession"]]["title"]))]
    if not masked:
        snapshot=json.loads((geo.parent/"coverage.json").read_text())
        if set(snapshot["experiments"])!={r["accession"] for r in eligible}:
            raise ValueError("Follow-up must include the complete bulk subset")
    refs=[]
    for r in sorted(eligible,key=lambda r:r["case"]):
        key=r["accession"]
        ref=dict(case=r["case"],accession=key,bioproject=r["bioproject"])
        if masked:
            ref.update(gsm=r["gsm"],**{f:r["sra_"+f] for f in FIELDS})
        else:
            s=source({"accession":key,"bioproject":r["bioproject"],"discovery_stratum":""},raw[key],geo)
            # Require reciprocal sample membership before using a series as reference.
            member=bool(s["geo_sample"]) and s["geo_sample"] in s["geo_series_sample_ids"]
            if not member:
                s["geo_series_design"]=""
            extra=grade(raw[key],s)
            if extra["compatibility"]!=r["compatibility"]:
                raise ValueError("Change to primary compatibility")
            ref.update(gsm=s["geo_sample"],series=s["geo_series"],member=int(member),
                       sra_reference=r["suitability"],suitability=extra["suitability"],
                       basis=extra["suitability_basis"])
        refs.append(ref)
    if not refs or (destination/"lock.json").exists():
        raise ValueError("Empty selection or existing lock")
    destination.mkdir(parents=True,exist_ok=True)
    write_tsv(destination/"reference.tsv",refs)
    digest=hashlib.sha256()
    for p in sorted(geo.glob("*.soft.gz")):
        digest.update((p.name+":"+sha(p)+"\n").encode())
    lock=dict(n=len(refs), primary=receipt["freeze_sha256"], package=receipt["package_sha256"],
              reference=sha(destination/"reference.tsv"),source=digest.hexdigest(),
              driver=sha(Path(__file__)),analysis="secondary, provisional, human review pending")
    (destination/"lock.json").write_text(json.dumps(lock,indent=2)+"\n")
    return refs, geo, lock, unique(primary,"accession")


def design_scores(refs, predictions):
    rows=[]
    for field in (*FIELDS,"all_available_on_project","at_least_two_fields"):
        triples=[]
        for r in refs:
            available=[f for f in FIELDS if r[f] and field in (f,"all_available_on_project","at_least_two_fields")]
            if not available or (field=="at_least_two_fields" and len(available)<2):
                continue
            p=predictions[r["accession"]]
            def match(mode):
                if p[mode+"_status"]!="ok":
                    return "failed"
                if len(available)==1 and not p[mode+"_"+available[0]]:
                    return ""
                return "yes" if all(r[f]==normalized(p[mode+"_"+f]) for f in available) else "miss"
            triples.append(("yes",match("linked"),match("sra")))
        rows.append(metric("archive","masked_design",field,"linked",triples,"sra"))
    return rows


def context_scores(refs, predictions):
    rows=[]
    for mode in ("sra","linked"):
        for kind in ("all","suitable","potentially_suitable","insufficient_information","reciprocal_membership"):
            triples=[(r["suitability"],predictions[r["accession"]][mode+"_suitability"],
                      predictions[r["accession"]]["sra_suitability"]) for r in refs
                     if kind=="all" or r["suitability"]==kind or (kind=="reciprocal_membership" and r["member"])]
            rows.append(metric("additional","context_suitability",kind,mode,triples,
                               "sra" if mode=="linked" else ""))
        calls=[(r["suitability"],"suitable","") for r in refs
               if predictions[r["accession"]][mode+"_suitability"]=="suitable"]
        rows.append(metric("additional","context_precision","predicted_suitable",mode,calls))
    return rows


def run(cohort,inputs,root,workers):
    masked=cohort=="archive"
    panel=root/cohort
    destination=root/("masked" if masked else "linked_bulk")
    refs,geo,lock,primary=freeze_context(cohort,inputs,panel,destination)
    keys=sorted(unique(refs,"accession"))
    data=replay.read_records(panel/"inputs.jsonl.gz")
    summaries=replay.read_records(inputs/"sources/sra_summary.jsonl.gz")
    replay.data={k:(dict(data[k],sample_attributes=[]) if masked else data[k]) for k in keys}
    replay.summary={k:summaries[k] for k in keys}
    replay.geo_dir=geo
    replay.is_archive=True
    with mp.get_context("fork").Pool(workers,initializer=replay.setup) as pool:
        results=pool.map(replay.inspect_one,keys,chunksize=16)
    preds=unique(results,"accession")
    if sha(destination/"reference.tsv")!=lock["reference"] or sorted(preds)!=keys:
        raise ValueError("Invalid prediction join")
    for r in refs:
        k=r["accession"]
        p=preds[k]
        if p["gsm_id"] and p["gsm_id"]!=r["gsm"]:
            raise ValueError("GSM mismatch")
        if masked and (p["sra_sample"] or p["linked_sample"]):
            raise ValueError("Unexpected sample attribute exposure")
        if not masked and p["sra_suitability"]!=primary[k]["pred_sra_suitability"]:
            raise ValueError("SRA replay changed in follow-up")
    scores=(design_scores if masked else context_scores)(refs,preds)
    write_tsv(destination/"predictions.tsv",results)
    write_tsv(destination/"scores.tsv",scores)
    report=dict(n=len(refs),verified_samples=sum(bool(r["gsm"]) for r in refs),
                sra=Counter(p["sra_status"] for p in results),linked=Counter(p["linked_status"] for p in results),
                hashes={f:sha(destination/f) for f in ("scores.tsv","lock.json","predictions.tsv")})
    if not masked:
        report.update(confirmed_series=sum(r["member"] for r in refs),
                      label_change=sum(r["sra_reference"]!=r["suitability"] for r in refs))
    (destination/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report)
    print((destination/"scores.tsv").read_text())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("cohort",choices=["archive","additional"])
    p.add_argument("inputs",type=Path)
    p.add_argument("root",type=Path)
    p.add_argument("--workers",type=int,default=4)
    run(**vars(p.parse_args()))
