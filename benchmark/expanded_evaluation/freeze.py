"""Separate scorer-only annotations from a project-disjoint accession replay."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent/"reviewer_closure")]
from reference import grade, FIELDS
from source_panel import read_tsv, write_tsv, source

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def freeze(archive, out, selection):
    if (out/"freeze.json").exists():
        raise ValueError("Already frozen. Choose an empty destination.")
    out.mkdir(parents=True,exist_ok=True)
    rows, inputs, counts = [], [], Counter()
    projects, studies, ids = set(), set(), set()
    geo = archive/"sources/geo_soft"
    archive_file = archive/"sources/review_evidence.jsonl.gz"
    if selection == "archive":
        known = json.loads((HERE.parent/"near_neighbor_500/freeze.json").read_text())
        if sha(archive_file) != known["inputs"]["expanded_6050/sources/review_evidence.jsonl.gz"]:
            raise ValueError("Changed historical archive")
    elif sha(archive_file) != json.loads((archive/"acquisition.json").read_text())["sha256"]:
        raise ValueError("Additional cohort manifest changed")
    with gzip.open(archive_file, "rt") as f:
        for r in map(json.loads,f):
            exp = r["accession"]
            if (not exp or not r["bioproject"] or not r["sra_study"] or exp in ids
                    or r["bioproject"] in projects or r["sra_study"] in studies):
                raise ValueError("Missing or duplicate project, study or experiment")
            projects.add(r["bioproject"])
            studies.add(r["sra_study"])
            ids.add(exp)
            linked = {}
            if selection == "archive":
                linked = source({"accession":exp,"bioproject":r["bioproject"],"discovery_stratum":""},r,geo)
                if linked["geo_series_sample_ids"] and linked["geo_sample"] not in linked["geo_series_sample_ids"]:
                    linked["geo_series_design"] = ""
            case = hashlib.sha256(("rs-eval-v1:"+r["bioproject"]).encode()).hexdigest()[:16]
            ref = grade(r, linked)
            rows.append(dict(case=case, accession=exp, bioproject=r["bioproject"], study=r["sra_study"],
                             biosample=r["biosample"], gsm=linked.get("geo_sample",""), cohort=selection, **ref))
            # Whitelist the facts available to Scout. Neither the stratum nor
            # source reference, study abstract or annotations enter the predictor.
            inputs.append({k:r[k] for k in ("accession","biosample","sample_attributes","design_description","construction_protocol")})
            counts[ref["compatibility"]] += 1
    if not rows or len({r['case'] for r in rows}) != len(rows):
        raise ValueError("Empty or duplicate reference cases")
    write_tsv(out/"reference.tsv",sorted(rows,key=lambda r:r["case"]))
    with (out/"inputs.jsonl.gz").open("wb") as f:
        f.write(gzip.compress(b"".join((json.dumps(r,ensure_ascii=False,sort_keys=True)+"\n").encode()
                                      for r in sorted(inputs,key=lambda r:r["accession"])),mtime=0))
    # Keep references, predictions and the reviewer packet in different folders.
    review = out/"review"
    review.mkdir(exist_ok=True)
    packet = [dict(case=r["case"], experiment=r["accession"],project=r["bioproject"],study=r["study"],
                   sample=r["biosample"],geo_sample=r["gsm"],source_url="https://www.ncbi.nlm.nih.gov/sra/?term="+r["accession"])
              for r in sorted(rows,key=lambda x:x["case"])]
    write_tsv(review/"cases.tsv",packet)
    for reviewer in ("A","B"):
        write_tsv(review/f"review_{reviewer}.tsv", [dict(case=r['case'],reviewer_id="",compatibility="",
            suitability="",**{k:"" for k in FIELDS},evidence_url="",reason="") for r in packet])
    lock = dict(n=len(rows), cohort=selection, screening=dict(counts), status="provisional, independent review pending",
                source_sha256=sha(archive_file), rule_sha256=sha(HERE/"reference.py"),
                original_rules_sha256=sha(HERE.parent/"reviewer_closure/source_reference.py"),
                files={p:sha(out/p) for p in ("reference.tsv","inputs.jsonl.gz","review/cases.tsv")})
    (out/"freeze.json").write_text(json.dumps(lock,indent=2)+"\n")
    print(selection,lock["n"], counts,Counter(r["suitability"] for r in rows),flush=True)
    print("SRA and GEO design labels", [(k,sum(bool(r["sra_"+k]) for r in rows),sum(bool(r["geo_"+k]) for r in rows)) for k in FIELDS])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("selection",choices=("archive","additional"))
    freeze(**vars(parser.parse_args()))
