"""Optional context follow-up for every new bulk reference with a GSM in its SRA title."""
import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]),str(HERE.parent/"heldout_20261211")]
from collect import atomic
from rnaseq_nav import RNASeqNavigator


def targets(panel):
    lock=json.loads((panel/"freeze.json").read_text())
    if lock["cohort"]!="additional" or hashlib.sha256((panel/"reference.tsv").read_bytes()).hexdigest()!=lock["files"]["reference.tsv"]:
        raise ValueError("Reference lock mismatch")
    with (panel/"reference.tsv").open() as f:
        return {r["accession"] for r in csv.DictReader(f,delimiter="\t") if r["compatibility"]=="compatible"}


def acquire(source,panel,root):
    if (root/"coverage.json").exists():
        raise ValueError("Already locked")
    wanted=targets(panel)
    inp=source/"sources/review_evidence.jsonl.gz"
    if hashlib.sha256(inp.read_bytes()).hexdigest()!=json.loads((panel/"freeze.json").read_text())["source_sha256"]:
        raise ValueError("Invalid input")
    with gzip.open(inp,"rt") as f:
        ids={r["accession"]:m[0] for r in map(json.loads,f) if r["accession"] in wanted
              and (m:=re.search(r"\bGSM\d+\b",r["title"]))}
    geo=root/"geo_soft"
    geo.mkdir(parents=True,exist_ok=True)
    client=RNASeqNavigator(email=os.environ["NCBI_EMAIL"]).discovery.geo_client
    local=threading.local()
    gate=threading.Lock()
    start=0
    def get(code):
        nonlocal start
        path=geo/(code+".soft.gz")
        if path.exists():
            return gzip.decompress(path.read_bytes()).decode()
        if not hasattr(local,"session"):
            local.session=requests.Session()
            local.session.headers["User-Agent"]="RNASeq-Scout benchmark (contact="+os.environ["NCBI_EMAIL"]+")"
        for trial in range(3):
            with gate:
                time.sleep(max(0,0.36-(time.monotonic()-start)))
                start=time.monotonic()
            try:
                response=local.session.get(client._build_url(code),timeout=20)
                response.raise_for_status()
                text=response.content.decode("utf-8-sig").strip()
                kind="Sample" if code.startswith("GSM") else "Series"
                if code not in re.findall(rf"^!{kind}_geo_accession\s*=\s*(\S+)",text,re.M):
                    raise ValueError("Wrong record")
                atomic(path,gzip.compress(text.encode(),mtime=0))
                return text
            except (requests.RequestException, ValueError):
                time.sleep(2**(trial+1))
        return ""
    def batch(names,series=False):
        result={}
        with ThreadPoolExecutor(4) as pool:
            for i,(code,record) in enumerate(zip(sorted(names),pool.map(get,sorted(names))),1):
                parent=re.search(r"^!Sample_series_id\s*=\s*(GSE\d+)",record,re.M)
                result[code]=(parent[1] if parent else "") if not series else bool(record)
                if i%100==0 or i==len(names):
                    print(code[:3],i,len(names),sum(map(bool,result.values())),flush=True)
        return result
    gsm=batch(set(ids.values()))
    gse=batch(set(gsm.values())-{""},True)
    atomic(root/"coverage.json",(json.dumps(dict(experiments=ids,samples=gsm,series=gse),indent=2,sort_keys=True)+"\n").encode())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("source","panel","root"):
        p.add_argument(name,type=Path)
    acquire(**vars(p.parse_args()))
