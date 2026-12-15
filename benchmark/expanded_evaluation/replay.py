"""Production inspect() on sealed public metadata, isolated from all provisional labels."""
import argparse
import gzip
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
import re
import socket
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT), str(HERE.parent/"heldout_20261211"), str(HERE.parent/"reviewer_closure")]
from run import fields_from_summary, compatibility, structured_baseline, scout_group, suitability, package_digest
from source_panel import write_tsv
from rnaseq_nav import RNASeqNavigator

DESIGN = ("condition","control","treatment","time_point","replicate_status")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_records(path):
    records = {}
    with gzip.open(path, "rt") as f:
        for r in map(json.loads, f):
            if r["accession"] in records:
                raise ValueError("Duplicate accession")
            records[r["accession"]] = r
    return records


def attributes(r):
    container = ET.Element("BioSampleSet")
    sample = ET.SubElement(container, "BioSample", accession=r["biosample"])
    fields = ET.SubElement(sample, "Attributes")
    for pair in r["sample_attributes"]:
        ET.SubElement(fields, "Attribute", attribute_name=pair["tag"]).text = pair["value"]
    return ET.tostring(container)


def offline(*args, **kwargs):
    raise RuntimeError("Network disabled in replay")


def setup():
    global nav
    socket.socket.connect = socket.socket.connect_ex = offline
    nav = RNASeqNavigator(email="offline@example.org")
    nav.discovery.client.fetch = lambda k:[summary[k]]
    nav.discovery.client.fetch_many = lambda ks:{k:[summary[k]] for k in ks if k in summary}
    nav.discovery.client.fetch_experiment_package = lambda k:dict(accession=k,
        methods="\n".join(dict.fromkeys(data[k][a] for a in ("design_description","construction_protocol") if data[k][a])),
        run_files={})
    nav.discovery.client.fetch_experiment_methods = lambda k:nav.discovery.client.fetch_experiment_package(k)["methods"]


def geo(code):
    if not re.fullmatch(r"GS[ME]\d+",code):
        raise ValueError("Invalid GEO code")
    return gzip.decompress((geo_dir/(code+".soft.gz")).read_bytes()).decode("utf-8-sig")


def inspect_one(key):
    raw = data[key]
    if set(raw) != {"accession","biosample","sample_attributes","design_description","construction_protocol"}:
        raise ValueError("Unexpected predictor field")
    fields, title = fields_from_summary(summary[key])
    base_group, baseline, _ = structured_baseline(fields)
    result = dict(accession=key, structured=baseline, structured_group=base_group,
                  strategy=fields[0], source=fields[1], selection=fields[2])
    def sample(code):
        if not code or code != raw["biosample"]:
            raise ValueError("Unmatched sample")
        return attributes(raw)

    def attempt(code, mode, detailed, allow_geo):
        nav.discovery.geo_client.fetch = geo if allow_geo else offline
        nav.discovery.client.fetch_biosample = sample
        try:
            outcome = nav.inspect(code, detailed=detailed, publications=False)
            if not outcome.success or not outcome.modality_insight or not outcome.suitability_insight:
                raise ValueError(outcome.error or "missing output")
            call = compatibility(outcome.modality_insight)
            result[mode] = call
            result[mode+"_group"] = scout_group(outcome.modality_insight)
            result[mode+"_modality"] = outcome.modality_insight.modality
            result[mode+"_suitability"] = suitability(outcome.suitability_insight, call)
            result[mode+"_status"] = "ok"
            result[mode+"_warnings"] = len(outcome.retrieval_warnings)
            result[mode+"_sample"] = int(bool(outcome.metadata.sample.attributes))
            for field in DESIGN:
                result[mode+"_"+field] = getattr(outcome.design_insight, "sample_"+field, "") or ""
        except Exception as e:
            result[mode+"_status"] = type(e).__name__+": "+str(e)[:130]
            for suffix in ("","_group","_modality","_suitability"):
                result[mode+suffix] = "failed"
            for field in DESIGN:
                result[mode+"_"+field] = ""
            result[mode+"_warnings"] = result[mode+"_sample"] = 0

    attempt(key, "sra", True, False)
    if is_archive:
        attempt(key, "linked", True, True)
        gsm = re.search(r"\bGSM\d+\b",title,re.I)
        for field in DESIGN:
            result["gsm_"+field] = ""
        result.update(gsm_id="",gsm_status="unavailable",gsm="",gsm_group="",gsm_modality="",
                      gsm_suitability="",gsm_warnings=0,gsm_sample=0)
        if gsm and (geo_dir/(gsm[0].upper()+".soft.gz")).exists():
            sample_code = gsm[0].upper()
            relations = re.findall(r"^!Sample_relation\s*=\s*SRA:\s*(.+)$",geo(sample_code),re.M|re.I)
            if any(re.search(rf"\b{key}\b", line) for line in relations):
                result["gsm_id"] = sample_code
                # GSM-only design assessment must not receive SRA sample annotations.
                attempt(sample_code, "gsm", False, True)
    return result


def replay(archive, panel, workers):
    global data,summary,geo_dir,is_archive
    lock = json.loads((panel/"freeze.json").read_text())
    is_archive = lock["cohort"] == "archive"
    if digest(panel/"inputs.jsonl.gz") != lock["files"]["inputs.jsonl.gz"]:
        raise ValueError("Input changed")
    if (panel/"predictions.json").exists():
        raise ValueError("Predictions already sealed")
    data = read_records(panel/"inputs.jsonl.gz")
    summary_file = archive/"sources/sra_summary.jsonl.gz"
    summary = read_records(summary_file)
    if len(data) != lock["n"] or data.keys() != summary.keys():
        raise ValueError("Unexpected summary coverage")
    geo_dir = archive/"sources/geo_soft"
    geo_hash = hashlib.sha256()
    if is_archive:
        for p in sorted(geo_dir.glob("*.soft.gz")):
            geo_hash.update((p.name+":"+digest(p)+"\n").encode())
        anchor = json.loads((HERE.parent/"near_neighbor_500/freeze.json").read_text())
        if geo_hash.hexdigest()!=anchor["geo_sha256"] or digest(summary_file)!=anchor["inputs"]["expanded_6050/sources/sra_summary.jsonl.gz"]:
            raise ValueError("Archived repository evidence changed")
    results = []
    with mp.get_context("fork").Pool(workers, initializer=setup) as pool:
        for i, record in enumerate(pool.imap(inspect_one,sorted(data),chunksize=20),1):
            results.append(record)
            if i%500 == 0:
                print(f"{i}/{len(data)}",flush=True)
    write_tsv(panel/"predictions.tsv",results)
    receipt = dict(n=len(results), freeze_sha256=digest(panel/"freeze.json"),
                   package_sha256=package_digest(ROOT), driver_sha256=digest(Path(__file__)),
                   summary_sha256=digest(summary_file), geo_sha256=geo_hash.hexdigest() if is_archive else None,
                   predictions_sha256=digest(panel/"predictions.tsv"),
                   errors=sum(r["sra_status"]!="ok" for r in results))
    (panel/"predictions.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(receipt,flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("panel",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    replay(**vars(parser.parse_args()))
