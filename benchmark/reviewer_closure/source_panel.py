"""Lock reviewer candidate selection using BioProject IDs and archived sources."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def soft_fields(directory, name):
    path = directory / f"{name}.soft.gz"
    fields = defaultdict(list)
    if path.exists():
        with gzip.open(path, "rt", encoding="utf-8") as handle:
            for line in handle:
                field, sep, value = line.strip().partition(" = ")
                if sep and field.startswith(("!Sample_", "!Series_")):
                    fields[field].append(value)
    return fields


def source(row, raw, geo):
    accession = row["accession"]
    gsm = re.search(r"\bGSM\d+\b", raw["title"])
    sample = soft_fields(geo, gsm[0]) if gsm else {}
    relations = sample.get("!Sample_relation", [])
    if not any(re.search(rf"\b{re.escape(accession)}\b", item) for item in relations):
        sample = {}
    series_ids = sample.get("!Sample_series_id", [])
    series = soft_fields(geo, series_ids[0]) if series_ids else {}
    return {
        "accession": accession,
        "bioproject": row["bioproject"],
        "discovery_stratum": row["discovery_stratum"],
        "title": raw["title"],
        "organism": raw["organism"],
        "layout": raw["library_layout"],
        "run_accessions": raw["run_accessions"],
        "sample_title": raw["sample_title"],
        "sample_attributes": raw["sample_attributes"],
        "study_title": raw["study_title"],
        "study_design": raw.get("study_abstract", ""),
        "experiment_design": raw.get("design_description", ""),
        "experiment_protocol": raw.get("construction_protocol", ""),
        "geo_sample": gsm[0] if sample else "",
        "geo_series": series_ids[0] if series_ids else "",
        "geo_sample_description": "\n".join(sample.get("!Sample_description", [])),
        "geo_sample_characteristics": sample.get("!Sample_characteristics_ch1", []),
        "geo_sample_protocol": "\n".join(sample.get("!Sample_extract_protocol_ch1", [])),
        "geo_series_design": "\n".join(series.get("!Series_overall_design", [])),
        "geo_series_sample_ids": series.get("!Series_sample_id", []),
    }


def prepare(frozen, output, exclude_manifests):
    output.mkdir(parents=True, exist_ok=True)
    if (output / "candidate_freeze.json").exists():
        raise ValueError("Candidate panel is already locked")
    seen = {row["accession"] for kind in ("reserved", "fresh", "verification")
            for row in read_tsv(frozen / f"{kind}_source_sample.tsv")}
    for path in exclude_manifests:
        seen.update(row["accession"] for row in read_tsv(path))
    by_stratum = defaultdict(list)
    for row in read_tsv(frozen / "manifest.tsv"):
        if row["cohort"] == "reserved" and row["accession"] not in seen:
            by_stratum[row["discovery_stratum"]].append(row)
    order = lambda row: hashlib.sha256(("reviewer-closure-v1|" + row["bioproject"]).encode()).hexdigest()
    selected = [row for stratum, rows in sorted(by_stratum.items())
                for row in sorted(rows, key=order)[:(165 if stratum == "bulk" else 24)]]
    ids = {row["accession"] for row in selected}
    with gzip.open(frozen / "sources/review_evidence.jsonl.gz", "rt", encoding="utf-8") as handle:
        evidence = {raw["accession"]: raw for raw in map(json.loads, handle) if raw["accession"] in ids}
    if evidence.keys() != ids or len({row["bioproject"] for row in selected}) != len(selected):
        raise ValueError("Evidence and candidate IDs differ or projects repeat")
    manifest_path = output / "candidate_manifest.tsv"
    write_tsv(manifest_path, selected)
    source_path = output / "candidate_sources.jsonl"
    with source_path.open("w", encoding="utf-8", newline="\n") as handle:
        for row in selected:
            record = source(row, evidence[row["accession"]], frozen / "sources/geo_soft")
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
    freeze = {
        "n": len(selected),
        "selection": "First 165 bulk and up to 24 per near-neighbor stratum in a fixed BioProject hash order, from the reserved cohort excluding all earlier source audits",
        "additional_manifest_exclusions": [hashlib.sha256(path.read_bytes()).hexdigest()
                                           for path in exclude_manifests],
        "candidate_manifest_sha256": hashlib.sha256(manifest_path.read_bytes()).hexdigest(),
        "candidate_sources_sha256": hashlib.sha256(source_path.read_bytes()).hexdigest(),
    }
    (output / "candidate_freeze.json").write_text(json.dumps(freeze, indent=2) + "\n", encoding="utf-8")
    print(freeze)


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("frozen", type=Path)
    args.add_argument("output", type=Path)
    args.add_argument("--exclude-manifest", type=Path, action="append", default=[])
    parsed = args.parse_args()
    prepare(parsed.frozen, parsed.output, parsed.exclude_manifest)
