"""Offline inspection with no access to discovery categories or reference decisions."""
import argparse
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "benchmark" / n) for n in ("heldout_20261211", "reviewer_closure")]
from run import compatibility, fields_from_summary, package_digest, structured_baseline, scout_group, suitability
from source_panel import read_tsv, write_tsv


def load_source(path, expected, ids):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Archive hash mismatch for {path}")
    records = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for row in map(json.loads, f):
            key = row["accession"]
            if key in ids:
                if key in records:
                    raise ValueError("Duplicate archived accession")
                records[key] = row
    if records.keys() != ids:
        raise ValueError(f"Incomplete source coverage for {path}")
    return records


def replay(panel, archive, scout, output, mode):
    sys.path.insert(0, str(scout.resolve()))
    from rnaseq_nav.navigator import RNASeqNavigator
    from rnaseq_nav.evidence import source_enrichment
    lock = json.loads((panel / "freeze.json").read_text())
    manifest = panel / "experiments.tsv"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != lock["files"][manifest.name]:
        raise ValueError("Experiment manifest changed")
    ids = {r["accession"] for r in read_tsv(manifest)}
    if len(ids) != 600:
        raise ValueError("Expected 600 distinct accessions")
    sources = archive / "sources"
    geo = sources / "geo_soft"
    h = hashlib.sha256()
    for path in sorted(geo.glob("*.soft.gz")):
        h.update((path.name + ":" + hashlib.sha256(path.read_bytes()).hexdigest() + "\n").encode())
    if h.hexdigest() != lock["geo_sha256"]:
        raise ValueError("Frozen GEO snapshot changed")
    def records(name):
        return load_source(sources / name, lock["inputs"]["expanded_6050/sources/" + name], ids)
    summary = records("sra_summary.jsonl.gz")
    raw = records("review_evidence.jsonl.gz")
    nav = RNASeqNavigator(email=os.environ.get("NCBI_EMAIL", "offline@example.org"))
    requested = set()

    def methods(accession):
        requested.add(accession)
        if mode == "no_package":
            return ""
        return "\n".join(dict.fromkeys(raw[accession].get(k) for k in
            ("design_description", "construction_protocol") if raw[accession].get(k)))

    def geo_record(accession):
        path = geo / f"{accession}.soft.gz"
        if not path.is_file():
            # Keep the warning portable and keep local paths out of published logs.
            raise FileNotFoundError(f"No archived GEO record for {accession}")
        return gzip.decompress(path.read_bytes()).decode()

    rows = []
    def no_enrichment(accession, **kwargs):
        return source_enrichment.SourceAwareEvidence(accession=accession, retrieval_status="Offline benchmark")
    with (patch.object(nav.discovery.client, "fetch", side_effect=lambda key: [summary[key]]),
          patch.object(nav.discovery.client, "fetch_experiment_methods", side_effect=methods),
          patch.object(nav.discovery.geo_client, "fetch", side_effect=geo_record),
          patch.object(source_enrichment, "enrich_source_evidence", side_effect=no_enrichment),
          patch("socket.socket.connect", side_effect=RuntimeError("Network is disabled for replay"))):
        for key in sorted(ids):
            fields, _ = fields_from_summary(summary[key])
            _, base, rule = structured_baseline(fields)
            result = nav.inspect(key)
            if not result.success or not result.modality_insight or not result.suitability_insight:
                raise ValueError(f"Inspection failed for {key}: {result.error}")
            m = result.modality_insight
            call = compatibility(m)
            rows.append(dict(accession=key, structured=base, rule=rule, strategy=fields[0], source=fields[1],
                selection=fields[2], scout=call, assay=m.modality, group=scout_group(m),
                suitability=suitability(result.suitability_insight, call),
                exact_methods_requested=int(key in requested), rationale=m.rationale,
                evidence=json.dumps(m.observed_evidence, ensure_ascii=False),
                warnings=json.dumps(result.retrieval_warnings + m.warnings, ensure_ascii=False)))
    write_tsv(output, rows)
    receipt = dict(n=len(rows), mode=mode, package_sha256=package_digest(scout),
        manifest_sha256=lock["files"][manifest.name], output_sha256=hashlib.sha256(output.read_bytes()).hexdigest(),
        exact_methods_requests=len(requested))
    output.with_suffix(".json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(receipt)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("panel", "archive", "scout", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--mode", choices=["full", "no_package"], default="full")
    replay(**vars(parser.parse_args()))
