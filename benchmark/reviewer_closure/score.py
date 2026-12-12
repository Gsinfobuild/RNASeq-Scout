"""Measure source-rubric agreement on locked, discovery-independent projects."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

from source_panel import read_tsv, write_tsv


MODELS = {
    "structured": "structured_baseline.tsv",
    "original": "original_scout.tsv",
    "previous": "verified_scout.tsv",
}
ASSAY_ENDPOINTS = ("modality_group", "bulk_compatibility")
SUITABILITY_ENDPOINT = "bulk_suitability"


def summarize_endpoint(rows, endpoint, predictions):
    model_stats = {}
    for name, files in predictions.items():
        if endpoint not in next(iter(files.values())):
            continue
        table = Counter((row[endpoint], files[row["accession"]][endpoint]) for row in rows)
        labels = sorted({expected for expected, _ in table} | {found for _, found in table})
        model_stats[name] = {
            "matches": sum(count for (expected, found), count in table.items() if expected == found),
            "n": len(rows),
            "confusion": {expected: {found: table[expected, found] for found in labels
                         if table[expected, found]} for expected in labels if any(table[expected, p] for p in labels)},
        }
    paired = {}
    for name in ("structured", "original", "previous"):
        if name not in model_stats:
            continue
        counts = Counter()
        for row in rows:
            accession = row["accession"]
            expected = row[endpoint]
            first = predictions[name][accession][endpoint] == expected
            revised = predictions["revised"][accession][endpoint] == expected
            counts["both_agree" if first and revised else "comparison_only" if first else
                   "revised_only" if revised else "neither_agrees"] += 1
        paired[name] = dict(counts)
    return {"reference": dict(Counter(row[endpoint] for row in rows)), "models": model_stats, "paired": paired}


def score(root, replay, run):
    published = root / "provisional_reference.tsv"
    reference_lock = json.loads((root / "reference_freeze.json").read_text(encoding="utf-8"))
    if hashlib.sha256(published.read_bytes()).hexdigest() != reference_lock["reference_sha256"]:
        raise ValueError("The provisional reference changed after it was locked")
    reference = read_tsv(published)
    models = {**MODELS, "revised": f"{run}_scout.tsv"}
    predictions = {model: {row["accession"]: row for row in read_tsv(replay / "predictions" / filename)}
                   for model, filename in models.items()}
    keys = {row["accession"] for row in read_tsv(replay / "manifest.tsv")}
    if len(keys) != 6050 or any(set(rows) != keys for rows in predictions.values()):
        raise ValueError("Predictions do not cover the same 6,050-case manifest")
    suited = [row for row in reference if row["in_primary_suitability_panel"] == "yes"]
    near = [row for row in reference if row["technical_scope"] == "near_neighbor"]
    scope = suited + near
    assay = [row for row in scope if row["bulk_compatibility"] != "unresolved"]
    groups = sorted({row["discovery_stratum"] for row in scope})
    stats = {
        "reference_status": "Provisional source rubric applied without prediction columns. Independent reviewer TSVs pending.",
        "n_replayed": len(keys),
        "benchmark_source_cases": len(scope),
        "assay_assessable": len(assay),
        "near_neighbors_eligible": len(near),
        "near_neighbors_assessable": sum(row["bulk_compatibility"] != "unresolved" for row in near),
        "assay_endpoints": {endpoint: summarize_endpoint(assay, endpoint, predictions)
                            for endpoint in ASSAY_ENDPOINTS},
        "suitability_endpoint": summarize_endpoint(suited, SUITABILITY_ENDPOINT, predictions),
        "compatibility_by_stratum": {
            group: summarize_endpoint([row for row in assay if row["discovery_stratum"] == group],
                                      "bulk_compatibility", predictions)
            for group in groups
        },
        "revised_replay": json.loads((replay / "predictions" / f"{run}_run.json").read_text(encoding="utf-8")),
    }
    comparisons = []
    for row in scope:
        accession = row["accession"]
        for endpoint in (*ASSAY_ENDPOINTS, SUITABILITY_ENDPOINT):
            if not row[endpoint]:
                continue
            comparison = {
                "accession": accession, "bioproject": row["bioproject"], "discovery_stratum": row["discovery_stratum"],
                "endpoint": endpoint, "reference": row[endpoint], "assay_evidence": row["assay_evidence"],
                "suitability_evidence": row["suitability_evidence"], "sra_url": row["sra_url"],
            }
            for name in models:
                comparison[name] = predictions[name][accession].get(endpoint, "")
            comparisons.append(comparison)
    write_tsv(root / "provisional_comparison.tsv", comparisons)
    (root / "benchmark_results.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    for name, summary in (list(stats["assay_endpoints"].items()) +
                          [(SUITABILITY_ENDPOINT, stats["suitability_endpoint"])]):
        print(name, summary["reference"], {model: (counts["matches"], counts["n"])
                                             for model, counts in summary["models"].items()}, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--run", default="closure")
    args = parser.parse_args()
    score(args.root, args.replay, args.run)
