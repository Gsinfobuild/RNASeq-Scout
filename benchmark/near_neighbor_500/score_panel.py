"""Paired agreement on the locked compatibility endpoint, including abstentions."""
import argparse
from collections import Counter
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reviewer_closure"))
from source_panel import read_tsv, write_tsv


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def index(path):
    rows = read_tsv(path)
    result = {r["accession"]: r for r in rows}
    if len(result) != 600 or len(rows) != 600:
        raise ValueError(f"Expected 600 distinct experiments in {path}")
    return result


def compare(panel, runs, output):
    lock = json.loads((panel / "freeze.json").read_text())
    for name, expected in lock["files"].items():
        if digest(panel / name) != expected:
            raise ValueError(f"Panel changed: {name}")
    refs = index(panel / "reference.tsv")
    if len({r["bioproject"] for r in refs.values()}) != 600:
        raise ValueError("Project repetition")
    predictions = {}
    receipts = {}
    for name in ("before", "after", "no_package"):
        path = runs / (name + ".tsv")
        receipt = json.loads(path.with_suffix(".json").read_text())
        if (receipt["output_sha256"] != digest(path)
                or receipt["manifest_sha256"] != lock["files"]["experiments.tsv"]
                or receipt["mode"] != ("no_package" if name == "no_package" else "full")):
            raise ValueError(f"Prediction provenance mismatch for {name}")
        predictions[name] = index(path)
        receipts[name] = receipt
        if predictions[name].keys() != refs.keys():
            raise ValueError("Prediction IDs differ from locked references")
    if receipts["after"]["package_sha256"] != receipts["no_package"]["package_sha256"]:
        raise ValueError("Ablation must use the revised implementation")
    comparisons = []
    for key, ref in refs.items():
        if len({model[key]["structured"] for model in predictions.values()}) != 1:
            raise ValueError("Structured baseline changed between runs")
        calls = {name: model[key]["scout"] for name, model in predictions.items()}
        call = predictions["after"][key]
        comparisons.append(dict(**ref, structured=call["structured"], **calls, assay=call["assay"],
            rationale=call["rationale"], strategy=call["strategy"], selection=call["selection"],
            source=call["source"], exact_methods_requested=call["exact_methods_requested"]))
    near = [r for r in comparisons if r["panel"] != "bulk_check"]
    sets = {"near": near}
    sets.update({name: [r for r in comparisons if r["panel"] == name]
                 for name in ("historical", "addition", "bulk_check")})
    sets.update({s: [r for r in near if r["discovery_stratum"] == s] for s in sorted(lock["near_strata"])})
    sets.update({s: [r for r in near if r["bulk_compatibility"] == s] for s in ("compatible", "incompatible")})
    sets["near_plus_controls"] = comparisons
    scores = []
    for group, rows in sets.items():
        stats = dict(group=group, n=len(rows))
        for name in ("structured", "before", "no_package", "after"):
            stats[name] = sum(r[name] == r["bulk_compatibility"] for r in rows)
        stats["after_percent"] = round(100 * stats["after"] / len(rows), 2)
        stats["abstentions"] = sum(r["after"] == "uncertain" for r in rows)
        for name in ("structured", "before", "no_package"):
            stats["gain_vs_" + name] = sum(r["after"] == r["bulk_compatibility"] != r[name] for r in rows)
            stats["loss_vs_" + name] = sum(r[name] == r["bulk_compatibility"] != r["after"] for r in rows)
        scores.append(stats)
    if [(s["n"], s["structured"], s["before"]) for s in scores if s["group"] == "historical"] != [(112, 39, 79)]:
        raise ValueError("Historical compatibility benchmark was not reproduced")
    if len(near) != 500:
        raise ValueError("Incorrect primary denominator")
    output.mkdir(exist_ok=True, parents=True)
    write_tsv(output / "scores.tsv", scores)
    write_tsv(output / "comparisons.tsv", comparisons)
    remaining = [r for r in near if r["after"] != r["bulk_compatibility"]]
    if remaining:
        write_tsv(output / "disagreements.tsv", remaining)
    summary = dict(status=lock["status"], endpoint="Bulk compatibility agreement. Uncertain calls count as mismatches.",
        target=500, achieved=scores[0]["after"], reference_sha256=lock["files"]["reference.tsv"],
        receipts=receipts, scores=scores, confusion={
            method: {label: dict(Counter(r[method] for r in near if r["bulk_compatibility"] == label))
                     for label in ("compatible", "incompatible")} for method in ("structured", "before", "no_package", "after")})
    (output / "scores.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    for row in scores:
        print(row["group"], row["n"], row["structured"], row["before"], row["no_package"], row["after"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("panel", "runs", "output"):
        parser.add_argument(key, type=Path)
    compare(**vars(parser.parse_args()))
