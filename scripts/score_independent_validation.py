#!/usr/bin/env python3
"""Score a frozen prediction TSV against independent reviewer labels."""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def read_rows(path: Path, label_name: str) -> dict[tuple[str, str], str]:
    rows: dict[tuple[str, str], str] = {}
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"accession", "endpoint", label_name}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"{path} must contain columns: {', '.join(sorted(required))}")
        for line_number, row in enumerate(reader, start=2):
            accession = (row.get("accession") or "").strip().upper()
            endpoint = (row.get("endpoint") or "").strip()
            label = " ".join((row.get(label_name) or "").split())
            if not accession or not endpoint or not label:
                raise ValueError(f"{path}:{line_number}: accession, endpoint, and {label_name} are required")
            key = (accession, endpoint)
            if key in rows:
                raise ValueError(f"{path}:{line_number}: duplicate key {key}")
            rows[key] = label
    return rows


def wilson(successes: int, total: int) -> list[float] | None:
    if not total:
        return None
    z = 1.959963984540054
    p = successes / total
    denom = 1 + z * z / total
    center = (p + z * z / (2 * total)) / denom
    half = z * ((p * (1 - p) / total + z * z / (4 * total * total)) ** 0.5) / denom
    return [round(max(0.0, center - half) * 100, 2), round(min(1.0, center + half) * 100, 2)]


def score(predictions: dict, references: dict) -> dict:
    missing_predictions = sorted(set(references) - set(predictions))
    missing_references = sorted(set(predictions) - set(references))
    if missing_predictions or missing_references:
        raise ValueError(
            f"Key mismatch: {len(missing_predictions)} reference row(s) lack predictions; "
            f"{len(missing_references)} prediction row(s) lack references."
        )
    by_endpoint = defaultdict(list)
    for key, reference in references.items():
        predicted = predictions[key]
        by_endpoint[key[1]].append((reference, predicted))

    results = {}
    for endpoint, pairs in sorted(by_endpoint.items()):
        correct = sum(reference == predicted for reference, predicted in pairs)
        matrix = Counter((reference, predicted) for reference, predicted in pairs)
        labels = sorted({value for pair in pairs for value in pair}, key=str.casefold)
        results[endpoint] = {
            "n": len(pairs),
            "exact_matches": correct,
            "agreement_percent": round(100 * correct / len(pairs), 2),
            "wilson_95_ci_percent": wilson(correct, len(pairs)),
            "confusion_matrix": {
                "labels": labels,
                "rows_reference_columns_prediction": {
                    reference: {predicted: matrix[(reference, predicted)] for predicted in labels}
                    for reference in labels
                },
            },
        }
    return {"n_accession_endpoint_pairs": len(references), "endpoints": results}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", required=True, type=Path, help="Frozen Scout output TSV; columns accession, endpoint, prediction")
    parser.add_argument("--references", required=True, type=Path, help="Independent review TSV; columns accession, endpoint, reference")
    parser.add_argument("--output", type=Path, help="Optional JSON output path")
    args = parser.parse_args()
    report = score(read_rows(args.predictions, "prediction"), read_rows(args.references, "reference"))
    rendered = json.dumps(report, indent=2, ensure_ascii=False)
    if args.output:
        args.output.write_text(rendered + "\n", encoding="utf-8")
    print(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
