"""Build a compact blinded packet with reserve cases and preserve join keys."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

from source_panel import read_tsv, write_tsv


def prepare(root, archive, previous_workflow):
    sys.path.insert(0, str(previous_workflow.resolve()))
    import review

    blind = root / "independent_review"
    (blind / "sources").mkdir(parents=True, exist_ok=True)
    manifest = read_tsv(root / "candidate_manifest.tsv")
    write_tsv(blind / "manifest.tsv", manifest)
    identifiers = {row["accession"] for row in manifest}
    original = archive / "sources/review_evidence.jsonl.gz"
    exported = blind / "sources/review_evidence.jsonl.gz"
    with gzip.open(original, "rt", encoding="utf-8") as handle, gzip.open(
        exported, "wt", encoding="utf-8", newline="\n"
    ) as filtered:
        for value in handle:
            if json.loads(value)["accession"] in identifiers:
                filtered.write(value)
    geo_link = blind / "sources/geo_soft"
    if not geo_link.exists():
        geo_link.symlink_to((archive / "sources/geo_soft").resolve(), target_is_directory=True)

    freeze = {
        "frozen_manifest_sha256": hashlib.sha256((blind / "manifest.tsv").read_bytes()).hexdigest(),
        "n": len(identifiers),
        "selection": "333 new reserved projects, with backup bulk cases to preserve a feasible suitability denominator",
    }
    (blind / "panel_freeze.json").write_text(json.dumps(freeze, indent=2) + "\n", encoding="utf-8")
    (blind / "audit").mkdir(exist_ok=True)
    (blind / "audit/panel_freeze.json").write_text(json.dumps({
        "manifest_sha256": freeze["frozen_manifest_sha256"], "n": freeze["n"],
    }, indent=2) + "\n", encoding="utf-8")
    review.INSTRUCTIONS = review.INSTRUCTIONS.replace(
        "and the relevant study context is documented well enough to plan reanalysis.",
        "the read layout is identifiable, and deposited evidence documents independently sourced "
        "biological replicates by group for the intended comparison. Record the relevant contrast "
        "or sampling design and the source for biological replication.",
    )
    sys.argv = [__file__, str(blind)]
    review.main()


def freeze_predictions(root, archive):
    blinded = root / "independent_review"
    manifest = read_tsv(blinded / "manifest.tsv")
    destination = blinded / "predictions"
    destination.mkdir(exist_ok=True)
    mapped = {}
    for filename, original_filename, endpoints in (
        ("scout.tsv", "closure_final_scout.tsv", ("modality_group", "bulk_compatibility", "bulk_suitability")),
        ("structured_baseline.tsv", "structured_baseline.tsv", ("modality_group", "bulk_compatibility")),
    ):
        original = {row["accession"]: row for row in read_tsv(archive / "predictions" / original_filename)}
        rows = [{
            "accession": row["accession"],
            "endpoint": endpoint,
            "prediction": original[row["accession"]][endpoint],
        } for row in manifest for endpoint in endpoints]
        path = destination / filename
        write_tsv(path, rows)
        mapped[filename] = hashlib.sha256(path.read_bytes()).hexdigest()
    (destination / "run_summary.json").write_text(json.dumps({
        "manifest_sha256": hashlib.sha256((blinded / "manifest.tsv").read_bytes()).hexdigest(),
        "prediction_files_sha256": mapped,
    }, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("previous_workflow", type=Path)
    parser.add_argument("--include-frozen-predictions", action="store_true")
    args = parser.parse_args()
    prepare(args.root, args.archive, args.previous_workflow)
    if args.include_frozen_predictions:
        freeze_predictions(args.root, args.archive)
