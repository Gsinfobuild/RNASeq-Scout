"""Extend the existing 112-case panel using archived metadata only."""
import argparse
import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reviewer_closure"))
from source_panel import read_tsv, source, write_tsv
from source_reference import assay


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def order(row):
    return hashlib.sha256(("near-neighbor-extension-v1|" + row["bioproject"]).encode()).hexdigest()


def select(pool, n):
    """Fill the least represented discovery strata first, breaking ties by name."""
    groups = defaultdict(list)
    for row in sorted(pool, key=order, reverse=True):
        groups[row["discovery_stratum"]].append(row)
    counts = Counter()
    selected = []
    while len(selected) < n:
        key = min((k for k in groups if groups[k]), key=lambda k: (counts[k], k))
        selected.append(groups[key].pop())
        counts[key] += 1
    return selected


def freeze(bench, output):
    if (output / "freeze.json").exists():
        raise ValueError("Panel already frozen. Use a new output directory.")
    output.mkdir(parents=True, exist_ok=True)
    archive = bench / "expanded_6050"
    original = bench / "reviewer_verification"
    references = original / "provisional_reference.tsv"
    if digest(references) != json.loads((original / "reference_freeze.json").read_text())["reference_sha256"]:
        raise ValueError("Historical reference hash mismatch")
    old = read_tsv(references)
    retained = [r for r in old if r["technical_scope"] == "near_neighbor" and r["source_assay"] != "unresolved"]
    controls = [r for r in old if r["in_primary_suitability_panel"] == "yes"]
    if (len(retained), len(controls)) != (112, 100):
        raise ValueError("Unexpected historical panel")
    exclusions = [archive / (kind + "_source_sample.tsv") for kind in ("reserved", "fresh", "verification")]
    exclusions += [bench / "heldout_20261211/audit/preliminary_disagreements.tsv"]
    exclusions += [bench / name / "candidate_manifest.tsv" for name in ("reviewer_closure", "reviewer_verification")]
    seen = {r["accession"] for path in exclusions for r in read_tsv(path)}
    manifest = read_tsv(archive / "manifest.tsv")
    by_id = {r["accession"]: r for r in manifest}
    if len(manifest) != 6050 or len(by_id) != 6050 or len({r["bioproject"] for r in manifest}) != 6050:
        raise ValueError("Archive must contain 6050 unique experiments and projects")
    sources = archive / "sources"
    with gzip.open(sources / "review_evidence.jsonl.gz", "rt", encoding="utf-8") as f:
        raw = {r["accession"]: r for r in map(json.loads, f)}
    screened, eligible = [], []
    for row in manifest:
        if row["discovery_stratum"] == "bulk":
            continue
        key = row["accession"]
        status = "previous_panel_or_audit"
        if key not in seen:
            rec = source(row, raw[key], sources / "geo_soft")
            label, kind, excerpt = assay(rec)
            status = "eligible" if label else "unresolved"
            if label:
                eligible.append(dict(accession=key, bioproject=row["bioproject"], discovery_stratum=row["discovery_stratum"],
                    source_assay=label, bulk_compatibility="compatible" if label == "bulk" else "incompatible",
                    assay_evidence_type=kind, assay_evidence=excerpt, geo_sample=rec["geo_sample"],
                    sra_url="https://www.ncbi.nlm.nih.gov/sra/" + key))
        screened.append(dict(accession=key, bioproject=row["bioproject"], stratum=row["discovery_stratum"], status=status))
    additions = select(eligible, 388)
    reference = []
    for name, rows in (("historical", retained), ("addition", additions), ("bulk_check", controls)):
        for row in rows:
            orig = by_id[row["accession"]]
            if orig["bioproject"] != row["bioproject"] or orig["bioproject"] != raw[row["accession"]]["bioproject"]:
                raise ValueError("Incorrect project linkage")
            reference.append(dict(panel=name, cohort=orig["cohort"], **{k: row[k] for k in additions[0]}))
    ids = {r["accession"]: r["panel"] for r in reference}
    if len(ids) != 600:
        raise ValueError("Duplicate experiment")
    for row in screened:
        row["status"] = ids.get(row["accession"], row["status"])
    write_tsv(output / "reference.tsv", reference)
    write_tsv(output / "screening.tsv", screened)
    # The replay input has no labels, cohort, discovery categories or reference text.
    write_tsv(output / "experiments.tsv", [dict(accession=k) for k in sorted(ids)])
    paths = exclusions + [references, archive / "manifest.tsv", sources / "review_evidence.jsonl.gz",
                          sources / "sra_summary.jsonl.gz"]
    lock = dict(status="Preliminary automated source rubric. Independent review pending.",
        selection="112 unchanged historical labels plus 388 additional projects selected by round-robin and SHA-256",
        screening=dict(Counter(r["status"] for r in screened)), additional_eligible=len(eligible),
        near_strata=dict(Counter(r["discovery_stratum"] for r in reference if r["panel"] != "bulk_check")),
        near_reference=dict(Counter(r["bulk_compatibility"] for r in reference if r["panel"] != "bulk_check")),
        historical_sha256=digest(references), inputs={str(p.relative_to(bench)): digest(p) for p in paths},
        files={name: digest(output / name) for name in ("reference.tsv", "screening.tsv", "experiments.tsv")})
    geo = sources / "geo_soft"
    h = hashlib.sha256()
    for path in sorted(geo.glob("*.soft.gz")):
        h.update((path.name + ":" + digest(path) + "\n").encode())
    lock["geo_sha256"] = h.hexdigest()
    (output / "freeze.json").write_text(json.dumps(lock, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(lock, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    freeze(args.benchmark, args.output)
