"""Create independently ordered blank forms, source records and a separate unblinded audit."""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reviewer_closure"))
from source_panel import read_tsv, source, write_tsv


def build(panel, archive, destination):
    lock = json.loads((panel / "freeze.json").read_text())
    manifest = panel / "experiments.tsv"
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != lock["files"][manifest.name]:
        raise ValueError("Experiment manifest digest mismatch")
    ids = {r["accession"] for r in read_tsv(manifest)}
    folder = destination / "blinded"
    folder.mkdir(parents=True, exist_ok=True)
    if any(folder.glob("*.tsv")):
        raise ValueError("Choose an empty destination to protect existing reviews")
    with gzip.open(archive / "sources/review_evidence.jsonl.gz", "rt", encoding="utf8") as handle:
        records = {r["accession"]: r for r in map(json.loads, handle) if r["accession"] in ids}
    if len(records) != 600:
        raise ValueError("Missing archived experiment")
    evidence = []
    for key, row in sorted(records.items()):
        item = source(dict(accession=key, bioproject=row["bioproject"], discovery_stratum=""),
                      row, archive / "sources/geo_soft")
        evidence.append(dict(accession=key, bioproject=row["bioproject"], experiment_title=row["title"],
            strategy=row["library_strategy"], source=row["library_source"], selection=row["library_selection"],
            layout=row["library_layout"], sample_title=row["sample_title"], geo_sample=item["geo_sample"],
            sample_description=item["geo_sample_description"], sample_protocol=item["geo_sample_protocol"],
            design=item["experiment_design"], protocol=item["experiment_protocol"], study_title=item["study_title"],
            sra_url="https://www.ncbi.nlm.nih.gov/sra/" + key))
    write_tsv(folder / "source_evidence.tsv", evidence)
    for code in ("A", "B", "C"):
        order = sorted(ids, key=lambda k: hashlib.sha256(("review-v1|" + code + "|" + k).encode()).digest())
        write_tsv(folder / f"reviewer_{code}.tsv", [dict(accession=k, bulk_compatibility="", library_type="",
            evidence_field="", supporting_quote="", reason="", reviewer_id="", date="") for k in order])
    (folder / "instructions.md").write_text(
        "# Independent compatibility review\n\n"
        "Use your assigned blank form and source_evidence.tsv. Match rows by accession. "
        "The 600 experiments are shuffled across the near-neighbor panel and bulk controls. "
        "Work independently before seeing anyone else's decisions. No assessments are prefilled.\n\n"
        "For each exact library, enter compatible, incompatible or uncertain for standard bulk RNA-seq analysis. "
        "Record the assay type, the field and a quotation supporting your judgment. "
        "A study can include different assays. Distinguish the indexed sample from companion arms and controls. "
        "A shared protocol or the name of a low-input kit alone may be insufficient. "
        "Use the SRA link for additional evidence and document any external sources in the reason column. "
        "Preserve uncertain cases, identify yourself and date the review. "
        "Compatibility is separate from replication or suitability for a specific contrast.\n",
        encoding="utf8")
    # Only the unblinded audit reads scores, after all reviewer materials have been written.
    by_key = {r["accession"]: r for r in evidence}
    audit = []
    for row in read_tsv(panel / "disagreements.tsv"):
        key = row["accession"]
        item = by_key[key]
        if re.search(r"\binput\b", item["experiment_title"].replace("_", " "), re.I) or row["discovery_stratum"] == "rna_ip":
            question = "Is the indexed library an input, a conventional companion or a captured fraction?"
        elif row["discovery_stratum"] in {"single_cell", "single_nucleus"}:
            question = "Is there evidence for individual cell or nucleus resolution beyond the project title or kit name?"
        else:
            question = "Which of the RNA and specialized library preparations applies to this sample?"
        audit.append(dict(accession=key, question=question, stratum=row["discovery_stratum"],
            provisional=row["bulk_compatibility"], scout=row["after"], structured=row["structured"],
            previous=row["before"], reference_excerpt=row["assay_evidence"], scout_reason=row["rationale"],
            **{k: v for k, v in item.items() if k != "accession"}))
    if audit:
        write_tsv(destination / "unblinded_disagreements.tsv", audit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "archive", "destination"):
        parser.add_argument(name, type=Path)
    build(**vars(parser.parse_args()))
