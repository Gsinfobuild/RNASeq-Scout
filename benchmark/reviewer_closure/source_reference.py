"""Build a provisional reference from deposited descriptions before scoring Scout."""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

from source_panel import read_tsv, write_tsv


ASSAY_LABELS = {
    "single_nucleus": r"\b(?:snRNA[ -]?seq|single[ -]nucl(?:eus|ei)\s+(?:RNA|transcriptom|capture)|single nuclei libraries)",
    "single_cell": r"\b(?:scRNA[ -]?seq|single[ -]cell\s+(?:RNA|transcriptom|gene expression)|cell[- ]specific barcod|individually barcoded cells)",
    "small_rna": r"\b(?:small[ -]RNA|miRNA|piRNA|microRNA|ncRNA)[ -]?(?:seq| librar| profil| sequencing)|\b(?:TruSeq|NEBNext).*?Small RNA",
    "long_read": r"\b(?:Iso[ -]Seq|PacBio[ -]HiFi|Oxford Nanopore|long[ -]read (?:RNA|cDNA)|direct RNA seq|SMRTbell)\b",
    "ribosome": r"\b(?:ribo[ -]seq|ribosome profil|ribosome[ -]protected|ribosome footprints?|ribosomal footprints?)",
    "rna_ip": r"\b(?:[a-z]*CLIP|RIP|MeRIP|m6A)[ -]?(?:seq| sequencing)|\b(?:immunoprecipit|IP)(?:ated|ation|[ _-]library)",
    "targeted": r"\b(?:TempO[ -]?Seq|AmpliSeq|V\(?D\)?J|TCR|BCR|targeted (?:RNA|transcript)|NanoString|probe[- ]based|capture panel)\b",
}
MOLECULAR_WORKFLOW = (
    r"\b(?:poly[\s(-]*a[\s)]*(?:\W{0,4}(?:select|enrich)|mRNA)|"
    r"oligo[ -]d[tT]|rRNA[^.;\n]{0,18}(?:deplet|remov)|"
    r"ribosomal RNA (?:deplet|remov)|Ribo[ -]?(?:zero|minus)|"
    r"TruSeq[^.;\n]{0,55}(?:mRNA|total RNA|Stranded RNA)|"
    r"(?:mRNA|total RNA)[^.;\n]{0,50}(?:library|librar(?:y|ies) prep)|"
    r"(?:RNA|mRNA) (?:was|were) (?:extracted|isolated)|"
    r"(?:extraction|isolation) of (?:total )?(?:RNA|mRNA)|"
    r"RNA[ -]seq librar(?:y|ies)|bulk[ -]*RNA[ -]*seq|transcriptome librar(?:y|ies))"
)
BULK_INPUT = r"(?<!\w)(?:bulk[ -]*RNA[ -]*seq|input|total RNA[ -]seq|(?:pooled|whole)[ -]tissue)(?!\w)"
METHOD_POINTER = r"\b(?:prepared|generated|constructed|sequenced|profiled|performed|enrichment|capture|extract|libraries|library|kit)\w*"
BIOLOGICAL = r"\b(?:biological replicate|biological sample|independent sample|individual animal|independent librar)\w*"
GROUP = r"\b(?:group|condition|time[ -]?point|time course|genotype|treatment|control|dose|samples? from|replicates? of)\w*"
NUMERIC_OR_PLURAL = r"\b(?:[2-9]\d*|1\d+|two|three|four|five|six|seven|eight|nine|ten|duplicate|triplicate|independent)\b"
NONAFFIRMATIVE = r"\b(?:technical replicates only|single biological replicate|planned|if possible|up to|only one|at most)\b"


def excerpt(text, pattern):
    match = re.search(pattern, text, re.I)
    if not match:
        return ""
    return " ".join(text[max(0, match.start()-60):match.end()+105].split())


def assay(record):
    stratum = record["discovery_stratum"]
    title = " ".join(record[key] for key in ("title", "sample_title", "geo_sample_description"))
    methods = "\n".join(dict.fromkeys(record[key] for key in
        ("experiment_design", "experiment_protocol", "geo_sample_protocol") if record[key]))
    conventional = excerpt(methods, MOLECULAR_WORKFLOW)
    bulk_marker = excerpt(title, BULK_INPUT)
    if stratum != "bulk":
        pattern = ASSAY_LABELS[stratum]
        direct = excerpt(title, pattern)
        method = excerpt(methods, pattern)
        dedicated = excerpt(record["study_title"], pattern)
        if direct and (stratum not in {"long_read", "targeted"} or method or dedicated):
            if not (bulk_marker and not method):
                return stratum, "indexed accession label", direct
        if method and (not bulk_marker or direct) and re.search(METHOD_POINTER, method, re.I):
            distinct = {kind for kind, signature in ASSAY_LABELS.items()
                        if kind != stratum and re.search(signature, methods, re.I)}
            if not distinct or dedicated or direct:
                return stratum, "indexed protocol or experiment design", method
        if conventional and bulk_marker and not direct:
            return "bulk", "indexed conventional comparator within a mixed study", conventional
        if not methods and dedicated:
            return "", "project title alone", dedicated
        return "", "assay requires manual adjudication", method or direct or conventional or title[:180]
    conflicts = {kind for kind, pattern in ASSAY_LABELS.items()
                 if re.search(pattern, title, re.I)}
    if conflicts and not bulk_marker:
        return "", "indexed title suggests a specialized or mixed assay", title[:200]
    specialist_protocol = any(re.search(pattern, methods, re.I) for pattern in ASSAY_LABELS.values())
    if conventional and record["layout"] and record["run_accessions"] and (bulk_marker or not specialist_protocol):
        return "bulk", "indexed conventional library preparation with a linked run", conventional
    return "", "conventional study label requires stronger indexed evidence", conventional or title[:180]


def suitability(record):
    if not record["organism"] or not record["run_accessions"]:
        return "insufficient_information", "The archived record lacks an organism or an addressable linked run."
    if not record["layout"]:
        return "potentially_suitable", "The submission has a run and organism, but sequencing read layout is missing."
    for key in ("geo_series_design", "experiment_design", "experiment_protocol", "geo_sample_protocol"):
        text = record[key]
        if any(re.search(pattern, text, re.I) for pattern in ASSAY_LABELS.values()):
            continue
        for sentence in re.split(r"[\n.!?]+(?=\s|$)", text):
            if (re.search(BIOLOGICAL, sentence, re.I) and re.search(GROUP, sentence, re.I)
                and re.search(NUMERIC_OR_PLURAL, sentence, re.I) and not re.search(NONAFFIRMATIVE, sentence, re.I)):
                note = " ".join(sentence.strip().split())
                return "suitable", f"{key}: {note[:410]}"
    return "potentially_suitable", (
        "A compatible indexed library, organism and linked run are documented. "
        "An assessable biological replicate structure by group was not resolved from the archived design and protocol."
    )


def generate(root):
    manifest = read_tsv(root / "candidate_manifest.tsv")
    records_path = root / "candidate_sources.jsonl"
    initial = json.loads((root / "candidate_freeze.json").read_text(encoding="utf-8"))
    if hashlib.sha256(records_path.read_bytes()).hexdigest() != initial["candidate_sources_sha256"]:
        raise ValueError("Sources differ from their frozen hash")
    with records_path.open(encoding="utf-8") as handle:
        evidence = {record["accession"]: record for record in map(json.loads, handle)}
    rows = []
    common_groups = {"single_cell": "cell_resolved_rna", "single_nucleus": "cell_resolved_rna",
                     "small_rna": "small_or_noncoding_rna", "bulk": "bulk_rna"}
    bulk_assessed = 0
    for row in manifest:
        record = evidence[row["accession"]]
        observed, source_type, text = assay(record)
        eligible = observed == "bulk" and row["discovery_stratum"] == "bulk" and bulk_assessed < 100
        if eligible:
            bulk_assessed += 1
        suitability_label, suitability_note = suitability(record) if eligible else ("", "")
        rows.append({
            "accession": record["accession"],
            "bioproject": record["bioproject"],
            "case_id": row["case_id"],
            "discovery_stratum": row["discovery_stratum"],
            "technical_scope": "near_neighbor" if row["discovery_stratum"] != "bulk" else "bulk_candidate",
            "reference_method": "provisional_source_rubric",
            "source_assay": observed or "unresolved",
            "modality_group": common_groups.get(observed, "other_specialized_rna") if observed else "unresolved",
            "bulk_compatibility": ("compatible" if observed == "bulk" else "incompatible") if observed else "unresolved",
            "in_primary_suitability_panel": "yes" if eligible else "no",
            "bulk_suitability": suitability_label,
            "assay_evidence_type": source_type,
            "assay_evidence": text,
            "suitability_evidence": suitability_note,
            "geo_sample": record["geo_sample"],
            "geo_series": record["geo_series"],
            "sra_url": "https://www.ncbi.nlm.nih.gov/sra/" + record["accession"],
        })
    review = root / "provisional_reference.tsv"
    write_tsv(review, rows)
    summary = {
        "status": "Provisional evidence rubric. Independent reviewer adjudication pending.",
        "reference_sha256": hashlib.sha256(review.read_bytes()).hexdigest(),
        "source_panel": dict(Counter(row["discovery_stratum"] for row in rows)),
        "near_neighbors_assessable": sum(row["technical_scope"] == "near_neighbor" and
                                       row["source_assay"] != "unresolved" for row in rows),
        "suitability_reference_distribution": dict(Counter(row["bulk_suitability"] for row in rows
                                                           if row["in_primary_suitability_panel"] == "yes")),
    }
    (root / "reference_freeze.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    generate(parser.parse_args().root)
