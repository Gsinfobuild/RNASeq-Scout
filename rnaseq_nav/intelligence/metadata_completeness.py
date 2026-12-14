"""MINSEQE-inspired metadata checklist without a compliance score."""
from __future__ import annotations


def build_metadata_completeness(metadata, experiment_at_glance=None, sample_design_evidence=None):
    samples = list(getattr(experiment_at_glance, "study_experiments", []) or [])
    if not samples:
        samples = list(getattr(metadata, "study_experiments", []) or [])
    sample_rows = list(sample_design_evidence or [])
    attr_sets = [list(getattr(sample, "sample_attributes", []) or []) for sample in samples]
    all_attrs = [attribute for attributes in attr_sets for attribute in attributes]
    if not all_attrs:
        all_attrs = list(getattr(getattr(metadata, "sample", None), "attributes", []) or [])

    runs = set()
    for sample in samples:
        runs.update(str(value).strip() for value in (getattr(sample, "run_accessions", []) or []) if str(value).strip())
    run_accession = getattr(getattr(metadata, "run", None), "accession", "")
    if run_accession:
        runs.add(str(run_accession))

    mapped = [sample for sample in samples if getattr(sample, "sample_accession", "") and getattr(sample, "run_accessions", [])]
    factors = []
    factor_terms = ("condition", "treatment", "exposure", "control", "disease", "genotype", "time", "tissue", "cell type", "group", "factor")
    def is_factor(name):
        name = name.lower().replace("_", " ")
        return "protocol" not in name and any(term in name for term in factor_terms)
    for attribute in all_attrs:
        name = str(getattr(attribute, "display_name", "") or getattr(attribute, "harmonized_name", "") or getattr(attribute, "name", "")).strip()
        if name and is_factor(name):
            factors.append(name)
    factor_annotated_count = 0
    if samples:
        for sample in samples:
            attributes = list(getattr(sample, "sample_attributes", []) or [])
            if any(
                is_factor(str(getattr(attribute, "name", "")))
                for attribute in attributes
            ):
                factor_annotated_count += 1
    elif sample_rows:
        factor_annotated_count = sum(
            any(term in str(row.get("reported_attributes", "")).lower() for term in factor_terms)
            for row in sample_rows
        )
    protocols = [
        str(value).strip()
        for value in (
            getattr(getattr(metadata, "experiment", None), "construction_protocol", ""),
            *(getattr(sample, "construction_protocol", "") for sample in samples),
        ) if str(value or "").strip()
    ]
    replicate_fields = [
        str(getattr(attribute, "name", "") or getattr(attribute, "display_name", ""))
        for attribute in all_attrs
        if "replicate" in str(getattr(attribute, "name", "") or getattr(attribute, "display_name", "")).lower()
    ]

    def status(present, partial=False, missing_text="Not found in retrieved records"):
        return "Present" if present and not partial else "Partial" if present else missing_text

    total_samples = len(samples) or len(sample_rows)
    annotated_count = sum(bool(getattr(sample, "sample_attributes", [])) for sample in samples) if samples else sum(bool(row.get("reported_attributes")) for row in sample_rows)
    relationship_count = len(mapped)
    supplementary = {value for obj in [metadata, *samples]
                     for code, fields in getattr(obj, "source_records", {}).items()
                     if code.startswith(("GSE", "GSM")) and isinstance(fields, dict)
                     for field, values in fields.items() if "supplementary_file" in field.lower()
                     for value in values if str(value).startswith(("ftp://", "https://", "http://"))}
    checks = [
        {
            "requirement": "Raw sequencing records",
            "status": status(bool(runs)),
            "evidence": f"{len(runs)} run accession(s) represented in retrieved records." if runs else "No run accession was present in the retrieved records.",
            "scope": "Run/study",
        },
        {
            "requirement": "Sample annotations",
            "status": status(bool(all_attrs), bool(total_samples and annotated_count < total_samples)),
            "evidence": f"Attributes were available for {annotated_count} of {total_samples} retrieved sample records." if total_samples else (f"{len(all_attrs)} attribute(s) were available for the inspected sample." if all_attrs else "No sample attributes were available in this result."),
            "scope": "Sample",
        },
        {
            "requirement": "Experimental factors",
            "status": status(bool(factors), bool(factors and total_samples and factor_annotated_count < total_samples)),
            "evidence": "; ".join(sorted(set(factors))) if factors else "No condition, treatment, control, genotype, time, tissue, or group field was identified in retrieved sample attributes.",
            "scope": "Sample/study; labels require biological review",
        },
        {
            "requirement": "Library or sample-preparation protocol",
            "status": status(bool(protocols)),
            "evidence": f"{len(protocols)} protocol text field(s) were retrieved." if protocols else "No protocol text was retrieved for this result.",
            "scope": "Experiment/sample",
        },
        {
            "requirement": "Sample-to-run relationship",
            "status": status(bool(mapped), bool(mapped and len(mapped) < max(1, total_samples))),
            "evidence": f"Explicit sample-to-run links were available for {relationship_count} of {total_samples} retrieved experiment/sample records." if total_samples else "No study-level sample-to-run table was retrieved.",
            "scope": "Sample/run",
        },
        {
            "requirement": "Processed data files",
            "status": "Review supplementary files" if supplementary else "Not assessed",
            "evidence": (f"GEO lists {len(supplementary)} supplementary file(s). Check content, units and sample mapping."
                         if supplementary else "No processed data were verified. Check the source repository."),
            "scope": "Study",
        },
        {
            "requirement": "Replicate relationship",
            "status": "Partial" if replicate_fields else "Not established",
            "evidence": ("Replicate-related labels were found (" + "; ".join(sorted(set(replicate_fields))) + "); they do not establish biological independence." if replicate_fields else "No retrieved field established replicate relationships or biological independence."),
            "scope": "Sample/study",
        },
    ]
    return {
        "title": "Metadata checklist (MINSEQE-inspired)",
        "notice": "A planning checklist only; it is not a formal MINSEQE compliance assessment or a dataset quality score.",
        "checks": checks,
    }
