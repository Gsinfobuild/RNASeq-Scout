"""Build a source-linked ledger of retrieved metadata and Scout interpretations."""
from __future__ import annotations

from typing import Any
from urllib.parse import quote


def _value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, (list, tuple, set)):
        return "; ".join(str(item) for item in value if item not in (None, ""))
    return str(value).strip()


def _record_url(identifier: str) -> str:
    accession = _value(identifier).upper()
    if not accession:
        return ""
    if accession.startswith(("GSE", "GSM")):
        return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={quote(accession)}"
    if accession.startswith(("SAMN", "SAMEA", "SAMD")):
        return f"https://www.ncbi.nlm.nih.gov/biosample/{quote(accession)}"
    if accession.startswith(("PRJNA", "PRJNB", "PRJEB", "PRJDB")):
        return f"https://www.ncbi.nlm.nih.gov/bioproject/{quote(accession)}"
    return f"https://www.ncbi.nlm.nih.gov/sra/?term={quote(accession)}"


def build_evidence_ledger(
    accession: str,
    metadata: Any,
    modality_insight: Any = None,
    design_insight: Any = None,
    suitability_insight: Any = None,
    sample_design_evidence: list[dict] | None = None,
    source_aware_evidence: Any = None,
) -> list[dict[str, str]]:
    """Return rows with value, source scope, source URL and evidence type.

    Repository fields remain labelled as observed. Scout classifications and
    design conclusions are explicitly labelled as interpretations.
    """
    ledger: list[dict[str, str]] = []

    def add(field: str, value: Any, source: str, scope: str, evidence_type: str = "Observed"):
        rendered = _value(value)
        if not rendered:
            return
        ledger.append({
            "field": field,
            "value": rendered,
            "evidence_type": evidence_type,
            "source_record": source or accession,
            "scope": scope,
            "source_url": _record_url(source or accession),
        })

    for section_name in ("project", "study", "experiment", "run", "sample"):
        section = getattr(metadata, section_name, None)
        if section is None:
            continue
        source = getattr(section, "biosample", "") or getattr(section, "accession", "") or accession
        scope = {"project": "Study", "study": "Study", "experiment": "Experiment", "run": "Run", "sample": "Sample"}[section_name]
        for name in (
            "accession", "title", "description", "organism", "library_strategy",
            "library_source", "library_selection", "layout", "platform", "instrument",
            "library_name", "construction_protocol", "package_methods", "total_spots", "total_bases",
        ):
            value = getattr(section, name, None)
            if value not in (None, "", []):
                add(name, value, source, scope)
        for attribute in getattr(section, "attributes", []) or []:
            name = getattr(attribute, "display_name", "") or getattr(attribute, "harmonized_name", "") or getattr(attribute, "name", "")
            add(f"sample_attribute:{name}", getattr(attribute, "value", ""), source, "Sample")

    for context in getattr(metadata, "assay_context_evidence", []) or []:
        if not isinstance(context, dict):
            continue
        gsm = _value(context.get("sample_accession", ""))
        gse = _value(context.get("series_accession", ""))
        for field, value in (
            ("linked_sample_title", context.get("sample_title", "")),
            ("linked_sample_description", context.get("sample_description", "")),
            ("linked_sample_protocol", context.get("sample_protocol", "")),
            ("linked_sample_library_source", context.get("sample_library_source", "")),
            ("linked_sra_relation", context.get("linked_sra_accession", "")),
            ("linked_series_title", context.get("series_title", "")),
            ("linked_series_description", context.get("series_description", "")),
        ):
            rendered = _value(value)
            if not rendered:
                continue
            is_series = field.startswith("linked_series_")
            identifier = gse if is_series else gsm
            ledger.append({
                "field": field,
                "value": rendered,
                "evidence_type": "Observed",
                "source_record": identifier or accession,
                "scope": "Study" if is_series else "Sample/experiment",
                "source_url": _value(context.get("series_url" if is_series else "sample_url", "")) or _record_url(identifier or accession),
            })

    for row in sample_design_evidence or []:
        sample_source = row.get("biosample_accession") or row.get("sample_accession") or accession
        for item in row.get("source_fields", []) or []:
            add(
                f"sample_attribute:{item.get('field', 'reported attribute')}",
                item.get("value"), item.get("source") or sample_source, "Sample",
            )
        for field in ("condition", "control", "treatment", "time_point", "time_context", "age", "developmental_stage", "review_notes", "replicate_status"):
            add(f"sample_{field}", row.get(field), sample_source, "Sample", "Scout interpretation")

    for insight, fields, scope in (
        (modality_insight, ("modality", "workflow_family", "rna_seq_compatible", "compatibility_status", "classification_confidence", "observed_evidence", "warnings", "rationale"), "Experiment"),
        (design_insight, ("condition", "control", "treatment", "time_point", "replicate_information", "design_confidence", "confidence_explanation"), "Study/experiment interpretation"),
        (design_insight, ("sample_condition", "sample_control", "sample_treatment", "sample_time_point", "sample_time_context", "sample_age", "sample_developmental_stage", "sample_replicate_status"), "Sample"),
        (suitability_insight, ("overall", "score", "rationale", "observed_evidence", "warnings", "missing_information"), "Analysis-specific interpretation"),
    ):
        if insight is None:
            continue
        for field in fields:
            add(field, getattr(insight, field, None), accession, scope, "Scout interpretation")

    source_aware = source_aware_evidence
    for item in getattr(source_aware, "items", []) or []:
        ledger.append({
            "field": "publication_or_repository_source",
            "value": _value(getattr(item, "title", "")) or _value(getattr(item, "status", "")),
            "evidence_type": _value(getattr(item, "confidence", "Associated")),
            "source_record": _value(getattr(item, "identifier", "")) or _value(getattr(item, "source_name", "")),
            "scope": _value(getattr(item, "source_type", "Publication")),
            "source_url": _value(getattr(item, "url", "")),
        })
    return ledger
