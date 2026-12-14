"""One inspection snapshot for interactive, command-line and PDF reporting."""
from dataclasses import fields, is_dataclass
from collections import Counter, defaultdict
from datetime import date, datetime
from enum import Enum
from types import SimpleNamespace
import json
import re

from rnaseq_nav.exporters.sample_sheet import build_sample_sheet
from rnaseq_nav.intelligence.workflow_steps import next_steps


def read(obj, path, default=None):
    for key in path.split("."):
        obj = obj.get(key) if isinstance(obj, dict) else getattr(obj, key, None)
    return default if obj is None or obj == "" else obj


def plain(value):
    """Preserve false, zero, unknown, repeated fields and exact repository text."""
    if is_dataclass(value):
        return {f.name: plain(getattr(value, f.name)) for f in fields(value)}
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [plain(item) for item in value]
    if isinstance(value, SimpleNamespace):
        return plain(vars(value))
    if isinstance(value, Enum):
        return plain(value.value)
    if isinstance(value, (date, datetime)):
        return value.isoformat()
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return str(value)


def unique(values):
    return list(dict.fromkeys(str(v).strip() for v in values if v is not None and str(v).strip()))


def records_for(result):
    return (read(result, "experiment_at_glance.study_experiments") or
            read(result, "metadata.study_experiments") or [])


def study_links(result, limit):
    """Reuse the inspected study, including partial retrieval warnings."""
    glance = read(result, "experiment_at_glance")
    if not glance:
        return None
    records = records_for(result)
    linked = [item for item in records if read(item, "experiment_accession")]
    selected = linked[:limit]
    runs = unique(run for item in selected for run in read(item, "run_accessions", []))
    code = read(result, "accession", "")
    truncated = bool(read(glance, "experiments_truncated") or len(linked) > limit)
    return dict(starting_accession=code, study_accession=code, experiments=selected,
                experiment_count=len(unique(read(r, "experiment_accession") for r in selected)),
                run_count=len(runs) or None, max_records=limit, truncated=truncated,
                study_records_retrieved=len(records), study_retrieval_limit=limit,
                study_retrieval_cap_reached=truncated, retrieval_errors=read(glance, "retrieval_warnings", []),
                retrieval_scope="geo_sample_links" if code.startswith("GSE") else "parent_study")


def inventory(result):
    """Index runs once. Keep the requested library separate from optional siblings."""
    records = records_for(result)
    meta = read(result, "metadata")
    runs, experiments, samples = {}, [], []
    for row in records or [None]:
        exp = read(row, "experiment_accession") if row else read(meta, "experiment.accession")
        sample = ((read(row, "biosample_accession") or read(row, "sample_accession")) if row else
                  (read(meta, "sample.biosample") or read(meta, "sample.accession")))
        experiments.append(exp)
        samples.append(sample)
        details = read(row or meta, "run_details", [])
        ids = list(read(row, "run_accessions", [])) if row else [read(meta, "run.accession")]
        by_id = {d["accession"]: d for d in details if d.get("accession")}
        for run_id in unique(ids + list(by_id)):
            data = by_id.get(run_id) or (plain(read(meta, "run")) if not row else {}) or {}
            runs.setdefault(run_id, dict(**data, experiment_id=exp, sample_id=sample))
    return unique(samples), unique(experiments), runs


def collect_files(result, fetch, enabled=True, fallback=None):
    """Check ENA metadata for every distinct run without downloading reads."""
    linked = read(result, "linked_records", {}) or {}
    runs = list(inventory(result)[2])
    for record in linked.get("experiments", []):
        runs.extend(read(record, "run_accessions", []))
    runs = unique(runs)
    evidence = dict(requested=enabled, run_ids=runs, listings={}, preflight=[], draft=[],
                    status="File listings not checked.")
    if enabled and not runs:
        evidence["status"] = "No run identifiers were resolved for the file lookup."
    elif enabled:
        try:
            listings = fetch(tuple(runs))
            evidence["listings"] = listings
            rows = []
            # The exact experiment may be outside a capped parent-study selection.
            for scope in (None, linked) if linked.get("experiments") else (None,):
                draft, preflight = build_sample_sheet(result, listings, linked_records=scope)
                rows.extend(zip(draft, preflight))
            seen = set()
            for draft_row, pre in rows:
                if pre["run_accession"] not in seen:
                    evidence["draft"].append(draft_row)
                    evidence["preflight"].append(pre)
                    seen.add(pre["run_accession"])
            listed = sum(bool(listings.get(code, {}).get("fastq_files")) for code in runs)
            evidence["status"] = f"ENA lists FASTQ files for {listed} of {len(runs)} requested runs. Access and read quality remain unverified."
        except Exception as exc:
            evidence["status"] = "ENA file lookup failed. Verify FASTQ availability before analysis."
            evidence["error"] = f"ENA file request failed ({type(exc).__name__})."
        archived = read(result, "metadata.source_records.SRA_package.run_files", {})
        missing = [r for r in runs if not evidence["listings"].get(r, {}).get("fastq_files")]
        retained = {k: v for k, v in archived.items() if k in runs and v}
        unresolved = [r for r in missing if r not in retained]
        if unresolved and fallback:
            try:
                returned = fallback(unresolved)
                retained.update({k: v for k, v in returned.items() if k in unresolved and v})
            except Exception as exc:
                evidence["fallback_error"] = f"SRA file lookup failed ({type(exc).__name__})."
        evidence["archive_files"] = retained
        if retained and missing:
            hits = sum(code in retained for code in missing)
            evidence["status"] += f" SRA supplies file metadata for {hits} of {len(missing)} run{'s' if len(missing) != 1 else ''} without ENA listings."
    result.file_evidence = evidence
    return evidence


def brief(result):
    """Compute the decision once from the same typed results used by both views."""
    samples, experiments, runs = inventory(result)
    accession = read(result, "accession", "")
    glance = read(result, "experiment_at_glance")
    m = read(result, "modality_insight")
    if isinstance(m, dict):
        m = SimpleNamespace(**m)
    flag = read(m, "rna_seq_compatible")
    status = read(m, "compatibility_status", "")
    level = ("GEO series" if accession.startswith("GSE") else
             "GEO sample" if accession.startswith("GSM") else
             "BioProject" if accession.startswith("PRJ") else
             "BioSample" if accession.startswith("SAM") else
             "SRA sample" if accession.startswith(("SRS", "ERS", "DRS")) else
             "SRA study" if glance else "SRA run" if accession.startswith(("SRR", "ERR", "DRR")) else "SRA experiment")
    records = records_for(result)
    reported = read(glance, "total_experiment_count")
    covered = (len(unique(read(r, "sample_accession") for r in records))
               if accession.startswith("GSE") else len(records))
    partial = bool(read(glance, "experiments_truncated") or (glance and not records)
                   or (reported is not None and covered < reported))
    unresolved = flag is None or bool(re.search("uncertain|unknown|conflict|insufficient|unresolved|indeterminate", status, re.I))
    if partial:
        verdict, tone = "Partial study coverage", "review"
    elif unresolved:
        verdict, tone = "Check the assay before analysis", "review"
    elif flag:
        verdict, tone = "Compatible with conventional bulk RNA-seq", "yes"
    elif "specializ" in status.lower():
        verdict, tone = "Use an assay-specific workflow", "other"
    else:
        verdict, tone = "Outside conventional bulk RNA-seq", "no"
    def total(field):
        values = [d.get(field) for d in runs.values()]
        return sum(values) if values and all(isinstance(v, int) for v in values) else None

    counts = {"Samples": len(samples) or None, "Experiments": len(experiments) or None,
              "Runs": len(runs) or None, "Bases": total("total_bases"), "Spots": total("total_spots")}
    warning_fields = ["retrieval_warnings", "experiment_at_glance.retrieval_warnings",
                      "study_biosample_evidence.warnings", "source_aware_evidence.warnings",
                      "source_aware_evidence.source_conflicts", "modality_insight.warnings",
                      "suitability_insight.warnings", "reanalysis_readiness.warnings",
                      "design_insight.warnings", "analysis_plan.warnings"]
    warnings = unique(str(v).removeprefix("Suitability warning: ") for path in warning_fields for v in read(result, path, []) or [])
    warnings += unique([read(result, "linked_records.error"), read(result, "file_evidence.error"),
                        read(result, "file_evidence.fallback_error")])
    if glance and not records:
        scope = "No sample or experiment records were resolved. Check the source study before choosing a workflow."
    elif reported is not None:
        units = "GEO samples" if accession.startswith("GSE") else "SRA experiment records"
        scope = f"{covered} of {reported} {units} retrieved."
    else:
        scope = "Counts describe the retrieved accession and its mapped libraries."
    coverage = read(result, "study_biosample_evidence")
    if coverage:
        scope += f" BioSample records retrieved for {read(coverage, 'retrieved_biosample_count', 0)} of {read(coverage, 'unique_biosample_count', 0)} requested IDs."
    assignments = defaultdict(set)
    for item in read(result, "sample_design_evidence", []):
        key = read(item, "biosample_accession") or read(item, "sample_accession")
        if key and key in samples:
            assignments[key].add(read(item, "condition", "Unresolved"))
    groups = Counter(next(iter(v)) if len(v) == 1 else "Multiple labels" for v in assignments.values())
    platforms = unique([read(result, "metadata.experiment.instrument")] +
                       [read(r, "instrument") for r in records])
    layouts = unique(str(v).replace("_", " ").lower() for v in
                     [read(result, "metadata.experiment.layout")] + [read(r, "layout") for r in records] if v)
    organisms = unique([read(result, "metadata.sample.organism")] + [read(r, "organism") for r in records])
    supplementary = []
    for obj in [read(result, "metadata")] + list(records):
        for name, fields_by_id in read(obj, "source_records", {}).items():
            if name.startswith(("GSM", "GSE")) and isinstance(fields_by_id, dict):
                for field, values in fields_by_id.items():
                    if "supplementary_file" in field.lower():
                        supplementary.extend(v for v in values if str(v).strip().upper() not in ("NONE", "N/A", ""))
    actions = next_steps(m, partial=partial)
    if tone == "yes" and read(result, "design_insight.reported_groups"):
        advice = read(result, "analysis_plan.recommendations", [])
        if advice:
            actions[-1] = advice[0]
    return dict(accession=accession, level=level, scope=scope, partial=partial,
                groups=dict(groups), layouts=layouts, platforms=platforms, organisms=organisms,
                supplementary_files=unique(supplementary),
                title=read(glance, "study_title") or read(result, "metadata.experiment.title") or
                      read(result, "report.title") or accession,
                assay=read(m, "modality", "Unresolved"), verdict=verdict, tone=tone,
                compatible="Uncertain" if partial or unresolved else ("Yes" if flag else "No"),
                suitability=read(result, "suitability_insight.overall", "Unassessed"),
                readiness=read(result, "reanalysis_readiness.verdict", "Unassessed"),
                confidence=read(m, "classification_confidence", "Unassessed"),
                rationale=read(m, "rationale") or read(result, "report.summary", ""),
                actions=actions, counts=counts, warnings=warnings,
                files=read(result, "file_evidence.status", "File listings not checked."))


def snapshot(result, accession=None, files=None):
    # The validator and normalizer retain the same object. Serialize it only
    # once so a long study does not embed multiple copies of the entire archive.
    if is_dataclass(result):
        data = {}
        for f in fields(result):
            value = getattr(result, f.name)
            if f.name in {"normalization", "validation"} and is_dataclass(value) and (
                    getattr(value, "metadata", None) is result.metadata):
                data[f.name] = {field.name: plain(getattr(value, field.name))
                                for field in fields(value) if field.name != "metadata"}
                data[f.name]["metadata"] = {"$ref": "#/metadata"}
            else:
                data[f.name] = plain(value)
    else:
        data = plain(result)
    if accession:
        data["accession"] = accession
    if files:
        data.setdefault("file_evidence", {})["status"] = files
    data["decision_summary"] = brief(data)
    data["report_schema"] = "rnaseq-scout/inspection-1"
    return data


def json_bytes(data):
    return json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False).encode("utf-8")
