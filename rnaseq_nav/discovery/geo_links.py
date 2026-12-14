"""Resolve deposited sample links without transferring another library's attributes."""
from copy import copy
import re

from rnaseq_nav.models import StudyExperiment


def experiment_links(metadata):
    fields = metadata.source_records.get(metadata.sample.accession, {})
    ids = [code.upper() for relation in fields.get("Sample_relation", [])
           if relation.upper().startswith("SRA:")
           for code in re.findall(r"\b[SED]RX\d+\b", relation, re.I)]
    if not ids and re.fullmatch(r"[SED]RX\d+", metadata.experiment.accession or ""):
        ids = [metadata.experiment.accession]
    return list(dict.fromkeys(ids))


def _linked(discovery, code, summaries):
    for item in summaries or []:
        if isinstance(item, (list, tuple)):
            item = item[0] if item else {}
        if not item or not item.get("ExpXml"):
            continue
        parsed = discovery.parser.parse(item["ExpXml"], item.get("Runs", ""))
        if parsed.experiment.accession == code:
            return parsed
    raise ValueError("The SRA response did not match the sample's deposited experiment link.")


def resolve_samples(discovery, samples, resolve=True):
    """One batch for the unique SRX links. Keep failures and unlinked GSMs."""
    codes = list(dict.fromkeys(code for m in samples for code in experiment_links(m)))
    cache, problems, records = {}, [], []
    batch = {}
    if resolve and len(codes) > 1 and callable(getattr(discovery.client, "fetch_many", None)):
        try:
            response = discovery.client.fetch_many(codes)
            if isinstance(response, dict):
                batch = response
        except Exception:
            # A per-accession fallback still validates every returned experiment.
            pass
    if resolve:
        for code in codes:
            try:
                cache[code] = _linked(discovery, code, batch.get(code) or discovery.client.fetch(code))
            except Exception as exc:
                problems.append({"accession": code, "error": str(exc)})
    for m in samples:
        links = experiment_links(m)
        if resolve and not links:
            problems.append({"accession": m.sample.accession, "error": "No SRA experiment link supplied"})
        all_runs = {}
        original_sources = dict(m.source_records)
        for code in links or [""]:
            linked = cache.get(code)
            exp = copy(m.experiment)
            source_records = dict(original_sources)
            details = []
            if linked:
                source_records[code] = linked.source_records["SRA"]
                details = linked.run_details
                all_runs.update({row["accession"]: row for row in details if row.get("accession")})
                for field in ("library_strategy", "layout", "platform", "instrument", "library_source",
                              "library_selection", "construction_protocol", "library_name"):
                    if not getattr(exp, field):
                        setattr(exp, field, getattr(linked.experiment, field))
                if len(links) == 1:
                    m.experiment = exp
                    m.experiment.accession = code
                    m.sample.biosample = m.sample.biosample or linked.sample.biosample
                    m.sample.organism = m.sample.organism or linked.sample.organism
                    m.project.accession = m.project.accession or linked.project.accession
                    m.run = linked.run
                m.source_records[code] = source_records[code]
            records.append(StudyExperiment(
                sample_accession=m.sample.accession, biosample_accession=m.sample.biosample or
                    (linked.sample.biosample if linked else ""),
                experiment_accession=code, experiment_title=exp.title, library_strategy=exp.library_strategy,
                organism=m.sample.organism or (linked.sample.organism if linked else ""),
                sample_name=m.sample.name, run_accessions=list(dict.fromkeys(
                    item["accession"] for item in details if item.get("accession"))),
                run_details=details, library_source=exp.library_source, library_selection=exp.library_selection,
                construction_protocol=exp.construction_protocol, platform=exp.platform,
                instrument=exp.instrument, layout=exp.layout, library_name=exp.library_name,
                sample_attributes=m.sample.attributes, source_records=source_records,
                study_accession=linked.study.accession if linked else "",
                project_accession=linked.project.accession if linked else m.project.accession,
            ))
        m.run_details = list(all_runs.values())
        if len(links) > 1:
            m.experiment.accession = ""
    return records, problems


def resolve_single_sample(discovery, metadata):
    records, issues = resolve_samples(discovery, [metadata])
    if len(records) > 1:
        metadata.study_experiments = records
    series = metadata.study.accession
    if re.fullmatch(r"GSE\d+", series or ""):
        try:
            parent = discovery.fetch(series)
            fields = parent.source_records.get(series, {})
            listed = fields.get("Series_sample_id", [])
            if listed and metadata.sample.accession not in listed:
                raise ValueError("Parent series does not list the selected sample.")
            metadata.source_records[series] = fields
            metadata.study.title = parent.study.title
            metadata.study.description = parent.study.description
            metadata.project.accession = metadata.project.accession or parent.project.accession
        except Exception as exc:
            issues.append({"accession": series, "error": str(exc)})
    return [f"{item['accession']} - {item['error']}" for item in issues]
