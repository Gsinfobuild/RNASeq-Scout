"""Source-aware evidence enrichment.

Explicit repository-to-publication links are preferred. Accession-based
PubMed search is a fallback and is labelled as an association rather than
a confirmed source link.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any
import os
import re

import requests

NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
USER_AGENT = "RNASeq-Scout/1.0"
STUDY_PREFIXES = (
    "GSE", "GSM", "SRP", "SRS", "SRX", "SRR", "ERP", "ERS", "ERX", "ERR", "DRP", "DRS", "DRX", "DRR",
    "PRJNA", "PRJNB", "PRJEB", "PRJDB",
)


@dataclass
class SourceEvidenceItem:
    source_type: str = ""
    source_name: str = ""
    identifier: str = ""
    title: str = ""
    status: str = "Observed"
    confidence: str = "Direct"
    url: str = ""
    details: dict[str, Any] = field(default_factory=dict)


@dataclass
class SourceAwareEvidence:
    accession: str = ""
    attempted: bool = False
    retrieval_status: str = "Not attempted"
    publication_count: int = 0
    pmc_count: int = 0
    items: list[SourceEvidenceItem] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    searched_accessions: list[str] = field(default_factory=list)
    source_conflicts: list[str] = field(default_factory=list)


def _headers() -> dict[str, str]:
    email = os.getenv("NCBI_EMAIL", "").strip()
    value = USER_AGENT
    if email:
        value += f" (mailto:{email})"
    return {"User-Agent": value}


def _get(url: str, params: dict[str, Any]) -> requests.Response:
    response = requests.get(url, params=params, headers=_headers(), timeout=15)
    response.raise_for_status()
    return response


def _repository_for(accession: str) -> str:
    value = accession.strip().upper()
    if value.startswith(("GSE", "GSM")):
        return "NCBI GEO"
    if value.startswith(("SRP", "SRS", "SRX", "SRR", "ERP", "ERS", "ERX", "ERR", "DRP", "DRS", "DRX", "DRR")):
        return "NCBI SRA"
    if value.startswith(("PRJNA", "PRJNB", "PRJEB", "PRJDB")):
        return "NCBI BioProject"
    return "Unknown"


def _pubmed_ids_for_accession(accession: str) -> list[str]:
    response = _get(
        f"{NCBI_EUTILS}/esearch.fcgi",
        {"db": "pubmed", "term": f"{accession}[All Fields]", "retmode": "json", "retmax": 20},
    )
    payload = response.json()
    return [
        str(item).strip()
        for item in payload.get("esearchresult", {}).get("idlist", [])
        if str(item).strip()
    ]


def _geo_explicit_pubmed_ids(accession: str) -> list[str]:
    """Read explicit PubMed identifiers deposited in a GEO record."""
    if not accession.upper().startswith(("GSE", "GSM")):
        return []
    try:
        from rnaseq_nav.clients.geo import GEOClient
        text = GEOClient().fetch(accession.upper())
    except Exception:
        return []

    ids: list[str] = []
    for line in str(text).splitlines():
        if "pubmed_id" not in line.lower():
            continue
        match = re.search(r"(\d{5,9})\s*$", line.strip())
        if match and match.group(1) not in ids:
            ids.append(match.group(1))
    return ids


def _pubmed_summaries(ids: list[str]) -> list[dict[str, Any]]:
    if not ids:
        return []
    response = _get(
        f"{NCBI_EUTILS}/esummary.fcgi",
        {"db": "pubmed", "id": ",".join(ids), "retmode": "json"},
    )
    payload = response.json().get("result", {})
    summaries = []
    for identifier in ids:
        item = payload.get(str(identifier))
        if not isinstance(item, dict):
            continue
        summaries.append({
            "pmid": str(identifier),
            "title": str(item.get("title", "")).strip(),
            "journal": str(item.get("fulljournalname", "")).strip(),
            "pubdate": str(item.get("pubdate", "")).strip(),
            "authors": [
                str(author.get("name", "")).strip()
                for author in item.get("authors", [])
                if isinstance(author, dict) and str(author.get("name", "")).strip()
            ],
        })
    return summaries


def _pmc_ids_for_pubmed(ids: list[str]) -> dict[str, str]:
    """
    Resolve PubMed IDs to PMC IDs using NCBI ELink.

    NCBI ELink responses may identify the source PubMed record
    explicitly through ``ids`` or may omit that identifier from
    individual linksets. Handle both forms while preserving the
    requested PubMed-to-PMC relationship.
    """
    if not ids:
        return {}

    response = requests.get(
        f"{NCBI_EUTILS}/elink.fcgi",
        {
            "dbfrom": "pubmed",
            "db": "pmc",
            "id": ",".join(ids),
            "retmode": "json",
        },
        timeout=15,
    )

    response.raise_for_status()
    payload = response.json()

    requested_ids = [
        str(value).strip()
        for value in ids
        if str(value).strip()
    ]

    result = {}

    for block in payload.get("linksets", []) or []:
        if not isinstance(block, dict):
            continue
        raw_ids = block.get("ids", block.get("IdList", block.get("Id", block.get("id", []))))
        if not isinstance(raw_ids, list):
            raw_ids = [raw_ids]
        source_ids = [str(value).strip() for value in raw_ids if str(value).strip()]
        # Never map by list position or choose one source from a combined linkset.
        if len(source_ids) == 1 and source_ids[0] in requested_ids:
            pubmed_id = source_ids[0]
        elif not source_ids and len(requested_ids) == 1:
            pubmed_id = requested_ids[0]
        else:
            continue

        if pubmed_id not in requested_ids:
            continue

        for linkset in block.get("linksetdbs", []) or []:
            if not isinstance(linkset, dict):
                continue

            dbto = str(
                linkset.get("dbto", "")
            ).strip().lower()

            if dbto != "pmc":
                continue

            links = linkset.get("links", []) or []

            if not isinstance(links, list):
                continue

            for target in links:
                target = str(target).strip()

                if target:
                    result[pubmed_id] = target
                    break

            if pubmed_id in result:
                break

    return result


def _extract_pmc_ids(payload) -> list[str]:
    """Extract PMC IDs from an NCBI ELink JSON payload."""
    found = set()

    def walk(node):
        if isinstance(node, dict):
            dbto = str(node.get("dbto", "")).strip().lower()
            if dbto == "pmc":
                links = node.get("links", [])
                if isinstance(links, list):
                    for value in links:
                        value = str(value).strip()
                        if value:
                            found.add(value)
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for value in node:
                walk(value)

    walk(payload)
    return sorted(found)


def _related_accessions(accession: str, metadata=None) -> list[str]:
    """Only follow parent identifiers returned with the inspected record."""
    candidates = []
    if metadata is not None:
        for name in ("project", "study", "experiment"):
            value = getattr(getattr(metadata, name, None), "accession", "")
            if value:
                candidates.append(str(value).strip().upper())
    candidates.append(accession)
    return list(dict.fromkeys(value for value in candidates
                             if re.fullmatch(r"(?:GSE|GSM|[SED]R[PRXS]|PRJNA|PRJNB|PRJEB|PRJDB)\d+", value)))


def enrich_source_evidence(accession: str, metadata=None) -> SourceAwareEvidence:
    """Find publications through the record and its known parents.

    PMC full text is a fallback when accession searches in PubMed are empty.
    Study observations never overwrite repository fields or sample roles.
    """
    from rnaseq_nav.evidence.publication_context import publication_context, instrument_conflict

    accession = str(accession or "").strip().upper()
    result = SourceAwareEvidence(accession=accession, attempted=True, retrieval_status="Completed")
    if not accession:
        result.retrieval_status = "Skipped — empty accession"
        return result
    repository = _repository_for(accession)
    if repository == "NCBI GEO":
        url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}"
    elif repository == "NCBI BioProject":
        url = f"https://www.ncbi.nlm.nih.gov/bioproject/?term={accession}"
    else:
        url = f"https://www.ncbi.nlm.nih.gov/sra/?term={accession}"
    candidates = _related_accessions(accession, metadata)
    result.items.append(SourceEvidenceItem(
        source_type="Repository", source_name=repository, identifier=accession,
        url=url, details={"related_accessions": candidates},
    ))
    if not accession.startswith(STUDY_PREFIXES):
        return result

    # A retrieved SOFT record already contains the explicit publication links.
    records = getattr(metadata, "source_records", {}) or {}
    geo = [v for k, v in records.items() if k.startswith(("GSE", "GSM")) and isinstance(v, dict)]
    explicit_ids = list(dict.fromkeys(
        str(value).strip() for record in geo for field, values in record.items()
        if field.lower().endswith("_pubmed_id") for value in values if str(value).strip().isdigit()
    )) if geo else _geo_explicit_pubmed_ids(accession)
    ids = list(explicit_ids)
    pmc_map = {}
    # Prefer project/study identifiers: articles seldom mention individual runs.
    for candidate in candidates:
        if ids:
            break
        result.searched_accessions.append(candidate)
        try:
            ids = _pubmed_ids_for_accession(candidate)
            if not ids:
                response = _get(f"{NCBI_EUTILS}/esearch.fcgi", {
                    "db": "pmc", "term": f"{candidate}[All Fields]",
                    "retmode": "json", "retmax": 5,
                })
                search = response.json().get("esearchresult", {})
                pmc_ids = search.get("idlist", [])
                if int(search.get("count", len(pmc_ids))) > 5:
                    result.warnings.append(f"PMC lookup for {candidate} limited to five articles.")
                for value in pmc_ids:
                    pmc_map.setdefault(str(value), "")
                if pmc_ids:
                    break
        except Exception as exc:
            result.warnings.append(f"Publication lookup for {candidate} failed: {type(exc).__name__}: {exc}")

    if len(ids) > 5:
        result.warnings.append("Publication enrichment limited to five PubMed records.")
        ids = ids[:5]
    # Resolve each PMID separately to avoid ELink merging several sources.
    for pmid in ids:
        try:
            for source, target in _pmc_ids_for_pubmed([pmid]).items():
                pmc_map.setdefault(str(target).removeprefix("PMC"), source)
        except Exception as exc:
            result.warnings.append(f"PMC link lookup for PMID {pmid} failed: {type(exc).__name__}: {exc}")

    for pmc_id, pmid in pmc_map.items():
        item = SourceEvidenceItem(
            source_type="Full text", source_name="PubMed Central", identifier=f"PMC{pmc_id}",
            confidence="Indirect", url=f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{pmc_id}/",
            details={"pmid": pmid, "link_basis": "Accession-associated search or PubMed link; article not yet checked"},
        )
        result.items.append(item)
        try:
            response = _get(f"{NCBI_EUTILS}/efetch.fcgi", {"db": "pmc", "id": pmc_id, "retmode": "xml"})
            context = publication_context(response.text, candidates)
            item.title = context.pop("title")
            item.details.update(context)
            if context.get("pmid") and context["pmid"] not in ids:
                ids.append(context["pmid"])
            if context["linked_accessions"]:
                item.confidence = "Direct"
                item.details["link_basis"] = "Exact related accession found in article text (references excluded)"
                instrument = getattr(getattr(metadata, "experiment", None), "instrument", "")
                experiment = getattr(metadata, "experiment", None)
                strategy = getattr(experiment, "library_strategy", "")
                source = getattr(experiment, "library_source", "")
                conflict = instrument_conflict(
                    instrument, context, library_strategy=strategy, library_source=source
                )
                if conflict:
                    result.source_conflicts.append(f"{item.identifier}: {conflict}")
            else:
                item.details["link_basis"] = "Candidate association; related accession not verified in article text"
        except Exception as exc:
            item.status = "Full text not retrieved"
            result.warnings.append(f"Full-text retrieval for PMC{pmc_id} failed: {type(exc).__name__}: {exc}")

    # PubMed summaries remain useful even if full-text resolution failed.
    try:
        summaries = _pubmed_summaries(ids)
        for summary in summaries:
            pmid = summary["pmid"]
            direct = pmid in explicit_ids
            result.items.append(SourceEvidenceItem(
                source_type="Publication", source_name="PubMed", identifier=pmid,
                title=summary["title"], confidence="Direct" if direct else "Indirect",
                url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                details={**summary, "link_basis": "Explicit GEO publication field" if direct else "Related-accession search or associated PMC article"},
            ))
        result.publication_count = len(summaries)
    except Exception as exc:
        result.warnings.append(f"PubMed summary retrieval failed: {type(exc).__name__}: {exc}")
    result.pmc_count = len(pmc_map)
    if result.warnings:
        result.retrieval_status = "Completed with warnings — see retrieval details"
    elif result.publication_count or result.pmc_count:
        result.retrieval_status = "Completed — publication evidence found; see link basis and scope"
    else:
        result.retrieval_status = "Completed — no publication found by related-accession searches"
    return result
