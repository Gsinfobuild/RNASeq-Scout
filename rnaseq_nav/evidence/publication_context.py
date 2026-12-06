"""Extract auditable study context, without assigning it to individual samples."""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET


def _text(element):
    return " ".join(" ".join(element.itertext()).split()) if element is not None else ""


def publication_context(xml: str, accessions: list[str]) -> dict:
    """Require an accession in article text, not just a cited reference.

    Assay/instrument observations are confined to Methods sections. Excerpts
    are evidence for the study; no treatment or replicate label is inferred.
    """
    root = ET.fromstring(xml)
    article = root if root.tag == "article" else root.find(".//article")
    if article is None:
        raise ValueError("PMC response contains no article")
    front = article.find("front/article-meta")
    ids = {node.get("pub-id-type"): _text(node)
           for node in article.findall("front/article-meta/article-id")}
    # Exclude reference lists, which can mention accessions from other studies.
    texts = [_text(article.find("body")), _text(article.find("front/article-meta/abstract"))]
    for section in article.findall("back/sec"):
        if section.get("sec-type", "").lower() != "ref-list":
            texts.append(_text(section))
    searchable = " ".join(texts)
    linked = [acc for acc in accessions
              if re.search(r"(?<![A-Z0-9])" + re.escape(acc) + r"(?![A-Z0-9])", searchable, re.I)]
    result = {
        "pmid": ids.get("pmid", ""),
        "title": _text(front.find("title-group/article-title")) if front is not None else "",
        "linked_accessions": linked,
        "scope": "Study-level publication; individual sample-group assignments are not established.",
        "methods_evidence": [], "reported_instruments": [],
        "instrument_evidence": [],
    }
    if not linked:
        return result
    seen = set()
    for section in article.findall(".//body//sec"):
        title = _text(section.find("title"))
        if not re.search(r"method|experimental procedure", title, re.I) and section.get("sec-type") != "methods":
            continue
        for paragraph in section.findall(".//p"):
            text = _text(paragraph)
            if text in seen:
                continue
            seen.add(text)
            fields = []
            if re.search(r"\b16\s*S\b", text, re.I) and re.search(r"sequenc|amplif|\bPCR\b", text, re.I):
                fields.append("16S marker sequencing described in study Methods")
            instruments = re.findall(
                r"\bIllumina\s+(?:MiSeq|MiniSeq|HiSeq(?:\s*\d+)?|NovaSeq(?:\s*\d+)?|NextSeq(?:\s*\d+)?|iSeq(?:\s*\d+)?)\b",
                text, re.I)
            for instrument in instruments:
                if instrument.lower() not in {v.lower() for v in result["reported_instruments"]}:
                    result["reported_instruments"].append(instrument)
                result["instrument_evidence"].append({
                    "instrument": instrument,
                    "section": title or "Methods",
                    "excerpt": text[:1600] + (" … [excerpt truncated]" if len(text) > 1600 else ""),
                })
            if instruments:
                fields.append("Sequencing instrument reported in study Methods")
            if re.search(r"\bgroup|\brandom|\bassign", text, re.I) and re.search(r"\bmice\b|\bpatients\b|\banimals\b|\bdonors\b", text, re.I):
                fields.append("Study groups; run-to-group mapping still requires sample evidence")
            if fields:
                result["methods_evidence"].append({
                    "section": title or "Methods", "observations": fields,
                    "excerpt": text[:1600] + (" … [excerpt truncated]" if len(text) > 1600 else ""),
                })
    return result


def _same_assay_evidence(text: str, library_strategy: str, library_source: str = "") -> bool:
    """Require a method passage to describe the deposited assay family."""
    strategy = re.sub(r"[^A-Z0-9]", "", (library_strategy or "").upper())
    source = (library_source or "").upper()
    if source == "METAGENOMIC" and strategy not in {"AMPLICON", "WGS"}:
        return False
    if strategy == "AMPLICON":
        return bool(re.search(r"\b(?:amplicon|16s|18s|its|marker\s+gene|rrna\s+gene)\b", text, re.I)
                    and re.search(r"sequenc|read[s]?|paired[- ]end", text, re.I))
    if strategy in {"RNASEQ", "MRNASEQ", "NCRNASEQ", "SMALLRNASEQ"}:
        return bool(re.search(r"rna[- ]seq|rna\s+sequenc|transcriptom|mrna[- ]seq", text, re.I)
                    and re.search(r"sequenc|read[s]?|paired[- ]end", text, re.I))
    if strategy in {"WGS", "WGA", "WXS", "EXOME"}:
        return bool(re.search(r"whole[- ]genome|genome sequenc|whole[- ]exome|exome sequenc", text, re.I))
    if strategy in {"CHIPSEQ", "ATACSEQ", "HIC", "BISULFITESEQ"}:
        assay_terms = {
            "CHIPSEQ": r"chip[- ]seq|chromatin immunoprecipitation",
            "ATACSEQ": r"atac[- ]seq|chromatin accessibility",
            "HIC": r"hi[- ]?c|chromosome conformation capture",
            "BISULFITESEQ": r"bisulfite",
        }
        return bool(re.search(assay_terms[strategy], text, re.I)
                    and re.search(r"sequenc|read[s]?|paired[- ]end", text, re.I))
    return False


def instrument_conflict(
    repository_instrument: str,
    context: dict,
    library_strategy: str = "",
    library_source: str = "",
) -> str:
    """Flag differing study/run claims without treating either as a correction."""
    instruments = list(dict.fromkeys(
        item.get("instrument", "")
        for item in context.get("instrument_evidence", [])
        if item.get("instrument")
        and _same_assay_evidence(item.get("excerpt", ""), library_strategy, library_source)
    ))
    if not repository_instrument or not instruments or not context.get("linked_accessions"):
        return ""
    def normal(value):
        return re.sub(r"[^a-z0-9]", "", value.lower().replace("illumina", ""))
    observed = normal(repository_instrument)
    if any(observed == normal(value) for value in instruments):
        return ""
    # A platform or family alone is not a conflicting instrument model.
    if not observed or any(observed in normal(value) or normal(value) in observed for value in instruments):
        return ""
    return (f"Instrument evidence differs: repository reports {repository_instrument}; "
            f"study Methods report {', '.join(instruments)}. The publication is study-level, "
            "so this is a possible source discrepancy, not a verified run-level error. "
            "The submitted repository value is retained.")
