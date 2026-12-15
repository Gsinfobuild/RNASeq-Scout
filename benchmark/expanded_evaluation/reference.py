"""Provisional metadata rules. No Scout imports, predictions or discovery categories."""
import re
from collections import defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reviewer_closure"))
from source_reference import ASSAY_LABELS, suitability, excerpt

FIELDS = ("condition", "control", "treatment", "time_point", "replicate_status")
BULK = r"\bbulk[ \-_]*(?:RNA|transcriptom)|\bwhole[ -]tissue RNA"
PREP = (r"\b(?:poly[ \-(]*a[ )]*(?:\W{0,4}(?:select|enrich)|mRNA)|oligo[ -]dt|"
        r"(?:rRNA|ribosomal RNA)[^.;\n]{0,22}(?:deplet|remov)|Ribo[ -]?(?:zero|minus)|"
        r"TruSeq[^.;\n]{0,55}(?:mRNA|total RNA|Stranded RNA)|"
        r"(?:mRNA|total RNA)[^.;\n]{0,52}(?:librar|seq)|(?:mRNA|RNA)[ -]?seq librar(?:y|ies)|"
        r"transcriptome librar(?:y|ies))")
EXCLUDE = (r"\b(?:ATAC[ -]?seq|ChIP[ -]?seq|spatial transcriptom|nascent RNA|GRO[ -]?seq|"
           r"PRO[ -]?seq|RNA amplicon|single[ -]cell|single[ -]nucle(?:us|i)|10x genomics|chromium|"
           r"small[ -]RNA|microRNA|miRNA|piRNA|siRNA|non[ -]?coding RNA|targeted panel|"
           r"immunoprecipitation|ribosome footprint|ribo[ -]?seq|VDJ|PacBio|Nanopore)\b")
NEGATED = r"\b(?:without|excluding|not using|not a|no evidence of)\s+(?:a |any )?"
INPUT = r"\b(?:input|comparator|matched mRNA)\b"


def signatures(text):
    return {name for name, pattern in ASSAY_LABELS.items() if re.search(pattern, text, re.I)}


def assay(r):
    """Project and structured strategy labels never supply a positive class."""
    title = " ".join((r["title"], r["sample_title"])).replace("_", " ")
    methods = "\n".join([r["design_description"], r["construction_protocol"]])
    specific, protocol = signatures(title), signatures(methods)
    signals = specific | protocol
    bulk = re.search(BULK, title, re.I)
    if signals:
        if len(signals) != 1 or bulk or re.search(INPUT, title, re.I):
            return "unresolved", "mixed or comparator", ""
        family, = signals
        pattern = ASSAY_LABELS[family]
        if re.search(NEGATED + "(?:" + pattern + ")", title + "\n" + methods, re.I):
            return "unresolved", "possible negation", ""
        if not specific and re.search(r"\b(?:matched|in parallel|separately|both libraries)\b", methods, re.I):
            return "unresolved", "potential shared protocol", ""
        return family, "indexed title" if specific else "indexed methods", excerpt(title if specific else methods, pattern)
    if re.search(EXCLUDE, title + "\n" + methods, re.I):
        return "unresolved", "alternative workflow", ""
    if bulk:
        return "bulk", "indexed title", excerpt(title, BULK)
    if (signatures(r["study_title"]) or re.search(EXCLUDE, r["study_title"], re.I)):
        return "unresolved", "study context ambiguous", ""
    if re.search(PREP, methods, re.I):
        return "bulk", "indexed methods", excerpt(methods, PREP)
    return "unresolved", "insufficient accession evidence", ""


def normalized(value):
    return " ".join(str(value).casefold().split())


def expected_fields(pairs):
    """Only explicit labels. Ambiguity, placeholders and untyped ages are never successes."""
    fields = defaultdict(set)
    for tag, value in pairs:
        key = normalized(tag.replace("_", " "))
        v = normalized(value)
        if v in {"", "na", "n/a", "missing", "none", "unknown", "not provided", "not applicable",
                 "not available", "not collected", "unspecified", "not determined", "no information"}:
            continue
        fields[key].add(v)

    def values(names):
        return set().union(*(fields[key] for key in names))
    def one(choices):
        if len(choices) != 1:
            return ""
        v, = choices
        return "" if re.search(r"\bor\b|mixed groups|pooled groups", v) else v

    groups = values(("condition", "experimental condition", "group", "experimental group", "sample group", "study group"))
    interventions = values(("treatment","drug treatment","treatment agent","exposure","intervention","stimulus","stimulation","drug"))
    times = values(("time point", "timepoint", "time", "sampling time", "collection time", "harvest time",
                    "collection day", "sampling day", "time of collection", "time after treatment", "time post treatment"))
    controls = {"control", "untreated control", "vehicle control", "healthy control", "ctrl", "no treatment (control)"}
    flags = values(("is control", "control status", "control"))
    contradictory = flags & {"no","false","0","not control","non-control"}
    control = ((one(groups) in controls or one(interventions) in controls or one(flags) in controls | {"true", "yes","1"})
               and len(groups) <= 1 and len(interventions) <= 1 and len(flags) <= 1 and not contradictory)
    treatment = one(interventions)
    if treatment in controls | {"untreated","unexposed","no","nil","mock untreated","no treatment"}:
        treatment = ""
    replicate = set()
    for name in ("biological replicate", "technical replicate", "replicate", "replicate number", "replication"):
        for v in fields[name]:
            hit = re.fullmatch(r"(?:rep(?:licate)?[ _#.-]*)?(\d+)", v)
            if hit:
                n = hit[1]
                replicate.add(f"{name} {n}" if name in ("biological replicate", "technical replicate")
                              else f"replicate {n}; type unspecified")
            else:
                replicate.add("")
    return dict(condition=one(groups), control="control" if control else "", treatment=treatment,
                time_point=one(times), replicate_status=one(replicate))


def grade(r, geo):
    family, kind, evidence = assay(r)
    compatibility = {"bulk":"compatible", "unresolved":"unresolved"}.get(family, "incompatible")
    # The original suitability rubric is kept fixed. It is applied to all
    # reference bulk libraries, regardless of predicted compatibility.
    level, note = "", ""
    if family == "bulk":
        level, note = suitability(dict(organism=r["organism"], layout=r["library_layout"],
            run_accessions=r["run_accessions"], experiment_design=r["design_description"],
            experiment_protocol=r["construction_protocol"], geo_series_design=geo.get("geo_series_design", ""),
            geo_sample_protocol=geo.get("geo_sample_protocol", "")))
    sra = expected_fields((a["tag"], a["value"]) for a in r["sample_attributes"])
    gsm = expected_fields(v.split(":", 1) for v in geo.get("geo_sample_characteristics", []) if ":" in v)
    return {"family":family, "compatibility":compatibility, "basis":kind,
            "assay_excerpt":evidence, "suitability":level, "suitability_basis":note,
            **{"sra_"+k:v for k,v in sra.items()}, **{"geo_"+k:v for k,v in gsm.items()}}
