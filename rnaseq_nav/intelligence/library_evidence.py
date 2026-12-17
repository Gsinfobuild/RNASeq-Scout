"""Resolve assay evidence for the indexed library independently of project discovery.

A label is more specific than a methods section shared across libraries. An
unverified repository link, project name or generic kit name cannot vote.
"""
from dataclasses import dataclass
import re


NUCLEUS = "Single-nucleus RNA-seq"
CELL = "Single-cell RNA-seq"
RIBO = "Ribosome profiling"
SMALL = "Small RNA sequencing"
IP = "RNA enrichment sequencing"
TARGET = "Targeted RNA sequencing"
REPERTOIRE = "Targeted immune repertoire sequencing"
LONG = "Long-read RNA sequencing"


@dataclass(frozen=True)
class Signal:
    modality: str
    record: str
    field: str
    excerpt: str

    def describe(self):
        return f"{self.record} {self.field} contains evidence for {self.modality} ({self.excerpt})."


@dataclass(frozen=True)
class Resolution:
    modality: str | None
    signals: tuple[Signal, ...]
    explanation: str
    confidence: str = "Moderate"


# Signatures describe the assay itself. Terms such as "single cell suspension",
# "TCR expression" and "rRNA depletion" are intentionally insufficient.
_SIGNATURES = {
    NUCLEUS: r"sn[- ]?RNA[- ]?seq\w*|single[- ]nucle(?:us|i)[- ](?:RNA[- ]?seq\w*|transcriptom\w*|capture|librar(?:y|ies)|were isolated[^.;]{0,95}(?:ICELL8|Chromium|10x))",
    CELL: r"sc[- ]?RNA[- ]?seq\w*|single[- ]cell[- ](?:RNA[- ]?seq\w*|transcriptom\w*|gene expression|barcoding and sequencing|RNA (?:was processed|librar(?:y|ies)|counting))|Microwell[- ]?seq|CITE[- ]?seq|Patch[- ]?seq|SCRB[- ]?Seq|10[xX]\s+3['’]\s+single[- ]cell",
    RIBO: r"ribo[- ]?seq\w*|ribosom(?:e|al)[- ](?:profill?ing|(?:protected[- ])?(?:RNA[- ])?footprint\w*|protected[- ](?:mRNA|(?:RNA[- ])?fragments?))|ARTseq(?:[™®]|\(TM\))?\s+Ribosome Profiling Kit",
    SMALL: r"(?:small[- ]?RNA|sRNA|miRNA|microRNA|piRNA|siRNA)[- ]?(?:seq(?:uencing)?|(?:sample )?(?:librar(?:y|ies)|prep(?:aration)?(?:\s+(?:kit|set))?)|profil(?:ing|e)|protocol|(?:PCR\s+)?primers)",
    IP: r"(?:[a-z]{0,6}CLIP|(?:Me|Ch|ds)?RIP|m6A)[- ]?seq(?:uencing)?|RNA immunoprecipitation sequencing|(?:iCLIP|eCLIP|PAR[- ]CLIP|HITS[- ]CLIP)|immunoprecipitation of (?:biotinylated )?RNAs?|immunoprecipitated RNA",
    TARGET: r"TempO[- ]?Seq|(?:Ion )?AmpliSeq(?:[™®]|\(TM\))? (?:for Illumina[®™]? )?(?:Transcriptome|RNA)|cDNA (?:is|was) amplified using (?:the )?Ion AmpliSeq|targeted (?:RNA|transcriptome)[- ](?:seq\w*|panel|capture|profiling)|NanoString\s+(?:nCounter|GeoMx)|GeoMx(?:[®™])?[- ](?:DSP|seq\s+code)",
    REPERTOIRE: r"(?:TCR|BCR)[- ]?seq\w*|V\s*\(?D\)?\s*J[- ](?:enrichment|sequencing|reagent|library|kit)|GEX\s*\+\s*VDJ|immune repertoire sequencing",
    LONG: r"Iso[- ]?Seq|direct RNA seq\w*|long[- ]read (?:RNA|cDNA)(?: seq\w*)?|SMRTbell|Oxford Nanopore(?:\s+Technologies)?(?:\s*\(ONT\))?\s+full[- ]length\s+cDNA\s+sequencing",
}
_PATTERNS = {label: re.compile(r"\b(?:" + pattern + r")\b", re.I) for label, pattern in _SIGNATURES.items()}
_SKIP = re.compile(
    r"\b(?:no(?!\.)|without(?= (?:using |performing )?(?:an? )?(?:single[- ]|[a-z]+[- ]?seq|targeted|ribosome|small RNA))|"
    r"unlike|instead of|compared (?:to|with)|rather than|not using|not a|"
    r"negative for|adapted from|separate (?:arm|assay|library)|the other (?:arm|assay)|"
    r"companion (?:library|assay)|another assay|previously published|dbGaP study)\b"
    r"|\b(?:was|were|is|are) not (?:prepared|performed|used|generated|constructed)\b"
    r"|\b(?:biological )?replicates per (?:group|condition) were sequenced by\b", re.I)
_BULK = re.compile(r"\bbulk\b|\bbulkRNA[- ]?seq\b|\bwhole(?: \w+)? tissue\b", re.I)
_INPUT = re.compile(r"\binput(?:rep\d*)?\b", re.I)
_FRAGMENT_CONTROL = re.compile(
    r"\b(?:fragmented (?:mRNA|RNA)[^.;]{0,70}(?:reserved|retained|kept|saved|aliquoted|set aside) as (?:an? )?input|"
    r"input samples? (?:are|were|was) (?:digested|size[- ]selected|gel[- ]purified)|"
    r"(?:eluted RNA|IP)[^.;]{0,35}and input RNA[^.;]{0,75}(?:ligation|size selection|gel purification))\b", re.I)
_BULK_DESCRIPTION = re.compile(r"\b(?:bulk|total)[- ]?RNA[- ]?seq(?:uencing)?\b", re.I)
_BOTH_ARMS = re.compile(r"\b(?:and|versus|vs\.?) (?:matched )?(?:bulk )?RNA[- ]?seq(?:uencing)?\b", re.I)
_COMPANION = re.compile(r"\b(?:mRNA|RNA)[- ]?seq(?:uencing)? library (?:paired|matched) with\b", re.I)
_RNA_LABEL = re.compile(r"\b(?:(?:total[- ]?)?mRNA|total[- ]?RNA|RNA[- ]?seq(?:uencing)?)(?:\b|\d)", re.I)
_MIXED = re.compile(
    r"\b(?:bulk[- ]?RNA|(?:total )?mRNA[- ]seq\w* (?:and|librar\w*)|(?:and|or|for) RNA[- ]?seq(?:uencing)?\b|"
    r"RNA[- ]?seq and (?:ribo|small)|(?:separate|other) (?:assay|arm)|"
    r"(?:total|polyA) RNA librar\w*|(?<!cell )(?<!nucleus )(?<!small )(?<!nuclei )"
    r"(?:mRNA|RNA)[- ]seq librar\w* were (?:prepared|generated|constructed))", re.I)
_SUFFIX = re.compile(r";\s*[^;]+;\s*(?:RNA[- ]?Seq|OTHER|RIP[- ]?Seq|CLIP[- ]?Seq)\s*$", re.I)


def verified_samples(metadata):
    """Ignore context from unrelated experiments, even if a stale flag is set."""
    allowed = {getattr(getattr(metadata, obj, None), "accession", "") for obj in ("experiment", "run")}
    allowed.discard("")
    for item in getattr(metadata, "assay_context_evidence", ()) or ():
        if not isinstance(item, dict) or item.get("relationship_verified") is not True:
            continue
        relation = item.get("linked_sra_accession")
        if relation and allowed and relation not in allowed:
            continue
        yield item


def affirmative(text):
    """Remove denied or explicitly out-of-scope sentences before matching."""
    return "\n".join(s for s in re.split(r"(?<=[.!?;])\s+|\n+", str(text or ""))
                     if not _SKIP.search(s))


def fragment_control(text):
    """Require a statement about the input fraction itself."""
    return _FRAGMENT_CONTROL.search(affirmative(text))


def _text(value):
    return re.sub(r"[ \t]+", " ", re.sub("[‐‑–—]", "-", str(value or "").replace("_", " "))).strip()


def _signals(fields):
    for record, field, value in fields:
        for sentence in affirmative(value).splitlines():
            for label, pattern in _PATTERNS.items():
                match = pattern.search(sentence)
                if not match:
                    continue
                if label == SMALL and re.search(r"\b(?:primers?|adapters?)\b", sentence[match.end():match.end()+25], re.I):
                    continue
                yield Signal(label, record, field, sentence[max(0, match.start()-45):match.end()+65])


def resolve_library(metadata):
    """Return a scoped decision or defer to the structured and capture rules."""
    exp = metadata.experiment
    identifier = getattr(exp, "accession", "") or "Experiment"
    labels = [(identifier, "title", _text(_SUFFIX.sub("", getattr(exp, "title", "") or ""))),
              (identifier, "library name", _text(getattr(exp, "library_name", "")))]
    methods = [(identifier, "construction protocol", _text(getattr(exp, "construction_protocol", ""))),
               (identifier, "SRA package methods", _text(getattr(exp, "package_methods", "")))]
    for sample in verified_samples(metadata):
        gsm = sample.get("sample_accession") or "Verified GEO sample"
        labels.append((gsm, "title", _text(sample.get("sample_title"))))
        labels.append((gsm, "description", _text(sample.get("sample_description"))))
        methods.append((gsm, "protocol", _text(sample.get("sample_protocol"))))
    names = "\n".join(value for _, field, value in labels if field != "description")
    protocols = "\n".join(value for _, _, value in methods)
    direct = tuple(_signals(labels))
    indirect = tuple(_signals(methods))
    all_signals = direct + indirect
    if _COMPANION.search(names) and direct and not any(_signals(
        (record, field, _COMPANION.split(value)[0]) for record, field, value in labels
    )):
        return Resolution(None, all_signals, "The named specialist assay belongs to a paired library. Confirm the methods for this RNA-seq library.", "Low")
    if _INPUT.search(names) and not any(s.modality == SMALL for s in direct):
        # An input may still have explicit small-RNA fragment selection.
        if any(s.modality == IP for s in direct):
            for record, field, text in methods:
                if match := fragment_control(text):
                    evidence = Signal(IP, record, field, match.group())
                    return Resolution(IP, direct + (evidence,), "The indexed input is a fragment control for an RNA enrichment experiment.")
            return Resolution(None, direct, "The assay title names RNA enrichment but the library is an input of unknown preparation.", "Low")
        return None
    # Sample-specific comparator labels take precedence over shared methods.
    if not direct and indirect:
        for record, field, text in labels:
            if field != "description":
                continue
            description = affirmative(text)
            match = _BULK_DESCRIPTION.search(description) if _MIXED.search(protocols) else None
            if not match and _RNA_LABEL.search(names):
                match = re.search(r"^total mRNA\s*$", description, re.I | re.M)
            if match:
                evidence = Signal("RNA-seq", record, field, match.group())
                return Resolution("RNA-seq", (evidence,), "The verified sample description identifies the bulk or total RNA-seq arm of a mixed protocol.")
    if _BULK.search(names):
        if direct or any(s.field == "construction protocol" for s in indirect) and not _MIXED.search(protocols):
            return Resolution(None, all_signals, "Bulk and specialized evidence conflict for the indexed library.", "Low")
        return None
    if not all_signals:
        return None
    if direct and not indirect and _BOTH_ARMS.search(names) and not any(_signals(
        item for item in labels if not _BOTH_ARMS.search(item[2])
    )):
        return Resolution(None, direct, "The title names two assay arms without identifying the indexed preparation.", "Low")
    families = {s.modality for s in all_signals}
    direct_families = {s.modality for s in direct}
    # Small-RNA reagents are also used for footprints and capture products.
    if families <= {SMALL, RIBO} and RIBO in families:
        families = {RIBO}
    if families <= {SMALL, IP} and IP in families:
        families = {IP}
    if families <= {CELL, NUCLEUS} and NUCLEUS in families:
        families = {NUCLEUS}
    if REPERTOIRE in families and re.search(r"\b(?:V\(?D\)?J|TCR|BCR)\b", names, re.I):
        families = {REPERTOIRE}
    if len(direct_families) == 1:
        chosen = next(iter(direct_families))
        if chosen == CELL and families == {NUCLEUS}:
            chosen = NUCLEUS
    elif len(families) != 1:
        return Resolution(None, all_signals, "Multiple assay types are described without a unique indexed library assignment.", "Low")
    else:
        chosen = next(iter(families))
        if chosen in {RIBO, SMALL, IP} and _RNA_LABEL.search(names) and (
            _MIXED.search(protocols) or re.search(r"\b(?:mRNA|total[- ]?RNA)\b", names, re.I)
            or re.search(r"\b(?:corresponding|aliquot\w*|separately|either|poly[- (]?A|matched)\b", protocols, re.I)
        ):
            # The GSM title often distinguishes the RNA-seq arm of a paired
            # experiment whose protocols were deposited together.
            if str(getattr(exp, "library_strategy", "")).upper() == "RNA_SEQ":
                return Resolution("RNA-seq", indirect, "The indexed RNA or mRNA label suggests a comparator. Verify its assignment before using the specialized protocol.", "Moderate")
            return None
        cell_source = str(getattr(exp, "library_source", "")).upper().replace(" ", "_") == "TRANSCRIPTOMIC_SINGLE_CELL"
        corroborated = ((chosen in {CELL, NUCLEUS} and cell_source)
                        or (chosen == RIBO and re.search(r"\b(?:RPFs?|footprints?)\b", names, re.I))
                        or (chosen == TARGET and re.search(r"RNA[- ]?seq librar\w* [^.;]{0,55}AmpliSeq", protocols, re.I)))
        if _MIXED.search(protocols) and not corroborated:
            return Resolution(None, indirect, "A shared protocol describes several libraries. Check the indexed sample assignment.", "Low")
    signals = tuple(s for s in all_signals if s.modality == chosen)
    first = signals[0]
    confidence = "High" if chosen in direct_families and any(s.modality == chosen for s in indirect) else "Moderate"
    return Resolution(chosen, signals, f"Evidence from the {first.field} of {first.record} supports {chosen}.", confidence)