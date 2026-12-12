"""
RNASeq Navigator — Modality / Workflow Intelligence

Classifies sequencing experiments from explicit library metadata and
determines whether the dataset is compatible with a conventional
RNA-seq analysis workflow.

This layer is intentionally conservative:
- explicit library strategy is preferred;
- unsupported strategies are not silently converted to RNA-seq;
- RNA-derived strategies such as small RNA / ncRNA sequencing are
  distinguished from conventional RNA_SEQ;
- classification is based on metadata evidence, not biological guesswork.
"""

import re
from dataclasses import dataclass, field
from typing import List
from types import SimpleNamespace


CELL_RESOLVED_MODALITIES = {"Single-cell RNA-seq", "Single-nucleus RNA-seq"}


@dataclass
class ModalityInsight:
    """Interpretation of the sequencing modality."""

    modality: str = "Unknown"
    library_strategy: str = ""
    library_source: str = ""
    library_selection: str = ""

    workflow_family: str = "Unknown"

    rna_seq_compatible: bool = False
    compatibility_status: str = "Uncertain"

    classification_confidence: str = "Low"

    observed_evidence: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    rationale: str = ""

    # Metadata-consistency assessment.
    #
    # These fields record disagreement between structured sequencing
    # metadata and free-text experiment titles without changing the
    # source-derived metadata itself.
    title_strategy_conflict: bool = False
    title_conflict_description: str = ""


def _clean(value) -> str:
    if value is None:
        return ""

    return str(value).strip()


def _get_experiment(metadata):
    if metadata is None:
        return None

    experiment = getattr(
        metadata,
        "experiment",
        None,
    )

    return experiment


def _strategy(metadata) -> str:
    experiment = _get_experiment(metadata)

    if experiment is None:
        return ""

    return _clean(
        getattr(
            experiment,
            "library_strategy",
            "",
        )
    ).upper()


def _source(metadata) -> str:
    experiment = _get_experiment(metadata)

    if experiment is None:
        return ""

    return _clean(
        getattr(
            experiment,
            "library_source",
            "",
        )
    ).upper()


def _selection(metadata) -> str:
    experiment = _get_experiment(metadata)

    if experiment is None:
        return ""

    return _clean(
        getattr(
            experiment,
            "library_selection",
            "",
        )
    ).upper()


def _title(metadata) -> str:
    """
    Retrieve the raw experiment title without modifying it.
    """

    experiment = _get_experiment(metadata)

    if experiment is None:
        return ""

    return _clean(
        getattr(
            experiment,
            "title",
            "",
        )
    )


def _title_suggests_rna_seq(title: str) -> bool:
    """
    Detect explicit RNA-seq terminology in an experiment title.

    This helper intentionally uses narrow, explicit terminology.
    It does not infer RNA-seq from general biological language.
    """

    normalized = _clean(title).lower()

    if not normalized:
        return False

    indicators = (
        "rna-seq",
        "rna seq",
        "rnaseq",
        "transcriptome sequencing",
    )

    return any(
        indicator in normalized
        for indicator in indicators
    )


def _detect_title_strategy_conflict(
    strategy: str,
    title: str,
):
    """
    Detect a direct conflict between structured library strategy
    and explicit RNA-seq wording in the experiment title.

    The structured library strategy remains authoritative.

    Returns
    -------
    tuple[bool, str]
        Conflict flag and human-readable description.
    """

    if not strategy or not title:
        return False, ""

    if strategy == "RNA_SEQ":
        return False, ""

    if not _title_suggests_rna_seq(title):
        return False, ""

    description = (
        f"Experiment title contains RNA-seq wording, but the "
        f"structured library strategy is {strategy}."
    )

    return True, description


_CELL_ASSAY = r"(?:scRNA[- ]?seq|single[- ]cell (?:RNA[- ]?seq(?:uencing)?|transcriptom\w*)|Microwell[- ]?seq|CITE[- ]?seq)"
_NUCLEAR_ASSAY = r"(?:snRNA[- ]?seq|single[- ]nucle(?:us|i) (?:RNA[- ]?seq(?:uencing)?|transcriptom\w*))"
_BULK_ASSAY = r"(?<![A-Za-z0-9])bulk[ _-]*(?:RNA[ _-]*seq(?:uencing)?|transcriptom\w*)\b"
_SHARED_BULK_PROTOCOL = (
    r"(?<![\w-])(?:bulk[ -])?RNA[- ]seq libraries were (?:prepared|generated|constructed)"
    r"[^.;\n]{0,100}\b(?:TruSeq|stranded mRNA|UltraExpress|poly\(?A\)?)\b"
)
_CELL_ASSAY_WITH_BARCODES = (
    r"\b(?:cell(?:ular)?[- ](?:specific )?barcod\w*|per[- ]cell (?:barcod\w*|gene expression)|"
    r"(?:individually barcoded|barcoded single) (?:cells|nuclei)|"
    r"single cells? (?:were )?(?:sorted|dispensed) into (?:\d+[- ]well |individual )?(?:plates|wells)|"
    r"(?:Chromium (?:Next GEM )?|10x Genomics )Single Cell [35](?:'|′)? (?:Reagent|Gene Expression|RNA)|"
    r"MATQ[- ]Drop)\b"
)
_SPECIALIZED_TITLES = (
    (r"\b(?:direct RNA seq(?:uencing)?|iso[- ]seq|long[- ]read RNA (?:seq|sequencing))\b", "Long-read RNA sequencing"),
    (r"\b(?:Ribo[- ]seq|ribosome profiling)\b", "Ribosome profiling"),
    (r"\b(?:small[- ]RNA|piRNA|miRNA)(?:[- ]seq(?:uencing)?|[- ]librar(?:y|ies))\b", "Small RNA sequencing"),
    (r"(?:^|:\s*)\s*(?:RIP|[a-z]*CLIP|MeRIP)[- ]seq\b", "RNA enrichment sequencing"),
    (r"\b(?:TempO[- ]?seq|AmpliSeq Transcriptome|targeted RNA panel)\b", "Targeted RNA sequencing"),
)
_SPECIALIZED_PROTOCOLS = (
    (r"\bRibosome[- ]Protected Footprint Isolation and Ribo[- ]seq Library Construction\b", "Ribosome profiling"),
    (r"\b(?:RIP|[a-z]*CLIP|MeRIP)[- ]seq libraries were (?:prepared|generated|constructed)\b", "RNA enrichment sequencing"),
    (r"\bfragments? (?:of|with) the same (?:size|length) as (?:the )?ribosome[- ]protected fragments\b", "Ribosome profiling control library"),
    (r"\bsmall RNA libraries were (?:prepared|produced|constructed|generated)\b", "Small RNA sequencing"),
    (r"\b(?:each (?:sample|fraction) was subjected to [a-z]*CLIP|immunoprecipitated with [^.;\n]{0,150}\. (?:The )?beads were washed[^.;\n]{0,150}bound material was eluted)\b", "RNA enrichment sequencing"),
)
_TARGETED_LIBRARIES = (
    r"\b(?:Ion\s+)?AmpliSeq(?:[™®]|\(TM\))?\s+Transcriptome(?:\s+\w+){0,5}\s+(?:panel|sequencing|kit)\b|"
    r"\b(?:libraries (?:were|are) (?:generated|constructed|prepared) (?:with|using) (?:the )?)"
    r"TempO[- ]?Seq\b|\bTempO[- ]?Seq\s+(?:librar(?:y|ies)|assay)\b"
)
_REPERTOIRE_LABEL = r"(?<![\w])V\s*\(?D\)?\s*J(?![\w])|\b(?:TCR|BCR)[- ]seq\b"
_REPERTOIRE_CAPTURE = r"\b(?:V\(?D\)?J (?:Enrichment|Reagent) Kits?|immune repertoire (?:library|sequencing))\b"


def _indexed_protocols(metadata, experiment):
    protocol = _clean(getattr(experiment, "construction_protocol", ""))
    yield _clean(getattr(experiment, "title", "")), protocol
    for context in getattr(metadata, "assay_context_evidence", []) or []:
        if isinstance(context, dict) and context.get("relationship_verified"):
            title = " ".join(_clean(context.get(key)) for key in ("sample_title", "sample_description"))
            yield title, _clean(context.get("sample_protocol"))


_NUCLEAR_LIBRARY_PREP = (
    r"\bsingle[- ]nucle(?:us|i) (?:capture|libraries were prepared|library preparation)\b|"
    r"\bRNA was (?:obtained|isolated) from single nuclei using (?:the )?Fluidigm C1\b|"
    r"\bsingle[- ]nuclei experiments were performed using [^.;\n]{0,160}\bto encapsulate nuclei\b"
)
_CHROMIUM_CELL_LIBRARY = (
    r"\bChromium Single Cell [35]['′’] Library & Gel Bead Kit[^;\n]{0,85}"
    r"\bChromium Single Cell [35]['′’] Chip\b"
)
_SINGLE_CELL_CAPTURE = (
    r"\bsingle (?:[a-z]+ )?cells were captured with (?:the )?C1\b|"
    r"\bsingle cells\s*:\s*10x Chromium\b"
)


_SPECIALIZED_STRATEGIES = {
    "RIBO_SEQ": "Ribosome profiling",
    "RIBOSOME_PROFILING": "Ribosome profiling",
    "RIP_SEQ": "RNA immunoprecipitation sequencing",
    "CLIP_SEQ": "RNA crosslinking immunoprecipitation sequencing",
    "ECLIP": "RNA crosslinking immunoprecipitation sequencing",
    "ECLIP_SEQ": "RNA crosslinking immunoprecipitation sequencing",
    "MERIP_SEQ": "RNA modification enrichment sequencing",
}


def _assay_result(result, modality, rationale, confidence="High"):
    result.modality = modality or "Conflicting sequencing evidence"
    result.workflow_family = "specialized_rna" if modality else "Unknown"
    result.rna_seq_compatible = False if modality else None
    result.compatibility_status = "Specialized workflow" if modality else "Uncertain"
    result.classification_confidence = confidence if modality else "Low"
    result.rationale = rationale
    (result.observed_evidence if modality else result.warnings).append(rationale)
    return result


def _bulk_result(result, rationale):
    result.modality = "RNA-seq"
    result.workflow_family = "bulk_rna_seq"
    result.rna_seq_compatible = True
    result.compatibility_status = "Compatible"
    result.classification_confidence = "High"
    result.rationale = rationale
    return result


def _linked_geo_cell_assay(metadata):
    """Use linked evidence for the indexed library and retain the nuclear subtype."""
    for context in getattr(metadata, "assay_context_evidence", []) or []:
        if not isinstance(context, dict) or not context.get("relationship_verified"):
            continue
        sample_title = _clean(context.get("sample_title"))
        sample_protocol = _clean(context.get("sample_protocol"))
        sample_description = _clean(context.get("sample_description"))
        source = _clean(context.get("sample_library_source"))
        strategy = _clean(context.get("sample_library_strategy")).upper().replace("-", "_")
        if strategy and strategy not in {"RNA_SEQ", "OTHER"}:
            continue
        if (re.search(_BULK_ASSAY, sample_title, re.I)
                or (re.search(r"\bwhole [a-z]+ tissue\b", sample_title, re.I)
                    and re.search(_BULK_ASSAY, sample_protocol, re.I))):
            continue
        sample_labels = "\n".join((sample_title, sample_description))
        protocol_signals = sample_protocol
        if (re.search(_SHARED_BULK_PROTOCOL, sample_protocol, re.I)
                or re.search(r"single[- ]cell ATAC[- ]seq", sample_protocol, re.I)):
            protocol_signals = ""
        nuclear = re.search(_NUCLEAR_ASSAY, sample_labels + "\n" + protocol_signals, re.I)
        cellular = re.search(_CELL_ASSAY, sample_labels + "\n" + protocol_signals, re.I)
        barcodes = re.search(_CELL_ASSAY_WITH_BARCODES + "|" + _CHROMIUM_CELL_LIBRARY, protocol_signals, re.I)
        nuclear_preparation = re.search(r"\bsingle[- ]nucle(?:us|i) libraries were [^.;\n]{0,80}\bICELL8\b", protocol_signals, re.I)
        if nuclear or nuclear_preparation or re.search(_NUCLEAR_LIBRARY_PREP, protocol_signals, re.I) or (barcodes and re.search(r"\bnucle(?:us|i)\b", sample_labels.replace("_", " "), re.I)):
            return context, "Single-nucleus RNA-seq", "High"
        if cellular or barcodes or re.search(_SINGLE_CELL_CAPTURE, protocol_signals, re.I) or source.upper().replace("_", " ") == "TRANSCRIPTOMIC SINGLE CELL":
            return context, "Single-cell RNA-seq", "High"
        series = "\n".join(_clean(context.get(key)) for key in ("series_title", "series_description"))
        if (re.search(r"\b(?:GEX|gene expression)\b", sample_title, re.I)
                and re.search(r"\bsingle[- ]cell\b", series, re.I)
                and not re.search(_BULK_ASSAY, sample_protocol + "\n" + series, re.I)):
            return context, "Single-cell RNA-seq", "Moderate"
    return None


def _enrichment_input_result(result, metadata, title, label):
    if not re.search(r"\binput\b", title.replace("_", " "), re.I):
        return _assay_result(result, None, "The submitted enrichment strategy leaves the indexed control's library type unclear.")
    protocols = [_clean(getattr(_get_experiment(metadata), "construction_protocol", ""))]
    protocols.extend(_clean(context.get("sample_protocol"))
                     for context in getattr(metadata, "assay_context_evidence", []) or []
                     if isinstance(context, dict) and context.get("relationship_verified"))
    combined = "\n".join(protocols)
    if re.search(r"\binput samples? (?:are|were|was) (?:digested|size[- ]selected|gel[- ]purified)\b", combined, re.I):
        return _assay_result(result, label, "The indexed input underwent enrichment-assay fragment preparation in parallel with the capture libraries.")
    if re.search(r"\b(?:stranded (?:mRNA|total RNA|RNA sequencing)[^.;\n]{0,60}(?:library|kit)|poly\(A\) mRNA isolation)\b", combined, re.I):
        return _bulk_result(result, "The indexed input is distinguished from the capture samples and has conventional mRNA or total-RNA library preparation.")
    return _assay_result(result, None, "The indexed input library requires sample-specific library preparation evidence before conventional bulk analysis.")



def generate_modality_insight(metadata) -> ModalityInsight:
    """
    Classify the sequencing modality from explicit experiment metadata.

    Returns
    -------
    ModalityInsight
        Conservative modality and workflow-compatibility assessment.
    """

    strategy = _strategy(metadata)
    source = _source(metadata)
    selection = _selection(metadata)
    title = _title(metadata)

    result = ModalityInsight(
        library_strategy=strategy,
        library_source=source,
        library_selection=selection,
    )

    (
        result.title_strategy_conflict,
        result.title_conflict_description,
    ) = _detect_title_strategy_conflict(
        strategy,
        title,
    )

    if result.title_strategy_conflict:
        result.warnings.append(
            result.title_conflict_description
            + " Structured library strategy is used for "
            "modality classification."
        )

    if strategy:
        result.observed_evidence.append(
            f"Library strategy identified: {strategy}."
        )

    if source:
        result.observed_evidence.append(
            f"Library source identified: {source}."
        )

    if selection:
        result.observed_evidence.append(
            f"Library selection identified: {selection}."
        )

    # A series can contain different assays under the same broad RNA-Seq strategy.
    records = getattr(metadata, "study_experiments", []) or []
    if records:
        assignments = set()
        for record in records:
            experiment = SimpleNamespace(
                title=getattr(record, "experiment_title", ""),
                construction_protocol=getattr(record, "construction_protocol", ""),
                library_strategy=_clean(getattr(record, "library_strategy", "")).upper().replace("-", "_"),
                library_source=_clean(getattr(record, "library_source", "")).upper().replace(" ", "_"),
                library_selection=_clean(getattr(record, "library_selection", "")).upper(),
            )
            child = generate_modality_insight(SimpleNamespace(experiment=experiment))
            assignments.add(child.modality)
        if len(assignments) > 1:
            result.modality = "Mixed or unresolved study assays"
            result.workflow_family = "Unknown"
            result.rna_seq_compatible = None
            result.compatibility_status = "Uncertain"
            result.classification_confidence = "Low"
            result.rationale = "The retrieved samples do not share one established assay: " + ", ".join(sorted(assignments)) + ". Inspect samples separately before choosing a workflow."
            result.warnings.append(result.rationale)
            return result

    # --------------------------------------------------------
    # Explicit RNA-seq
    # --------------------------------------------------------

    if strategy in _SPECIALIZED_STRATEGIES or (
            strategy == "TARGETED_CAPTURE" and source == "TRANSCRIPTOMIC"):
        label = _SPECIALIZED_STRATEGIES.get(strategy, "Targeted RNA sequencing")
        if strategy in {"RIP_SEQ", "CLIP_SEQ", "ECLIP", "ECLIP_SEQ", "MERIP_SEQ"} and re.search(
                r"\b(?:input|RIP[- ]seq of control)\b", title.replace("_", " "), re.I):
            return _enrichment_input_result(result, metadata, title, label)
        return _assay_result(result, label, f"The submitted library strategy identifies {label}.")

    experiment = _get_experiment(metadata)
    platform = _clean(getattr(experiment, "platform", ""))
    long_platform = re.search(r"\b(?:OXFORD[ _-]+NANOPORE|PACBIO(?:[ _-]+SMRT)?)\b", platform, re.I)
    if strategy in {"FL_CDNA", "FULL_LENGTH_CDNA"} and (long_platform or re.search(r"\bIso[- ]Seq\b", title, re.I)):
        return _assay_result(result, "Long-read RNA sequencing", "The full-length cDNA record identifies a long-read sequencing workflow.")

    protocol = _clean(getattr(experiment, "construction_protocol", ""))
    bulk_title = bool(re.search(_BULK_ASSAY + r"|\bbulk\b", title, re.I))
    transcriptomic_other = strategy == "OTHER" and source == "TRANSCRIPTOMIC"
    vague_other = strategy == "OTHER" and source in {"", "OTHER", "TRANSCRIPTOMIC"}
    indexed_control = re.search(r"\binput\b", title.replace("_", " "), re.I)
    if (strategy == "RNA_SEQ" or vague_other) and not bulk_title and not indexed_control:
        for library_label, indexed_protocol in _indexed_protocols(metadata, experiment):
            if re.search(_REPERTOIRE_LABEL, library_label + " " + title, re.I) and re.search(
                _REPERTOIRE_CAPTURE, indexed_protocol, re.I
            ):
                return _assay_result(result, "Targeted immune repertoire sequencing",
                                     "The indexed library label and protocol identify V(D)J enrichment.")
            if re.search(_BULK_ASSAY + "|" + _SHARED_BULK_PROTOCOL, indexed_protocol, re.I):
                continue
            if re.search(_TARGETED_LIBRARIES, indexed_protocol, re.I):
                return _assay_result(result, "Targeted RNA sequencing",
                                     "The indexed library protocol identifies a targeted transcript panel.")
            if vague_other and re.search(r"\b(?:ribosome profiling|Ribo[- ]seq)\b", title, re.I) and re.search(
                r"\b(?:ribosome[- ]protected|ribosome footprints?|polysome extraction)\b",
                indexed_protocol, re.I,
            ):
                return _assay_result(result, "Ribosome profiling",
                                     "The indexed title and protocol identify ribosome footprint sequencing.")

    if strategy == "RNA_SEQ" or transcriptomic_other:
        if long_platform:
            return _assay_result(result, "Long-read RNA sequencing", "The deposited sequencing platform requires a long-read workflow.")
        if not bulk_title and not indexed_control:
            for pattern, label in _SPECIALIZED_TITLES:
                if re.search(pattern, title, re.I):
                    return _assay_result(result, label, f"The indexed experiment title identifies {label}.", "Moderate")
            if not re.search(_SHARED_BULK_PROTOCOL + "|" + _BULK_ASSAY, protocol, re.I):
                for pattern, label in _SPECIALIZED_PROTOCOLS:
                    if re.search(pattern, protocol, re.I):
                        return _assay_result(result, label, f"The indexed experiment protocol supports {label}.", "Moderate")

    if strategy == "RNA_SEQ":
        shared_bulk_protocol = bool(re.search(_SHARED_BULK_PROTOCOL + r"|\b(?:the other|another|a separate) (?:arm|assay)\b", protocol, re.I))
        for pattern, modality in ((_NUCLEAR_ASSAY, "Single-nucleus RNA-seq"), (_CELL_ASSAY, "Single-cell RNA-seq")):
            title_match = re.search(r"(?:^|:\s*|[\[(]\s*)" + pattern + r"\b", title, re.I)
            protocol_match = re.search(
                r"(?:^|[.;]\s+)" + pattern + r"\s+(?:libraries\s+were\s+(?:prepared|generated|constructed)|\(10x)|"
                r"\b(?:was|were) used for " + pattern + r"\b", protocol, re.I
            ) and not shared_bulk_protocol
            if bulk_title and (title_match or protocol_match):
                return _assay_result(result, None, "The indexed record contains conflicting bulk and cell-resolved assay evidence. Verify which protocol applies to this library.")
            if title_match or protocol_match:
                source_label = "experiment title" if title_match else "library construction protocol"
                confidence = "High" if protocol_match or source in {"TRANSCRIPTOMIC_SINGLE_CELL", "TRANSCRIPTOMIC SINGLE CELL"} else "Moderate"
                return _assay_result(result, modality, f"The {source_label} identifies {modality}.", confidence)

        if source in {"TRANSCRIPTOMIC_SINGLE_CELL", "TRANSCRIPTOMIC SINGLE CELL"}:
            if bulk_title:
                return _assay_result(result, None, "The bulk assay title conflicts with the submitted single-cell library source.")
            return _assay_result(result, "Single-cell RNA-seq", "The submitted library source explicitly identifies single-cell transcriptomic sequencing.")

        linked = _linked_geo_cell_assay(metadata) if not bulk_title else None
        if linked:
            context, modality, confidence = linked
            gsm = _clean(context.get("sample_accession"))
            srx = _clean(context.get("linked_sra_accession"))
            result.observed_evidence.append(f"Verified repository link: {gsm} maps to {srx}.")
            if _clean(context.get("sample_title")):
                result.observed_evidence.append(f"GEO sample title: {_clean(context.get('sample_title'))}.")
            sample_protocol = _clean(context.get("sample_protocol"))
            if confidence == "High" and sample_protocol:
                result.observed_evidence.append(f"Linked GEO sample protocol: {sample_protocol[:700]}")
            return _assay_result(result, modality, f"The verified GEO sample {gsm} supports {modality} for this library.", confidence)

        # GEX is used for different library types. If the title explicitly
        # names both a GSM and a GEX library but its linked GEO context is
        # unavailable or not verifiable, do not silently assume bulk RNA-seq.
        if re.search(r"\bGSM\d+\b", title, re.I) and re.search(r"\bGEX\b", title, re.I):
            result.modality = "RNA-seq subtype unresolved"
            result.workflow_family = "Unknown"
            result.rna_seq_compatible = None
            result.compatibility_status = "Uncertain"
            result.classification_confidence = "Low"
            result.rationale = (
                "The SRA title names a GEO GEX sample, but the linked sample protocol or parent-series evidence could not be verified. "
                "GEX alone does not establish bulk or single-cell sequencing, so bulk compatibility remains uncertain."
            )
            result.warnings.append(result.rationale)
            return result

        if (re.search(r"\bDNA extraction\b", protocol, re.I)
                and re.search(r"\b(?:ASV feature table|amplicon sequence variants?)\b", protocol, re.I)
                and re.search(r"\bSILVA\b", protocol, re.I)):
            result.modality = "Conflicting sequencing evidence"
            result.rna_seq_compatible = None
            result.rationale = "The RNA-Seq strategy conflicts with a DNA-based amplicon analysis in the library protocol."
            result.warnings.append(result.rationale)
            return result

        if source in {"GENOMIC", "METAGENOMIC", "METATRANSCRIPTOMIC"}:
            return _assay_result(result, None, "The RNA-Seq strategy conflicts with the submitted library source.")

        return _bulk_result(result, "The library strategy is explicitly RNA_SEQ, supporting classification as an RNA-seq dataset.")

    # --------------------------------------------------------
    # Small RNA / ncRNA
    # --------------------------------------------------------

    if strategy in {
        "SMALL_RNA",
        "MIRNA_SEQ",
        "NCRNA_SEQ",
    }:

        if strategy in {
            "SMALL_RNA",
            "MIRNA_SEQ",
        }:
            result.modality = (
                "miRNA sequencing"
                if strategy == "MIRNA_SEQ"
                else "Small RNA sequencing"
            )
        else:
            result.modality = "Non-coding RNA sequencing"

        if strategy == "MIRNA_SEQ" and re.match(r"^(?:GSM\d+:\s*)?piRNA[- ]seq\b", title, re.I):
            result.modality = "piRNA sequencing"
            result.observed_evidence.append("Experiment title identifies piRNA sequencing.")
        result.workflow_family = "specialized_rna"
        result.rna_seq_compatible = False
        result.compatibility_status = "Specialized workflow"
        result.classification_confidence = "High"

        result.warnings.append(
            "This RNA-derived sequencing strategy should not "
            "automatically be processed as conventional bulk RNA-seq."
        )

        result.rationale = (
            "The library strategy indicates an RNA-derived sequencing "
            "experiment, but not conventional bulk RNA_SEQ. A specialized "
            "workflow should be selected."
        )

        return result

    # --------------------------------------------------------
    # Amplicon
    # --------------------------------------------------------

    if strategy == "AMPLICON":

        result.modality = "Amplicon sequencing"
        result.workflow_family = "amplicon"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "AMPLICON data should not be processed using a conventional "
            "RNA-seq expression workflow."
        )

        result.rationale = (
            "The library strategy is explicitly AMPLICON. The dataset "
            "therefore does not represent a conventional RNA-seq "
            "expression experiment."
        )

        return result

    # --------------------------------------------------------
    # Whole-genome sequencing
    # --------------------------------------------------------

    if strategy in {
        "WGS",
        "WGA",
    }:

        result.modality = "Whole-genome sequencing"
        result.workflow_family = "genome"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "Whole-genome sequencing data should not be processed using "
            "an RNA-seq expression workflow."
        )

        result.rationale = (
            "The library strategy indicates genome-level sequencing "
            "rather than transcriptome sequencing."
        )

        return result

    # --------------------------------------------------------
    # Whole-exome sequencing
    # --------------------------------------------------------

    if strategy in {
        "WXS",
        "EXOME",
    }:

        result.modality = "Whole-exome sequencing"
        result.workflow_family = "exome"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "Exome sequencing data should not be processed using an "
            "RNA-seq expression workflow."
        )

        result.rationale = (
            "The library strategy indicates targeted exome sequencing "
            "rather than transcriptome sequencing."
        )

        return result

    # --------------------------------------------------------
    # ChIP-seq
    # --------------------------------------------------------

    if strategy in {
        "CHIP_SEQ",
        "CHIP-SEQ",
    }:

        result.modality = "ChIP-seq"
        result.workflow_family = "chromatin"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "ChIP-seq data require a chromatin/immunoprecipitation "
            "analysis workflow rather than RNA-seq expression analysis."
        )

        result.rationale = (
            "The library strategy indicates ChIP-seq rather than "
            "transcriptome sequencing."
        )

        return result

    # --------------------------------------------------------
    # ATAC-seq
    # --------------------------------------------------------

    if strategy in {
        "ATAC_SEQ",
        "ATAC-SEQ",
    }:

        result.modality = "ATAC-seq"
        result.workflow_family = "chromatin_accessibility"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "ATAC-seq data require a chromatin-accessibility workflow "
            "rather than RNA-seq expression analysis."
        )

        result.rationale = (
            "The library strategy indicates ATAC-seq rather than "
            "transcriptome sequencing."
        )

        return result

    # --------------------------------------------------------
    # Bisulfite sequencing
    # --------------------------------------------------------

    if strategy in {
        "BISULFITE-SEQ",
        "BISULFITE_SEQ",
    }:

        result.modality = "Bisulfite sequencing"
        result.workflow_family = "methylation"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "Bisulfite sequencing requires a methylation-analysis "
            "workflow rather than RNA-seq expression analysis."
        )

        result.rationale = (
            "The library strategy indicates bisulfite sequencing."
        )

        return result

    # --------------------------------------------------------
    # Hi-C
    # --------------------------------------------------------

    if strategy in {
        "HI_C",
        "HI-C",
        "HIC",
    }:

        result.modality = "Hi-C"
        result.workflow_family = "chromatin_conformation"
        result.rna_seq_compatible = False
        result.compatibility_status = "Not compatible"
        result.classification_confidence = "High"

        result.warnings.append(
            "Hi-C data require a chromatin-conformation analysis "
            "workflow rather than conventional RNA-seq expression analysis."
        )

        result.rationale = (
            "The library strategy identifies Hi-C sequencing rather "
            "than conventional RNA-seq."
        )

        return result

    # --------------------------------------------------------
    # Unknown strategy
    # --------------------------------------------------------

    result.modality = (
        "Sequencing modality not established"
        if not strategy
        else f"Unclassified sequencing strategy ({strategy})"
    )

    result.workflow_family = "Unknown"
    result.rna_seq_compatible = None
    result.compatibility_status = "Uncertain"
    result.classification_confidence = "Low"

    result.warnings.append(
        "The sequencing strategy does not provide sufficient evidence "
        "to establish compatibility with a conventional RNA-seq workflow."
    )

    result.rationale = (
        "The available library strategy does not match a supported "
        "RNA-seq modality classification."
    )

    return result
