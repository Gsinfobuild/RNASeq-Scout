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


def _linked_geo_single_cell_evidence(metadata):
    """Return verified linked-GEO evidence that supports cell-resolved RNA."""
    results = []
    for context in getattr(metadata, "assay_context_evidence", []) or []:
        if not isinstance(context, dict) or not context.get("relationship_verified"):
            continue
        sample_title = _clean(context.get("sample_title", ""))
        sample_protocol = _clean(context.get("sample_protocol", ""))
        sample_description = _clean(context.get("sample_description", ""))
        library_source = _clean(context.get("sample_library_source", ""))
        series_title = _clean(context.get("series_title", ""))
        series_description = _clean(context.get("series_description", ""))
        sample_text = "\n".join((sample_title, sample_protocol, sample_description, library_source))
        series_text = "\n".join((series_title, series_description))
        if re.search(r"\bbulk\b", sample_text, re.I):
            continue
        direct_cell_signal = bool(re.search(
            r"single[- ]cell|single[- ]nucle(?:us|i)|scRNA[- ]?seq|CITE[- ]?seq|transcriptomic single cell",
            sample_text,
            re.I,
        ))
        gex_title = bool(re.search(r"\b(?:GEX|gene expression)\b", sample_title, re.I))
        series_cell_signal = bool(re.search(r"single[- ]cell|single cell", series_text, re.I))
        if direct_cell_signal or (gex_title and series_cell_signal):
            results.append((context, direct_cell_signal, gex_title and series_cell_signal))
    return results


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

    if strategy == "RNA_SEQ":
        protocol = _clean(getattr(_get_experiment(metadata), "construction_protocol", ""))
        nuclear = r"(?:snRNA[- ]?seq|single[- ]nucle(?:us|i) RNA[- ]seq)"
        cellular = r"(?:scRNA[- ]?seq|single[- ]cell RNA[- ]seq)"
        for pattern, modality in ((nuclear, "Single-nucleus RNA-seq"), (cellular, "Single-cell RNA-seq")):
            # Require a positive assay label or a statement about preparation of this library.
            title_match = re.search(
                r"(?:^|:\s*|[\[(]\s*)" + pattern + r"\b", title, re.I
            )
            protocol_match = re.search(
                r"(?:^|[.;]\s+)" + pattern + r"\s+(?:libraries\s+were\s+(?:prepared|generated|constructed)|\(10x)|"
                r"\b(?:was|were) used for " + pattern + r"\b", protocol, re.I
            )
            if title_match or (protocol_match and not re.search(r"\bbulk\b", title, re.I)):
                result.modality = modality
                result.workflow_family = "specialized_rna"
                result.compatibility_status = "Specialized workflow"
                result.classification_confidence = "High" if protocol_match or source in {"TRANSCRIPTOMIC_SINGLE_CELL", "TRANSCRIPTOMIC SINGLE CELL"} else "Moderate"
                if re.search(r"\bbulk\b", title, re.I):
                    result.modality = "Conflicting sequencing evidence"
                    result.workflow_family = "Unknown"
                    result.rna_seq_compatible = None
                    result.compatibility_status = "Uncertain"
                    result.classification_confidence = "Low"
                    result.rationale = "The title contains both bulk and cell-resolved assay labels; verify the library protocol."
                    result.warnings.append(result.rationale)
                    return result
                source_label = "experiment title" if title_match else "library construction protocol"
                result.rationale = f"The {source_label} identifies {modality}."
                result.observed_evidence.append(result.rationale)
                return result

        if source in {"TRANSCRIPTOMIC_SINGLE_CELL", "TRANSCRIPTOMIC SINGLE CELL"}:
            result.modality = "Single-cell RNA-seq"
            result.workflow_family = "specialized_rna"
            result.rna_seq_compatible = False
            result.compatibility_status = "Specialized workflow"
            result.classification_confidence = "High"
            result.rationale = "The submitted library source explicitly identifies single-cell transcriptomic sequencing."
            result.observed_evidence.append(result.rationale)
            return result

        linked_cell_evidence = _linked_geo_single_cell_evidence(metadata)
        if linked_cell_evidence:
            context, direct_signal, gex_series_signal = linked_cell_evidence[0]
            gsm = _clean(context.get("sample_accession", ""))
            srx = _clean(context.get("linked_sra_accession", ""))
            gse = _clean(context.get("series_accession", ""))
            result.modality = "Single-cell RNA-seq"
            result.workflow_family = "specialized_rna"
            result.rna_seq_compatible = False
            result.compatibility_status = "Specialized workflow"
            result.classification_confidence = "High" if direct_signal or gex_series_signal else "Moderate"
            result.rationale = (
                f"The verified GEO sample {gsm} is linked to SRA experiment {srx} and its sample or study evidence identifies a single-cell gene-expression assay. "
                "RNA_SEQ is a broad strategy label; this accession requires a cell-resolved workflow rather than conventional bulk RNA-seq."
            )
            result.observed_evidence.extend([
                f"Verified repository link: {gsm} maps to {srx}.",
                f"GEO sample title: {_clean(context.get('sample_title', ''))}.",
            ])
            if _clean(context.get("sample_protocol", "")):
                result.observed_evidence.append(
                    f"GEO sample protocol identifies the assay: {_clean(context.get('sample_protocol', ''))[:700]}"
                )
            if gse and _clean(context.get("series_description", "")):
                result.observed_evidence.append(
                    f"Linked GEO series {gse} describes single-cell profiling."
                )
            result.warnings.append(
                "The submitted RNA_SEQ strategy does not distinguish bulk from single-cell RNA-seq; the verified GEO sample and series evidence were used to resolve the workflow."
            )
            return result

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

        result.modality = "RNA-seq"
        result.workflow_family = "bulk_rna_seq"
        result.rna_seq_compatible = True
        result.compatibility_status = "Compatible"
        result.classification_confidence = "High"

        result.rationale = (
            "The library strategy is explicitly RNA_SEQ, supporting "
            "classification as an RNA-seq dataset."
        )

        return result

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
