"""
RNASeq Scout

Study Experimental Landscape Intelligence

Summarizes the observed assay families and experimental
context labels across a study.

This layer is deliberately descriptive. It does not infer
controls, treatments, biological replicates, time points,
or statistical contrasts.
"""

from collections import Counter
from typing import Iterable

from rnaseq_nav.models import (
    StudyExperiment,
    StudyExperimentalLandscape,
)


def _clean(value: str) -> str:
    """Normalize a metadata string for comparison."""
    return (value or "").strip()


def _classify_assay_family(
    library_strategy: str,
    title: str,
) -> str:
    """
    Classify an experiment into an observed assay family.

    Classification hierarchy
    -------------------------
    1. Explicit LibraryStrategy provides the primary
       repository-level modality evidence.
    2. Experiment title provides finer assay-family
       resolution when the strategy is broad.
    3. Title is used as a fallback when LibraryStrategy
       is unavailable.

    This function intentionally does not infer experimental
    design such as controls, treatments, or replicates.
    """

    strategy = _clean(library_strategy)
    title = _clean(title)

    strategy_upper = strategy.upper()
    title_lower = title.lower()

    # ------------------------------------------------------
    # Explicit specialized RNA strategies
    # ------------------------------------------------------

    if strategy_upper in {
        "SMALL_RNA",
        "SMALL-RNA",
    }:
        return "Small RNA sequencing"

    if strategy_upper in {
        "NCRNA_SEQ",
        "NCRNA-SEQ",
    }:
        # ncRNA-Seq may be represented in SRA titles as
        # sRNA-seq. Preserve the observed title label when
        # available; otherwise retain the repository strategy.
        if "srna-seq" in title_lower:
            return "sRNA-seq"
        return "ncRNA-Seq"

    # ------------------------------------------------------
    # Explicit non-RNA sequencing strategies
    # ------------------------------------------------------

    if strategy_upper in {
        "AMPLICON",
    }:
        return "Amplicon sequencing"

    if strategy_upper in {
        "WGS",
        "WGA",
    }:
        return "Whole-genome sequencing"

    if strategy_upper in {
        "WXS",
        "EXOME",
    }:
        return "Exome sequencing"

    if strategy_upper in {
        "CHIP_SEQ",
        "CHIP-SEQ",
    }:
        return "ChIP-seq"

    if strategy_upper in {
        "ATAC_SEQ",
        "ATAC-SEQ",
    }:
        return "ATAC-seq"

    if strategy_upper in {
        "HI-C",
        "HIC",
    }:
        return "Hi-C"

    if "BISULFITE" in strategy_upper:
        return "Bisulfite sequencing"

    # ------------------------------------------------------
    # RNA-Seq strategy
    # ------------------------------------------------------

    if strategy_upper in {
        "RNA_SEQ",
        "RNA-SEQ",
    }:
        # Preserve explicit assay-family terminology from
        # the title when present.
        if "tex+ rna-seq" in title_lower:
            return "TEX+ RNA-seq"

        if "srna-seq" in title_lower:
            return "sRNA-seq"

        if "small rna-seq" in title_lower:
            return "Small RNA sequencing"

        if "ncrna-seq" in title_lower:
            return "ncRNA-Seq"

        if "rna-seq" in title_lower:
            return "RNA-seq"

        return "RNA-seq"

    # ------------------------------------------------------
    # Title-based fallback
    # ------------------------------------------------------

    if "tex+ rna-seq" in title_lower:
        return "TEX+ RNA-seq"

    if "srna-seq" in title_lower:
        return "sRNA-seq"

    if "small rna-seq" in title_lower:
        return "Small RNA sequencing"

    if "ncrna-seq" in title_lower:
        return "ncRNA-Seq"

    if "atac-seq" in title_lower:
        return "ATAC-seq"

    if "amplicon" in title_lower:
        return "Amplicon sequencing"

    if "wgs" in title_lower:
        return "Whole-genome sequencing"

    if "rna-seq" in title_lower:
        return "RNA-seq"

    return "Unclassified"



import re

def _geo_record_context(record: StudyExperiment) -> str:
    """
    Extract an explicitly observed GEO context label.

    This helper uses only repository-derived sample/experiment
    labels. It does not infer treatment, control, time point,
    or biological replicate structure.
    """

    observed_values = []

    for field_name in (
        "sample_name",
        "experiment_title",
    ):
        value = getattr(
            record,
            field_name,
            None,
        )

        if value:
            observed_values.append(
                str(value).strip()
            )

    for value in observed_values:
        lowered = value.lower()

        if re.search(
            r"(^|[^a-z0-9])df[\s_-]*1([^a-z0-9]|$)",
            lowered,
        ):
            return "DF1 cells"

        if re.search(
            r"(^|[^a-z0-9])mdck([^a-z0-9]|$)",
            lowered,
        ):
            return "MDCK cells"

        if "influenza a" in lowered:
            return "Influenza A virus"

    return ""


def _extract_context(title: str) -> str:
    """
    Extract an observed experimental-context label.

    The existing landscape API supplies the experiment title
    directly. Generic behavior is preserved: when the title
    contains a colon, the text following the final colon is
    returned.

    GEO-specific labels are normalized only when explicitly
    observed in the title.
    """
    title = _clean(title)

    if not title:
        return "Unspecified"

    lowered = title.lower()

    # ----------------------------------------------------------
    # GEO-specific observed context normalization
    # ----------------------------------------------------------
    #
    # GEO sample names commonly contain underscores:
    #
    #   DF1_0_07_Run_1
    #   MDCK_0_02_Run_2
    #
    # These are recognized as observed cell-line labels only.
    # No treatment/control interpretation is made.
    #
    if re.search(
        r"(^|[^a-z0-9])df[\\s_-]*1([^a-z0-9]|$)",
        lowered,
    ):
        return "DF1 cells"

    if re.search(
        r"(^|[^a-z0-9])mdck([^a-z0-9]|$)",
        lowered,
    ):
        return "MDCK cells"

    if "influenza a" in lowered:
        return "Influenza A virus"

    # ----------------------------------------------------------
    # Original generic behavior
    # ----------------------------------------------------------

    if ":" not in title:
        return "Unspecified"

    context = title.rsplit(":", 1)[1].strip()

    return context or "Unspecified"


def generate_study_experimental_landscape(
    records: Iterable[StudyExperiment],
) -> StudyExperimentalLandscape:
    """
    Generate a descriptive study-level experimental landscape.

    Parameters
    ----------
    records : Iterable[StudyExperiment]
        Study-level experiment records retrieved from SRA.

    Returns
    -------
    StudyExperimentalLandscape
        Counts and observed labels describing the study.

    Notes
    -----
    This function intentionally does not infer:

    - controls
    - treatments
    - biological replicates
    - time points
    - statistical contrasts
    """

    records = list(records)

    assay_family_counts = Counter()
    context_counts = Counter()
    assay_context_counts = {}

    warnings = []

    for record in records:

        title = (
            record.experiment_title
            if record.experiment_title
            else ""
        )

        library_strategy = (
            record.library_strategy
            if record.library_strategy
            else ""
        )

        assay_family = _classify_assay_family(
            library_strategy,
            title,
        )

        context = _extract_context(title)

        # Prefer explicit observed GEO sample/experiment labels.
        _geo_context = _geo_record_context(record)
        if _geo_context:
            context = _geo_context

        attrs = getattr(record, "sample_attributes", []) or []
        explicit_context = [f"{a.name}: {a.value}" for a in attrs
                            if a.name.lower().replace("_", " ") in {"condition", "group", "genotype", "treatment"} and a.value]
        if explicit_context:
            context = "; ".join(dict.fromkeys(explicit_context))
        if str(getattr(record, "library_source", "")).upper().replace(" ", "_") == "TRANSCRIPTOMIC_SINGLE_CELL":
            assay_family = "Single-cell RNA-seq"
        assay_family_counts[assay_family] += 1
        context_counts[context] += 1

        if assay_family not in assay_context_counts:
            assay_context_counts[assay_family] = {}

        assay_context_counts[assay_family][context] = (
            assay_context_counts[assay_family].get(
                context,
                0,
            )
            + 1
        )

    if not records:
        warnings.append(
            "No study experiment records were available."
        )

    if "Unclassified" in assay_family_counts:
        warnings.append(
            "One or more experiment records could not be "
            "assigned to a recognized assay family from "
            "available repository metadata."
        )

    landscape = StudyExperimentalLandscape(
        total_experiments=len(records),
        assay_family_counts=dict(
            assay_family_counts
        ),
        context_counts=dict(
            context_counts
        ),
        assay_context_counts=assay_context_counts,
        observed_assay_families=sorted(
            assay_family_counts.keys()
        ),
        observed_contexts=sorted(
            context_counts.keys()
        ),
        warnings=warnings,
    )

    return landscape
