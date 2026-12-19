"""
RNASeq Navigator

Layer 3 — Dataset Suitability Intelligence

Evaluates whether the available metadata provides enough
information to consider a dataset suitable for downstream
RNA-seq analysis.

Scientific policy
-----------------

This module evaluates metadata availability, consistency,
and compatibility with the intended RNA-seq workflow.

It does NOT claim that a dataset is biologically valid for
a specific research question unless the available metadata
supports that conclusion.

It distinguishes:

    Observed evidence
    Warnings
    Missing information
    Workflow compatibility
    Overall suitability

Version: 1.3
"""

from rnaseq_nav.intelligence.modality_intelligence import CELL_RESOLVED_MODALITIES
from rnaseq_nav.intelligence.library_evidence import verified_samples
from dataclasses import dataclass, field
import re
from typing import List


# ==========================================================
# Suitability Result
# ==========================================================

@dataclass
class SuitabilityInsight:
    """
    Structured assessment of dataset suitability.
    """

    overall: str = "Insufficient information"

    score: int = 0

    observed_evidence: List[str] = field(
        default_factory=list
    )

    warnings: List[str] = field(
        default_factory=list
    )

    missing_information: List[str] = field(
        default_factory=list
    )

    rationale: str = ""


# ==========================================================
# Utility Functions
# ==========================================================

def _clean(value):
    """
    Convert a metadata value into a clean string.
    """

    if value is None:
        return ""

    return str(value).strip()


def _get_experiment(metadata):
    """
    Safely retrieve experiment metadata.
    """

    return getattr(
        metadata,
        "experiment",
        None,
    )


def _get_sample(metadata):
    """
    Safely retrieve sample metadata.
    """

    return getattr(
        metadata,
        "sample",
        None,
    )


def _get_run(metadata):
    """
    Safely retrieve run metadata.
    """

    return getattr(
        metadata,
        "run",
        None,
    )


# ==========================================================
# Evidence Assessment
# ==========================================================

def _assess_library_strategy(metadata):
    """
    Assess whether sequencing/library strategy is available.
    """

    experiment = _get_experiment(
        metadata
    )

    strategy = _clean(
        getattr(
            experiment,
            "library_strategy",
            "",
        )
    )

    if strategy:

        return (
            True,
            f"Library strategy identified: {strategy}.",
        )

    return (
        False,
        "",
    )


def _assess_layout(metadata):
    """
    Assess whether sequencing layout is available.
    """

    experiment = _get_experiment(
        metadata
    )

    layout = _clean(
        getattr(
            experiment,
            "layout",
            "",
        )
    )

    if layout:

        return (
            True,
            f"Sequencing layout identified: {layout}.",
        )

    return (
        False,
        "",
    )


def _assess_platform(metadata):
    """
    Assess whether sequencing platform is available.
    """

    experiment = _get_experiment(
        metadata
    )

    platform = _clean(
        getattr(
            experiment,
            "platform",
            "",
        )
    )

    if platform:

        return (
            True,
            f"Sequencing platform identified: {platform}.",
        )

    return (
        False,
        "",
    )


def _assess_organism(metadata):
    """
    Assess whether organism information is available.
    """

    sample = _get_sample(
        metadata
    )

    organism = _clean(
        getattr(
            sample,
            "organism",
            "",
        )
    )

    if organism:

        return (
            True,
            f"Organism identified: {organism}.",
        )

    return (
        False,
        "",
    )


def _assess_experiment_title(metadata):
    """
    Assess whether an experiment title is available.
    """

    experiment = _get_experiment(
        metadata
    )

    title = _clean(
        getattr(
            experiment,
            "title",
            "",
        )
    )

    if title:

        return (
            True,
            f"Experiment description available: {title}.",
        )

    return (
        False,
        "",
    )


def _assess_run(metadata):
    """
    Assess whether meaningful sequencing-run evidence exists.

    Run-level evidence may be represented by a run accession,
    total spot count, total base count, or public-status
    information.

    Run existence must not be interpreted as evidence of
    biological replication.
    """

    records = getattr(metadata, "study_experiments", []) or []
    if records:
        runs = {code for row in records for code in row.run_accessions if code}
        nonpublic = {d.get("accession") for row in records for d in row.run_details if d.get("public") is False}
        if runs - nonpublic:
            return True, f"{len(runs - nonpublic)} study runs identified without an explicit nonpublic flag."
        return False, ""

    run = _get_run(
        metadata
    )

    accession = _clean(
        getattr(
            run,
            "accession",
            "",
        )
    )

    total_spots = getattr(
        run,
        "total_spots",
        None,
    )

    total_bases = getattr(
        run,
        "total_bases",
        None,
    )

    public = getattr(
        run,
        "public",
        None,
    )

    if public is False:
        return False, ""

    if accession:

        return (
            True,
            f"Sequencing run identified: {accession}.",
        )

    if total_spots and total_spots > 0:

        return (
            True,
            "Sequencing run information available "
            f"with {total_spots} spots.",
        )

    if total_bases and total_bases > 0:

        return (
            True,
            "Sequencing run information available "
            f"with {total_bases} bases.",
        )

    if public is True:

        return (
            True,
            "Sequencing run is identified as public.",
        )

    return (
        False,
        "",
    )


# ==========================================================
# Modality Compatibility
# ==========================================================

def _assess_rna_seq_compatibility(
    modality_insight,
):
    """
    Assess compatibility with conventional RNA-seq analysis.

    The modality intelligence layer is treated as the primary
    source for this decision.

    Returns
    -------
    tuple
        status, evidence, warning
    """

    if modality_insight is None:

        return (
            "unknown",
            "",
            "RNA-seq workflow compatibility has not "
            "been established.",
        )

    compatible = getattr(
        modality_insight,
        "rna_seq_compatible",
        None,
    )

    modality = _clean(
        getattr(
            modality_insight,
            "modality",
            "",
        )
    )

    status = _clean(
        getattr(
            modality_insight,
            "compatibility_status",
            "",
        )
    )

    strategy = _clean(
        getattr(
            modality_insight,
            "library_strategy",
            "",
        )
    )

    if compatible is True:

        evidence = (
            f"Dataset classified as {modality or 'RNA-seq'} "
            "and compatible with the conventional RNA-seq "
            "workflow."
        )

        return (
            "compatible",
            evidence,
            "",
        )

    if compatible is False and modality in CELL_RESOLVED_MODALITIES:
        return "incompatible", modality_insight.rationale, "A cell-resolved workflow is required."

    if compatible is False and getattr(modality_insight, "workflow_family", "") == "specialized_rna":
        return "incompatible", modality_insight.rationale, "Use a workflow specific to this RNA assay."

    if compatible is False:

        warning = (
            f"Dataset classified as "
            f"{modality or 'a non-RNA-seq modality'}"
        )

        if strategy:

            warning += (
                f" based on library strategy {strategy}."
            )

        else:

            warning += "."

        return (
            "incompatible",
            "",
            warning,
        )

    return (
        "unknown",
        "",
        (
            "RNA-seq workflow compatibility could not "
            "be established from the available metadata."
        ),
    )


# ==========================================================
# Main Suitability Function
# ==========================================================

def _replication_unestablished(text):
    return any(phrase in text for phrase in (
        "could not be established",
        "biological replicate status is not established",
        "biological replication is not established",
    ))


_COUNT_WORDS = {
    "one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6,
    "seven": 7, "eight": 8, "nine": 9, "ten": 10,
}
_COUNT = r"(?:[1-9]\d*|" + "|".join(_COUNT_WORDS) + r")"
_BIOLOGICAL_UNITS = r"(?:independent\s+)?biological\s+(?:replicates|samples)"
_GROUP = (
    r"(?:experimental\s+|treatment\s+|different\s+|type\s+of\s+)?"
    r"(?:groups?|conditions?|time[ -]*points?|mutant[- ]?time[ -]*points?|"
    r"genotypes?|treatments?|doses?|cell\s+types?|strains?|sex(?:es)?|tissues?|"
    r"(?:[\w/ -]{1,40}\s+)?combinations?)"
)
_QUALIFIED_REPLICATION = (
    r"\b(?:if|at most|up to|fewer than|only one|planned|pooled into|"
    r"technical replicates only|single biological replicate|not|never|without|no|would|will|could|proposed|expected|targeted|intended|pooled together|combined into)\b"
)


def _replication_is_documented(sentence):
    """Recognize per-group, explicitly enumerated, high-signal, and cross-checked factorial designs."""
    if re.search(_QUALIFIED_REPLICATION, sentence, re.I):
        return False
    replicate = rf"\b(?:n\s*=\s*)?(?P<count>{_COUNT})(?:\s*[-–]\s*{_COUNT})?\s+{_BIOLOGICAL_UNITS}\b"
    group_scope = (
        rf"\b(?:per|(?:(?:for|in|from|of)\s+)?(?:each|every)(?:\s+of\s+(?:the\s+)?{_COUNT})?|"
        rf"of\s+{_COUNT}(?:\s+different)?)\s+{_GROUP}\b"
    )
    reported = list(re.finditer(replicate, sentence, re.I))
    # A single stated unit in another arm precludes a per-group call.
    if re.search(r"\b(?:one|1)\s+(?:independent\s+)?biological\s+(?:replicate|sample)\b", sentence, re.I):
        return False
    if any(_count(item["count"]) < 2 for item in reported):
        return False
    # Guard against technical replicates and ChIP/RIP input+IP pairs.
    if re.search(r"\btechnical\s+replicates?\b", sentence, re.I):
        return False
    if re.search(r"\b(?:input\s+and\s+ip|ip\s+and\s+input)\b", sentence, re.I):
        return False

    # Group-first constructions must place the count in the same clause.
    for match in reported:
        prefix = sentence[:match.start()]
        if re.search(
            rf"\b(?:each|every)\s+(?:of\s+(?:the\s+)?{_COUNT}\s+)?{_GROUP}"
            r"(?:\s+(?:included|contained|had|comprised|with|consisted of)|\s*[:,])\s*$",
            prefix, re.I,
        ):
            return True
    if reported and re.search(group_scope, sentence, re.I):
        return True
    if reported and re.search(r"\breplicates\s+each\b", sentence, re.I) and re.search(rf"\b{_GROUP}\b", sentence, re.I):
        return True

    if len(reported) >= 2:
        roles = set()
        for i, item in enumerate(reported):
            boundary = reported[i + 1].start() if i + 1 < len(reported) else len(sentence)
            label = sentence[item.end():boundary]
            if re.search(r"\bfrom (?:the )?(?:untreated|control|vehicle)\b", label, re.I):
                roles.add("control")
            if re.search(r"\bfrom (?:the )?(?:\w+[- ]{1,2})?treated\b", label, re.I):
                roles.add("treatment")
        if roles == {"control", "treatment"}:
            return True

    # If the sentence states a sample total, let the factorial math check below decide.
    total = re.search(r"(?:\btotal(?:ing|ling)?\s+(?:of\s+)?|=\s*)([1-9]\d*)\s+samples?\b", sentence, re.I)

    # High-signal explicit biological replication phrasing without requiring group-scope echo.
    # Skip when a total sample count is stated (verified below) or when replication is only
    # stated vaguely "across groups".
    if not total and not re.search(r"\bacross\s+(?:the\s+)?groups?\b", sentence, re.I):
        if re.search(
            r"\b(?:[2-9]|two|three|four|five|six)\s+(?:independent\s+|separate\s+)?biological\s+replicates?\b",
            sentence, re.I,
        ):
            return True
        if re.search(r"\bin\s+(?:triplicate|duplicate)\b", sentence, re.I):
            return True
        if re.search(
            r"\btriplicate\s+(?:cultures?|samples?|libraries?|experiments?|batches?)\b",
            sentence, re.I,
        ):
            return True

    if not total:
        return False
    factors = [_count(group[1]) for group in re.finditer(
        rf"\b(?:n\s*=\s*)?({_COUNT})\s+(?:different\s+)?{_GROUP}\b", sentence, re.I
    )]
    if not factors or any(count < 2 for count in factors):
        return False
    if reported:
        units = _count(reported[0]["count"])
    else:
        independent = re.search(
            rf"\b(?:n\s*=\s*)?({_COUNT})\s+(?:individual|independent)\s+"
            r"(?:animals|donors|participants|organisms|patients|cultures)\b",
            sentence, re.I,
        )
        units = _count(independent[1]) if independent else 0
    if units < 2:
        return False
    for factor in factors:
        units *= factor
    return units == int(total[1])


def _count(token):
    return int(token) if token.isdecimal() else _COUNT_WORDS[token.lower()]


def _documented_design(metadata, design):
    """Return the source of group-level evidence for this experiment, if present."""
    if design is None:
        return ""
    experiment = _get_experiment(metadata)
    protocol = _clean(getattr(experiment, "construction_protocol", ""))
    methods = _clean(getattr(experiment, "package_methods", ""))
    title = _clean(getattr(experiment, "title", ""))
    # The discovery client sets package_methods only after matching the
    # requested experiment. A general study abstract has no such guarantee.
    package = (getattr(metadata, "source_records", None) or {}).get("SRA_package")
    if package and package.get("accession") != getattr(experiment, "accession", ""):
        methods = ""
    evidence = [(protocol, "library protocol", False)]
    if methods and methods != protocol:
        evidence.append((methods, "indexed SRA experiment methods", True))
    for context in verified_samples(metadata):
        evidence.append((_clean(context.get("sample_protocol")), "linked GEO sample protocol", False))
        evidence.append((_clean(context.get("series_description")), "linked GEO series design", True))

    conflict = r"\b(?:technical replicates only|single biological replicate|no biological replicates?|(?:one|1) biological replicate per)\b"
    if any(re.search(conflict, text, re.I) for text in (protocol, methods)):
        return ""
    explicit_bulk = re.search(r"\bbulk[- ]*RNA[- ]*seq\b", title, re.I)
    for text, origin, require_single_assay in evidence:
        if not text or re.search(conflict, text, re.I):
            continue
        multi_assay = re.search(r"\b(?:single[- ]cell|single[- ]nucleus|scRNA[- ]seq|snRNA[- ]seq|ATAC[- ]seq|ChIP[- ]seq|Ribo[- ]seq|MeRIP[- ]seq)\b", text, re.I)
        if multi_assay and (require_single_assay or not explicit_bulk):
            continue
        if any(_replication_is_documented(line) for line in re.split(r"(?<=[.!?])\s+|\n", text)):
            return origin
    return ""


def generate_suitability_insight(
    metadata,
    design_insight=None,
    modality_insight=None,
):
    """
    Generate a dataset suitability assessment.

    Parameters
    ----------
    metadata
        Normalized sequencing metadata.

    design_insight
        Optional Layer 2 experimental design interpretation.

    modality_insight
        Optional Layer 1.5 modality/workflow interpretation.

    Returns
    -------
    SuitabilityInsight
        Structured suitability assessment.

    Scientific policy
    -----------------

    This function evaluates the information available in
    metadata. It does not fabricate biological replicates,
    controls, treatment groups, or statistical designs.

    An explicitly incompatible sequencing modality takes
    precedence over generic metadata completeness when the
    intended workflow is conventional RNA-seq.
    """

    insight = SuitabilityInsight()

    evidence_count = 0

    # ======================================================
    # Modality compatibility
    # ======================================================

    compatibility, compatibility_evidence, compatibility_warning = (
        _assess_rna_seq_compatibility(
            modality_insight,
        )
    )

    if compatibility_evidence:

        insight.observed_evidence.append(
            compatibility_evidence
        )

    if compatibility_warning:

        insight.warnings.append(
            compatibility_warning
        )


    # ======================================================
    # Library strategy
    # ======================================================

    available, evidence = _assess_library_strategy(
        metadata
    )

    if available:

        evidence_count += 1

        insight.observed_evidence.append(
            evidence
        )

    else:

        insight.missing_information.append(
            "Library strategy"
        )


    # ======================================================
    # Sequencing layout
    # ======================================================

    available, evidence = _assess_layout(
        metadata
    )

    if available:

        evidence_count += 1

        insight.observed_evidence.append(
            evidence
        )

    else:

        insight.missing_information.append(
            "Sequencing layout"
        )


    # ======================================================
    # Sequencing platform
    # ======================================================

    available, evidence = _assess_platform(
        metadata
    )

    if available:

        evidence_count += 1

        insight.observed_evidence.append(
            evidence
        )

    else:

        insight.missing_information.append(
            "Sequencing platform"
        )


    # ======================================================
    # Organism
    # ======================================================

    available, evidence = _assess_organism(
        metadata
    )

    if available:

        evidence_count += 1

        insight.observed_evidence.append(
            evidence
        )

    else:

        insight.missing_information.append(
            "Organism identification"
        )


    # ======================================================
    # Experiment description
    # ======================================================

    available, evidence = _assess_experiment_title(
        metadata
    )

    if available:

        evidence_count += 1

        insight.observed_evidence.append(
            evidence
        )

    else:

        insight.missing_information.append(
            "Experiment description"
        )


    # ======================================================
    # Sequencing run
    # ======================================================

    available, evidence = _assess_run(
        metadata
    )

    if available:

        evidence_count += 1

        insight.observed_evidence.append(
            evidence
        )

    else:

        insight.missing_information.append(
            "Sequencing run information"
        )


    # ======================================================
    # Layer 2 integration
    # ======================================================

    if (
        design_insight is not None
        and compatibility == "compatible"
    ):

        # --------------------------------------------------
        # Experimental condition
        # --------------------------------------------------

        condition = _clean(
            getattr(
                design_insight,
                "condition",
                "",
            )
        )

        if condition:

            insight.observed_evidence.append(
                "An experimental condition is suggested "
                "by the available metadata."
            )

        else:

            insight.warnings.append(
                "Experimental condition could not be "
                "clearly established from the metadata."
            )


        # --------------------------------------------------
        # Control
        # --------------------------------------------------

        control = _clean(
            getattr(
                design_insight,
                "control",
                "",
            )
        )

        if not control:

            insight.warnings.append(
                "A control group could not be established "
                "from the available metadata."
            )

            if "Control-group annotation" not in (
                insight.missing_information
            ):

                insight.missing_information.append(
                    "Control-group annotation"
                )


        # --------------------------------------------------
        # Treatment
        # --------------------------------------------------

        treatment = _clean(
            getattr(
                design_insight,
                "treatment",
                "",
            )
        )

        if not treatment:

            insight.warnings.append(
                "A treatment group could not be "
                "unambiguously established."
            )

            if (
                "Treatment-group annotation, if applicable"
                not in insight.missing_information
            ):

                insight.missing_information.append(
                    "Treatment-group annotation, if applicable"
                )


        # --------------------------------------------------
        # Replicates
        # --------------------------------------------------

        replicate_information = _clean(
            getattr(
                design_insight,
                "replicate_information",
                "",
            )
        )

        replicate_lower = replicate_information.lower()

        if replicate_information:

            if (
                _replication_unestablished(replicate_lower)
            ):

                insight.warnings.append(
                    "Replicate structure could not be "
                    "established from the available metadata."
                )

                if (
                    "Biological replicate annotation"
                    not in insight.missing_information
                ):

                    insight.missing_information.append(
                        "Biological replicate annotation"
                    )

            else:

                insight.observed_evidence.append(
                    "Replicate information established: "
                    f"{replicate_information}"
                )

                if (
                    "biological or technical replicate status "
                    "is not established"
                    in replicate_lower or "type unspecified" in replicate_lower
                ):

                    insight.warnings.append(
                        "Biological versus technical replicate "
                        "status could not be established from "
                        "the available metadata."
                    )

                    if (
                        "Biological versus technical "
                        "replicate status"
                        not in insight.missing_information
                    ):

                        insight.missing_information.append(
                            "Biological versus technical "
                            "replicate status"
                        )

        else:

            insight.warnings.append(
                "Replicate structure could not be established "
                "from the available metadata."
            )

            if (
                "Biological replicate annotation"
                not in insight.missing_information
            ):

                insight.missing_information.append(
                    "Biological replicate annotation"
                )

    elif compatibility == "compatible":

        insight.warnings.append(
            "Experimental design information has not "
            "been evaluated."
        )

        insight.missing_information.append(
            "Experimental design assessment"
        )


    # ======================================================
    # Explicit modality gate
    # ======================================================

    if compatibility == "incompatible":

        insight.score = 0
        if (getattr(modality_insight, "modality", "") in CELL_RESOLVED_MODALITIES
                or getattr(modality_insight, "workflow_family", "") == "specialized_rna"):
            insight.overall = "Requires a specialized RNA-seq workflow"
            insight.rationale = modality_insight.rationale
            return insight

        insight.overall = (
            "Not suitable for RNA-seq analysis"
        )

        modality = _clean(
            getattr(
                modality_insight,
                "modality",
                "",
            )
        )

        strategy = _clean(
            getattr(
                modality_insight,
                "library_strategy",
                "",
            )
        )

        if modality and strategy:

            insight.rationale = (
                f"The dataset is classified as {modality} "
                f"from the explicit library strategy "
                f"{strategy}. It should not be processed "
                "using a conventional RNA-seq expression "
                "workflow."
            )

        elif modality:

            insight.rationale = (
                f"The dataset is classified as {modality}, "
                "which is not compatible with a conventional "
                "RNA-seq expression workflow."
            )

        else:

            insight.rationale = (
                "The available sequencing metadata indicate "
                "a modality that is not compatible with a "
                "conventional RNA-seq expression workflow."
            )

        return insight


    # ======================================================
    # Unknown modality gate
    # ======================================================

    if compatibility == "unknown":

        insight.score = 0

        insight.overall = (
            "RNA-seq compatibility uncertain"
        )

        insight.rationale = (
            "The available metadata do not establish that "
            "the dataset is compatible with a conventional "
            "RNA-seq workflow. Additional sequencing "
            "strategy information should be inspected before "
            "planning downstream RNA-seq analysis."
        )

        return insight


    # ======================================================
    # Suitability classification for RNA-seq-compatible data
    # ======================================================

    # ------------------------------------------------------
    # Strong metadata foundation
    # ------------------------------------------------------

    if evidence_count >= 5:

        insight.score = 3

    elif evidence_count >= 3:

        insight.score = 2

    elif evidence_count >= 1:

        insight.score = 1

    else:

        insight.score = 0


    # ======================================================
    # Design limitations affect suitability
    # ======================================================

    design_supported = _documented_design(metadata, design_insight)
    if design_supported:
        insight.observed_evidence.append(f"Biological replication by group documented in {design_supported}.")
    else:
        insight.missing_information.append("Independent biological replication by group")

    run = _get_run(metadata)
    named_run = bool(_clean(getattr(run, "accession", ""))) and getattr(run, "public", None) is not False
    organism_known = _assess_organism(metadata)[0]
    layout_known = _assess_layout(metadata)[0]
    core_supported = named_run and organism_known and layout_known


    # ======================================================
    # Final classification
    # ======================================================

    if evidence_count >= 5 and core_supported and design_supported:

        insight.overall = (
            "Suitable"
        )

        insight.rationale = (
            "The deposited metadata identify a linked sequencing run, organism, and layout. "
            "The indexed methods or verified study design document biological replication by group. "
            "Confirm sample assignments and inspect read quality before statistical testing."
        )


    elif evidence_count >= 3 and _assess_run(metadata)[0] and organism_known:

        insight.overall = (
            "Potentially suitable"
        )

        insight.rationale = (
            "Core sequencing and biological metadata are "
            "available, but important aspects of the "
            "experimental design remain incomplete or "
            "uncertain."
        )


    else:

        insight.overall = (
            "Insufficient information"
        )

        insight.rationale = (
            "The available metadata do not provide enough "
            "information to establish strong suitability "
            "for downstream RNA-seq analysis."
        )


    return insight