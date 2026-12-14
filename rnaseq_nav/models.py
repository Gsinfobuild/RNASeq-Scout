"""
RNASeq Scout

Metadata Models

Version 0.2.0

Defines the core metadata objects used throughout
RNASeq Scout.
"""

from dataclasses import dataclass, field
from typing import List, Optional


# ==========================================================
# Project Metadata
# ==========================================================

@dataclass
class ProjectMetadata:
    """
    BioProject-level metadata.
    """

    accession: str = ""


# ==========================================================
# Study Metadata
# ==========================================================

@dataclass
class StudyMetadata:
    """
    Study (SRP) metadata.
    """

    accession: str = ""

    title: str = ""

    description: str = ""


# ==========================================================
# Experiment Metadata
# ==========================================================

@dataclass
class ExperimentMetadata:
    """
    Experiment (SRX) metadata.
    """

    accession: str = ""

    # Experiment title
    title: str = ""

    # Sequencing information
    library_strategy: str = ""
    library_source: str = ""
    library_selection: str = ""

    # Layout
    layout: str = ""

    # Sequencing platform
    platform: str = ""

    # Instrument model
    instrument: str = ""

    # Library construction protocol
    #
    # Preserved from the SRA ExpXml record without
    # interpretation. Downstream intelligence layers may
    # use this evidence to characterize experimental design.
    construction_protocol: str = ""

    # Keep exact package design/protocol text separate from the summary.
    library_name: str = ""
    package_methods: str = ""


# ==========================================================
# Run Metadata
# ==========================================================

@dataclass
class RunMetadata:
    """
    Run (SRR) metadata.
    """

    accession: str = ""

    total_spots: Optional[int] = None

    total_bases: Optional[int] = None

    public: Optional[bool] = None

    cluster: str = ""

    static_data: Optional[bool] = None


# ==========================================================
# Sample Attribute
# ==========================================================

@dataclass
class SampleAttribute:
    """
    Raw attribute reported by an NCBI BioSample record.

    The attribute is preserved as deposited metadata.
    No biological interpretation is performed here.
    """

    name: str = ""

    value: str = ""

    harmonized_name: str = ""

    display_name: str = ""


# ==========================================================
# Sample Metadata
# ==========================================================

@dataclass
class SampleMetadata:
    """
    Sample (SRS/SAMN/SAMEA/SAMD) metadata.

    Fields obtained from BioSample are preserved as raw
    repository evidence. Downstream intelligence layers
    may interpret these fields, but this model does not
    infer biological meaning.
    """

    accession: str = ""

    biosample: str = ""

    organism: str = ""

    # BioSample title
    title: str = ""

    # BioSample sample name
    name: str = ""

    # BioSample description/comment
    description: str = ""

    # Structured BioSample attributes
    attributes: List[SampleAttribute] = field(
        default_factory=list
    )


# ==========================================================
# Study Sample Metadata
# ==========================================================

@dataclass
class StudyExperiment:
    """
    Sample-level metadata within a study.
    """

    sample_accession: str = ""

    biosample_accession: str = ""

    experiment_accession: str = ""

    experiment_title: str = ""

    library_strategy: str = ""

    run_accessions: List[str] = field(
        default_factory=list
    )

    # Per-run statistics from SRA ESummary, when supplied by NCBI.
    # Keeping them attached to the corresponding sample/experiment
    # prevents study summaries from losing run-level provenance.
    run_details: List[dict] = field(default_factory=list)

    organism: str = ""

    sample_name: str = ""
    library_source: str = ""
    library_selection: str = ""
    construction_protocol: str = ""
    platform: str = ""
    instrument: str = ""
    layout: str = ""
    sample_attributes: List[SampleAttribute] = field(default_factory=list)
    retrieval_status: str = "Retrieved"
    retrieval_error: str = ""
    library_name: str = ""
    study_accession: str = ""
    study_title: str = ""
    project_accession: str = ""
    source_records: dict = field(default_factory=dict)


# ==========================================================
# Reanalysis Readiness
# ==========================================================

@dataclass
class ReanalysisReadinessInsight:
    """
    Evidence-based assessment of whether a public sequencing
    dataset contains enough information to support defensible
    downstream reanalysis.

    This layer does not score datasets and does not invent
    experimental design information. Evidence is explicitly
    classified as observed, inferred, not established, or missing.
    """

    verdict: str = "Insufficient evidence"

    observed_evidence: List[str] = field(
        default_factory=list
    )

    inferred_evidence: List[str] = field(
        default_factory=list
    )

    not_established: List[str] = field(
        default_factory=list
    )

    missing_information: List[str] = field(
        default_factory=list
    )

    warnings: List[str] = field(
        default_factory=list
    )

    rationale: str = ""


# ==========================================================
# Study Experimental Landscape
# ==========================================================

@dataclass
class StudyExperimentalLandscape:
    """
    Observed experimental structure across a study.

    This model records assay families and experimental context
    labels directly observed in study-level experiment metadata.

    It does not infer controls, treatments, replicates, time
    points, or statistical contrasts.
    """

    total_experiments: int = 0

    assay_family_counts: dict[str, int] = field(
        default_factory=dict
    )

    context_counts: dict[str, int] = field(
        default_factory=dict
    )

    assay_context_counts: dict[str, dict[str, int]] = field(
        default_factory=dict
    )

    observed_assay_families: List[str] = field(
        default_factory=list
    )

    observed_contexts: List[str] = field(
        default_factory=list
    )

    warnings: List[str] = field(
        default_factory=list
    )


# ==========================================================
# Master Metadata Object
# ==========================================================

@dataclass
class Metadata:
    """
    Master metadata object used throughout RNASeq Scout.
    """

    project: ProjectMetadata = field(
        default_factory=ProjectMetadata
    )

    study: StudyMetadata = field(
        default_factory=StudyMetadata
    )

    experiment: ExperimentMetadata = field(
        default_factory=ExperimentMetadata
    )

    run: RunMetadata = field(
        default_factory=RunMetadata
    )

    sample: SampleMetadata = field(
        default_factory=SampleMetadata
    )

    study_experiments: List[StudyExperiment] = field(
        default_factory=list
    )

    # Run-level accessions and counts returned with a direct SRA
    # experiment/run record. StudyExperiment.run_details carries the
    # equivalent data when records are retrieved as a collection.
    run_details: List[dict] = field(default_factory=list)

    # Explicitly linked cross-repository evidence used to resolve assay
    # subtype when the SRA strategy is broad (for example, RNA_SEQ).
    assay_context_evidence: List[dict] = field(default_factory=list)
    # Original deposited fields remain distinct from inferred and normalized values.
    source_records: dict = field(default_factory=dict)
