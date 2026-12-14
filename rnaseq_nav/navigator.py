"""
RNASeq Navigator
================

Public Navigator API

Version: 1.4

Purpose
-------
Provides the single public interface to the RNASeq Navigator
framework.

All user interfaces (CLI, GUI, Web, Python API) should interact
with this class.

Pipeline
--------
    Fetch
      ↓
    Normalize
      ↓
    Validate
      ↓
    Metadata Intelligence
      ↓
    Modality / Workflow Intelligence
      ↓
    Experimental Design Intelligence
      ↓
    Dataset Suitability
      ↓
    Reanalysis Readiness
      ↓
    Analysis Planning
      ↓
    Interpret
      ↓
    Build Report
      ↓
    InspectionResult

Author
------
RNASeq Navigator Project
"""

from rnaseq_nav.accession import collection_field
from rnaseq_nav.discovery.dataset_discovery import (
    DatasetDiscovery,
)

from rnaseq_nav.normalization.normalizer import (
    MetadataNormalizer,
)

from rnaseq_nav.validation.validator import (
    MetadataValidator,
)

from rnaseq_nav.intelligence.interpreter import (
    DatasetInterpreter,
)

from rnaseq_nav.intelligence.report_builder import (
    DatasetReportBuilder,
)

from rnaseq_nav.intelligence.metadata_intelligence import (
    generate_metadata_insight,
)

from rnaseq_nav.intelligence.study_landscape import (
    generate_study_experimental_landscape,
)

from rnaseq_nav.intelligence.sample_evidence import build_sample_design_evidence, reported_study_groups
from rnaseq_nav.intelligence.modality_intelligence import (
    generate_modality_insight,
)

from rnaseq_nav.intelligence.design_intelligence import (
    generate_design_insight,
)

from rnaseq_nav.intelligence.suitability import (
    generate_suitability_insight,
)

from rnaseq_nav.intelligence.reanalysis_readiness import (
    generate_reanalysis_readiness,
)

from rnaseq_nav.intelligence.analysis_planner import (
    generate_analysis_plan,
)

from rnaseq_nav.intelligence.sample_enrichment import (
    enrich_sample_from_biosample,
)

from rnaseq_nav.intelligence.study_biosample_evidence import (
    generate_study_biosample_evidence,
)
from rnaseq_nav.evidence.evidence_ledger import build_evidence_ledger
from rnaseq_nav.intelligence.metadata_completeness import build_metadata_completeness


from rnaseq_nav.core import (
    InspectionResult,
)


from datetime import datetime, timezone
from rnaseq_nav.discovery.geo_links import resolve_single_sample


class RNASeqNavigator:
    """
    Public API for RNASeq Navigator.

    This class coordinates the complete metadata inspection
    pipeline.

    Public methods
    --------------

    fetch()
        Fetch metadata.

    normalize()
        Fetch and normalize metadata.

    validate()
        Fetch, normalize, and validate metadata.

    inspect()
        Execute the complete pipeline and return an
        InspectionResult.
    """

    # ======================================================
    # Initialization
    # ======================================================

    def __init__(
        self,
        email: str,
    ):
        """
        Initialize RNASeq Navigator.

        Parameters
        ----------
        email : str
            Email address used for NCBI Entrez requests.
        """

        self.discovery = DatasetDiscovery(
            email=email
        )

        self.normalizer = MetadataNormalizer()

        self.validator = MetadataValidator()

        self.interpreter = DatasetInterpreter()

        self.report_builder = DatasetReportBuilder()

    # ======================================================
    # Fetch
    # ======================================================

    def fetch(
        self,
        accession: str,
    ):
        """
        Fetch metadata for an accession.

        Parameters
        ----------
        accession : str
            SRA accession such as SRR17730393.

        Returns
        -------
        Metadata
            Metadata returned by the discovery layer.
        """

        return self.discovery.fetch(
            accession
        )

    # ======================================================
    # Normalize
    # ======================================================

    def normalize(
        self,
        accession: str,
    ):
        """
        Fetch and normalize metadata.

        Parameters
        ----------
        accession : str
            SRA accession.

        Returns
        -------
        NormalizationResult
            Structured normalization result.
        """

        metadata = self.fetch(
            accession
        )

        normalization = (
            self.normalizer.normalize(
                metadata
            )
        )

        return normalization

    # ======================================================
    # Validate
    # ======================================================

    def validate(
        self,
        accession: str,
    ):
        """
        Fetch, normalize, and validate metadata.

        Parameters
        ----------
        accession : str
            SRA accession.

        Returns
        -------
        ValidationResult
            Structured validation result.
        """

        metadata = self.fetch(
            accession
        )

        normalization = (
            self.normalizer.normalize(
                metadata
            )
        )

        normalized_metadata = (
            normalization.metadata
        )

        validation = (
            self.validator.validate(
                normalized_metadata
            )
        )

        return validation

    # ======================================================
    # Inspect
    # ======================================================

    def _merge_geo_study_evidence(
        self,
        metadata,
        geo_context,
    ):
        """
        Merge explicitly observed GEO study evidence into the
        representative metadata object.

        Only evidence that is consistent across the complete study
        is propagated into representative metadata.

        Multi-valued study evidence is intentionally not collapsed
        into a single representative value.
        """
        if metadata is None or not geo_context:
            return metadata

        study_experiments = (
            geo_context.get("study_experiments", [])
            or []
        )

        if not study_experiments:
            return metadata

        # ----------------------------------------------------------
        # Library strategy
        # ----------------------------------------------------------
        strategies = {
            str(item.library_strategy).strip()
            for item in study_experiments
            if getattr(item, "library_strategy", None)
            and str(item.library_strategy).strip()
        }

        if (len(strategies) == 1 and all(item.library_strategy for item in study_experiments)
                and not geo_context.get("retrieval_failures") and not geo_context.get("truncated")):
            metadata.experiment.library_strategy = (
                next(iter(strategies))
            )

        if not geo_context.get("retrieval_failures") and not geo_context.get("truncated"):
            for field_name in ("library_source", "library_selection", "platform", "instrument", "layout", "construction_protocol"):
                values = [str(getattr(item, field_name, "") or "").strip() for item in study_experiments]
                if values and all(values) and len(set(values)) == 1:
                    setattr(metadata.experiment, field_name, values[0])

        # ----------------------------------------------------------
        # Organism
        # ----------------------------------------------------------
        #
        # Only propagate organism when the complete study has one
        # consistent organism.
        #
        # If multiple organisms occur, leave the representative
        # sample organism unchanged rather than inventing a single
        # organism.
        # ----------------------------------------------------------
        organisms = {
            str(item.organism).strip()
            for item in study_experiments
            if getattr(item, "organism", None)
            and str(item.organism).strip()
        }

        study_complete = (
            not geo_context.get("retrieval_failures")
            and not geo_context.get("truncated")
            and len(study_experiments) == geo_context.get(
                "total_samples_listed", len(study_experiments)
            )
            and all(str(getattr(item, "organism", "") or "").strip()
                    for item in study_experiments)
        )
        if study_complete and len(organisms) == 1:
            metadata.sample.organism = next(iter(organisms))

        elif study_complete and len(organisms) > 1:
            metadata.sample.organism = "; ".join(sorted(organisms))

        return metadata

    def _build_experiment_at_a_glance(
        self,
        accession: str,
        geo_context=None,
        progress_callback=None,
    ):
        """
        Build a study-level ExperimentAtGlance summary.

        Study-level retrieval is performed only for study accessions.
        """

        from rnaseq_nav.core.results import ExperimentAtGlance

        # --------------------------------------------------
        # GEO Series
        # --------------------------------------------------

        if accession.startswith("GSE"):
            if geo_context is not None:
                context = geo_context
            elif progress_callback:
                context = self.discovery.fetch_geo_study(accession, progress_callback=progress_callback)
            else:
                context = self.discovery.fetch_geo_study(accession)

            study_experiments = context["study_experiments"]
            metadata = context["metadata"]

            unique_samples = {
                item.sample_accession
                for item in study_experiments
                if item.sample_accession
            }

            unique_biosamples = {
                item.biosample_accession
                for item in study_experiments
                if item.biosample_accession
            }

            run_accessions = {
                run_accession
                for item in study_experiments
                for run_accession in item.run_accessions
                if run_accession
            }

            return ExperimentAtGlance(
                study_title=metadata.experiment.title,
                study_description=metadata.study.description,
                unique_sample_count=len(unique_samples),
                unique_biosample_count=len(unique_biosamples),
                experiment_count=len(study_experiments),
                total_experiment_count=context.get("total_samples_listed"),
                experiments_truncated=context.get("truncated", False),
                run_count=len(run_accessions) if run_accessions else None,
                study_experiments=study_experiments,
                retrieval_warnings=[str(item) for item in context.get("retrieval_failures", []) + context.get("link_failures", [])]
                    + (["GEO sample retrieval was truncated."] if context.get("truncated") else [])
                    + ([] if context.get("sra_resolution_attempted") and not context.get("link_failures") else
                       ["Run links have not been fully retrieved; an empty count does not establish absence."]),
            )

        # --------------------------------------------------
        # NCBI SRA studies
        # --------------------------------------------------

        if not collection_field(accession):
            return None

        if progress_callback:
            context = self.discovery.fetch_experiment_at_a_glance(
                accession, progress_callback=progress_callback
            )
        else:
            context = self.discovery.fetch_experiment_at_a_glance(accession)

        study_experiments = context["study_experiments"]

        unique_samples = {
            item.sample_accession
            for item in study_experiments
            if item.sample_accession
        }

        unique_biosamples = {
            item.biosample_accession
            for item in study_experiments
            if item.biosample_accession
        }

        run_accessions = {
            run_accession
            for item in study_experiments
            for run_accession in item.run_accessions
            if run_accession
        }

        titles = {item.study_title for item in study_experiments if getattr(item, "study_title", "")}
        return ExperimentAtGlance(
            study_title=next(iter(titles)) if len(titles) == 1 else context["project_title"],
            study_description=context["project_description"],
            unique_sample_count=len(unique_samples),
            unique_biosample_count=len(unique_biosamples),
            experiment_count=len(study_experiments),
            total_experiment_count=context.get("total_experiment_count"),
            experiments_truncated=context.get("experiments_truncated", False),
            run_count=len(run_accessions),
            retrieval_warnings=context.get("retrieval_warnings", []) + (
                [f"Retrieved {len(study_experiments)} of {context.get('total_experiment_count')} SRA experiments; study counts and summaries may be incomplete."]
                if context.get("experiments_truncated") else []
            ),
            study_experiments=study_experiments,
        )


    def inspect(
        self,
        accession: str,
        enrich_biosample: bool = False,
        enrich_study_biosamples: bool = False,
        study_biosample_limit: int = 500,
        progress_callback=None,
        *,
        detailed=False,
        geo_sample_limit=None,
        publications=True,
    ):
        """
        Execute the complete metadata inspection pipeline.

        Pipeline
        --------

        1. Fetch metadata
        2. Normalize metadata
        3. Validate normalized metadata
        4. Build study-level Experiment-at-a-Glance summary when applicable
        5. Generate metadata intelligence
        6. Classify sequencing modality and workflow compatibility
        7. Generate experimental design intelligence
        8. Generate dataset suitability assessment
        9. Generate evidence-based reanalysis readiness assessment
        10. Generate contextual analysis plan
        11. Interpret normalized metadata
        12. Build dataset report
        13. Return InspectionResult

        Parameters
        ----------
        accession : str
            SRA run, experiment or study, GEO sample or series.
        detailed : bool
            Include direct BioSample evidence and exact SRA package methods.
        geo_sample_limit : int or None
            Maximum number of sample records retrieved for a GEO series.
        publications : bool
            Allow publication lookup. Repository fields are retained either way.

        enrich_biosample : bool
            When True, explicitly retrieve and parse the
            associated NCBI BioSample record before
            normalization. Defaults to False.

        enrich_study_biosamples : bool
            When True, retrieve and aggregate BioSample
            evidence for up to 500 experiments from the
            accession's study. For run or experiment accessions,
            Scout resolves the parent study when available.
            Defaults to False. This does not affect the default
            inspection path.

        study_biosample_limit : int
            Maximum number of study experiments (1–500) included in optional
            study BioSample retrieval.

        progress_callback : callable, optional
            Receives (stage, completed, total) updates during supported
            study, GEO sample, and BioSample retrieval steps.

        Returns
        -------
        InspectionResult
            Structured inspection result containing metadata,
            study-level context when applicable, intelligence
            layers, analysis planning, and dataset report.
        """

        try:

            accession = accession.strip().upper()
            if geo_sample_limit is not None and not 1 <= int(geo_sample_limit) <= 500:
                raise ValueError("geo_sample_limit must be between 1 and 500.")
            if not 1 <= int(study_biosample_limit) <= 500:
                raise ValueError("study_biosample_limit must be between 1 and 500.")

            # ------------------------------------------------
            # Step 1
            # Fetch metadata
            # ------------------------------------------------

            if progress_callback:
                progress_callback("Retrieving accession metadata", 0, 1)
            # Fetch the SRA study once, in batches, below. A separate search
            # for one representative experiment can misdescribe the study.
            collection = collection_field(accession)
            if collection:
                from rnaseq_nav.models import Metadata
                metadata = Metadata()
            else:
                metadata = self.fetch(accession)
            if progress_callback:
                progress_callback("Retrieving accession metadata", 1, 1)

            # ------------------------------------------------
            # GEO study context
            # ------------------------------------------------
            #
            # Resolve the study collection before normalization so
            # explicitly observed study-level sequencing evidence
            # can participate in downstream interpretation.
            #
            # The study context is retained separately and is never
            # used to invent run-level metadata or experimental
            # design.
            # ------------------------------------------------

            geo_context = None
            retrieval_warnings = []
            is_study = bool(collection) or accession.startswith("GSE")
            if accession.startswith("GSM"):
                retrieval_warnings.extend(resolve_single_sample(self.discovery, metadata))

            if accession.upper().startswith("GSE"):
                geo_options = {
                    "resolve_sra": True,
                    "max_samples": int(geo_sample_limit or (study_biosample_limit if enrich_study_biosamples else 100)),
                    "series_metadata": metadata,
                }
                if progress_callback:
                    geo_options["progress_callback"] = progress_callback
                geo_context = self.discovery.fetch_geo_study(accession, **geo_options)

                metadata = self._merge_geo_study_evidence(
                    metadata,
                    geo_context,
                )

            # ------------------------------------------------
            # Step 1.5
            # Optional BioSample enrichment
            # ------------------------------------------------
            #
            # BioSample enrichment is deliberately opt-in.
            # The default inspection path remains unchanged.
            #
            # Enrichment happens before normalization so that
            # downstream intelligence layers can access the
            # richer sample metadata when explicitly requested.
            #
            # The enrichment layer performs retrieval and
            # metadata merging only. It does not infer
            # experimental groups, treatments, controls,
            # replicates, or statistical contrasts.

            if (enrich_biosample or detailed) and not is_study and getattr(metadata.sample, "biosample", ""):
                try:
                    metadata = enrich_sample_from_biosample(metadata, self.discovery.client)
                except Exception as exc:
                    retrieval_warnings.append(f"BioSample enrichment failed; retained repository metadata: {type(exc).__name__}: {exc}")
            elif enrich_biosample and not is_study:
                retrieval_warnings.append("No BioSample identifier was supplied; sample enrichment could not be attempted.")

            # SRA titles sometimes preserve a linked GSM accession. Resolve
            # that exact GEO sample and its parent series so broad RNA_SEQ
            # metadata can be distinguished from cell-resolved GEX libraries.
            # The discovery layer verifies the deposited GSM-to-SRA relation;
            # a title token alone is never allowed to override classification.
            try:
                linked_geo_context = (self.discovery.fetch_linked_geo_assay_context(metadata)
                                      if not is_study and not accession.startswith("GSM") else None)
                if linked_geo_context:
                    metadata.assay_context_evidence.append(linked_geo_context)
                    if linked_geo_context.get("series_warning"):
                        retrieval_warnings.append(linked_geo_context["series_warning"])
                    if not linked_geo_context.get("relationship_verified"):
                        retrieval_warnings.append(
                            "A GEO sample accession was named in the SRA title, but its deposited SRA relation could not be verified; GEO context was retained for review and not used to change assay compatibility."
                        )
            except Exception as exc:
                retrieval_warnings.append(
                    "Linked GEO assay context could not be retrieved; retained the original SRA metadata: "
                    f"{type(exc).__name__}: {exc}"
                )

            # Wait for verified sample protocols before making an extra SRA request.
            try:
                if not is_study:
                    if detailed and getattr(metadata.experiment, "accession", "") and not metadata.experiment.package_methods:
                        package = self.discovery.client.fetch_experiment_package(metadata.experiment.accession)
                        if package and package.get("accession") == metadata.experiment.accession:
                            # A run query must not gain files from sibling runs.
                            selected = {r["accession"] for r in metadata.run_details}
                            package["run_files"] = {k: v for k, v in package.get("run_files", {}).items() if k in selected}
                            metadata.source_records["SRA_package"] = package
                            metadata.experiment.package_methods = package["methods"]
                            if not metadata.study.description and not accession.startswith("GSM"):
                                metadata.study.description = package.get("study_abstract", "")
                            if not metadata.sample.title:
                                metadata.sample.title = package.get("sample_title", "")
                        else:
                            retrieval_warnings.append("No matching SRA experiment package was returned.")
                    else:
                        self.discovery.recover_library_methods(metadata)
            except Exception as exc:
                retrieval_warnings.append(
                    f"Could not retrieve indexed SRA library methods: {type(exc).__name__}: {exc}"
                )

            # ------------------------------------------------
            # Step 2
            # Normalize metadata
            # ------------------------------------------------

            if geo_context is not None:
                if progress_callback is not None:
                    experiment_at_glance = self._build_experiment_at_a_glance(
                        accession,
                        geo_context=geo_context,
                        progress_callback=progress_callback,
                    )
                else:
                    experiment_at_glance = self._build_experiment_at_a_glance(
                        accession,
                        geo_context=geo_context,
                    )
            elif progress_callback is not None:
                experiment_at_glance = self._build_experiment_at_a_glance(
                    accession,
                    progress_callback=progress_callback,
                )
            else:
                experiment_at_glance = self._build_experiment_at_a_glance(accession)

            if is_study and experiment_at_glance and hasattr(metadata, "experiment"):
                records = experiment_at_glance.study_experiments
                if geo_context is None:
                    studies = {item.study_accession for item in records if item.study_accession}
                    if len(studies) == 1:
                        metadata.study.accession = next(iter(studies))
                    if collection in {"sample_accession", "biosample_accession"}:
                        for source, target in [("sample_accession", "accession"), ("biosample_accession", "biosample")]:
                            ids = {getattr(item, source) for item in records if getattr(item, source)}
                            if len(ids) == 1:
                                setattr(metadata.sample, target, next(iter(ids)))
                    metadata.study.title = experiment_at_glance.study_title or accession
                    metadata.study.description = experiment_at_glance.study_description
                    projects = {item.project_accession for item in records if item.project_accession}
                    if len(projects) == 1:
                        metadata.project.accession = next(iter(projects))
                    metadata.experiment.title = metadata.study.title
                    self._merge_geo_study_evidence(metadata, {
                        "study_experiments": records, "truncated": experiment_at_glance.experiments_truncated
                    })
                metadata.study_experiments = records
                retrieval_warnings.extend(experiment_at_glance.retrieval_warnings)

            normalization = self.normalizer.normalize(metadata)
            normalized_metadata = normalization.metadata
            validation = self.validator.validate(normalized_metadata)

            # ------------------------------------------------
            # Step 5
            # Study Experimental Landscape
            # ------------------------------------------------
            #
            # Reuse the study-level experiment records already
            # retrieved for Experiment-at-a-Glance. No second
            # study-level NCBI retrieval is performed here.
            #
            # This layer describes observed assay families and
            # experimental context labels. It does not infer
            # controls, treatments, replicates, time points, or
            # statistical contrasts.

            study_experimental_landscape = None

            if experiment_at_glance is not None:
                study_experimental_landscape = (
                    generate_study_experimental_landscape(
                        experiment_at_glance.study_experiments
                    )
                )

            # ------------------------------------------------
            # Optional Study BioSample Evidence
            # ------------------------------------------------
            #
            # This layer is deliberately opt-in. When enabled,
            # it reuses StudyExperiment records already retrieved
            # for Experiment-at-a-Glance. For an individual run or
            # experiment, it resolves the parent study only when
            # explicitly requested and caps the sample sweep at 500.
            #
            # The BioSample layer retrieves only the unique
            # BioSample records represented by those study
            # experiments and preserves their observed
            # experiment/run relationships.
            #
            # It remains descriptive and does not infer
            # experimental groups, treatments, controls,
            # replicates, time points, or statistical contrasts.

            study_biosample_evidence = None
            study_biosample_records = []

            if enrich_study_biosamples:
                reported_experiment_count = None
                if experiment_at_glance is not None:
                    available_records = (
                        experiment_at_glance.study_experiments or []
                    )
                    reported_experiment_count = (
                        experiment_at_glance.total_experiment_count
                    )
                    if geo_context is not None:
                        reported_experiment_count = geo_context.get(
                            "total_samples_listed", reported_experiment_count
                        )
                    study_biosample_records = (
                        available_records
                        if len(available_records) <= study_biosample_limit
                        else available_records[:study_biosample_limit]
                    )
                else:
                    study = getattr(normalized_metadata, "study", None)
                    parent_study = str(
                        getattr(study, "accession", "")
                        or (study if isinstance(study, str) else "")
                        or ""
                    ).strip().upper()
                    if parent_study:
                        try:
                            study_options = {
                                "max_results": study_biosample_limit,
                                "include_count": True,
                            }
                            if progress_callback:
                                study_options["progress_callback"] = progress_callback
                            study_biosample_records, reported_experiment_count = self.discovery.fetch_study(
                                parent_study, **study_options
                            )
                            study_biosample_records = list(
                                study_biosample_records or []
                            )[:study_biosample_limit]
                        except Exception as exc:
                            retrieval_warnings.append(
                                "Study BioSample enrichment could not retrieve "
                                f"parent-study experiments: {type(exc).__name__}: {exc}"
                            )
                    else:
                        retrieval_warnings.append(
                            "Study BioSample enrichment was requested, but no "
                            "parent study accession was available."
                        )

                if (
                    reported_experiment_count is not None
                    and reported_experiment_count > len(study_biosample_records)
                ):
                    retrieval_warnings.append(
                        "Study BioSample enrichment covers "
                        f"{len(study_biosample_records)} of "
                        f"{reported_experiment_count} reported study records "
                        f"(maximum {study_biosample_limit} experiments)."
                    )
                elif experiment_at_glance is not None and len(
                    experiment_at_glance.study_experiments or []
                ) > study_biosample_limit:
                    retrieval_warnings.append(
                        "Study BioSample enrichment is limited to the first "
                        f"{study_biosample_limit} experiment records."
                    )

                if study_biosample_records:
                    try:
                        biosample_options = {}
                        if progress_callback:
                            biosample_options["progress_callback"] = progress_callback
                        study_biosample_evidence = generate_study_biosample_evidence(
                            study_biosample_records,
                            self.discovery.client,
                            **biosample_options,
                        )
                    except Exception as exc:
                        retrieval_warnings.append(
                            "Study BioSample enrichment failed; retained the "
                            f"dataset inspection: {type(exc).__name__}: {exc}"
                        )

            # ------------------------------------------------
            # Source-aware evidence enrichment
            # ------------------------------------------------
            #
            # This remains separate from normalized metadata.
            # It records public repository/publication evidence
            # without inferring experimental design.
            #
            from rnaseq_nav.evidence.source_enrichment import (
                enrich_source_evidence,
            )

            source_aware_evidence = None
            if publications:
                try:
                    source_aware_evidence = enrich_source_evidence(accession, metadata=normalized_metadata)
                except Exception as exc:
                    retrieval_warnings.append(f"Publication evidence unavailable ({type(exc).__name__}: {exc})")

            # ------------------------------------------------
            # Step 6
            # Modality / Workflow Intelligence
            # ------------------------------------------------
            #
            # Establish sequencing modality from structured
            # library metadata before generating higher-level
            # biological interpretation.

            modality_insight = (
                generate_modality_insight(
                    normalized_metadata,
                )
            )

            # ------------------------------------------------
            # Step 7
            # Metadata Intelligence
            # ------------------------------------------------
            #
            # Metadata interpretation can use the established
            # modality to avoid allowing contradictory free-text
            # titles to override structured sequencing evidence.

            metadata_insight = (
                generate_metadata_insight(
                    normalized_metadata,
                    modality_insight=modality_insight,
                )
            )

            # ------------------------------------------------
            # Step 8
            # Experimental Design Intelligence
            # ------------------------------------------------

            # Resolve sample mappings before design, suitability and readiness.
            # An optional sweep of a sibling study cannot define a single run.
            sample_design_evidence = build_sample_design_evidence(
                getattr(experiment_at_glance, "study_experiments", [])
                or study_biosample_records
                or getattr(normalized_metadata, "study_experiments", [])
                or [],
                study_biosample_evidence,
            )
            design_options = {}
            if study_biosample_evidence is not None:
                design_options["study_biosample_evidence"] = study_biosample_evidence
            if is_study and getattr(modality_insight, "rna_seq_compatible", None) is True:
                groups = reported_study_groups(sample_design_evidence, experiment_at_glance, accession)
                if groups:
                    design_options["reported_groups"] = groups
            design_insight = generate_design_insight(normalized_metadata, **design_options)

            # ------------------------------------------------
            # Step 9
            # Dataset Suitability
            # ------------------------------------------------

            suitability_insight = (
                generate_suitability_insight(
                    normalized_metadata,
                    design_insight,
                    modality_insight,
                )
            )

            # ------------------------------------------------
            # Step 10
            # Reanalysis Readiness
            # ------------------------------------------------
            #
            # This layer assesses whether the available public
            # metadata provide enough evidence for defensible
            # downstream reanalysis. It does not replace
            # dataset suitability and does not infer missing
            # experimental design information.
            #

            reanalysis_readiness = (
                generate_reanalysis_readiness(
                    normalized_metadata,
                    modality_insight,
                    design_insight,
                    suitability_insight,
                    experiment_at_glance,
                    study_experimental_landscape,
                )
            )

            # ------------------------------------------------
            # Step 11
            # Analysis Planning
            # ------------------------------------------------

            analysis_plan = (
                generate_analysis_plan(
                    normalized_metadata,
                    metadata_insight,
                    design_insight,
                    suitability_insight,
                    modality_insight,
                )
            )

            # ------------------------------------------------
            # Step 11
            # Interpret metadata
            # ------------------------------------------------

            description = (
                self.interpreter.describe(
                    normalized_metadata,
                    modality_insight=modality_insight,
                )
            )

            # ------------------------------------------------
            # Step 12
            # Build report
            # ------------------------------------------------

            report = (
                self.report_builder.build(
                    normalized_metadata,
                    normalization,
                    validation,
                    description,
                )
            )

            # ------------------------------------------------
            # Step 13
            # Return successful result
            # ------------------------------------------------

            evidence_ledger = build_evidence_ledger(
                accession, normalized_metadata,
                modality_insight=modality_insight,
                design_insight=design_insight,
                suitability_insight=suitability_insight,
                sample_design_evidence=sample_design_evidence,
                source_aware_evidence=source_aware_evidence,
            )
            metadata_completeness = build_metadata_completeness(
                normalized_metadata,
                experiment_at_glance=experiment_at_glance,
                sample_design_evidence=sample_design_evidence,
            )

            return InspectionResult(

                success=True,

                accession=accession,

                metadata=normalized_metadata,
                inspected_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
                inspection_options=dict(detailed=detailed, publications=publications,
                    sample_biosample=bool(enrich_biosample or detailed) and not is_study,
                    study_biosamples=enrich_study_biosamples, biosample_limit=study_biosample_limit,
                    geo_sample_limit=geo_context and geo_options["max_samples"]),

                experiment_at_glance=experiment_at_glance,

                study_experimental_landscape=(
                    study_experimental_landscape
                ),

                study_biosample_evidence=(
                    study_biosample_evidence
                ),

                source_aware_evidence=source_aware_evidence,
                retrieval_warnings=retrieval_warnings,
                sample_design_evidence=sample_design_evidence,
                evidence_ledger=evidence_ledger,
                metadata_completeness=metadata_completeness,

                metadata_insight=metadata_insight,

                modality_insight=modality_insight,

                design_insight=design_insight,

                suitability_insight=suitability_insight,

                reanalysis_readiness=reanalysis_readiness,

                analysis_plan=analysis_plan,

                report=report,

                normalization=normalization,

                validation=validation,

                error=None,

            )

        except Exception as exc:

            # ------------------------------------------------
            # Controlled failure
            # ------------------------------------------------

            return InspectionResult(

                success=False,

                accession=accession,

                metadata=None,

                experiment_at_glance=None,

                study_experimental_landscape=None,

                study_biosample_evidence=None,

                source_aware_evidence=None,

                metadata_insight=None,

                modality_insight=None,

                design_insight=None,

                suitability_insight=None,

                reanalysis_readiness=None,

                analysis_plan=None,

                report=None,

                normalization=None,

                validation=None,

                error=str(exc),

            )
