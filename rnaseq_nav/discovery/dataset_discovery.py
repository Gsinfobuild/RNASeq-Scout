"""
RNASeq Navigator

Dataset Discovery Engine

Version 3.0
API STATUS: STABLE

Public API
----------
fetch(accession)

search(
    organism,
    strategy="RNA-Seq",
    layout=None,
    platform=None,
    source=None,
    selection=None,
    max_results=20,
    diversity="project",
)

NOTE
----
The search() signature is frozen for backward compatibility.
New filters should only be added as OPTIONAL keyword arguments.
Existing parameters must never be removed.
"""

from __future__ import annotations

import re
from typing import Optional
import xml.etree.ElementTree as ET

from rnaseq_nav.clients.ncbi import NCBIClient
from rnaseq_nav.clients.geo import GEOClient
from rnaseq_nav.parsers.sra_parser import SRAParser
from rnaseq_nav.parsers.geo_parser import GEOParser
from rnaseq_nav.models import StudyExperiment
from rnaseq_nav.accession import detect_accession
from rnaseq_nav.discovery.diversity import DatasetDiversity
from rnaseq_nav.discovery.ranker import DatasetRanker
from rnaseq_nav.intelligence.library_evidence import verified_samples


class DatasetDiscovery:
    """
    Stable public interface for dataset discovery.
    """

    API_VERSION = "1.0"

    def __init__(
        self,
        email: str,
        api_key: Optional[str] = None,
        verbose: bool = False,
    ):

        self.client = NCBIClient(
            email=email,
            api_key=api_key,
            verbose=verbose,
        )

        self.parser = SRAParser()

        self.geo_client = GEOClient(
            email=email,
        )

        self.geo_parser = GEOParser()

    # ---------------------------------------------------------
    # PUBLIC API (STABLE)
    # ---------------------------------------------------------

    def fetch(self, accession: str):
        """
        Retrieve one accession.

        Parameters
        ----------
        accession
            SRR / ERR / DRR / SRX / SRP / PRJNA ...

        Returns
        -------
        Metadata
        """

        detected = detect_accession(accession)

        if (
            detected["database"] == "GEO"
            and detected["type"] in {"Series", "Sample"}
        ):
            text = self.geo_client.fetch(
                detected["accession"]
            )

            return self.geo_parser.parse(text)

        summary = self.client.fetch(accession)

        record = summary[0]

        runs = record["Runs"]
        accession = accession.strip().upper()
        if accession.startswith(("SRR", "ERR", "DRR")):
            root = ET.fromstring(f"<ROOT>{runs}</ROOT>")
            matching = [node for node in root.findall("Run") if node.get("acc") == accession]
            if not matching:
                raise ValueError(f"The response did not contain requested run {accession}")
            runs = ET.tostring(matching[0], encoding="unicode")
        return self.parser.parse(record["ExpXml"], runs)

    def recover_library_methods(self, metadata):
        """Fill a gap in broad SRA descriptions with one exact package lookup."""
        experiment = metadata.experiment
        strategy = str(experiment.library_strategy or "").upper().replace("-", "_")
        source = str(experiment.library_source or "").upper().replace(" ", "_")
        if strategy not in {"RNA_SEQ", "SSRNA_SEQ", "OTHER"} or source not in {"", "OTHER", "TRANSCRIPTOMIC"}:
            return
        if getattr(metadata, "study_experiments", None) or getattr(experiment, "package_methods", ""):
            return
        if any(str(s.get("sample_protocol") or "").strip() for s in verified_samples(metadata)):
            return
        protocol = str(experiment.construction_protocol or "").strip()
        if len(protocol) >= 40:
            return
        accession = str(experiment.accession or "").strip().upper()
        if re.fullmatch(r"(?:SRX|ERX|DRX)\d+", accession):
            methods = self.client.fetch_experiment_methods(accession)
            if isinstance(methods, str) and methods.strip():
                experiment.package_methods = methods.strip()

    # Compatibility with callers using the former targeted-only lookup.
    recover_targeted_library_methods = recover_library_methods

    def fetch_linked_geo_assay_context(self, metadata):
        """Resolve a GEO sample explicitly named by an SRA experiment title.

        Modality interpretation may use the returned GEO context only when
        the sample's SRA relation matches this experiment or run. An
        unverified title match is retained for audit but cannot override the
        SRA classification.
        """
        title = str(getattr(getattr(metadata, "experiment", None), "title", "") or "")
        match = re.search(r"\bGSM\d+\b", title, re.I)
        if not match:
            return None

        gsm = match.group(0).upper()
        sample = self.fetch(gsm)
        related_sra = str(getattr(getattr(sample, "experiment", None), "accession", "") or "").upper()
        expected = {
            str(value or "").strip().upper()
            for value in (
                getattr(getattr(metadata, "experiment", None), "accession", ""),
                getattr(getattr(metadata, "run", None), "accession", ""),
            )
            if str(value or "").strip()
        }
        relation_verified = bool(related_sra and related_sra in expected)
        series_accession = str(getattr(getattr(sample, "study", None), "accession", "") or "").upper()
        series = None
        series_warning = ""
        if relation_verified and series_accession.startswith("GSE"):
            try:
                series = self.fetch(series_accession)
            except Exception as exc:
                series_warning = f"Could not retrieve linked GEO Series {series_accession}: {type(exc).__name__}: {exc}"

        return {
            "source_repository": "NCBI GEO",
            "sample_accession": gsm,
            "sample_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}",
            "sample_title": str(getattr(getattr(sample, "sample", None), "name", "") or getattr(getattr(sample, "experiment", None), "title", "")),
            "sample_description": str(getattr(getattr(sample, "sample", None), "description", "") or ""),
            "sample_protocol": str(getattr(getattr(sample, "experiment", None), "construction_protocol", "") or ""),
            "sample_library_source": str(getattr(getattr(sample, "experiment", None), "library_source", "") or ""),
            "sample_library_strategy": str(getattr(getattr(sample, "experiment", None), "library_strategy", "") or ""),
            "linked_sra_accession": related_sra,
            "series_accession": series_accession,
            "series_url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={series_accession}" if series_accession else "",
            "series_title": str(getattr(getattr(series, "study", None), "title", "") or ""),
            "series_description": str(getattr(getattr(series, "study", None), "description", "") or ""),
            "series_warning": series_warning,
            "relationship_verified": relation_verified,
        }

    # ---------------------------------------------------------
    # Study-level retrieval
    # ---------------------------------------------------------

    # GEO study-level retrieval

    def fetch_geo_study(
        self,
        accession: str,
        max_samples: int = 100,
        resolve_sra: bool = False,
        progress_callback=None,
    ):
        """
        Retrieve a GEO Series and its explicitly listed GSM samples.
        """
        detected = detect_accession(accession)

        if not (
            detected["database"] == "GEO"
            and detected["type"] == "Series"
        ):
            raise ValueError(
                "fetch_geo_study() requires a GEO Series "
                f"accession (GSE), not '{accession}'."
            )

        if max_samples < 1:
            raise ValueError(
                "max_samples must be at least 1."
            )

        series_text = self.geo_client.fetch(
            detected["accession"]
        )

        series_metadata = self.geo_parser.parse(
            series_text
        )

        all_sample_accessions = self.geo_parser.sample_accessions(series_text)
        sample_accessions = all_sample_accessions[:max_samples]
        failures = []

        study_experiments = []
        link_failures = []

        geo_records = []
        for sample_index, sample_accession in enumerate(sample_accessions, start=1):
            try:
                sample_text = self.geo_client.fetch(sample_accession)
                metadata = self.geo_parser.parse(sample_text)
            except Exception as exc:
                failures.append({"accession": sample_accession, "error": str(exc)})
                if progress_callback:
                    progress_callback("Retrieving GEO samples", sample_index, len(sample_accessions))
                continue
            geo_records.append(metadata)
            if progress_callback:
                progress_callback("Retrieving GEO samples", sample_index, len(sample_accessions))

        linked_accessions = list(dict.fromkeys(
            metadata.experiment.accession.strip().upper()
            for metadata in geo_records
            if metadata.experiment.accession
        ))
        batch_records = {}
        if resolve_sra and linked_accessions:
            fetch_many = getattr(self.client, "fetch_many", None)
            if callable(fetch_many):
                try:
                    candidate_records = fetch_many(linked_accessions)
                    if isinstance(candidate_records, dict):
                        batch_records = candidate_records
                except Exception:
                    # Per-accession fallback below preserves partial success.
                    batch_records = {}

        for metadata in geo_records:
            runs = []
            run_details = []
            experiment_accession = metadata.experiment.accession.strip().upper()
            if resolve_sra and experiment_accession:
                summaries = batch_records.get(experiment_accession, [])
                try:
                    if not summaries:
                        summaries = self.client.fetch(experiment_accession)
                    linked_records = self.parser.parse_study_experiments(summaries)
                    exact = [item for item in linked_records
                             if item.experiment_accession.strip().upper() == experiment_accession]
                    if not exact:
                        raise ValueError("SRA response did not match the GEO experiment link")
                    runs = list(dict.fromkeys(run for item in exact for run in item.run_accessions))
                    run_details_by_accession = {}
                    for item in exact:
                        for detail in getattr(item, "run_details", []) or []:
                            run_id = str(detail.get("accession", "")).strip().upper()
                            if run_id:
                                run_details_by_accession[run_id] = detail
                    run_details = list(run_details_by_accession.values())
                    matching_summary = None
                    for summary in summaries:
                        candidate = self.parser.parse_study_experiments([summary])
                        if any(item.experiment_accession.strip().upper() == experiment_accession
                               for item in candidate):
                            matching_summary = summary[0] if isinstance(summary, (list, tuple)) else summary
                            break
                    if matching_summary is None:
                        raise ValueError("Matching SRA experiment metadata was not returned")
                    linked_metadata = self.parser.parse(
                        matching_summary["ExpXml"], matching_summary.get("Runs", "")
                    )
                    for field_name in ("layout", "platform", "instrument", "library_source",
                                       "library_selection", "construction_protocol"):
                        if not getattr(metadata.experiment, field_name):
                            setattr(metadata.experiment, field_name,
                                    getattr(linked_metadata.experiment, field_name))
                except Exception as exc:
                    link_failures.append({"accession": experiment_accession, "error": str(exc)})
            elif resolve_sra:
                link_failures.append({"accession": metadata.sample.accession,
                                      "error": "No SRA link supplied"})
            study_experiments.append(
                StudyExperiment(
                    sample_accession=metadata.sample.accession,
                    biosample_accession=metadata.sample.biosample,
                    experiment_accession=metadata.experiment.accession,
                    experiment_title=metadata.experiment.title,
                    library_strategy=metadata.experiment.library_strategy,
                    organism=metadata.sample.organism,
                    sample_name=metadata.sample.name,
                    run_accessions=runs,
                    run_details=run_details,
                    library_source=metadata.experiment.library_source,
                    library_selection=metadata.experiment.library_selection,
                    construction_protocol=metadata.experiment.construction_protocol,
                    platform=metadata.experiment.platform,
                    instrument=metadata.experiment.instrument,
                    layout=metadata.experiment.layout,
                    sample_attributes=metadata.sample.attributes,
                )
            )

        series_metadata.study_experiments = study_experiments

        return {
            "metadata": series_metadata,
            "sample_accessions": sample_accessions,
            "total_samples_listed": len(all_sample_accessions),
            "truncated": len(all_sample_accessions) > max_samples,
            "retrieval_failures": failures,
            "link_failures": link_failures,
            "sra_resolution_attempted": resolve_sra,
            "study_experiments": study_experiments,
        }

    def fetch_study(
        self,
        accession: str,
        max_results: int = 1000,
        include_count: bool = False,
        progress_callback=None,
    ):
        """
        Retrieve all experiment records belonging to a study.

        Parameters
        ----------
        accession : str
            Study-level accession such as SRP, ERP, or DRP.

        Returns
        -------
        list[StudyExperiment]
            Experiment-level records associated with the study.
        """

        if max_results <= 0:
            raise ValueError(
                "max_results must be greater than zero."
            )

        options = {"max_results": max_results}
        if progress_callback:
            options["progress_callback"] = progress_callback
        if include_count:
            options["include_count"] = True
        try:
            summaries = self.client.fetch_study(accession, **options)
        except TypeError as exc:
            if "progress_callback" not in options or "progress_callback" not in str(exc):
                raise
            options.pop("progress_callback", None)
            summaries = self.client.fetch_study(accession, **options)

        total_count = None
        if include_count:
            summaries, total_count = summaries

        records = self.parser.parse_study_experiments(summaries)
        return (records, total_count) if include_count else records

    # ---------------------------------------------------------
    # PUBLIC API (STABLE)
    # ---------------------------------------------------------

    def fetch_linked_sra_records(
        self,
        accession: str,
        max_records: int = 500,
        progress_callback=None,
    ) -> dict:
        """
        Discover experiment/run records through the accession's parent study.

        This method uses the study relationship reported by the existing
        metadata parser. It does not guarantee that every link shown on
        an NCBI webpage has been retrieved.

        Parameters
        ----------
        accession : str
            Starting SRA run, experiment or study accession, or a GEO Series.
        max_records : int
            Maximum number of experiment records returned to the caller.
            Defaults to 500.

        Returns
        -------
        dict
            Starting accession, parent study accession, experiment records,
            unique experiment/run counts, and a truncation indicator.
        """
        accession = accession.strip().upper()

        if max_records <= 0:
            raise ValueError(
                "max_records must be greater than zero."
            )

        if not accession:
            raise ValueError(
                "A starting accession is required."
            )

        if accession.startswith("GSE"):
            geo_options = {
                "max_samples": max_records,
                "resolve_sra": True,
            }
            if progress_callback is not None:
                geo_options["progress_callback"] = progress_callback
            context = self.fetch_geo_study(accession, **geo_options)
            records = []
            errors = list(context.get("retrieval_failures", []))
            errors.extend(context.get("link_failures", []))
            seen = set()
            for sample in context["study_experiments"]:
                linked = (sample.experiment_accession or "").strip().upper()
                if not linked:
                    errors.append({"accession": sample.sample_accession,
                                   "error": "No SRA experiment link in GEO sample"})
                    continue
                if linked in seen:
                    continue
                seen.add(linked)
                records.append(sample)
            retrieved_count = len(records)
            selected_records = records[:max_records]
            truncated = bool(context.get("truncated", False) or retrieved_count > max_records)
            runs = {
                run
                for record in selected_records
                for run in record.run_accessions
                if run
            }
            return {
                "starting_accession": accession, "study_accession": accession,
                "experiments": selected_records, "experiment_count": len(selected_records),
                # No matching run is an unknown count when the linked SRA
                # lookup failed or yielded no run records, not a confirmed 0.
                "run_count": len(runs) if runs else None,
                "truncated": truncated, "max_records": max_records,
                "study_records_retrieved": retrieved_count,
                "study_retrieval_limit": max_records,
                "study_retrieval_cap_reached": truncated,
                "retrieval_scope": "geo_sample_links", "retrieval_errors": errors,
                "complete_link_coverage_verified": False,
            }

        metadata = self.fetch(accession)
        study = getattr(metadata, "study", None)
        study_accession = (
            getattr(study, "accession", "") or ""
        ).strip().upper()

        if not study_accession:
            raise ValueError(
                f"No parent study accession could be resolved for "
                f"'{accession}'. Linked-record discovery requires a "
                "parent study."
            )

        retrieval_limit = 1000
        study_options = {"max_results": retrieval_limit}
        if progress_callback is not None:
            study_options["progress_callback"] = progress_callback
        records = self.fetch_study(study_accession, **study_options)
        records = list(records or [])

        # Remove duplicate experiment records while preserving order.
        unique_records = []
        seen_experiments = set()

        for record in records:
            experiment_accession = (
                getattr(record, "experiment_accession", "") or ""
            ).strip().upper()

            # Retain records with no accession, but do not deduplicate
            # them by an empty identifier.
            if experiment_accession:
                if experiment_accession in seen_experiments:
                    continue
                seen_experiments.add(experiment_accession)

            unique_records.append(record)

        truncated = len(unique_records) > max_records
        selected_records = unique_records[:max_records]

        unique_runs = {
            run.strip().upper()
            for record in selected_records
            for run in (getattr(record, "run_accessions", []) or [])
            if isinstance(run, str) and run.strip()
        }

        return {
            "starting_accession": accession,
            "study_accession": study_accession,
            "experiments": selected_records,
            "experiment_count": len(selected_records),
            "run_count": len(unique_runs),
            "truncated": truncated,
            "max_records": max_records,
            "study_records_retrieved": len(records),
            "study_retrieval_limit": retrieval_limit,
            "study_retrieval_cap_reached": len(records) >= retrieval_limit,
            "retrieval_scope": "parent_study",
            "complete_link_coverage_verified": False,
        }

    def fetch_experiment_at_a_glance(
        self,
        accession: str,
        progress_callback=None,
    ):
        """
        Retrieve the study-level information required to build
        an Experiment-at-a-Glance summary.

        Returns
        -------
        dict
            Contains study experiments and associated BioProject
            title/description.
        """

        study_experiments, total_experiment_count = self.fetch_study(
            accession, include_count=True, progress_callback=progress_callback
        )

        project_accession = ""

        if study_experiments:
            first = study_experiments[0]

            # BioProject accession is not currently stored in
            # StudyExperiment, so obtain it from the canonical
            # single-record metadata retrieval.
            metadata = self.fetch(accession)

            project_accession = (
                metadata.project.accession
            )

        project_title = ""
        project_description = ""

        if project_accession:
            bioproject_xml = (
                self.client.fetch_bioproject(
                    project_accession
                )
            )

            (
                project_title,
                project_description,
            ) = self.parser.parse_bioproject(
                bioproject_xml
            )

        return {
            "study_experiments": study_experiments,
            "total_experiment_count": total_experiment_count,
            "experiments_truncated": (
                total_experiment_count is not None
                and len(study_experiments) < total_experiment_count
            ),
            "project_accession": project_accession,
            "project_title": project_title,
            "project_description": project_description,
        }


    def search(
        self,
        organism: str,
        strategy: str = "RNA-Seq",
        layout: Optional[str] = None,
        platform: Optional[str] = None,
        source: Optional[str] = None,
        selection: Optional[str] = None,
        max_results: int = 20,
        diversity: str = "project",
    ):
        """
        Search public sequencing datasets.

        Optional metadata filters use case-insensitive
        exact matching and are applied after retrieval.

        diversity:
            "project": best-scoring record per project
            "study": one record per study
            "run": preserve individual records

        Filtering occurs after retrieval, so fewer than
        max_results records may be returned.
        """


        allowed_diversity = {"project", "study", "run"}
        if diversity not in allowed_diversity:
            raise ValueError(
                f"Unsupported diversity '{diversity}'. "
                f"Choose one of: {', '.join(sorted(allowed_diversity))}."
            )

        if max_results < 1:
            raise ValueError("max_results must be at least 1.")

        query = (
            f'"{organism}"[Organism] '
            f'AND "{strategy}" '
            f'AND public[Access]'
        )

        summaries = self.client.search(
            query=query,
            max_results=max_results,
        )

        metadata_list = []

        for summary in summaries:
            # Entrez ESummary returns a list of documents for each search hit.
            records = summary if isinstance(summary, (list, tuple)) else [summary]
            for record in records:
                try:
                    if isinstance(record, dict):
                        metadata = self.parser.parse(record["ExpXml"], record.get("Runs", ""))
                    else:
                        metadata = self.parser.parse(record)
                    metadata_list.append(metadata)
                except (KeyError, TypeError, ValueError, ET.ParseError):
                    continue
        if summaries and not metadata_list:
            raise ValueError("SRA returned records, but none could be read. Try a known accession.")

        filters = (
            ("layout", layout),
            ("platform", platform),
            ("library_source", source),
            ("library_selection", selection),
        )

        for field_name, expected in filters:
            if expected is None:
                continue

            expected_value = str(expected).strip().casefold()

            metadata_list = [
                metadata
                for metadata in metadata_list
                if str(
                    getattr(
                        metadata.experiment,
                        field_name,
                        "",
                    ) or ""
                ).strip().casefold() == expected_value
            ]

        if diversity == "project":
            metadata_list = DatasetRanker.best_per_project(
                metadata_list
            )
        elif diversity == "study":
            metadata_list = DatasetDiversity.unique_studies(
                metadata_list
            )

        return metadata_list
