"""
RNASeq Navigator

SRA Parser
==========

Version: 2.0

Purpose
-------
Parse the ExpXml and Runs XML returned by the NCBI
SRA ESummary API into RNASeq Navigator Metadata objects.

Author:
RNASeq Navigator Project
"""

import xml.etree.ElementTree as ET

from rnaseq_nav.models import Metadata, StudyExperiment


def _organism_name(element):
    if element is None:
        return ""
    return (element.get("ScientificName") or "").strip() or (element.get("CommonName") or "").strip()


def _optional_int(value):
    try:
        return int(value) if value not in (None, "") else None
    except (TypeError, ValueError):
        return None


class SRAParser:
    """
    Parser for NCBI SRA metadata.
    """

    def parse_bioproject(
        self,
        bioproject_xml,
    ) -> tuple[str, str]:
        """
        Parse BioProject XML and return the project title
        and description.

        Returns
        -------
        tuple[str, str]
            (title, description)
        """

        if not bioproject_xml:
            return "", ""

        if isinstance(bioproject_xml, bytes):
            bioproject_xml = bioproject_xml.decode(
                "utf-8",
                errors="replace",
            )

        root = ET.fromstring(bioproject_xml)

        title = ""
        description = ""

        title_node = root.find(
            ".//ProjectDescr/Title"
        )

        if title_node is not None and title_node.text:
            title = title_node.text.strip()

        description_node = root.find(
            ".//ProjectDescr/Description"
        )

        if (
            description_node is not None
            and description_node.text
        ):
            description = description_node.text.strip()

        return title, description


    def parse_study_experiments(self, summaries) -> list[StudyExperiment]:
        """
        Parse study-level ESummary records into StudyExperiment objects.

        Each ESummary record represents an SRA experiment and may
        contain one or more associated runs.
        """

        study_experiments = []

        for summary_wrapper in summaries:

            if not summary_wrapper:
                continue

            # NCBI ESummary responses can have two shapes:
            # 1. The historical single-record wrapper: [record]
            # 2. A direct record returned from batched ESummary requests.
            #
            # Preserve support for the original representation while
            # accepting the direct batched representation.
            if isinstance(summary_wrapper, (list, tuple)):
                if not summary_wrapper:
                    continue
                record = summary_wrapper[0]
            else:
                record = summary_wrapper

            if not hasattr(record, "get"):
                continue

            expxml = record.get("ExpXml", "")
            runs_xml = record.get("Runs", "")

            if not expxml:
                continue

            root = ET.fromstring(
                f"<ROOT>{expxml}</ROOT>"
            )

            sample = root.find("Sample")
            biosample = root.find("Biosample")
            experiment = root.find("Experiment")
            organism = root.find("Organism")

            sample_accession = ""
            biosample_accession = ""
            experiment_accession = ""
            experiment_title = ""
            library_strategy = ""
            sample_name = ""

            if sample is not None:
                sample_accession = sample.attrib.get(
                    "acc", ""
                )
                sample_name = sample.attrib.get(
                    "name", ""
                )

            if biosample is not None and biosample.text:
                biosample_accession = (
                    biosample.text.strip()
                )

            if experiment is not None:
                experiment_accession = experiment.attrib.get(
                    "acc", ""
                )
                experiment_title = experiment.attrib.get(
                    "name", ""
                )

            library_descriptor = root.find(
                "Library_descriptor"
            )

            if library_descriptor is not None:
                strategy = library_descriptor.find(
                    "LIBRARY_STRATEGY"
                )

                if strategy is not None and strategy.text:
                    library_strategy = strategy.text.strip()

            organism_name = _organism_name(organism)

            run_accessions = []
            run_details = []

            if runs_xml:
                run_root = ET.fromstring(
                    f"<ROOT>{runs_xml}</ROOT>"
                )

                for run in run_root.findall("Run"):
                    accession = run.attrib.get(
                        "acc", ""
                    )

                    if accession:
                        public_text = run.attrib.get("is_public")
                        run_accessions.append(
                            accession
                        )
                        run_details.append({
                            "accession": accession,
                            "total_spots": _optional_int(run.attrib.get("total_spots")),
                            "total_bases": _optional_int(run.attrib.get("total_bases")),
                            "public": (
                                public_text.lower() == "true"
                                if public_text is not None
                                else None
                            ),
                        })

            study_experiments.append(
                StudyExperiment(
                    sample_accession=sample_accession,
                    biosample_accession=biosample_accession,
                    experiment_accession=experiment_accession,
                    experiment_title=experiment_title,
                    library_strategy=library_strategy,
                    run_accessions=run_accessions,
                    run_details=run_details,
                    organism=organism_name,
                    sample_name=sample_name,
                )
            )

        return study_experiments


    def parse(self, expxml: str, runs_xml: str = "") -> Metadata:
        """
        Parse ExpXml and Runs XML into a Metadata object.

        Parameters
        ----------
        expxml : str
            XML stored in the ExpXml field.

        runs_xml : str
            XML stored in the Runs field.

        Returns
        -------
        Metadata
        """

        metadata = Metadata()

        # ==========================================================
        # Parse ExpXml
        # ==========================================================

        root = ET.fromstring(f"<ROOT>{expxml}</ROOT>")

        # ----------------------------------------------------------
        # Summary
        # ----------------------------------------------------------

        summary = root.find("Summary")

        if summary is not None:

            title = summary.find("Title")

            if title is not None and title.text:
                metadata.experiment.title = title.text.strip()

            platform = summary.find("Platform")

            if platform is not None:

                if platform.text:
                    metadata.experiment.platform = (
                        platform.text.strip()
                    )

                instrument_model = platform.attrib.get(
                    "instrument_model"
                )

                if instrument_model:
                    metadata.experiment.instrument = (
                        instrument_model
                    )

            statistics = summary.find("Statistics")

            if statistics is not None:

                total_spots = statistics.attrib.get(
                    "total_spots"
                )

                total_bases = statistics.attrib.get(
                    "total_bases"
                )

                if total_spots:
                    metadata.run.total_spots = int(
                        total_spots
                    )

                if total_bases:
                    metadata.run.total_bases = int(
                        total_bases
                    )

        # ----------------------------------------------------------
        # Study
        # ----------------------------------------------------------

        study = root.find("Study")

        if study is not None:
            metadata.study.accession = (
                study.attrib.get("acc", "")
            )
            metadata.study.title = study.attrib.get("name", "")

        # ----------------------------------------------------------
        # Experiment
        # ----------------------------------------------------------

        experiment = root.find("Experiment")

        if experiment is not None:
            metadata.experiment.accession = (
                experiment.attrib.get("acc", "")
            )

        # ----------------------------------------------------------
        # Organism
        # ----------------------------------------------------------

        organism = root.find("Organism")

        metadata.sample.organism = _organism_name(organism)

        # ----------------------------------------------------------
        # Sample
        # ----------------------------------------------------------

        sample = root.find("Sample")

        if sample is not None:
            metadata.sample.accession = (
                sample.attrib.get("acc", "")
            )

        # ----------------------------------------------------------
        # Instrument
        # ----------------------------------------------------------

        instrument = root.find("Instrument")

        if (
            instrument is not None
            and not metadata.experiment.instrument
        ):

            if instrument.attrib:

                first_key = next(
                    iter(instrument.attrib)
                )

                metadata.experiment.instrument = (
                    instrument.attrib[first_key]
                )

        # ----------------------------------------------------------
        # Library Descriptor
        # ----------------------------------------------------------

        library = root.find("Library_descriptor")

        if library is not None:

            metadata.experiment.library_name = library.findtext("LIBRARY_NAME", "").strip()

            strategy = library.find(
                "LIBRARY_STRATEGY"
            )

            if (
                strategy is not None
                and strategy.text
            ):
                metadata.experiment.library_strategy = (
                    strategy.text.strip()
                )

            source = library.find(
                "LIBRARY_SOURCE"
            )

            if (
                source is not None
                and source.text
            ):
                metadata.experiment.library_source = (
                    source.text.strip()
                )

            selection = library.find(
                "LIBRARY_SELECTION"
            )

            if (
                selection is not None
                and selection.text
            ):
                metadata.experiment.library_selection = (
                    selection.text.strip()
                )

            protocol = library.find(
                "LIBRARY_CONSTRUCTION_PROTOCOL"
            )

            if (
                protocol is not None
                and protocol.text
            ):
                metadata.experiment.construction_protocol = (
                    protocol.text.strip()
                )

            layout = library.find(
                "LIBRARY_LAYOUT"
            )

            if layout is not None:

                if layout.find("PAIRED") is not None:
                    metadata.experiment.layout = (
                        "PAIRED"
                    )

                elif layout.find("SINGLE") is not None:
                    metadata.experiment.layout = (
                        "SINGLE"
                    )

        # ----------------------------------------------------------
        # BioProject
        # ----------------------------------------------------------

        bioproject = root.find("Bioproject")

        if (
            bioproject is not None
            and bioproject.text
        ):
            metadata.project.accession = (
                bioproject.text.strip()
            )

        # ----------------------------------------------------------
        # BioSample
        # ----------------------------------------------------------

        biosample = root.find("Biosample")

        if (
            biosample is not None
            and biosample.text
        ):
            metadata.sample.biosample = (
                biosample.text.strip()
            )

        # ==========================================================
        # Parse Runs XML
        # ==========================================================

        if runs_xml:
            run_root = ET.fromstring(f"<ROOT>{runs_xml}</ROOT>")
            for run in run_root.findall("Run"):
                public_text = run.attrib.get("is_public")
                static_data_text = run.attrib.get("static_data_available")
                metadata.run_details.append({
                    "accession": run.attrib.get("acc", ""),
                    "total_spots": _optional_int(run.attrib.get("total_spots")),
                    "total_bases": _optional_int(run.attrib.get("total_bases")),
                    "public": (
                        public_text.lower() == "true"
                        if public_text is not None
                        else None
                    ),
                    "cluster": run.attrib.get("cluster_name", ""),
                    "static_data": (
                        static_data_text.lower() == "true"
                        if static_data_text is not None
                        else None
                    ),
                })

            if metadata.run_details:
                first_run = metadata.run_details[0]
                metadata.run.accession = first_run.get("accession", "")
                if first_run.get("total_spots") is not None:
                    metadata.run.total_spots = first_run["total_spots"]
                if first_run.get("total_bases") is not None:
                    metadata.run.total_bases = first_run["total_bases"]
                if first_run.get("public") is not None:
                    metadata.run.public = first_run["public"]
                metadata.run.cluster = first_run.get("cluster", "")
                if first_run.get("static_data") is not None:
                    metadata.run.static_data = first_run["static_data"]

        return metadata
