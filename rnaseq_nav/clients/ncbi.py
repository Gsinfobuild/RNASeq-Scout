"""
RNASeq Navigator

NCBI Entrez Client

Version 2.1

Purpose
-------
Provides a reusable interface for retrieving RNA-seq
metadata from the NCBI Sequence Read Archive (SRA).

Public API
----------
fetch(accession)
    Retrieve one dataset by accession.

search(query)
    Search SRA using an Entrez query.
"""

from __future__ import annotations

import re
import time
import xml.etree.ElementTree as ET
from typing import List

from Bio import Entrez


class NCBIClient:
    """
    Client for retrieving RNA-seq metadata from NCBI.
    """

    # -----------------------------------------------------

    def __init__(
        self,
        email: str,
        api_key: str | None = None,
        verbose: bool = False,
    ):

        self.email = email
        self.api_key = api_key
        self.verbose = verbose

        Entrez.email = email
        Entrez.tool = "RNASeq-Navigator"

        if api_key:
            Entrez.api_key = api_key

    # -----------------------------------------------------
    # Logger
    # -----------------------------------------------------

    def _log(
        self,
        message: str,
        level: str = "INFO",
    ):

        if self.verbose:
            print(f"[{level}] {message}")

    # -----------------------------------------------------
    # Internal helper
    # -----------------------------------------------------

    def _fetch_summary(self, uid: str):
        """
        Retrieve one parsed ESummary record.
        """

        handle = Entrez.esummary(
            db="sra",
            id=uid,
            retmode="xml",
        )

        try:
            summary = Entrez.read(handle)
        finally:
            handle.close()

        return summary

    # -----------------------------------------------------
    # Fetch one accession
    # -----------------------------------------------------

    def fetch(self, accession: str):
        """
        Retrieve one SRA record by accession.

        Supports:
            SRR, SRX, SRP
            ERR, ERX, ERP
            DRR, DRX, DRP
            PRJNA, PRJEB, PRJDB
            SAMN, SAMEA, SAMD
        """

        self._log(f"Searching accession: {accession}")

        try:

            handle = Entrez.esearch(
                db="sra",
                term=accession,
                retmode="xml",
            )

            try:
                result = Entrez.read(handle)
            finally:
                handle.close()

            ids = result.get("IdList", [])

            if not ids:
                raise ValueError(
                    f"No SRA record found for '{accession}'."
                )

            uid = ids[0]

            self._log(f"UID = {uid}")

            return self._fetch_summary(uid)

        except Exception as error:

            raise RuntimeError(
                f"Failed to retrieve '{accession}'. "
                f"{type(error).__name__}: {error}"
            ) from error

    def fetch_experiment_methods(self, accession: str) -> str:
        """Retrieve the protocol and design text from one exact SRA experiment package."""
        if not re.fullmatch(r"(?:SRX|ERX|DRX)\d+", accession):
            raise ValueError("Expected an SRA experiment accession")
        with Entrez.esearch(db="sra", term=f"{accession}[ACCN]", retmode="xml") as handle:
            ids = Entrez.read(handle).get("IdList", [])
        if not ids:
            return ""
        with Entrez.efetch(db="sra", id=",".join(ids[:5]), rettype="full", retmode="xml") as handle:
            root = ET.parse(handle).getroot()
        for experiment in root.iter("EXPERIMENT"):
            if experiment.get("accession") != accession:
                continue
            design = experiment.find("DESIGN")
            if design is None:
                return ""
            methods = (
                design.findtext("DESIGN_DESCRIPTION", "").strip(),
                design.findtext("LIBRARY_DESCRIPTOR/LIBRARY_CONSTRUCTION_PROTOCOL", "").strip(),
            )
            return "\n".join(dict.fromkeys(method for method in methods if method))
        return ""

    def fetch_many(self, accessions: list[str], batch_size: int = 200) -> dict:
        """Fetch SRA experiment records for several accessions in batches.

        Results are keyed only by exact experiment accessions parsed from
        ExpXml. A search hit that merely mentions an accession is discarded.
        """
        requested = list(dict.fromkeys(
            str(value).strip().upper() for value in accessions if str(value).strip()
        ))
        if not requested:
            return {}
        if batch_size <= 0:
            raise ValueError("batch_size must be greater than zero.")

        from rnaseq_nav.parsers.sra_parser import SRAParser

        try:
            found = {accession: [] for accession in requested}
            parser = SRAParser()
            # Bound the search expression size for Entrez request URLs.
            for query_offset in range(0, len(requested), 25):
                query_accessions = requested[query_offset:query_offset + 25]
                term = " OR ".join(f"{value}[All Fields]" for value in query_accessions)
                handle = Entrez.esearch(
                    db="sra", term=term, retmax=max(100, len(query_accessions) * 5), retmode="xml"
                )
                try:
                    result = Entrez.read(handle)
                finally:
                    handle.close()
                uids = list(result.get("IdList", []))
                for offset in range(0, len(uids), batch_size):
                    batch = uids[offset:offset + batch_size]
                    handle = Entrez.esummary(db="sra", id=",".join(batch), retmode="xml")
                    try:
                        summaries = Entrez.read(handle)
                    finally:
                        handle.close()
                    if not isinstance(summaries, (list, tuple)):
                        summaries = [summaries]
                    for summary in summaries:
                        for record in parser.parse_study_experiments([summary]):
                            accession = record.experiment_accession.strip().upper()
                            if accession in found and summary not in found[accession]:
                                found[accession].append(summary)
                    if offset + batch_size < len(uids):
                        time.sleep(0.11 if self.api_key else 0.34)
                if query_offset + 25 < len(requested):
                    time.sleep(0.11 if self.api_key else 0.34)
            return {key: value for key, value in found.items() if value}
        except Exception as error:
            raise RuntimeError(
                f"Failed to retrieve batched SRA accessions. {type(error).__name__}: {error}"
            ) from error

    # -----------------------------------------------------
    # Fetch all records belonging to a study
    # -----------------------------------------------------

    def fetch_study(
        self,
        accession: str,
        max_results: int = 1000,
        batch_size: int = 200,
        include_count: bool = False,
        progress_callback=None,
    ) -> List | tuple[List, int]:

        """
        Retrieve SRA records belonging to a study accession.

        NCBI first returns the matching SRA UIDs through ESearch.
        The UIDs are then retrieved in batches using ESummary rather
        than issuing one HTTP request per UID.

        Parameters
        ----------
        accession : str
            Study-level accession such as SRP, ERP, or DRP.

        max_results : int
            Maximum number of SRA records to retrieve.

        batch_size : int
            Number of SRA UIDs sent in each ESummary request.

        include_count : bool
            When true, return (summaries, total matching SRA records).

        Returns
        -------
        List
            Parsed ESummary records.
        """

        self._log(
            f"Searching study accession: {accession}"
        )

        if max_results <= 0:
            raise ValueError(
                "max_results must be greater than zero."
            )

        if batch_size <= 0:
            raise ValueError(
                "batch_size must be greater than zero."
            )

        try:

            # -------------------------------------------------
            # Step 1: retrieve SRA UIDs for the study
            # -------------------------------------------------

            handle = Entrez.esearch(
                db="sra",
                term=accession,
                retmax=max_results,
                retmode="xml",
            )

            try:
                result = Entrez.read(handle)
            finally:
                handle.close()

            total_count = int(result.get("Count", 0) or 0)
            ids = list(
                result.get("IdList", [])
            )
            if not total_count:
                total_count = len(ids)

            if progress_callback:
                progress_callback("Retrieving study records", 0, len(ids))

            self._log(
                f"Study records found: {len(ids)}"
            )

            if not ids:
                raise ValueError(
                    f"No SRA records found for '{accession}'."
                )

            # -------------------------------------------------
            # Step 2: retrieve ESummary records in batches
            # -------------------------------------------------

            summaries = []

            for start in range(
                0,
                len(ids),
                batch_size,
            ):

                batch_ids = ids[
                    start:start + batch_size
                ]

                self._log(
                    "Retrieving study records "
                    f"{start + 1}-{start + len(batch_ids)} "
                    f"of {len(ids)}"
                )

                handle = Entrez.esummary(
                    db="sra",
                    id=",".join(batch_ids),
                    retmode="xml",
                )

                try:
                    batch_result = Entrez.read(
                        handle
                    )
                finally:
                    handle.close()

                # Biopython normally returns a list for
                # multi-record SRA ESummary responses.
                # Keep the fallback so a single-record response
                # is also handled safely.
                if isinstance(
                    batch_result,
                    list,
                ):
                    batch_summaries = batch_result

                elif isinstance(
                    batch_result,
                    tuple,
                ):
                    batch_summaries = list(
                        batch_result
                    )

                else:
                    batch_summaries = [
                        batch_result
                    ]

                summaries.extend(
                    batch_summaries
                )
                if progress_callback:
                    progress_callback("Retrieving study records", len(summaries), len(ids))

                # NCBI permits higher request rates with an API
                # key. Without one, retain the existing conservative
                # delay, but apply it once per HTTP request rather
                # than once per individual UID.
                if start + batch_size < len(ids):
                    if not self.api_key:
                        time.sleep(0.34)
                    else:
                        time.sleep(0.11)

            self._log(
                "Study summaries retrieved: "
                f"{len(summaries)}"
            )

            if include_count:
                return summaries, total_count
            return summaries

        except Exception as error:

            raise RuntimeError(
                f"Failed to retrieve study '{accession}'. "
                f"{type(error).__name__}: {error}"
            ) from error

    # -----------------------------------------------------
    # Fetch BioProject record
    # -----------------------------------------------------

    def fetch_bioproject(
        self,
        accession: str,
    ):
        """
        Retrieve the BioProject XML record for an accession.
        """

        self._log(
            f"Fetching BioProject: {accession}"
        )

        try:

            handle = Entrez.esearch(
                db="bioproject",
                term=accession,
                retmode="xml",
            )

            try:
                result = Entrez.read(handle)
            finally:
                handle.close()

            ids = result.get("IdList", [])

            if not ids:
                raise ValueError(
                    f"No BioProject record found for '{accession}'."
                )

            uid = ids[0]

            handle = Entrez.efetch(
                db="bioproject",
                id=uid,
                retmode="xml",
            )

            try:
                return handle.read()
            finally:
                handle.close()

        except Exception as error:

            raise RuntimeError(
                f"Failed to retrieve BioProject '{accession}'. "
                f"{type(error).__name__}: {error}"
            ) from error

    # -----------------------------------------------------
    # Fetch BioSample record
    # -----------------------------------------------------

    def fetch_biosample(
        self,
        accession: str,
    ):
        """
        Retrieve a BioSample XML record for an accession.

        Supports BioSample accessions such as SAMEA, SAMN,
        and SAMD, as well as SRA sample accessions such as
        ERS, SRS, and DRS when NCBI resolves them to a
        BioSample record.

        Parameters
        ----------
        accession : str
            BioSample or SRA sample accession.

        Returns
        -------
        bytes
            Raw BioSample XML returned by NCBI.

        Notes
        -----
        This method performs retrieval only. XML interpretation
        is handled separately by BioSampleParser.
        """

        self._log(
            f"Fetching BioSample: {accession}"
        )

        try:

            handle = Entrez.esearch(
                db="biosample",
                term=accession,
                retmode="xml",
            )

            try:
                result = Entrez.read(handle)
            finally:
                handle.close()

            ids = result.get("IdList", [])

            if not ids:
                raise ValueError(
                    f"No BioSample record found for '{accession}'."
                )

            uid = ids[0]

            self._log(
                f"BioSample UID = {uid}"
            )

            handle = Entrez.efetch(
                db="biosample",
                id=uid,
                retmode="xml",
            )

            try:
                return handle.read()
            finally:
                handle.close()

        except Exception as error:

            raise RuntimeError(
                f"Failed to retrieve BioSample '{accession}'. "
                f"{type(error).__name__}: {error}"
            ) from error

    # -----------------------------------------------------
    # Search
    # -----------------------------------------------------

    def search(
        self,
        query: str,
        max_results: int = 20,
    ) -> List:

        self._log(f"Query: {query}")

        try:

            handle = Entrez.esearch(
                db="sra",
                term=query,
                retmax=max_results,
                retmode="xml",
            )

            try:
                result = Entrez.read(handle)
            finally:
                handle.close()

            ids = result.get("IdList", [])

            self._log(f"Candidates found: {len(ids)}")

            summaries = []

            for uid in ids:

                summaries.append(
                    self._fetch_summary(uid)
                )

                # Respect NCBI rate limits
                if not self.api_key:
                    time.sleep(0.34)
                else:
                    time.sleep(0.11)

            return summaries

        except Exception as error:

            raise RuntimeError(
                f"Search failed. "
                f"{type(error).__name__}: {error}"
            ) from error
