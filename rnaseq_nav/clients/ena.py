"""Small ENA file-report client for read-file preflight checks.

This client retrieves file locations and repository-reported sizes only.
It does not download reads or assess sequence quality.
"""

from __future__ import annotations

import csv
import io
from typing import Any

import requests


class ENAClient:
    """Retrieve public FASTQ file metadata for SRA run accessions."""

    FILE_REPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
    FIELDS = (
        "run_accession",
        "fastq_ftp",
        "fastq_md5",
        "fastq_bytes",
        "read_count",
        "base_count",
        "library_layout",
        "instrument_platform",
        "instrument_model",
    )

    def __init__(self, timeout: int = 30):
        self.timeout = timeout

    @staticmethod
    def _split(value: str) -> list[str]:
        return [part.strip() for part in (value or "").split(";") if part.strip()]

    @staticmethod
    def _http_url(value: str) -> str:
        value = (value or "").strip()
        if value.startswith("ftp://"):
            return "http://" + value[len("ftp://"):]
        if value.startswith("//"):
            return "https:" + value
        if value and "://" not in value:
            return "https://" + value
        return value

    def _fetch_batch(self, accessions: list[str]) -> list[dict[str, str]]:
        response = requests.get(
            self.FILE_REPORT_URL,
            params={
                "accession": ",".join(accessions),
                "result": "read_run",
                "fields": ",".join(self.FIELDS),
                "format": "tsv",
                "download": "true",
            },
            timeout=self.timeout,
        )
        response.raise_for_status()
        return list(csv.DictReader(io.StringIO(response.text), delimiter="\t"))

    def fetch_run_files(
        self,
        run_accessions: list[str],
        batch_size: int = 100,
    ) -> dict[str, dict[str, Any]]:
        """Return ENA file metadata keyed by exact run accession.

        Missing runs are retained with an explicit status so callers can
        distinguish a failed lookup from a run with no FASTQ file listing.
        """
        accessions = list(dict.fromkeys(
            str(value).strip().upper()
            for value in run_accessions
            if str(value).strip()
        ))
        if batch_size <= 0:
            raise ValueError("batch_size must be greater than zero.")

        results: dict[str, dict[str, Any]] = {
            accession: {
                "run_accession": accession,
                "availability": "No ENA FASTQ file record found",
                "fastq_files": [],
                "fastq_bytes_total": None,
                "read_count": "",
                "base_count": "",
                "library_layout": "",
                "instrument_platform": "",
                "instrument_model": "",
            }
            for accession in accessions
        }

        for offset in range(0, len(accessions), batch_size):
            batch = accessions[offset:offset + batch_size]
            for row in self._fetch_batch(batch):
                accession = (row.get("run_accession") or "").strip().upper()
                if accession not in results:
                    continue

                urls = self._split(row.get("fastq_ftp", ""))
                checksums = self._split(row.get("fastq_md5", ""))
                sizes = self._split(row.get("fastq_bytes", ""))
                files = []
                for index, url in enumerate(urls):
                    try:
                        size = int(sizes[index]) if index < len(sizes) and sizes[index] else None
                    except (TypeError, ValueError):
                        size = None
                    files.append({
                        "url": self._http_url(url),
                        "md5": checksums[index] if index < len(checksums) else "",
                        "bytes": size,
                    })

                known_sizes = [item["bytes"] for item in files if item["bytes"] is not None]
                results[accession] = {
                    "run_accession": accession,
                    "availability": "FASTQ files listed" if files else "No FASTQ URL listed",
                    "fastq_files": files,
                    "fastq_bytes_total": sum(known_sizes) if known_sizes else None,
                    "read_count": row.get("read_count", ""),
                    "base_count": row.get("base_count", ""),
                    "library_layout": row.get("library_layout", ""),
                    "instrument_platform": row.get("instrument_platform", ""),
                    "instrument_model": row.get("instrument_model", ""),
                }

        return results
